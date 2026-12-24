// C++ source for one step of a model that is solved by assignments alone.
// @author Olumuyiwa Oluwasanmi

module nimblecas.simulation;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.tape;
import :solver;

namespace nimblecas::sim {

namespace {

using detail::fail;

auto identifier(std::string_view name) -> bool {
    const auto word = [](char c) {
        return std::isalnum(static_cast<unsigned char>(c)) != 0 || c == '_';
    };
    return !name.empty() && std::isdigit(static_cast<unsigned char>(name.front())) == 0 &&
           std::ranges::all_of(name, word);
}

auto literal(double v) -> std::string {
    // Hexadecimal digits keep every bit.
    return std::format("{}0x{:a}", std::signbit(v) ? "-" : "", std::abs(v));
}

struct Source {
    std::string name;
    detail::Solver solver;
    std::vector<std::string> states;
    detail::Values start;
    std::string body;   // the stage functions
    std::string calls;  // their use inside rates
    std::size_t stages = 0;
};

// What every variable starts from: parameters, held values, guesses and initial conditions.
auto start_of(const FlatModel& flat) -> detail::Values {
    detail::Values out;
    const auto put = [&](const std::vector<std::pair<std::string, double>>& list) {
        for (const auto& [k, v] : list) {
            out.insert_or_assign(k, v);
        }
    };
    put(flat.parameters);
    put(flat.discrete);
    for (const auto& [k, v] : detail::first_values(flat)) {
        out.try_emplace(k, v);
    }
    put(flat.initial);
    return out;
}

auto add_stage(Source& out, const detail::Stage& stage) -> Checked<void> {
    if (!stage.torn.empty()) {
        return fail(MathError::not_implemented,
                    "the equations of " + stage.origins + " are solved by iteration");
    }
    const auto function = std::format("{}_stage{}", out.name, out.stages++);
    return stage.program.to_cpp(function)
        .transform_error(detail::about("cannot write " + function))
        .transform([&](const std::string& code) {
            out.body += code;
            out.calls += std::format("    {{\n        std::array<double, {}> o{{}};\n",
                                     stage.assigned.size());
            out.calls += std::format("        {}(v, o);\n", function);
            std::size_t i = 0;
            for (const std::size_t slot : stage.assigned) {
                out.calls += std::format("        v[{}] = o[{}];\n", slot, i++);
            }
            out.calls += "    }\n";
        });
}

auto rates_and_step(Source& out, const std::string& rates_function) -> std::string {
    const std::string& name = out.name;
    const std::size_t n = out.states.size();
    std::string names;
    std::string start;
    for (const auto& state : out.states) {
        names += std::format("\"{}\", ", state);
        const auto found = out.start.find(state);
        start += literal(found == out.start.end() ? 0.0 : found->second) + ", ";
    }
    std::string text = std::format(
        "inline constexpr std::array<std::string_view, {0}> {1}_states{{{{{2}}}}};\n"
        "inline constexpr std::array<double, {0}> {1}_start{{{{{3}}}}};\n",
        n, name, names, start);
    text += out.body + rates_function;
    text += std::format(
        "inline void {0}_rates(double time, std::span<const double, {1}> x, "
        "std::span<double, {1}> dx) {{\n    std::array<double, {2}> v{{}};\n    v[0] = time;\n",
        name, n, out.solver.names.size());
    std::size_t slot = 0;
    for (const auto& variable : out.solver.names) {
        const auto state = std::ranges::find(out.states, variable);
        const auto fixed = out.start.find(variable);
        if (state != out.states.end()) {
            text += std::format("    v[{}] = x[{}];\n", slot, state - out.states.begin());
        } else if (slot != 0 && fixed != out.start.end()) {
            text += std::format("    v[{}] = {};\n", slot, literal(fixed->second));
        }
        ++slot;
    }
    text += out.calls;
    text += std::format(
        "    std::array<double, {0}> out{{}};\n    {1}_outputs(v, out);\n"
        "    std::copy_n(out.begin(), {0}, dx.begin());\n}}\n",
        n, name);
    text += std::format(
        "inline void {0}_step(double time, double dt, std::span<double, {1}> x) {{\n"
        "    std::array<std::array<double, {1}>, 4> k{{}};\n"
        "    std::array<double, {1}> at{{}};\n"
        "    {0}_rates(time, x, k[0]);\n"
        "    for (std::size_t s = 1; s < 4; ++s) {{\n"
        "        const double part = s == 3 ? dt : 0.5 * dt;\n"
        "        for (std::size_t i = 0; i < {1}; ++i) {{\n"
        "            at[i] = x[i] + part * k[s - 1][i];\n"
        "        }}\n"
        "        {0}_rates(time + part, at, k[s]);\n"
        "    }}\n"
        "    for (std::size_t i = 0; i < {1}; ++i) {{\n"
        "        x[i] += dt / 6.0 * (k[0][i] + 2.0 * k[1][i] + 2.0 * k[2][i] + k[3][i]);\n"
        "    }}\n}}\n",
        name, n);
    return text;
}

// The body of a model with events and samplers.
struct Hybrid {
    const FlatModel& flat;
    Source& out;
    std::vector<std::size_t> order;  // of each sampler within its stage
    std::string programs;  // conditions, assignments
};

// A program and the text that calls it into `o`.
auto compiled(Hybrid& h, std::span<const Expr> list, const std::string& function)
    -> Checked<void> {
    return tape::Tape::compile(list, h.out.solver.names)
        .and_then([&](const tape::Tape& t) { return t.to_cpp(function); })
        .transform_error(detail::about("cannot write " + function))
        .transform([&](const std::string& code) { h.programs += code; });
}

// <function>_apply(v, next): the values the assignments give, into the places of next.
auto assignment(Hybrid& h, const std::vector<std::pair<std::string, Expr>>& list,
                const std::string& function) -> Checked<void> {
    std::vector<Expr> values;
    std::string stores;
    for (const auto& [target, value] : list) {
        const auto slot = h.out.solver.slot.find(target);
        if (slot == h.out.solver.slot.end()) {
            return fail(MathError::domain_error, "no variable to assign: " + target);
        }
        stores += std::format("    next[{}] = o[{}];\n", slot->second, values.size());
        values.push_back(value);
    }
    return compiled(h, values, function).transform([&] {
        h.programs += std::format(
            "inline void {0}_apply(std::span<const double, {3}> v, std::span<double, {3}> "
            "next) {{\n    std::array<double, {1}> o{{}};\n    {0}(v, o);\n{2}}}\n",
            function, values.size(), stores, h.out.solver.names.size());
    });
}

auto events_of(Hybrid& h) -> Checked<std::string> {
    const std::string& name = h.out.name;
    std::vector<Expr> conditions;
    std::string directions;
    std::string actions;
    std::size_t k = 0;
    return try_for_each(h.flat.events, [&](const Event& event) -> Checked<void> {
        conditions.push_back(event.when);
        directions += std::format("{}, ", event.direction);
        const auto function = std::format("{}_action{}", name, k);
        return assignment(h, event.assign, function).transform([&] {
            actions += std::format("            if (hit[{}]) {{ {}_apply(at, next); }}\n", k++,
                                   function);
        });
    }).and_then([&]() -> Checked<std::string> {
        if (conditions.empty()) {
            conditions.push_back(Expr::integer(1));
            directions = "0, ";
        }
        return compiled(h, conditions, name + "_conditions").transform([&] {
            h.programs += std::format(
                "inline constexpr std::array<int, {0}> {1}_directions{{{{{2}}}}};\n",
                conditions.size(), name, directions);
            return std::move(actions);
        });
    });
}

// The calls of one sampling instant, and the sampling times.
auto samplers_of(Hybrid& h, std::string& periods) -> Checked<std::string> {
    const std::string& name = h.out.name;
    // By stage, and within a stage by the order of dependence.
    std::array<std::vector<std::string>, 3> together;
    std::array<std::vector<std::string>, 3> in_turn;
    std::size_t levels = 1;
    for (const std::size_t level : h.order) {
        levels = std::max(levels, level + 1);
    }
    for (auto& list : together) {
        list.resize(levels);
    }
    for (auto& list : in_turn) {
        list.resize(levels);
    }
    std::size_t k = 0;
    return try_for_each(h.flat.samplers, [&](const Sampler& sampler) -> Checked<void> {
        periods += std::format("    {{{}, {}}},\n", literal(sampler.offset),
                               literal(sampler.period));
        const auto function = std::format("{}_sample{}", name, k);
        std::size_t part = 0;
        std::vector<std::vector<std::pair<std::string, Expr>>> parts;
        if (sampler.sequential) {
            for (const auto& one : sampler.assign) {
                parts.push_back({one});
            }
        } else {
            parts.push_back(sampler.assign);
        }
        const std::size_t stage = sampler.stage;  // flattening refuses above 2
        const std::size_t level = h.order.at(k);
        return try_for_each(parts, [&](const auto& list) -> Checked<void> {
            const auto each_name = std::format("{}_{}", function, part++);
            return assignment(h, list, each_name).transform([&] {
                if (sampler.sequential) {
                    in_turn.at(stage).at(level) += std::format(
                        "    if (due[{0}]) {{\n        next = m.v;\n        {1}_apply(m.v, next);\n"
                        "        m.v = next;\n        {2}_solve(m.v);\n    }}\n",
                        k, each_name, name);
                } else {
                    together.at(stage).at(level) +=
                        std::format("    if (due[{}]) {{ {}_apply(m.v, next); }}\n", k, each_name);
                }
            });
        }).transform([&] { ++k; });
    }).and_then([&]() -> Checked<std::string> {
        std::string out;
        auto turn = in_turn.begin();
        for (const auto& stage : together) {
            auto then = turn->begin();
            for (const std::string& same : stage) {
                out += "    next = m.v;\n" + same + "    m.v = next;\n    " + name +
                       "_solve(m.v);\n" + *then++;
            }
            ++turn;
        }
        return std::move(out);
    });
}

auto model_text(Hybrid& h, const std::vector<std::size_t>& states,
                const std::vector<std::size_t>& rate_slots) -> Checked<std::string> {
    const std::string& name = h.out.name;
    const std::size_t n = h.out.solver.names.size();
    std::string periods;
    return events_of(h).and_then([&](const auto& actions) -> Checked<std::string> {
        return samplers_of(h, periods).and_then([&](const auto& samples) -> Checked<std::string> {
            std::string names;
            std::string start;
            for (const auto& variable : h.out.solver.names) {
                const auto found = h.out.start.find(variable);
                names += std::format("\"{}\", ", variable);
                start += literal(found == h.out.start.end() ? 0.0 : found->second) + ", ";
            }
            std::string state_list;
            std::string rate_list;
            for (const std::size_t s : states) {
                state_list += std::format("{}, ", s);
            }
            for (const std::size_t s : rate_slots) {
                rate_list += std::format("{}, ", s);
            }
            const std::size_t events = std::max<std::size_t>(h.flat.events.size(), 1);
            const std::size_t samplers = h.flat.samplers.size();
            std::string text = std::format(
                "inline constexpr std::array<std::string_view, {0}> {1}_names{{{{{2}}}}};\n"
                "struct {1}_model {{\n    double time = 0.0;\n    std::array<double, {0}> v{{{{{3}}}}};\n"
                "    std::array<std::uint64_t, {4}> ticks{{}};\n}};\n",
                n, name, names, start, samplers);
            text += h.out.body + h.programs;
            text += std::format("inline void {}_solve(std::array<double, {}>& v) {{\n{}}}\n", name, n,
                                h.out.calls);
            text += std::format(
                "inline constexpr std::array<std::size_t, {0}> {1}_state_slots{{{{{2}}}}};\n"
                "inline constexpr std::array<std::size_t, {0}> {1}_rate_slots{{{{{3}}}}};\n",
                states.size(), name, state_list, rate_list);
            // One Runge-Kutta step of h from the solved point a.
            text += std::format(
                "inline auto {0}_stepped(const std::array<double, {1}>& a, double h) "
                "-> std::array<double, {1}> {{\n"
                "    std::array<std::array<double, {2}>, 4> k{{}};\n"
                "    std::array<double, {1}> at = a;\n"
                "    for (std::size_t s = 0; s < 4; ++s) {{\n"
                "        if (s > 0) {{\n"
                "            const double part = s == 3 ? h : 0.5 * h;\n"
                "            at = a;\n            at[0] = a[0] + part;\n"
                "            for (std::size_t i = 0; i < {2}; ++i) {{\n"
                "                at[{0}_state_slots[i]] += part * k[s - 1][i];\n            }}\n"
                "            {0}_solve(at);\n        }}\n"
                "        for (std::size_t i = 0; i < {2}; ++i) {{\n"
                "            k[s][i] = at[{0}_rate_slots[i]];\n        }}\n    }}\n"
                "    at = a;\n    at[0] = a[0] + h;\n"
                "    for (std::size_t i = 0; i < {2}; ++i) {{\n"
                "        at[{0}_state_slots[i]] += h / 6.0 * (k[0][i] + 2.0 * k[1][i] + 2.0 * k[2][i] + "
                "k[3][i]);\n    }}\n    {0}_solve(at);\n    return at;\n}}\n",
                name, n, states.size());
            text += std::format(
                "inline auto {0}_crossed(const std::array<double, {1}>& a, "
                "const std::array<double, {1}>& b) -> std::array<bool, {2}> {{\n"
                "    std::array<double, {2}> from{{}};\n    std::array<double, {2}> to{{}};\n"
                "    {0}_conditions(a, from);\n    {0}_conditions(b, to);\n"
                "    std::array<bool, {2}> out{{}};\n"
                "    for (std::size_t i = 0; i < {2}; ++i) {{\n"
                "        const bool up = from[i] < 0.0 && to[i] >= 0.0;\n"
                "        const bool down = from[i] > 0.0 && to[i] <= 0.0;\n"
                "        out[i] = ({0}_directions[i] >= 0 && up) || ({0}_directions[i] <= 0 && down);\n"
                "    }}\n    return out;\n}}\n",
                name, n, events);
            if (samplers != 0) {
                text += std::format(
                    "inline constexpr std::array<std::array<double, 2>, {}> {}_periods{{{{\n{}}}}};\n",
                    samplers, name, periods);
                text += std::format(
                    "inline auto {0}_next_sample(const {0}_model& m, std::size_t i) -> double {{\n"
                    "    return {0}_periods[i][0] + static_cast<double>(m.ticks[i]) * "
                    "{0}_periods[i][1];\n}}\n"
                    "inline void {0}_sample({0}_model& m, double slack) {{\n"
                    "    std::array<bool, {1}> due{{}};\n    bool any = false;\n"
                    "    for (std::size_t i = 0; i < {1}; ++i) {{\n"
                    "        due[i] = {0}_next_sample(m, i) <= m.time + slack;\n"
                    "        any = any || due[i];\n    }}\n    if (!any) {{\n        return;\n    }}\n"
                    // A held value that jumps can carry a condition over zero: those events act here.
                    "    std::array<double, {3}> before{{}};\n    {0}_conditions(m.v, before);\n"
                    "    auto next = m.v;\n{2}"
                    "    std::array<double, {3}> after{{}};\n    {0}_conditions(m.v, after);\n"
                    "    std::array<bool, {3}> hit{{}};\n"
                    "    for (std::size_t i = 0; i < {3}; ++i) {{\n"
                    "        const bool up = before[i] <= 0.0 && after[i] > 0.0;\n"
                    "        const bool down = before[i] >= 0.0 && after[i] < 0.0;\n"
                    "        hit[i] = ({0}_directions[i] >= 0 && up) || ({0}_directions[i] <= 0 && down);\n"
                    "    }}\n"
                    "    if (std::ranges::find(hit, true) != hit.end()) {{\n"
                    "        const auto at = m.v;\n        static_cast<void>(at);\n        next = m.v;\n{4}"
                    "        m.v = next;\n        {0}_solve(m.v);\n    }}\n"
                    "    for (std::size_t i = 0; i < {1}; ++i) {{\n        if (due[i]) {{\n"
                    "            ++m.ticks[i];\n        }}\n    }}\n}}\n",
                    name, samplers, samples, events, actions);
            }
            const std::string sample = samplers != 0 ? name + "_sample(m, slack);\n" : "\n";
            const std::string limit =
                samplers != 0 ? std::format(
                                    "        for (std::size_t i = 0; i < {}; ++i) {{\n"
                                    "            until = std::min(until, {}_next_sample(m, i));\n"
                                    "        }}\n",
                                    samplers, name)
                              : std::string();
            text += std::format(
                "inline auto {0}_init() -> {0}_model {{\n    {0}_model m;\n    {0}_solve(m.v);\n"
                "    const double slack = 1e-12;\n    static_cast<void>(slack);\n    {1}"
                "    return m;\n}}\n",
                name, sample);
            text += std::format(
                "inline auto {0}_advance({0}_model& m, double dt) -> bool {{\n"
                "    const double end = m.time + dt;\n    const double slack = 1e-9 * dt;\n"
                "    int events = 0;\n"
                "    while (m.time < end - slack) {{\n        double until = end;\n{1}"
                "        const double h = until - m.time;\n        m.v[0] = m.time;\n"
                "        const auto a = m.v;\n        auto b = {0}_stepped(a, h);\n"
                "        const auto whole = {0}_crossed(a, b);\n"
                "        if (std::ranges::find(whole, true) == whole.end()) {{\n"
                "            m.v = b;\n            m.time = until;\n        }} else {{\n"
                "            double low = 0.0;\n            double high = h;\n"
                "            for (int i = 0; i < 60; ++i) {{\n"
                "                const double middle = 0.5 * (low + high);\n"
                "                const auto there = {0}_crossed(a, {0}_stepped(a, middle));\n"
                "                if (std::ranges::find(there, true) == there.end()) {{\n"
                "                    low = middle;\n                }} else {{\n"
                "                    high = middle;\n                }}\n            }}\n"
                "            const auto at = {0}_stepped(a, high);\n"
                "            const auto hit = {0}_crossed(a, at);\n            auto next = at;\n{2}"
                "            static_cast<void>(hit);\n"
                "            m.v = next;\n            m.time += high;\n            {0}_solve(m.v);\n"
                "            if (++events > 1000) {{\n                return false;\n            }}\n"
                "        }}\n        {3}"
                "        if (!std::ranges::all_of(m.v, [](double x) {{ return std::isfinite(x); }})) {{\n"
                "            return false;\n        }}\n    }}\n    return true;\n}}\n",
                name, limit, actions, sample);
            return std::move(text);
        });
    });
}

}  // namespace

auto step_source(const Model& model, std::string_view name) -> Checked<std::string> {
    if (!identifier(name)) {
        return fail(MathError::domain_error, "not an identifier: " + std::string(name));
    }
    return flatten(model).and_then([&](const FlatModel& flat) -> Checked<std::string> {
        if (!flat.events.empty() || !flat.samplers.empty() || !flat.delays.empty()) {
            return fail(MathError::not_implemented, "events and samplers are not generated");
        }
        return analyze(flat).and_then([&](const Structure& structure) {
            return detail::prepare(flat, structure).and_then([&](detail::Solver solver) {
                Source out{.name = std::string(name), .solver = std::move(solver),
                           .states = structure.states, .start = {}, .body = {}, .calls = {}};
                out.start = start_of(flat);
                std::vector<Expr> rates;
                for (const auto& state : out.states) {
                    rates.push_back(Expr::symbol(state + "'"));
                }
                return detail::each(out.solver.stages,
                                    [&](const detail::Stage& s) { return add_stage(out, s); })
                    .and_then([&] {
                        return tape::Tape::compile(rates, out.solver.names)
                            .and_then([&](const tape::Tape& t) {
                                return t.to_cpp(out.name + "_outputs");
                            })
                            .transform_error(detail::about("cannot write the rates"));
                    })
                    .transform([&](const std::string& code) { return rates_and_step(out, code); });
            });
        });
    });
}

auto model_source(const Model& model, std::string_view name) -> Checked<std::string> {
    if (!identifier(name)) {
        return fail(MathError::domain_error, "not an identifier: " + std::string(name));
    }
    return flatten(model).and_then([&](const FlatModel& flat) -> Checked<std::string> {
        if (!flat.delays.empty()) {
            return fail(MathError::not_implemented, "a transport delay is not generated");
        }
        return analyze(flat).and_then([&](const Structure& structure) {
            return detail::prepare(flat, structure)
                .and_then([&](detail::Solver solver) -> Checked<std::string> {
                    Source out{.name = std::string(name), .solver = std::move(solver),
                               .states = structure.states, .start = start_of(flat), .body = {},
                               .calls = {}};
                    std::vector<std::size_t> states;
                    std::vector<std::size_t> rates;
                    for (const auto& state : out.states) {
                        const auto at = out.solver.slot.find(state);
                        const auto rate = out.solver.slot.find(state + "'");
                        if (at == out.solver.slot.end() || rate == out.solver.slot.end()) {
                            return fail(MathError::not_implemented, "no rate for " + state);
                        }
                        states.push_back(at->second);
                        rates.push_back(rate->second);
                    }
                    return detail::sample_order(flat, structure)
                        .and_then([&](std::vector<std::size_t> order) {
                            Hybrid hybrid{.flat = flat, .out = out, .order = std::move(order),
                                          .programs = {}};
                            return detail::each(out.solver.stages,
                                                [&](const detail::Stage& s) {
                                                    return add_stage(out, s);
                                                })
                                .and_then(
                                    [&] { return model_text(hybrid, states, rates); });
                        });
                });
        });
    });
}

}  // namespace nimblecas::sim
