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
    bool iterate = false;  // whether the code keeps the last solution, from which an iteration can start
    bool solves = false;   // whether a stage needs linear equations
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

// Newton's method for the torn unknowns of a stage, from where they are, as detail::solve does it: a step is
// halved while the residuals grow. Where it fails every value becomes a NaN, which advance reports.
auto iteration(const Source& out, const detail::Stage& stage, const std::string& function) -> std::string {
    const std::size_t n = stage.torn.size();
    const std::size_t before = stage.assigned.size();
    std::string torn;
    for (const std::size_t slot : stage.torn) {
        torn += std::format("{}, ", slot);
    }
    return std::format(
        "    {{\n        constexpr std::array<std::size_t, {0}> torn{{{{{1}}}}};\n"
        "        std::array<double, {2}> o{{}};\n        bool done = false;\n"
        "        for (int it = 0; it < 200 && !done; ++it) {{\n            {3}(v, o);\n"
        "            std::array<double, {0}> step{{}};\n            std::array<double, {4}> slope{{}};\n"
        "            std::copy_n(o.begin() + {5}, {4}, slope.begin());\n"
        "            double before = 0.0;\n            std::array<double, {0}> from{{}};\n"
        "            for (std::size_t i = 0; i < {0}; ++i) {{\n"
        "                step[i] = -o[{6} + i];\n                before = std::max(before, std::abs(o[{6} + i]));\n"
        "                from[i] = v[torn[i]];\n            }}\n"
        "            if (!std::isfinite(before) || !{7}_linear(slope, step)) {{\n                break;\n            }}\n"
        "            bool moved = false;\n            double part = 1.0;\n"
        "            for (int halving = 0; halving < 40 && !moved; ++halving, part *= 0.5) {{\n"
        "                done = true;\n                for (std::size_t i = 0; i < {0}; ++i) {{\n"
        "                    v[torn[i]] = from[i] + part * step[i];\n"
        "                    done = done && std::abs(step[i]) <= 1e-10 * (1.0 + std::abs(v[torn[i]]));\n"
        "                }}\n                if (done) {{\n                    break;\n                }}\n"
        "                {3}(v, o);\n                moved = true;\n"
        "                for (std::size_t i = 0; i < {0}; ++i) {{\n"
        "                    moved = moved && std::abs(o[{6} + i]) <= before;\n                }}\n            }}\n"
        "            if (!moved && !done) {{\n                break;\n            }}\n{8}        }}\n"
        "        {3}(v, o);\n        if (!done) {{\n"
        "            v.fill(std::numeric_limits<double>::quiet_NaN());\n        }}\n",
        n, torn, stage.program.output_count(), function, n * n, before + n, before, out.name,
        stage.linear ? "            done = true;\n" : "");
}

auto add_stage(Source& out, const detail::Stage& stage) -> Checked<void> {
    if (!stage.torn.empty() && !out.iterate) {
        return fail(MathError::not_implemented,
                    "the equations of " + stage.origins +
                        " are solved by iteration, for which model_source keeps the last solution");
    }
    const auto function = std::format("{}_stage{}", out.name, out.stages++);
    return stage.program.to_cpp(function)
        .transform_error(detail::about("cannot write " + function))
        .transform([&](const std::string& code) {
            out.body += code;
            if (stage.torn.empty()) {
                out.calls += std::format("    {{\n        std::array<double, {}> o{{}};\n",
                                         stage.assigned.size());
                out.calls += std::format("        {}(v, o);\n", function);
            } else {
                out.solves = true;
                out.calls += iteration(out, stage, function);
            }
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

// x with a x = x by elimination with partial pivoting, as {name}_linear.
auto linear_text(const std::string& name) -> std::string {
    return std::format(
        "template <std::size_t N, std::size_t M>\n"
        "inline auto {0}_linear(std::array<double, M>& a, std::array<double, N>& x) -> bool {{\n"
        "    for (std::size_t c = 0; c < N; ++c) {{\n        std::size_t best = c;\n"
        "        for (std::size_t r = c + 1; r < N; ++r) {{\n"
        "            if (std::abs(a[r * N + c]) > std::abs(a[best * N + c])) {{\n                best = r;\n            }}\n        }}\n"
        "        if (!(std::abs(a[best * N + c]) > 0.0)) {{\n            return false;\n        }}\n"
        "        for (std::size_t k = 0; k < N; ++k) {{\n            std::swap(a[c * N + k], a[best * N + k]);\n        }}\n"
        "        std::swap(x[c], x[best]);\n"
        "        for (std::size_t r = c + 1; r < N; ++r) {{\n            const double f = a[r * N + c] / a[c * N + c];\n"
        "            for (std::size_t k = c; k < N; ++k) {{\n                a[r * N + k] -= f * a[c * N + k];\n            }}\n"
        "            x[r] -= f * x[c];\n        }}\n    }}\n"
        "    for (std::size_t c = N; c-- > 0;) {{\n        for (std::size_t k = c + 1; k < N; ++k) {{\n"
        "            x[c] -= a[c * N + k] * x[k];\n        }}\n        x[c] /= a[c * N + c];\n    }}\n"
        "    return std::ranges::all_of(x, [](double y) {{ return std::isfinite(y); }});\n}}\n",
        name);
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

// The history of the delayed inputs as cubic pieces, one for each step, and what reads and keeps it. With
// it steps end where a delayed input can jump or bend: `breaks`, each with the number of delays behind it.
struct DelayCode {
    std::string types;    // before the model
    std::string members;  // of the model
    std::string functions;
};
auto delays_of(Hybrid& h) -> Checked<DelayCode> {
    const std::string& name = h.out.name;
    const std::vector<Delay>& delays = h.flat.delays;
    DelayCode out;
    if (delays.empty()) {
        out.functions = std::format(
            "inline void {0}_delayed(const {0}_model&, std::array<double, {1}>&, bool) {{}}\n", name, h.out.solver.names.size());
        return out;
    }
    std::vector<Expr> inputs;
    std::string table;
    double longest = 0.0;
    for (const Delay& d : delays) {
        inputs.push_back(d.input);
        const auto slot = h.out.solver.slot.find(d.variable);
        if (slot == h.out.solver.slot.end()) {
            return fail(MathError::domain_error, "no variable to delay: " + d.variable);
        }
        longest = std::max(longest, d.tau);
        table += std::format("    {{{}, {}, {}}},\n", literal(static_cast<double>(slot->second)), literal(d.tau), literal(d.history));
    }
    return compiled(h, inputs, name + "_inputs").transform([&] {
        const std::size_t n = delays.size();
        out.types = std::format(
            "struct {0}_piece {{\n    double from = 0.0;\n    double to = 0.0;\n"
            "    std::array<std::array<double, {1}>, 4> values{{}};\n}};\n",
            name, n);
        out.members = std::format("    std::vector<{0}_piece> history;\n    std::vector<std::pair<double, int>> breaks;\n", name);
        out.functions = std::format(
            "// By delay: the variable, the time and the value before there is any.\n"
            "inline constexpr std::array<std::array<double, 3>, {1}> {0}_delays{{{{\n{2}}}}};\n"
            "// The delayed variables at the time v[0], at a joint of two pieces from the later one if `after`.\n"
            "inline void {0}_delayed(const {0}_model& m, std::array<double, {3}>& v, bool after) {{\n"
            "    for (std::size_t k = 0; k < {1}; ++k) {{\n        const double t = v[0] - {0}_delays[k][1];\n"
            "        const double slack = 1e-11 * (1.0 + std::abs(v[0]));\n"
            "        const double when = after ? t + slack : t - slack;\n"
            "        double value = {0}_delays[k][2];\n"
            "        if (when >= 0.0 && !m.history.empty()) {{\n"
            "            auto p = std::ranges::lower_bound(m.history, when, {{}}, &{0}_piece::to);\n"
            "            if (p == m.history.end()) {{\n                --p;\n            }}\n"
            "            const double x = 3.0 * (t - p->from) / (p->to - p->from);\n"
            "            const std::array<double, 4> w{{-(x - 1.0) * (x - 2.0) * (x - 3.0) / 6.0, x * (x - 2.0) * (x - 3.0) / 2.0,\n"
            "                                        -x * (x - 1.0) * (x - 3.0) / 2.0, x * (x - 1.0) * (x - 2.0) / 6.0}};\n"
            "            value = 0.0;\n            for (std::size_t i = 0; i < 4; ++i) {{\n"
            "                value += w[i] * p->values[i][k];\n            }}\n        }}\n"
            "        v[static_cast<std::size_t>({0}_delays[k][0])] = value;\n    }}\n}}\n"
            "// What jumps or bends at t does so again after each delay.\n"
            "inline void {0}_note({0}_model& m, double t, int depth) {{\n"
            "    for (const auto& d : {0}_delays) {{\n        const double when = t + d[1];\n"
            "        const bool known = std::ranges::any_of(m.breaks, [when](const auto& b) {{\n"
            "            return std::abs(b.first - when) <= 1e-9 * (1.0 + when);\n        }});\n"
            "        if (depth < 5 && !known) {{\n            m.breaks.emplace_back(when, depth + 1);\n        }}\n    }}\n}}\n",
            name, n, table, h.out.solver.names.size());
        return out;
    });
}

auto model_text(Hybrid& h, const std::vector<std::size_t>& states,
                const std::vector<std::size_t>& rate_slots) -> Checked<std::string> {
    const std::string& name = h.out.name;
    const std::size_t n = h.out.solver.names.size();
    std::string periods;
    return delays_of(h).and_then([&](const DelayCode& delays) -> Checked<std::string> {
    return events_of(h).and_then([&](const auto& actions) -> Checked<std::string> {
        return samplers_of(h, periods).and_then([&](const auto& samples) -> Checked<std::string> {
            const bool delayed = !h.flat.delays.empty();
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
            std::string text = delays.types + std::format(
                "inline constexpr std::array<std::string_view, {0}> {1}_names{{{{{2}}}}};\n"
                "struct {1}_model {{\n    double time = 0.0;\n    std::array<double, {0}> v{{{{{3}}}}};\n"
                "    std::array<std::uint64_t, {4}> ticks{{}};\n{5}}};\n",
                n, name, names, start, samplers, delays.members);
            text += (h.out.solves ? linear_text(name) : std::string{}) + h.out.body + h.programs + delays.functions;
            text += std::format("inline void {}_solve(std::array<double, {}>& v) {{\n{}}}\n", name, n,
                                h.out.calls);
            text += std::format(
                "inline constexpr std::array<std::size_t, {0}> {1}_state_slots{{{{{2}}}}};\n"
                "inline constexpr std::array<std::size_t, {0}> {1}_rate_slots{{{{{3}}}}};\n",
                states.size(), name, state_list, rate_list);
            // One Runge-Kutta step of h from the solved point a.
            text += std::format(
                "inline auto {0}_stepped(const {0}_model& m, const std::array<double, {1}>& a, double h) "
                "-> std::array<double, {1}> {{\n"
                "    std::array<std::array<double, {2}>, 4> k{{}};\n"
                "    std::array<double, {1}> at = a;\n"
                "    for (std::size_t s = 0; s < 4; ++s) {{\n"
                "        if (s > 0) {{\n"
                "            const double part = s == 3 ? h : 0.5 * h;\n"
                "            at = a;\n            at[0] = a[0] + part;\n"
                "            for (std::size_t i = 0; i < {2}; ++i) {{\n"
                "                at[{0}_state_slots[i]] += part * k[s - 1][i];\n            }}\n"
                "            {0}_delayed(m, at, false);\n            {0}_solve(at);\n        }}\n"
                "        for (std::size_t i = 0; i < {2}; ++i) {{\n"
                "            k[s][i] = at[{0}_rate_slots[i]];\n        }}\n    }}\n"
                "    at = a;\n    at[0] = a[0] + h;\n"
                "    for (std::size_t i = 0; i < {2}; ++i) {{\n"
                "        at[{0}_state_slots[i]] += h / 6.0 * (k[0][i] + 2.0 * k[1][i] + 2.0 * k[2][i] + "
                "k[3][i]);\n    }}\n    {0}_delayed(m, at, false);\n    {0}_solve(at);\n    return at;\n}}\n",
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
                    "            ++m.ticks[i];\n        }}\n    }}\n{5}}}\n",
                    name, samplers, samples, events, actions, delayed ? std::format("    {}_note(m, m.time, 0);\n", name) : std::string{});
            }
            if (delayed) {
                // After a step: what the delays read later, and past a break the values from its other side.
                text += std::format(
                    "inline void {0}_remember({0}_model& m, const std::array<double, {1}>& a, const std::array<double, {1}>& b, double h) {{\n"
                    "    {0}_piece p{{.from = a[0], .to = a[0] + h, .values = {{}}}};\n    {0}_inputs(a, p.values[0]);\n"
                    "    {0}_inputs({0}_stepped(m, a, h / 3.0), p.values[1]);\n    {0}_inputs({0}_stepped(m, a, 2.0 * h / 3.0), p.values[2]);\n"
                    "    {0}_inputs(b, p.values[3]);\n    m.history.push_back(p);\n"
                    "    std::erase_if(m.history, [&](const {0}_piece& q) {{ return q.to < p.to - 1.001 * {2} - h; }});\n}}\n"
                    "inline void {0}_arrive({0}_model& m) {{\n    std::array<double, {3}> before{{}};\n    {0}_conditions(m.v, before);\n"
                    "    const double slack = 1e-11 * (1.0 + m.time);\n    for (std::size_t i = 0; i < m.breaks.size(); ++i) {{\n"
                    "        if (m.breaks[i].first <= m.time + slack) {{\n            const int depth = m.breaks[i].second;\n"
                    "            m.breaks.erase(m.breaks.begin() + static_cast<std::ptrdiff_t>(i--));\n            {0}_note(m, m.time, depth);\n        }}\n    }}\n"
                    "    m.v[0] = m.time;\n    {0}_delayed(m, m.v, true);\n    {0}_solve(m.v);\n"
                    "    std::array<double, {3}> after{{}};\n    {0}_conditions(m.v, after);\n    std::array<bool, {3}> hit{{}};\n"
                    "    for (std::size_t i = 0; i < {3}; ++i) {{\n        const bool up = before[i] <= 0.0 && after[i] > 0.0;\n"
                    "        const bool down = before[i] >= 0.0 && after[i] < 0.0;\n"
                    "        hit[i] = ({0}_directions[i] >= 0 && up) || ({0}_directions[i] <= 0 && down);\n    }}\n"
                    "    if (std::ranges::find(hit, true) != hit.end()) {{\n        const auto at = m.v;\n        static_cast<void>(at);\n"
                    "        auto next = m.v;\n{4}        m.v = next;\n        {0}_solve(m.v);\n        {0}_note(m, m.time, 0);\n    }}\n}}\n",
                    name, n, literal(std::ranges::max(h.flat.delays, {}, &Delay::tau).tau), events, actions);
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
                "inline auto {0}_init() -> {0}_model {{\n    {0}_model m;\n    {0}_delayed(m, m.v, true);\n    {0}_solve(m.v);\n{2}"
                "    const double slack = 1e-12;\n    static_cast<void>(slack);\n    {1}"
                "    return m;\n}}\n",
                name, sample, delayed ? std::format("    {}_note(m, 0.0, 0);\n", name) : std::string{});
            text += std::format(
                "inline auto {0}_advance({0}_model& m, double dt) -> bool {{\n"
                "    const double end = m.time + dt;\n    const double slack = 1e-9 * dt;\n"
                "    int events = 0;\n"
                "    while (m.time < end - slack) {{\n        double until = end;\n{1}"
                "{4}        const double h = until - m.time;\n        m.v[0] = m.time;\n"
                "        const auto a = m.v;\n        auto b = {0}_stepped(m, a, h);\n"
                "        const auto whole = {0}_crossed(a, b);\n"
                "        if (std::ranges::find(whole, true) == whole.end()) {{\n"
                "{5}            m.v = b;\n            m.time = until;\n        }} else {{\n"
                "            double low = 0.0;\n            double high = h;\n"
                "            for (int i = 0; i < 60; ++i) {{\n"
                "                const double middle = 0.5 * (low + high);\n"
                "                const auto there = {0}_crossed(a, {0}_stepped(m, a, middle));\n"
                "                if (std::ranges::find(there, true) == there.end()) {{\n"
                "                    low = middle;\n                }} else {{\n"
                "                    high = middle;\n                }}\n            }}\n"
                "            const auto at = {0}_stepped(m, a, high);\n{6}"
                "            const auto hit = {0}_crossed(a, at);\n            auto next = at;\n{2}"
                "            static_cast<void>(hit);\n"
                "            m.v = next;\n            m.time += high;\n            {0}_solve(m.v);\n{7}"
                "            if (++events > 1000) {{\n                return false;\n            }}\n"
                "        }}\n{8}        {3}"
                "        if (!std::ranges::all_of(m.v, [](double x) {{ return std::isfinite(x); }})) {{\n"
                "            return false;\n        }}\n    }}\n    return true;\n}}\n",
                name, limit, actions, sample,
                delayed ? std::format("        until = std::min(until, m.time + {1});\n        for (const auto& b : m.breaks) {{\n"
                                      "            if (b.first > m.time + slack) {{\n                until = std::min(until, b.first);\n            }}\n        }}\n",
                                      name, literal(std::ranges::min(h.flat.delays, {}, &Delay::tau).tau))
                        : std::string{},
                delayed ? std::format("            {}_remember(m, a, b, h);\n", name) : std::string{},
                delayed ? std::format("            {}_remember(m, a, at, high);\n", name) : std::string{},
                delayed ? std::format("            {}_note(m, m.time, 0);\n", name) : std::string{},
                delayed ? std::format("        {}_arrive(m);\n", name) : std::string{});
            return std::move(text);
        });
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
            return fail(MathError::not_implemented, "events, samplers and delays need model_source");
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
        return analyze(flat).and_then([&](const Structure& structure) {
            return detail::prepare(flat, structure)
                .and_then([&](detail::Solver solver) -> Checked<std::string> {
                    Source out{.name = std::string(name), .solver = std::move(solver),
                               .states = structure.states, .start = start_of(flat), .body = {},
                               .calls = {}, .iterate = true};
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
