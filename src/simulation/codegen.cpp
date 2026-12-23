// C++ source for one step of a model that is solved by assignments alone.
// @author Olumuyiwa Oluwasanmi

module nimblecas.simulation;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.tape;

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

}  // namespace

auto step_source(const Model& model, std::string_view name) -> Checked<std::string> {
    if (!identifier(name)) {
        return fail(MathError::domain_error, "not an identifier: " + std::string(name));
    }
    return flatten(model).and_then([&](const FlatModel& flat) -> Checked<std::string> {
        if (!flat.events.empty() || !flat.samplers.empty()) {
            return fail(MathError::not_implemented, "events and samplers are not generated");
        }
        return analyze(flat).and_then([&](const Structure& structure) {
            return detail::prepare(flat, structure).and_then([&](detail::Solver solver) {
                Source out{.name = std::string(name), .solver = std::move(solver),
                           .states = structure.states, .start = {}, .body = {}, .calls = {}};
                const auto put = [&](const std::vector<std::pair<std::string, double>>& list) {
                    for (const auto& [k, v] : list) {
                        out.start.insert_or_assign(k, v);
                    }
                };
                put(flat.parameters);
                put(flat.discrete);
                for (const auto& [k, v] : detail::first_values(flat)) {
                    out.start.try_emplace(k, v);
                }
                put(flat.initial);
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

}  // namespace nimblecas::sim
