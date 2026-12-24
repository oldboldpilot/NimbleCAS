// Tests for nimblecas.hybrid_automata. Expected values are closed forms, derived at the case.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.hybrid_automata;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::sim;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto s(const std::string& name) -> Expr { return Expr::symbol(name); }
auto num(double v) -> Expr { return Expr::real(v); }
auto less(const Expr& a, const Expr& b) -> Expr { return a.add(num(-1).mul(b)); }
auto near(double a, double b, double tolerance = 1e-7) -> bool { return std::abs(a - b) <= tolerance; }
auto value(const HybridRun& r, std::size_t k, double t, bool before = false) -> double {
    return values_at(r, t, before).transform([k](const std::vector<double>& v) { return v.at(k); }).value_or(std::numeric_limits<double>::quiet_NaN());
}
auto message(const auto& r) -> std::string {
    return r.transform([](const auto&...) { return std::string("no error"); }).or_else([](const ModelError& e) -> Checked<std::string> { return e.message; }).value_or("");
}
auto code(const auto& r) -> std::optional<MathError> {
    return r.transform([](const auto&...) { return std::optional<MathError>{}; }).or_else([](const ModelError& e) -> Checked<std::optional<MathError>> { return e.code; }).value_or(std::nullopt);
}

// Dropped from 1 under gravity 10, leaving with 0.8 of its speed.
auto ball() -> HybridAutomaton {
    return {.variables = {{"h", 1.0}, {"w", 0.0}},
            .modes = {{.name = "fall", .rates = {{"h", s("w")}, {"w", num(-10)}}, .invariants = {s("h")}}},
            .transitions = {{.from = "fall", .to = "fall", .guards = {num(-1).mul(s("h")), num(-1).mul(s("w"))}, .resets = {{"w", num(-0.8).mul(s("w"))}}}},
            .initial = "fall"};
}

auto bounces(TestContext& t) -> void {
    const double first = std::sqrt(0.2);
    t.with(run_automaton(ball(), 1.5), "ball", [&](const HybridRun& r) {
        t.expect(r.taken.size() == 2 && near(r.intervals.at(1).from, first) && near(r.intervals.at(2).from, 2.6 * first), "it hits at sqrt(0.2) and 1.6 of that later");
        t.expect(near(value(r, 1, r.intervals.at(1).from, true), -10 * first) && near(value(r, 1, r.intervals.at(1).from), 8 * first), "the speed on both sides");
        double miss = 0.0;
        for (int k = 0; k <= 200; ++k) {
            const double at = k * 1.6 * first / 200.0;
            miss = std::max(miss, std::abs(value(r, 0, first + at) - (8 * first * at - 5 * at * at)));
        }
        t.expect(miss < 1e-7, std::format("the parabola between two hits: {}", miss));
        t.expect_error(values_at(r, 1.6), MathError::domain_error, "after the end");
    });
    // The hits accumulate at 9 sqrt(0.2) = 4.02.
    t.expect(code(run_automaton(ball(), 5.0)) == MathError::not_converged, "a Zeno run ends with an error");
}

// T' = -T while off, down to 1, and T' = 5 - T while on, up to 2.
auto thermostat() -> HybridAutomaton {
    return {.variables = {{"T", 2.0}},
            .modes = {{.name = "off", .rates = {{"T", num(-1).mul(s("T"))}}, .invariants = {less(s("T"), num(1))}},
                      {.name = "on", .rates = {{"T", less(s("top"), s("T"))}}, .invariants = {less(num(2), s("T"))}}},
            .transitions = {{.from = "off", .to = "on", .guards = {less(num(1), s("T"))}}, {.from = "on", .to = "off", .guards = {less(s("T"), num(2))}}},
            .initial = "off",
            .parameters = {{"top", 5.0}}};
}

auto switching(TestContext& t) -> void {
    // Off for ln 2, on for ln(4/3).
    const double off = std::log(2.0);
    const double period = off + std::log(4.0 / 3.0);
    t.with(run_automaton(thermostat(), 5.0), "thermostat", [&](const HybridRun& r) {
        bool right = r.intervals.size() == 11;
        for (std::size_t k = 0; k < r.intervals.size(); ++k) {
            const double from = static_cast<double>(k / 2) * period + (k % 2 == 1 ? off : 0.0);
            right = right && near(r.intervals[k].from, from) && r.intervals[k].mode == (k % 2 == 0 ? "off" : "on");
        }
        t.expect(right, "the modes in turn");
        const double in_third = 2.0 * period + 0.3;
        t.expect(near(value(r, 0, in_third), 2.0 * std::exp(-0.3)) && mode_at(r, in_third) == "off" && mode_at(r, r.intervals.at(1).from) == "on" && mode_at(r, r.intervals.at(1).from, true) == "off", "values and modes");
    });
    // The same as a part of a model, and with the upper temperature as an input.
    auto open = thermostat();
    open.parameters.clear();
    open.inputs = {"top"};
    t.with(automaton_component("room", open), "component", [&](const Component& c) {
        const Model m{.components = {c, source("five", num(5))}, .connections = {{"five.y", "room.top"}}, .open = {}};
        t.with(simulate(m, 5.0, {.samples = 101}), "simulation " + message(simulate(m, 5.0)), [&](const Trajectory& a) {
            t.with(run_automaton(thermostat(), 5.0), "run", [&](const HybridRun& r) {
                const auto temperature = series(a, "room.T").value_or(std::vector<double>{});
                const auto mode = series(a, "room.mode").value_or(std::vector<double>{});
                double miss = temperature.size() == 101 && mode.size() == 101 ? 0.0 : 1.0;
                for (std::size_t k = 0; k < temperature.size(); ++k) {
                    miss = std::max({miss, std::abs(temperature[k] - value(r, 0, a.times[k])), std::abs(mode[k] - (mode_at(r, a.times[k]) == "on" ? 1.0 : 0.0))});
                }
                t.expect(miss < 1e-6, std::format("the component and the run differ by {}", miss));
            });
        });
    });
    t.expect(message(run_automaton(open, 1.0)).contains("inputs"), "an open automaton does not run alone");
}

auto at_once(TestContext& t) -> void {
    // From a to b and c without time, since the guards hold where the modes are entered.
    HybridAutomaton chain{.variables = {{"x", 1.0}},
                          .modes = {{.name = "a", .rates = {}}, {.name = "b", .rates = {}}, {.name = "c", .rates = {{"x", num(1)}}}},
                          .transitions = {{.from = "a", .to = "b", .guards = {}, .resets = {{"x", num(2).mul(s("x"))}}}, {.from = "b", .to = "c", .guards = {less(s("x"), num(1.5))}, .resets = {{"x", s("x").add(num(1))}}}},
                          .initial = "a"};
    t.with(run_automaton(chain, 2.0), "chain", [&](const HybridRun& r) {
        t.expect(r.intervals.size() == 3 && r.intervals.at(1).to == 0.0 && r.intervals.at(1).start.front() == 2.0 && near(value(r, 0, 2.0), 5.0) && mode_at(r, 0.0) == "c" && mode_at(r, 0.0, true) == "a", "two transitions at time 0");
    });
    chain.transitions.push_back({.from = "c", .to = "a", .guards = {}});
    t.expect(code(run_automaton(chain, 2.0)) == MathError::not_converged, "a circle without time");
    // x falls to 0, where the invariant ends and nothing can be taken.
    const HybridAutomaton stuck{.variables = {{"x", 1.0}}, .modes = {{.name = "down", .rates = {{"x", num(-1)}}, .invariants = {s("x")}}}, .transitions = {}, .initial = "down"};
    t.expect(message(run_automaton(stuck, 2.0)).contains("down") && code(run_automaton(stuck, 2.0)) == MathError::domain_error && run_automaton(stuck, 0.5).has_value(), "an invariant that ends names its mode");
}

auto together(TestContext& t) -> void {
    // x' = 1 and y' = 2 are set to 0 together once x >= 1 and y >= 3, every 1.5; z counts alone, every 0.4.
    const HybridAutomaton x{.variables = {{"x", 0.0}}, .modes = {{.name = "run", .rates = {{"x", num(1)}}}}, .transitions = {{.from = "run", .to = "run", .guards = {less(s("x"), num(1))}, .resets = {{"x", num(0)}}, .label = "tick"}}, .initial = "run"};
    const HybridAutomaton y{.variables = {{"y", 0.0}, {"z", 0.0}, {"n", 0.0}},
                            .modes = {{.name = "go", .rates = {{"y", s("rate")}, {"z", num(1)}}}},
                            .transitions = {{.from = "go", .to = "go", .guards = {less(s("y"), num(3))}, .resets = {{"y", num(0)}}, .label = "tick"},
                                            {.from = "go", .to = "go", .guards = {less(s("z"), num(0.4))}, .resets = {{"z", num(0)}, {"n", s("n").add(num(1))}}}},
                            .initial = "go",
                            .parameters = {{"rate", 2.0}}};
    t.with(compose(x, y), "both", [&](const HybridAutomaton& both) {
        t.expect(both.modes.size() == 1 && both.modes.front().name == "run|go" && both.transitions.size() == 2, "one mode, a common transition and one of its own");
        t.with(run_automaton(both, 3.1), "run", [&](const HybridRun& r) {
            t.expect(near(value(r, 0, 3.1), 0.1) && near(value(r, 1, 3.1), 0.2) && near(value(r, 2, 3.1), 0.3) && near(value(r, 3, 3.1), 7.0, 1e-12),
                     std::format("clocks {} and {}, the third {} after {}", value(r, 0, 3.1), value(r, 1, 3.1), value(r, 2, 3.1), value(r, 3, 3.1)));
        });
    });
    // The second reads the variable of the first.
    const HybridAutomaton reader{.variables = {{"sum", 0.0}}, .modes = {{.name = "add", .rates = {{"sum", s("x")}}}}, .transitions = {}, .initial = "add", .parameters = {}, .inputs = {"x"}};
    const HybridAutomaton ramp{.variables = {{"x", 0.0}}, .modes = {{.name = "up", .rates = {{"x", num(1)}}}}, .transitions = {}, .initial = "up"};
    t.with(compose(ramp, reader), "reader", [&](const HybridAutomaton& both) {
        t.expect(both.inputs.empty(), "the input is closed");
        t.expect_that(run_automaton(both, 3.0), [](const HybridRun& r) { return near(value(r, 1, 3.0), 4.5); }, "the integral of t");
    });
    t.expect(!compose(x, x), "a variable of both");
}

auto refusals(TestContext& t) -> void {
    auto a = thermostat();
    a.initial = "warm";
    t.expect(message(validate(a)).contains("warm"), "a first mode that does not exist");
    a = thermostat();
    a.transitions.front().to = "hot";
    t.expect(message(validate(a)).contains("hot"), "a transition to nowhere");
    a = thermostat();
    a.modes.front().rates.front().second = s("q");
    t.expect(message(validate(a)).contains("off"), "an unknown name in a rate names the mode");
    a = thermostat();
    a.modes.front().rates.emplace_back("T", num(1));
    t.expect(!validate(a), "two rates for one variable");
    a = thermostat();
    a.variables.emplace_back("top", 1.0);
    t.expect(message(validate(a)).contains("top"), "a name used twice");
    t.expect(!run_automaton(thermostat(), -1.0) && !run_automaton(thermostat(), 1.0, {.relative = 0.0}), "bad options");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.hybrid_automata")
        .test("a bouncing ball", bounces)
        .test("a thermostat, alone and as a component", switching)
        .test("transitions without time", at_once)
        .test("composition", together)
        .test("what is refused", refusals)
        .run();
}
