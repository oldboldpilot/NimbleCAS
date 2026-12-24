// Fuzz tests for nimblecas.hybrid_automata (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A case is a seed. The automata are thermostats, bouncing balls and clocks, whose runs have closed forms.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.hybrid_automata;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::sim;
using fuzz::Verdict;

namespace {

struct Random {
    explicit Random(std::int64_t seed) : engine(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 7) {}
    auto below(std::uint64_t n) -> std::uint64_t { return engine() % n; }
    auto between(double lo, double hi) -> double { return lo + (hi - lo) * static_cast<double>(below(1000001)) / 1000000.0; }
    std::mt19937_64 engine;
};
auto num(double v) -> Expr { return Expr::real(v); }
auto s(const std::string& name) -> Expr { return Expr::symbol(name); }
auto less(const Expr& a, const Expr& b) -> Expr { return a.add(num(-1).mul(b)); }
auto holds(bool right, const std::string& what) -> Verdict { return right ? fuzz::pass() : Verdict{what}; }
auto verdict(const Checked<Verdict>& r) -> Verdict {
    return r.or_else([](const ModelError& e) -> Checked<Verdict> { return Verdict{"an error: " + e.message}; }).value_or(fuzz::pass());
}
auto value(const HybridRun& run, std::size_t k, double t, bool before = false) -> double {
    return values_at(run, t, before).transform([k](const std::vector<double>& v) { return v.at(k); }).value_or(std::numeric_limits<double>::quiet_NaN());
}

// T' = k (cold - T) while off, down to low, and k (hot - T) while on, up to high.
struct Thermostat {
    double cold, low, high, hot, rate;
    std::string variable = "T";
    std::string prefix;

    [[nodiscard]] auto automaton(bool open) const -> HybridAutomaton {
        const Expr t = s(variable);
        const auto rates = [&](const Expr& goal) { return std::vector<std::pair<std::string, Expr>>{{variable, num(rate).mul(less(goal, t))}}; };
        HybridAutomaton out{.variables = {{variable, high}},
                            .modes = {{.name = prefix + "off", .rates = rates(num(cold)), .invariants = {less(t, num(low))}}, {.name = prefix + "on", .rates = rates(s(prefix + "hot")), .invariants = {less(num(high), t)}}},
                            .transitions = {{.from = prefix + "off", .to = prefix + "on", .guards = {less(num(low), t)}}, {.from = prefix + "on", .to = prefix + "off", .guards = {less(t, num(high))}}},
                            .initial = prefix + "off"};
        if (open) {
            out.inputs = {prefix + "hot"};
        } else {
            out.parameters = {{prefix + "hot", hot}};
        }
        return out;
    }
    [[nodiscard]] auto off() const -> double { return std::log((high - cold) / (low - cold)) / rate; }
    [[nodiscard]] auto on() const -> double { return std::log((hot - low) / (hot - high)) / rate; }
    // The temperature and the mode at a time that is not close to a transition.
    [[nodiscard]] auto at(double t) const -> std::pair<double, std::string> {
        const double phase = std::fmod(t, off() + on());
        return phase < off() ? std::pair{cold + (high - cold) * std::exp(-rate * phase), prefix + "off"} : std::pair{hot + (low - hot) * std::exp(-rate * (phase - off())), prefix + "on"};
    }
    [[nodiscard]] auto near_transition(double t) const -> bool {
        const double period = off() + on();
        const double phase = std::fmod(t, period);
        return std::min({phase, std::abs(phase - off()), period - phase}) < 1e-5;
    }
};
auto random_thermostat(Random& r, std::string variable = "T", std::string prefix = "") -> Thermostat {
    const double cold = r.between(-2, 2);
    const double low = cold + r.between(0.3, 2);
    const double high = low + r.between(0.2, 2);
    return {.cold = cold, .low = low, .high = high, .hot = high + r.between(0.3, 2), .rate = r.between(0.3, 2), .variable = std::move(variable), .prefix = std::move(prefix)};
}

auto run_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Thermostat room = random_thermostat(r);
    const double end = r.between(0.5, 8);
    return verdict(run_automaton(room.automaton(false), end).transform([&](const HybridRun& run) -> Verdict {
        double from = 0.0;
        bool off = true;
        for (const ModeInterval& i : run.intervals) {
            if (!(std::abs(i.from - from) <= 1e-6 * (1.0 + from)) || i.mode != (off ? "off" : "on")) {
                return std::format("mode {} from {} instead of {}", i.mode, i.from, from);
            }
            from += off ? room.off() : room.on();
            off = !off;
        }
        if (!(from >= end - 1e-6) || run.taken.size() + 1 != run.intervals.size()) {
            return "the run ends too early";
        }
        for (int k = 0; k < 20; ++k) {
            const double t = r.between(0, end);
            const auto [temperature, mode] = room.at(t);
            if (!room.near_transition(t) && (!(std::abs(value(run, 0, t) - temperature) <= 1e-6 * (1.0 + std::abs(temperature))) || mode_at(run, t) != mode)) {
                return std::format("{} instead of {} at {}", value(run, 0, t), temperature, t);
            }
        }
        return fuzz::pass();
    }));
}

// A ball on a table: at the hit k the speeds before and after differ by the factor e, and the height is 0.
auto ball_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double height = r.between(0.2, 3);
    const double g = r.between(1, 20);
    const double e = r.between(0.4, 0.95);
    const HybridAutomaton ball{.variables = {{"h", height}, {"w", 0.0}},
                               .modes = {{.name = "fall", .rates = {{"h", s("w")}, {"w", num(-g)}}, .invariants = {s("h")}}},
                               .transitions = {{.from = "fall", .to = "fall", .guards = {num(-1).mul(s("h")), num(-1).mul(s("w"))}, .resets = {{"w", num(-e).mul(s("w"))}}}},
                               .initial = "fall"};
    const double first = std::sqrt(2.0 * height / g);
    const double hits = static_cast<double>(1 + r.below(4));
    double last = first;
    double pause = 2.0 * first * e;
    for (double k = 1.0; k < hits; k += 1.0) {
        last += pause;
        pause *= e;
    }
    const double end = last + 0.5 * pause;
    return verdict(run_automaton(ball, end).transform([&](const HybridRun& run) -> Verdict {
        if (static_cast<double>(run.taken.size()) != hits || !(std::abs(run.intervals.back().from - last) <= 1e-6 * last)) {
            return std::format("{} hits, the last at {}, instead of {} and {}", run.taken.size(), run.intervals.back().from, hits, last);
        }
        const double speed = g * 0.5 * pause;
        const double hit = run.intervals.back().from;
        return holds(std::abs(value(run, 1, hit) - speed) <= 1e-6 * g * first && std::abs(value(run, 1, hit, true) + speed / e) <= 1e-6 * g * first && std::abs(value(run, 0, hit)) <= 1e-7 * height && std::abs(value(run, 0, end) - 0.5 * speed * speed / g) <= 1e-6 * height,
                     "speeds or heights at the last hit and at the top after it");
    }));
}

// The component in a model with its input from a source gives the closed form too.
auto component_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Thermostat room = random_thermostat(r);
    const double end = r.between(0.5, 5);
    return verdict(automaton_component("room", room.automaton(true)).and_then([&](const Component& c) {
        return simulate(Model{.components = {c, source("heat", num(room.hot))}, .connections = {{"heat.y", "room.hot"}}, .open = {}}, end, {.samples = 14});
    }).transform([&](const Trajectory& run) -> Verdict {
        const auto temperature = series(run, "room.T").value_or(std::vector<double>{});
        const auto mode = series(run, "room.mode").value_or(std::vector<double>{});
        for (std::size_t k = 0; k < run.times.size(); ++k) {
            const double t = run.times[k];
            const auto [want, name] = room.at(t);
            if (temperature.size() != run.times.size() || (!room.near_transition(t) && (!(std::abs(temperature[k] - want) <= 1e-5 * (1.0 + std::abs(want))) || mode.at(k) != (name == "on" ? 1.0 : 0.0)))) {
                return std::format("the component differs from {} at {}", want, t);
            }
        }
        return fuzz::pass();
    }));
}

// Two automata that share nothing run side by side as if alone.
auto compose_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Thermostat a = random_thermostat(r, "T", "a");
    const Thermostat b = random_thermostat(r, "U", "b");
    const double end = r.between(0.5, 5);
    return verdict(compose(a.automaton(false), b.automaton(false)).and_then([&](const HybridAutomaton& both) { return run_automaton(both, end); }).transform([&](const HybridRun& run) -> Verdict {
        for (int k = 0; k < 20; ++k) {
            const double t = r.between(0, end);
            const auto [ta, ma] = a.at(t);
            const auto [tb, mb] = b.at(t);
            if (!a.near_transition(t) && !b.near_transition(t) &&
                (!(std::abs(value(run, 0, t) - ta) <= 1e-6 * (1.0 + std::abs(ta))) || !(std::abs(value(run, 1, t) - tb) <= 1e-6 * (1.0 + std::abs(tb))) || mode_at(run, t) != ma + "|" + mb)) {
                return std::format("{} and {} instead of {} and {} at {}", value(run, 0, t), value(run, 1, t), ta, tb, t);
            }
        }
        return fuzz::pass();
    }));
}

// One change that makes an automaton wrong is refused by everything that takes one.
auto validate_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    HybridAutomaton a = random_thermostat(r).automaton(false);
    if (!validate(a)) {
        return "a correct automaton is refused";
    }
    const auto kind = r.below(9);
    switch (kind) {
        case 0: a.initial = "none"; break;
        case 1: a.transitions.at(r.below(2)).from = "none"; break;
        case 2: a.transitions.at(r.below(2)).to = ""; break;
        case 3: a.modes.at(r.below(2)).rates.front().first = "none"; break;
        case 4: a.modes.at(r.below(2)).invariants.push_back(s("none")); break;
        case 5: a.transitions.at(r.below(2)).guards.push_back(s("none")); break;
        case 6: a.transitions.at(r.below(2)).resets = {{"T", num(1)}, {"T", num(2)}}; break;
        case 7: a.variables.front().second = std::numeric_limits<double>::infinity(); break;
        default: a.modes.back().name = a.modes.front().name; break;
    }
    return holds(!validate(a) && !run_automaton(a, 1.0) && !automaton_component("c", a), std::format("change {} is not refused", kind));
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("nimblecas.hybrid_automata", 40)
        .function("validate", validate_law, seed)
        .function("run_automaton", run_law, seed)
        .function("values_at", ball_law, seed)
        .function("mode_at", run_law, seed)
        .function("compose", compose_law, seed)
        .function("automaton_component", component_law, seed)
        .run();
}
