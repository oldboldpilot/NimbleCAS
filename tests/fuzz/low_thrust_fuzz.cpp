// Fuzz tests for nimblecas.low_thrust (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.low_thrust;

using namespace nimblecas;
using namespace nimblecas::astro;

template <>
struct std::formatter<State> {
    constexpr auto parse(std::format_parse_context& context) { return context.begin(); }
    auto format(const State& s, auto& context) const {
        return std::format_to(context.out(), "State({}, {})", s.r, s.v);
    }
};

namespace {

auto hostile(fuzz::Source& s, double usual, double chance = 0.05) -> double {
    return s.chance(chance) ? fuzz::any_real().draw(s) : usual;
}
auto scalars(double lo, double hi) -> fuzz::Domain<double> {
    return {.draw = [lo, hi](fuzz::Source& s) { return hostile(s, lo + (hi - lo) * s.unit()); }};
}
// A near-circular orbit about a unit body, sometimes spoiled.
auto states() -> fuzz::Domain<State> {
    return {.draw = [](fuzz::Source& s) {
        const double r = 0.8 + s.unit();
        const double v = std::sqrt(1.0 / r) * (0.9 + 0.2 * s.unit());
        const double i = 0.1 + s.unit();
        State out{{r, 0.0, 0.0}, {0.1 * s.unit() - 0.05, v * std::cos(i), v * std::sin(i)}};
        if (s.chance(0.1)) {
            out.r.at(s.below(3)) = fuzz::any_real().draw(s);
        }
        if (s.chance(0.1)) {
            out.v.at(s.below(3)) = fuzz::any_real().draw(s);
        }
        return out;
    }};
}
auto targets() -> fuzz::Domain<ElementTargets> {
    return {.draw = [](fuzz::Source& s) {
        ElementTargets t;
        if (s.chance(0.7)) {
            t.a = hostile(s, 0.8 + s.unit());
        }
        if (s.chance(0.2)) {
            t.e = hostile(s, 0.3 * s.unit());
        }
        if (s.chance(0.2)) {
            t.i = hostile(s, s.unit());
        }
        if (s.chance(0.1)) {
            t.raan = hostile(s, s.unit());
        }
        if (s.chance(0.1)) {
            t.argp = hostile(s, s.unit());
        }
        return t;
    }};
}
auto counts(int lo, int hi) -> fuzz::Domain<std::size_t> {
    return fuzz::mapped(fuzz::integers(lo, hi), [](std::int64_t v) { return static_cast<std::size_t>(v); });
}

// x'' = u with a drag coefficient that makes it mildly nonlinear.
auto oscillator(double drag) -> ControlDynamics {
    return [drag](double, std::span<const double> x, std::span<const double> u, std::span<double> d) -> Result<void> {
        d[0] = x[1];
        d[1] = u[0] - drag * x[1] * std::abs(x[1]);
        return {};
    };
}

// --- Laws ----------------------------------------------------------------------------------------

// The double integrator from rest to rest: cost 6 L^2 / T^3, whatever the mesh.
auto integrator_cost(double length, double duration, std::size_t segments, std::size_t degree) -> fuzz::Verdict {
    const auto s = minimum_energy_control(oscillator(0.0), std::array{0.0, 0.0}, std::array{length, 0.0}, duration,
                                          1, {.segments = segments, .degree = degree});
    if (!s) {
        return std::format("{}", to_string_view(s.error()));
    }
    const double expected = 6.0 * length * length / (duration * duration * duration);
    // Two Radau points cannot hold the cubic path; three or more can.
    return std::abs(s->cost - expected) <= 1e-6 * (1.0 + expected) ? fuzz::pass() : fuzz::Verdict{"cost"};
}

// Raising or lowering a circle costs at least the difference of the circular speeds, and little more.
auto spiral_cost(double from, double to) -> fuzz::Verdict {
    if (std::abs(from - to) < 0.02) {
        return fuzz::skip();
    }
    const State start{{from, 0.0, 0.0}, {0.0, std::sqrt(1.0 / from), 0.0}};
    const auto done = q_law_transfer(start, {.a = to}, 0.01, 1.0, {.max_time = 300.0});
    if (!done) {
        return std::format("{}", to_string_view(done.error()));
    }
    const double ideal = std::abs(std::sqrt(1.0 / from) - std::sqrt(1.0 / to));
    return done->delta_v >= 0.95 * ideal - 0.002 && done->delta_v <= 1.1 * ideal + 0.002
               ? fuzz::pass()
               : fuzz::Verdict{std::format("delta v {} for {}", done->delta_v, ideal)};
}

}  // namespace

auto main() -> int {
    fuzz::Suite suite("fuzz: nimblecas.low_thrust", 40);
    suite.function("q_law_direction",
                   [](const State& s, const ElementTargets& t, double mu, double weight) {
                       return q_law_direction(s, t, mu, {weight, 1.0, 1.0, 1.0, 1.0});
                   },
                   states(), targets(), scalars(0.5, 2.0), scalars(0.1, 3.0))
        .function("q_law_transfer",
                  [](const State& s, const ElementTargets& t, double f, double time, double tolerance) {
                      return q_law_transfer(s, t, f, 1.0,
                                            {.tolerance = tolerance, .max_time = time, .max_steps = 200})
                          .transform([](const LowThrustArrival& a) { return std::array{a.time, a.delta_v}; });
                  },
                  states(), targets(), scalars(0.0, 0.05), scalars(0.0, 20.0), scalars(1e-3, 0.3))
        .function("minimum_energy_control",
                  [](double a, double b, double duration, double drag, std::size_t segments, std::size_t degree) {
                      return minimum_energy_control(oscillator(drag), std::array{0.0, 0.0}, std::array{a, b},
                                                    duration, 1,
                                                    {.segments = segments, .degree = degree, .iterations = 20})
                          .transform([](const ControlSolution& c) { return std::pair{c.cost, c.defect}; });
                  },
                  scalars(-2.0, 2.0), scalars(-2.0, 2.0), scalars(0.1, 5.0), scalars(0.0, 1.0), counts(0, 5),
                  counts(1, 6))
        .law("the double integrator's cost", integrator_cost, fuzz::reals(-3.0, 3.0), fuzz::reals(0.3, 4.0),
             counts(1, 4), counts(3, 7))
        .law("a spiral costs the difference of the speeds", spiral_cost, fuzz::reals(0.8, 1.5),
             fuzz::reals(0.8, 1.5));
    return suite.run();
}
