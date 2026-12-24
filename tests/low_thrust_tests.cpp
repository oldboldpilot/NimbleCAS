// Tests for nimblecas.low_thrust. Known answers: the double integrator's optimal control in closed
// form, Edelbaum's plane change and the difference of the circular speeds for spirals, and integration of the
// collocation control with nimblecas.odesolve.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.low_thrust;
import nimblecas.odesolve;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::astro;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto circle(double r, double i) -> State {
    const double v = 1.0 / std::sqrt(r);
    return {{r, 0.0, 0.0}, {0.0, v * std::cos(i), v * std::sin(i)}};
}

auto spirals(TestContext& t) -> void {
    // Raising a circle from 1 to 1.2: a slow spiral costs the difference of the circular speeds.
    const double ideal = 1.0 - 1.0 / std::sqrt(1.2);
    const auto up = q_law_transfer(circle(1.0, 0.3), {.a = 1.2}, 0.005, 1.0, {.max_time = 200.0});
    t.expect(up && std::abs(up->elements.p / (1.0 - up->elements.e * up->elements.e) - 1.2) <= 1.3e-3,
             "arrived");
    t.expect(up && up->delta_v >= 0.98 * ideal && up->delta_v <= 1.05 * ideal, "near the ideal");
    t.expect(up && std::abs(up->delta_v - 0.005 * up->time) <= 1e-15, "delta v");
    // Inclination alone, against Edelbaum's plane change at constant radius.
    const auto turn = q_law_transfer(circle(1.0, 0.3), {.a = 1.0, .i = 0.4}, 0.005, 1.0, {.max_time = 400.0});
    const double edelbaum = 2.0 * std::sin(std::numbers::pi * 0.1 / 4.0);
    t.expect(turn && std::abs(turn->elements.i - 0.4) <= 1e-3, "turned");
    t.expect(turn && turn->delta_v >= 0.95 * edelbaum && turn->delta_v <= 1.4 * edelbaum, "against Edelbaum");
    const auto along = q_law_direction(circle(1.0, 0.3), {.a = 1.2}, 1.0);
    t.expect(along && (*along)[1] > 0.999, "raise along the velocity");
    t.expect(!q_law_transfer(circle(1.0, 0.3), {.a = 1.2}, 0.005, 1.0, {.max_time = 1.0}), "too short");
    t.expect(!q_law_direction(circle(1.0, 0.3), {}, 1.0) && !q_law_direction(circle(1.0, 0.0), {.raan = 1.0}, 1.0),
             "nothing to aim at, no node");
}

auto integrator(TestContext& t) -> void {
    // x'' = u from rest at 0 to rest at 1 in unit time: u = 6 - 12 t, cost 6.
    const ControlDynamics f = [](double, std::span<const double> x, std::span<const double> u,
                                 std::span<double> d) -> Result<void> {
        d[0] = x[1];
        d[1] = u[0];
        return {};
    };
    const auto s = minimum_energy_control(f, std::array{0.0, 0.0}, std::array{1.0, 0.0}, 1.0, 1);
    t.expect(s && std::abs(s->cost - 6.0) <= 1e-8, "cost");
    if (s) {
        double worst = 0.0;
        for (std::size_t k = 0; k < s->controls.size(); ++k) {
            const double time = s->times[k];
            worst = std::max({worst, std::abs(s->controls[k][0] - (6.0 - 12.0 * time)),
                              std::abs(s->states[k][0] - time * time * (3.0 - 2.0 * time))});
        }
        t.expect(worst <= 1e-7, "control and path");
    }
    t.expect(!minimum_energy_control(f, std::array{0.0, 0.0}, std::array{1.0}, 1.0, 1), "sizes");
    t.expect(minimum_energy_control(f, std::array{0.0, 0.0}, std::array{1.0, 0.0}, 1.0, 1, {.iterations = 10'000}).has_value(), "the most iterations");
    t.expect_error(minimum_energy_control(f, std::array{0.0, 0.0}, std::array{1.0, 0.0}, 1.0, 1, {.iterations = std::numeric_limits<std::size_t>::max()}),
                   MathError::domain_error, "too many iterations");
}

auto transfer(TestContext& t) -> void {
    // Planar orbit in polar variables r, angle, radial and transverse speed, mu = 1: from the unit
    // circle to the circle of radius 1.3 with the angle left where the straight guess ends.
    const ControlDynamics f = [](double, std::span<const double> x, std::span<const double> u,
                                 std::span<double> d) -> Result<void> {
        d[0] = x[2];
        d[1] = x[3] / x[0];
        d[2] = x[3] * x[3] / x[0] - 1.0 / (x[0] * x[0]) + u[0];
        d[3] = -x[2] * x[3] / x[0] + u[1];
        return {};
    };
    const std::array x0{1.0, 0.0, 0.0, 1.0};
    const std::array x1{1.3, 4.0, 0.0, 1.0 / std::sqrt(1.3)};
    const auto s = minimum_energy_control(f, x0, x1, 4.6, 2, {.segments = 6, .degree = 5});
    t.expect(s.has_value(), "converged");
    if (!s) {
        return;
    }
    // Fly the control, interpolated within each segment, and compare the end.
    const OdeRhs flown = [&](double time, std::span<const double> y, std::span<double> d) -> Result<void> {
        const std::size_t segment = std::min<std::size_t>(5, static_cast<std::size_t>(time / (4.6 / 6.0)));
        std::array<double, 2> u{};
        for (std::size_t a = 0; a < 5; ++a) {
            double weight = 1.0;
            const std::size_t i = segment * 5 + a;
            for (std::size_t b = 0; b < 5; ++b) {
                const std::size_t j = segment * 5 + b;
                if (b != a) {
                    weight *= (time - s->times[j]) / (s->times[i] - s->times[j]);
                }
            }
            u[0] += weight * s->controls[i][0];
            u[1] += weight * s->controls[i][1];
        }
        return f(time, y, u, d);
    };
    const auto run = solve_ivp(flown, 0.0, x0, 4.6, {.method = OdeMethod::dop853, .relative = 1e-11});
    double miss = 1.0;
    if (run) {
        const auto end = run->final_state();
        miss = std::max({std::abs(end[0] - x1[0]), std::abs(end[1] - x1[1]), std::abs(end[2] - x1[2]),
                         std::abs(end[3] - x1[3])});
    }
    t.expect(miss <= 1e-5, "the flown control arrives");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.low_thrust")
        .test("Q-law spirals", spirals)
        .test("the double integrator", integrator)
        .test("orbit transfer", transfer)
        .run();
}
