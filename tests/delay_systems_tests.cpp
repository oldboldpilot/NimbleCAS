// Tests for nimblecas.delay_systems. The solutions are exact ones: polynomials by the method of steps, by hand; the state-dependent
// equation of Feldstein and Neves, whose solution is sqrt(t) up to t = 2 and t/4 + 1/2 + (1 - sqrt(2)/2) sqrt(t) after it, which
// is checked by substitution; exponentials of a root of the characteristic equation.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.delay_systems;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Vector = std::vector<double>;

auto constant(Vector v) -> std::function<Vector(double)> { return [v](double) { return v; }; }
auto near(const Result<Vector>& v, double want, double tolerance = 1e-8, std::size_t k = 0) -> bool { return v && std::abs(v->at(k) - want) <= tolerance; }

auto constant_delays(TestContext& t) -> void {
    // y' = -y(t - 1), y = 1: 1 - t, then 1 - t + (t - 1)^2 / 2, then one term more.
    const DelayProblem one{.rhs = [](double, std::span<const double>, const DelayedValues& late, std::span<double> out) -> Result<void> {
                               out.front() = -late.values.front().front();
                               return {};
                           },
                           .values_at = {constant_delay(1.0)},
                           .history = constant({1.0})};
    const auto y = solve_delay_system(one, 3.0);
    t.expect(y && near(y->at(0.5), 0.5) && near(y->at(1.5), -0.375) && near(y->at(3.0), -2.0 + 2.0 - 1.0 / 6.0), "y' = -y(t - 1)");
    t.expect(y && y->breaking_points().size() == 3 && std::abs(y->breaking_points()[1].time - 1.0) < 1e-10 && y->breaking_points()[1].order == 2 && y->breaking_points()[2].order == 3, "its breaking points");
    t.expect(y && near(y->slope(1.5), -0.5) && near(y->at(-1.0), 1.0) && !y->at(3.5) && y->error() < 1e-7, "slope, history, end and error");
    // u' = v(t - 1/2), v' = u(t - 1), u = 1, v = t before 0: u = 1 + t^2/2 - t/2 and v = t up to 1/2.
    const DelayProblem two{.rhs = [](double, std::span<const double>, const DelayedValues& late, std::span<double> out) -> Result<void> {
                               out.front() = late.values.front().back();
                               out.back() = late.values.back().front();
                               return {};
                           },
                           .values_at = {constant_delay(0.5), constant_delay(1.0)},
                           .history = [](double s) { return Vector{1.0, s}; }};
    const auto uv = solve_delay_system(two, 1.5);
    t.expect(uv && near(uv->at(0.5), 0.875) && near(uv->at(1.0), 1.0) && near(uv->at(1.0), 1.0, 1e-8, 1), "a system with two delays");
    // v' = u(t - 1) = 1 + s^2/2 - s/2 with s = t - 1 up to 1.5.
    t.expect(uv && near(uv->at(1.5), 1.0 + 0.5 + 1.0 / 48.0 - 1.0 / 16.0, 1e-8, 1), "and its second component");
}

auto moving_delays(TestContext& t) -> void {
    const DelayProblem feldstein{.rhs = [](double s, std::span<const double>, const DelayedValues& late, std::span<double> out) -> Result<void> {
                                     out.front() = 0.5 / std::sqrt(s) * late.values.front().front();
                                     return {};
                                 },
                                 .values_at = {[](double, std::span<const double> y) -> Result<double> { return y.front() - std::numbers::sqrt2 + 1.0; }},
                                 .history = constant({1.0}),
                                 .start = 1.0};
    const auto y = solve_delay_system(feldstein, 5.0);
    t.expect(y && near(y->at(1.7), std::sqrt(1.7)) && near(y->at(4.5), 4.5 / 4 + 0.5 + (1 - std::numbers::sqrt2 / 2) * std::sqrt(4.5)), "a delay that depends on the state");
    t.expect(y && std::ranges::any_of(y->breaking_points(), [](const BreakingPoint& b) { return std::abs(b.time - 2.0) < 1e-8 && b.order == 2; }), "its breaking point 2");
    // y' = y(t/2), y(0) = 1: the sum of 2^(-k(k-1)/2) t^k / k!.
    const DelayProblem pantograph{.rhs = [](double, std::span<const double>, const DelayedValues& late, std::span<double> out) -> Result<void> {
                                      out.front() = late.values.front().front();
                                      return {};
                                  },
                                  .values_at = {[](double s, std::span<const double>) -> Result<double> { return 0.5 * s; }},
                                  .history = constant({1.0})};
    double sum = 0.0;
    double term = 1.0;
    for (int k = 0; k < 30; ++k) {
        sum += term;
        term *= 2.0 / (k + 1) * std::exp2(-k);
    }
    const auto p = solve_delay_system(pantograph, 2.0);
    t.expect(p && near(p->at(2.0), sum), "a delay that vanishes at the start");
}

auto neutral(TestContext& t) -> void {
    // y' = y'(t - 1) + 1, y = t before 0: the slope is 2, then 3, then 4.
    const DelayProblem stairs{.rhs = [](double, std::span<const double>, const DelayedValues& late, std::span<double> out) -> Result<void> {
                                  out.front() = late.slopes.front().front() + 1.0;
                                  return {};
                              },
                              .values_at = {},
                              .slopes_at = {constant_delay(1.0)},
                              .history = [](double s) { return Vector{s}; },
                              .history_slope = constant({1.0})};
    const auto y = solve_delay_system(stairs, 3.0);
    t.expect(y && near(y->at(1.0), 2.0) && near(y->at(3.0), 9.0) && near(y->slope(2.5), 4.0), "stairs");
    t.expect(y && y->breaking_points().size() == 3 && y->breaking_points().back().order == 1, "jumps of the slope that do not fade");
    auto incomplete = stairs;
    incomplete.history_slope = {};
    t.expect(!solve_delay_system(incomplete, 1.0), "no slope of the history");
}

auto jumps_and_refusals(TestContext& t) -> void {
    // y' = y(t - 1), y = 1 before 0 and y(0) = 2, history 3 before -1/2.
    DelayProblem p{.rhs = [](double, std::span<const double>, const DelayedValues& late, std::span<double> out) -> Result<void> {
                       out.front() = late.values.front().front();
                       return {};
                   },
                   .values_at = {constant_delay(1.0)},
                   .history = [](double s) { return Vector{s < -0.5 ? 3.0 : 1.0}; },
                   .initial = {2.0},
                   .history_jumps = {-0.5}};
    const auto y = solve_delay_system(p, 2.0);
    t.expect(y && near(y->at(0.5), 3.5) && near(y->at(1.0), 4.0) && near(y->at(1.5), 4.0 + 1.0 + 3.0 / 8.0), "jumps in the history and at the start");
    const auto refused = [&](const DelayProblem& q, double end, MathError why) { return solve_delay_system(q, end).transform([](const DelaySolution&) { return 0; }) == std::unexpected(why); };
    t.expect(refused(p, 0.0, MathError::domain_error), "no interval");
    p.values_at = {constant_delay(-1.0)};
    t.expect(refused(p, 1.0, MathError::domain_error), "a negative delay");
    p.values_at = {[](double s, std::span<const double>) -> Result<double> { return s + 1.0; }};
    t.expect(refused(p, 1.0, MathError::domain_error), "a time in the future");
    const DelayProblem blowup{.rhs = [](double, std::span<const double> v, const DelayedValues&, std::span<double> out) -> Result<void> {
                                  out.front() = v.front() * v.front();
                                  return {};
                              },
                              .values_at = {},
                              .history = constant({1.0})};
    t.expect(refused(blowup, 2.0, MathError::not_converged), "a singularity at 1");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.delay_systems").test("constant delays", constant_delays).test("moving delays", moving_delays).test("neutral", neutral).test("jumps and refusals", jumps_and_refusals).run();
}
