// Tests for nimblecas.mittag_leffler with known answers.
// @author Olumuyiwa Oluwasanmi
//
// The expansions are checked against the closed forms pi cot(pi z) and the rest, and digamma against mpmath.

import std;
import nimblecas.core;
import nimblecas.testing;
import nimblecas.mittag_leffler;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using C = std::complex<double>;
constexpr double kPi = std::numbers::pi;
auto near(const Result<C>& got, C expected, double tolerance) -> bool {
    return got.transform([&](C v) { return std::abs(v - expected) <= tolerance * (1.0 + std::abs(expected)); }).value_or(false);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.mittag_leffler")
        .test("trigonometric",
              [](TestContext& t) {
                  const C z{0.3, 0.4};
                  t.expect(near(cotangent_expansion(z), kPi * std::cos(kPi * z) / std::sin(kPi * z), 1e-10), "pi cot(pi z)");
                  t.expect(near(cosecant_expansion(z), kPi / std::sin(kPi * z), 1e-10), "pi / sin(pi z)");
                  t.expect(near(tangent_expansion(z), kPi * std::tan(kPi * z), 1e-10), "pi tan(pi z)");
                  t.expect(near(secant_expansion(z), kPi / std::cos(kPi * z), 1e-10), "pi / cos(pi z)");
                  t.expect(near(cotangent_expansion({2.5, 0.0}), {0.0, 0.0}, 1e-10), "cot at 5/2 is 0");
                  t.expect_error(cotangent_expansion({3.0, 0.0}), MathError::domain_error, "a pole of cot");
                  t.expect_error(tangent_expansion({0.5, 0.0}), MathError::domain_error, "a pole of tan");
                  t.expect_error(cosecant_expansion({std::numeric_limits<double>::infinity(), 0.0}), MathError::domain_error, "not finite");
              })
        .test("digamma",
              [](TestContext& t) {
                  t.expect(near(digamma_expansion({1.0, 0.0}), {-0.5772156649015329, 0.0}, 1e-10), "psi(1) = -gamma");
                  t.expect(near(digamma_expansion({2.0, 0.0}), {0.42278433509846713, 0.0}, 1e-10), "psi(2) = 1 - gamma");
                  t.expect(near(digamma_expansion({0.5, 0.0}), {-1.9635100260214235, 0.0}, 1e-10), "psi(1/2) = -gamma - 2 ln 2");
                  t.expect(near(digamma_expansion({1.5, 0.8}), {0.2547937174734517, 0.6514409845419811}, 1e-9), "a complex argument");
                  t.expect_error(digamma_expansion({0.0, 0.0}), MathError::domain_error, "a pole");
                  t.expect_error(digamma_expansion({-3.0, 0.0}), MathError::domain_error, "a negative integer");
              })
        .test("given_poles",
              [](TestContext& t) {
                  // A finite partial fraction: 2/(z - 1) - 1/(z + 2) at z = 0 is -2 - 1/2 = -5/2.
                  const std::array<SimplePole, 2> poles{SimplePole{{1.0, 0.0}, {2.0, 0.0}}, SimplePole{{-2.0, 0.0}, {-1.0, 0.0}}};
                  t.expect(near(partial_fraction(poles, {0.0, 0.0}), {-2.5, 0.0}, 1e-14), "a simple partial fraction");
                  // With one subtracted power (genus 1): adds residue / a at each.
                  t.expect(near(partial_fraction(poles, {0.0, 0.0}, 1), {-2.5 + 2.0 / 1.0 + (-1.0) / (-2.0), 0.0}, 1e-14), "genus 1");
                  t.expect_error(partial_fraction(poles, {1.0, 0.0}), MathError::domain_error, "at a pole");
                  // A double pole: 1/(z - 1) + 3/(z - 1)^2 at z = 0 is -1 + 3 = 2.
                  const std::array<Pole, 1> order2{Pole{{1.0, 0.0}, {{1.0, 0.0}, {3.0, 0.0}}}};
                  t.expect(near(mittag_leffler(order2, {0.0, 0.0}), {2.0, 0.0}, 1e-14), "a double pole");
                  t.expect_error(mittag_leffler(std::array<Pole, 1>{Pole{{1.0, 0.0}, {}}}, {0.0, 0.0}), MathError::domain_error, "no coefficients");
              })
        .run();
}
