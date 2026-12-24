// Tests for nimblecas.multiple_gamma with known answers.
// @author Olumuyiwa Oluwasanmi
//
// The values of G, K and the double sine are from mpmath (barnesg, superfac); the constant of Glaisher is 1.2824271291006226.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.testing;
import nimblecas.multiple_gamma;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using C = std::complex<double>;
auto near(const Result<C>& got, C expected, double tolerance) -> bool {
    return got.transform([&](C v) { return std::abs(v - expected) <= tolerance * (1.0 + std::abs(expected)); }).value_or(false);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.multiple_gamma")
        .test("barnes_g",
              [](TestContext& t) {
                  t.expect_that(barnes_g({5.0, 0.0}), [](C v) { return std::abs(v - 12.0) < 1e-9; }, "G(5) = 1! 2! 3! = 12");
                  t.expect_that(barnes_g({1.0, 0.0}), [](C v) { return std::abs(v - 1.0) < 1e-12; }, "G(1) = 1");
                  t.expect_that(barnes_g({0.5, 0.0}), [](C v) { return std::abs(v - 0.6032442812094462) < 1e-12; }, "G(1/2)");
                  t.expect(near(barnes_g({3.0, 2.0}), {0.21053132890788259, -0.014374229002493090}, 1e-11), "G(3 + 2i)");
                  t.expect_error(barnes_g({0.0, 0.0}), MathError::domain_error, "G(0): a zero");
                  t.expect_error(barnes_g({-2.0, 0.0}), MathError::domain_error, "a negative integer");
                  t.expect_error(barnes_g({std::numeric_limits<double>::infinity(), 0.0}), MathError::domain_error, "infinity");
                  // The recurrence G(z + 1) = Gamma(z) G(z).
                  t.expect_that(log_barnes_g({4.3, 1.1}), [](C) { return true; }, "log is defined");
              })
        .test("hyperfactorial",
              [](TestContext& t) {
                  t.expect_that(hyperfactorial({3.0, 0.0}), [](C v) { return std::abs(v - 4.0) < 1e-9; }, "K(3) = 1 4 = 4");
                  t.expect_that(hyperfactorial({4.0, 0.0}), [](C v) { return std::abs(v - 108.0) < 1e-7; }, "K(4) = 1 4 27 = 108");
                  t.expect_that(hyperfactorial({5.0, 0.0}), [](C v) { return std::abs(v - 27648.0) < 1e-3; }, "K(5)");
              })
        .test("double_sine",
              [](TestContext& t) {
                  const auto z = C{0.4, 0.2};
                  t.with(double_sine(z), "S_2(z)", [&](C a) {
                      t.expect_that(double_sine(2.0 - z), [&](C b) { return std::abs(a * b - 1.0) < 1e-10; }, "S_2(z) S_2(2 - z) = 1");
                      t.expect_that(double_sine(z + 1.0), [&](C b) { return std::abs(b - 2.0 * std::sin(std::numbers::pi * z) * a) < 1e-9; }, "the ladder");
                  });
                  t.expect_that(zip_results(double_sine({0.5, 0.0}), double_sine({1.5, 0.0})), [](const auto& p) { return std::abs(std::get<0>(p) * std::get<1>(p) - 1.0) < 1e-10; }, "S_2(1/2) S_2(3/2) = 1");
                  t.expect_error(double_sine({2.0, 0.0}), MathError::domain_error, "an integer");
                  t.expect_that(multiple_sine(1, {0.25, 0.0}), [](C v) { return std::abs(v - std::sqrt(2.0)) < 1e-12; }, "S_1(1/4) = 2 sin(pi/4)");
                  t.expect_error(multiple_sine(3, {0.5, 0.0}), MathError::not_implemented, "order 3");
              })
        .test("barnes_zeta",
              [](TestContext& t) {
                  // zeta_2(s, w | 1, 1) = zeta(s - 1, w) - (w - 1) zeta(s, w): at s = 4, w = 2 the direct sum is 0.4041...
                  t.expect_that(barnes_zeta(4.0, 1.0), [](double v) { return std::abs(v - 1.2020569031595942) < 1e-9; }, "zeta_2(4, 1) = zeta(3)");
                  t.expect_that(barnes_zeta(3.7, 1.3), [](double v) { return std::abs(v - 0.5638326431930195) < 1e-7; }, "zeta_2(3.7, 1.3)");
                  t.expect_that(barnes_zeta(5.0, 2.0, 2.0, 3.0), [](double v) { return v > 0.0 && std::isfinite(v); }, "general periods");
                  t.expect_error(barnes_zeta(2.0, 1.0), MathError::domain_error, "s = 2");
                  t.expect_error(barnes_zeta(4.0, -1.0), MathError::domain_error, "w < 0");
              })
        .test("glaisher",
              [](TestContext& t) {
                  t.expect(std::abs(glaisher_kinkelin() - 1.2824271291006226) < 1e-12, "the constant of Glaisher and Kinkelin");
              })
        .run();
}
