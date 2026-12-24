// Tests for nimblecas.g_expectation. The value for x^3 comes from the self-similar solution of the G-heat equation, whose
// two parts are joined where the curvature is 0, solved with mpmath to 25 digits.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.expr_points;
import nimblecas.g_expectation;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expression_of(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }

auto n(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto poly(std::initializer_list<std::int64_t> c) -> BigRationalPoly {
    std::vector<BigRational> out;
    std::ranges::transform(c, std::back_inserter(out), n);
    return BigRationalPoly::from_coeffs(out);
}

auto polynomials(TestContext& t) -> void {
    t.expect(curvature(poly({1, -4, 6, -4, 1})) == Curvature::convex, "(x - 1)^4: the second derivative touches 0");
    t.expect(curvature(poly({0, 0, -1, 0, 1})) == Curvature::mixed && curvature(poly({0, 0, 0, 1})) == Curvature::mixed, "x^4 - x^2 and x^3");
    t.expect(curvature(poly({0, 0, -1, 0, -1})) == Curvature::concave && curvature(poly({3, 2})) == Curvature::linear, "the others");
    t.expect(g_normal_mean(poly({0, 0, 0, 0, 1}), n(1), n(2)) == n(12) && g_normal_mean(poly({0, 0, 0, 0, -1}), n(1), n(2)) == n(-3), "x^4 with either sign");
    t.expect(g_normal_mean(poly({0, 0, 0, 1}), n(1), n(2)) == std::unexpected(MathError::not_implemented) && g_normal_mean(poly({0, 0, 0, 1}), n(2), n(2)) == n(0), "x^3");
    t.expect(!g_normal_mean(poly({1}), n(2), n(1)) && !g_normal_mean(poly({1}), n(-1), n(1)), "bounds");
}
auto heat(TestContext& t) -> void {
    const VarianceRange range{.lower = 0.25, .upper = 1.0};
    t.with(solve_g_heat([](double x) { return x * x * x; }, range, 1.0, 0.0, {}), "solve_g_heat gives a value", [&](const auto& cube) {
        t.expect(std::abs(cube.value - 0.49937869664373121) < 2e-4, std::format("E X^3 is positive: {} +- {}", cube.value, cube.difference));
    });
    t.with(solve_g_heat([](double x) { return -x * x; }, range, 2.0, 1.0, {}), "solve_g_heat gives a value", [&](const auto& square) {
        t.expect(std::abs(square.value + 1.5) < 1e-9, "a concave function has the lower variance");
    });
    t.expect_that(solve_g_heat([](double x) { return std::abs(x); }, {.lower = 0.0, .upper = 0.0}, 1.0, -2.0, {}), [&](const auto& value) {
        return value.value == 2.0;
    }, "no variance");
    // The largest probability of X > 0 is s / (s + r) for the deviations s = 1 and r = 1/2.
    t.with(g_normal_tail(0.0, range), "g_normal_tail gives a value", [&](const auto& tail) {
        t.expect(std::abs(tail.largest - 2.0 / 3) < 1e-15 && std::abs(tail.smallest - 1.0 / 3) < 1e-15, "a tail");
    });
    // One variance: both are the normal probability. A far tail: 2/3 erfc(20 / sqrt 2) / 2 with the deviation 1/2.
    t.with(g_normal_tail(1.0, {.lower = 2.0, .upper = 2.0}), "g_normal_tail gives a value", [&](const auto& one) {
        t.expect(one.smallest == one.largest, "one variance");
    });
    t.expect_that(g_normal_tail(10.0, range), [&](const auto& value) {
        return std::abs(value.smallest / (std::erfc(20.0 / std::numbers::sqrt2) / 3.0) - 1.0) < 1e-12;
    }, "a small probability");
    t.expect(g_function(2.0, range) == 1.0 && g_function(-2.0, range) == -0.25, "G");
    t.expect(!g_function(1.0, {.lower = 2.0, .upper = 1.0}) && !g_normal_tail(0.0, {.lower = 0.0, .upper = 1.0}) && !solve_g_heat({}, range, 1.0, 0.0, {}) && !solve_g_heat([](double x) { return x; }, range, 1.0, 0.0, {.points = 1003}), "arguments");
}
auto formula(TestContext& t) -> void {
    t.with(g_ito_formula(expression_of("t*x^3")), "g_ito_formula gives a value", [&](const auto& d) {
        testing::expect_values(t, d.time, "x^3", "time");
        testing::expect_values(t, d.noise, "3*t*x^2", "noise");
        testing::expect_values(t, d.variation, "3*t*x", "variation");
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.g_expectation").test("polynomials", polynomials).test("heat", heat).test("formula", formula).run();
}
