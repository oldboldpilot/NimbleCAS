// Tests for nimblecas.schur_interpolation with known answers.
// @author Olumuyiwa Oluwasanmi
//
// Worked by hand with the lemma of Schwarz and Pick and checked with sympy; the theorem is that of Garnett, Bounded Analytic Functions, chapter I,
// theorem 2.2.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.testing;
import nimblecas.exact_complex;
import nimblecas.schur_interpolation;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto z(std::int64_t re, std::int64_t im = 0, std::int64_t d = 1) -> ExactComplex {
    const auto over = [&](std::int64_t v) { return BigRational::make(BigInt::from_i64(v), BigInt::from_i64(d)).value_or(BigRational{}); };
    return {over(re), over(im)};
}
auto poly(std::vector<ExactComplex> c) -> ExactComplexPoly { return ExactComplexPoly{std::move(c)}; }
// A quotient of polynomials with whole real coefficients.
auto quotient(const std::vector<std::int64_t>& top, const std::vector<std::int64_t>& below) -> ExactComplexQuotient {
    const auto of = [](const std::vector<std::int64_t>& c) { return poly(c | std::views::transform([](std::int64_t v) { return z(v); }) | std::ranges::to<std::vector>()); };
    return {of(top), of(below)};
}
auto same(const ExactComplexQuotient& g) {
    return [=](const ExactComplexQuotient& f) { return f == reduced(g); };
}
auto solved(const std::vector<DiscCondition>& c) -> Result<SchurSolutions> { return schur_interpolation(c); }
auto solution(const std::vector<DiscCondition>& c, const ExactComplexQuotient& g = {}) -> Result<ExactComplexQuotient> {
    return schur_interpolation(c).and_then([&](const SchurSolutions& s) { return schur_solution(s, g); });
}
auto impossible(const SchurSolutions& s) -> bool { return !s.solvable && !s.unique; }
auto many(const SchurSolutions& s) -> bool { return s.solvable && !s.unique; }

}  // namespace

auto main() -> int {
    const ExactComplex half = z(1, 0, 2);
    return TestSuite("nimblecas.schur_interpolation")
        .test("two_points",
              [=](TestContext& t) {
                  // f(0) = 0: f = z f_1, and f_1(1/2) = 2 f(1/2).
                  t.expect_that(solution({{z(0), {z(0)}}, {half, {z(1, 0, 4)}}}), same(quotient({0, 1}, {2})), "0 -> 0, 1/2 -> 1/4: z / 2");
                  t.expect_that(solution({{z(0), {z(0)}}, {half, {half}}}), same(quotient({0, 1}, {1})), "1/2 -> 1/2: only z");
                  t.expect_that(solved({{z(0), {z(0)}}, {half, {half}}}), [](const SchurSolutions& s) { return s.solvable && s.unique && s.parameters == std::vector{exact_complex(0), exact_complex(1)}; }, "its parameters 0 and 1");
                  t.expect_that(solved({{z(0), {z(0)}}, {half, {z(501, 0, 1000)}}}), impossible, "1/2 -> 0.501: impossible");
                  t.expect_that(solved({{z(0), {z(0)}}, {half, {z(499, 0, 1000)}}}), many, "1/2 -> 0.499: many");
                  t.expect_that(solution({{z(0), {z(0)}}, {half, {z(1, 0, 4)}}}, quotient({0, 1}, {1})), same(quotient({0, 2, -3, 4}, {4, -3, 2})), "with g = z");
              })
        .test("derivatives",
              [=](TestContext& t) {
                  // The parameters of 1/2 + 3/4 z + ..: 1/2, and (3/4) / (1 - 1/4) = 1.
                  t.expect_that(solution({{z(0), {half, z(3, 0, 4)}}}), same(quotient({1, 2}, {2, 1})), "1/2 + 3/4 z: (1 + 2 z) / (2 + z)");
                  t.expect_that(solved({{z(0), {half, z(4, 0, 5)}}}), impossible, "1/2 + 4/5 z");
                  t.expect_that(solution({{half, {z(1, 0, 4), z(1), z(1)}}}), same(quotient({0, 0, 1}, {1})), "the only one with the first 3 coefficients of z^2 at 1/2");
                  t.expect_that(solved({{half, {z(1, 0, 4), z(1)}}}), many, "2 coefficients leave a choice");
              })
        .test("constants",
              [=](TestContext& t) {
                  const ExactComplex on = z(3, 4, 5);
                  t.expect_that(solution({{half, {on}}}), same({poly({on}), poly({z(1)})}), "a value of modulus 1");
                  t.expect_that(solved({{half, {on}}, {z(0), {z(0)}}}), impossible, "and another one");
                  t.expect_that(solved({{half, {on, z(0), z(1)}}}), impossible, "or a derivative");
                  t.expect_that(solved({{half, {on, z(0)}}, {z(0), {on}}}), [](const SchurSolutions& s) { return s.unique; }, "that agree");
                  t.expect_that(solution({}, quotient({1}, {2})), same(quotient({1}, {2})), "no condition: every g");
              })
        .test("parameters",
              [=](TestContext& t) {
                  // z (z - 1/2) / (1 - z / 2) ends after two steps.
                  const ExactComplexQuotient b = quotient({0, -1, 2}, {2, -1});
                  t.expect_eq(schur_parameters(b, 10), std::vector{z(0), z(-1, 0, 2), z(1)}, "of a Blaschke product");
                  t.expect_that(from_schur_parameters(std::vector{z(0), z(-1, 0, 2), z(1)}), same(b), "and back");
                  t.expect_eq(schur_parameters(quotient({1}, {2}), 3), std::vector{half, z(0), z(0)}, "of the constant 1/2");
                  t.expect_eq(schur_parameters(quotient({1, 1}, {2}), 4), std::vector{half, z(2, 0, 3), z(2, 0, 5), z(2, 0, 7)}, "of (1 + z) / 2: 2 / (2 n + 1)");
                  t.expect_error(schur_parameters(quotient({1, 1}, {1}), 3), MathError::domain_error, "1 + z is no function into the disc");
                  t.expect_error(schur_parameters(quotient({1}, {0, 1}), 3), MathError::domain_error, "1 / z");
                  t.expect_error(schur_parameters(b, 501), MathError::not_implemented, "501 parameters");
                  t.expect_error(from_schur_parameters(std::vector{z(1), z(0)}), MathError::domain_error, "a modulus of 1 before the last");
                  t.expect_error(from_schur_parameters(std::vector{z(2)}), MathError::domain_error, "2");
              })
        .test("blaschke",
              [=](TestContext& t) {
                  const ExactComplexQuotient b = quotient({0, -1, 2}, {2, -1});
                  t.expect_eq(is_blaschke_product(b), true, "z (z - 1/2) / (1 - z / 2)");
                  t.expect_eq(is_blaschke_product(quotient({2, -1}, {-1, 2})), false, "a pole at 1/2, although |f| = 1 on the circle");
                  t.expect_eq(is_blaschke_product(quotient({1}, {0, 1})), false, "1 / z");
                  t.expect_eq(is_blaschke_product(quotient({0, 1}, {2})), false, "z / 2");
                  t.expect_that(frostman_shift(b, z(1, 0, 3)), same(quotient({-2, -2, 6}, {6, -2, -2})), "(b - 1/3) / (1 - b / 3)");
                  t.expect_eq(frostman_shift(b, z(1, 0, 3)).and_then(is_blaschke_product), true, "is one again");
                  t.expect_error(frostman_shift(b, z(1)), MathError::domain_error, "|w| = 1");
              })
        .test("errors",
              [=](TestContext& t) {
                  t.expect_error(solved({{z(1), {z(0)}}}), MathError::domain_error, "a point on the circle");
                  t.expect_error(solved({{z(0), {z(0)}}, {z(0), {z(0)}}}), MathError::domain_error, "a point twice");
                  t.expect_error(solved({{z(0), {}}}), MathError::domain_error, "no coefficient");
                  t.expect_error(solution({{z(0), {z(2)}}}), MathError::domain_error, "no solution");
                  t.expect_error(solution({{z(0), {z(0)}}}, quotient({2}, {1})), MathError::domain_error, "g = 2");
                  t.expect_error(solution({{z(0), {z(0)}}}, quotient({1}, {})), MathError::division_by_zero, "g = 1 / 0");
              })
        .run();
}
