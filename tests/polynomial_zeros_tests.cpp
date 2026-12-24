// Tests for nimblecas.polynomial_zeros with known answers.
// @author Olumuyiwa Oluwasanmi
//
// The polynomial of Lehmer has one zero outside the circle, its inverse inside and 8 on the circle (D. H. Lehmer 1933); the digits were computed with mpmath.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.exact_complex;
import nimblecas.testing;
import nimblecas.polynomial_zeros;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto z(std::int64_t re, std::int64_t im = 0) -> ExactComplex { return exact_complex(re, im); }
auto poly(const std::vector<std::int64_t>& c) -> ExactComplexPoly {
    return ExactComplexPoly{c | std::views::transform([](std::int64_t v) { return exact_complex(v); }) | std::ranges::to<std::vector>()};
}
auto linear(const ExactComplex& root) -> ExactComplexPoly { return ExactComplexPoly{{-root, exact_complex(1)}}; }
auto digits(std::string_view text) -> balls::ComplexBall {
    return real_ball(BigFloat::from_string(text, 400).transform([](const BigFloat& v) { return widened(balls::from_bigfloat(v), balls::power_of_two(-190)); }).value_or(balls::Ball{}));
}
auto counts(std::size_t inside, std::size_t on, std::size_t outside) {
    return [=](const ZerosByCircle& c) { return c.inside.size() == inside && c.on.size() == on && c.outside.size() == outside; };
}
auto lehmer() -> ExactComplexPoly { return poly({1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1}); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.polynomial_zeros")
        .test("zeros",
              [](TestContext& t) {
                  t.expect_that(polynomial_zeros(poly({-2, 0, 1}), 200), [](const auto& v) {
                      return v.size() == 2 && overlap(v.back().at, digits("1.41421356237309504880168872420969807856967187537694807317667973799")) && v.back().at.re.r.top() <= -199;
                  }, "sqrt(2) with 200 bits");
                  const auto p = linear(z(1)) * linear(z(1)) * linear(z(1)) * poly({1, 0, 1}) * poly({1, 0, 1}) * poly({0, 0, 1});
                  t.expect_that(polynomial_zeros(p, 60), [](const auto& v) {
                      return v.size() == 4 && v.back().multiplicity == 3 && overlap(v.back().at, balls::complex_ball(1)) && std::ranges::count(v, 2, &PolynomialZero::multiplicity) == 3;
                  }, "(z - 1)^3 (z^2 + 1)^2 z^2");
                  t.expect_that(polynomial_zeros(poly({5}), 60), [](const auto& v) { return v.empty(); }, "a constant");
                  t.expect_error(polynomial_zeros({}, 60), MathError::domain_error, "0");
                  t.expect_error(polynomial_zeros(poly({1, 1}), 1), MathError::domain_error, "1 bit");
                  t.expect_error(polynomial_zeros(poly({1, 1}), 20'000), MathError::not_implemented, "many bits");
              })
        .test("wilkinson",
              [](TestContext& t) {
                  // The zeros 1 .. 20, which double precision loses.
                  ExactComplexPoly p = poly({1});
                  for (std::int64_t k = 1; k <= 20; ++k) {
                      p = p * linear(z(k));
                  }
                  t.expect_that(polynomial_zeros(p, 100), [](const auto& v) {
                      std::int64_t k = 0;
                      return v.size() == 20 && std::ranges::all_of(v, [&](const PolynomialZero& r) { return overlap(r.at, balls::complex_ball(++k)); });
                  }, "1 .. 20");
              })
        .test("circle",
              [](TestContext& t) {
                  t.expect_that(zeros_by_circle(lehmer(), 200), [](const ZerosByCircle& c) { return counts(1, 8, 1)(c) && overlap(c.outside.front().at, digits("1.17628081825991750654407033847403505069341580656469525983010634703")); }, "Lehmer: 1, 8, 1");
                  std::vector<std::int64_t> unity(31, 0);
                  unity.front() = -1;
                  unity.back() = 1;
                  t.expect_that(zeros_by_circle(poly(unity), 60), counts(0, 30, 0), "the 30th roots of unity");
                  // z^2 = 1 + 10^-40 and 1 - 10^-40: no digits of double precision tell them from 1.
                  const auto tiny = BigRational::make(BigInt::from_i64(1), BigInt::from_i64(10).pow(40)).value_or(BigRational{});
                  const auto one = BigRational::from_int(1);
                  t.expect_that(zeros_by_circle(ExactComplexPoly{{ExactComplex{one.add(tiny).negate(), {}}, z(0), z(1)}}, 60), counts(0, 0, 2), "just outside");
                  t.expect_that(zeros_by_circle(ExactComplexPoly{{ExactComplex{one.subtract(tiny).negate(), {}}, z(0), z(1)}}, 60), counts(2, 0, 0), "just inside");
                  // Both 1 + 10^-6 and its mirror image, at a precision that does not tell them from 1.
                  const auto near = [](std::int64_t n, std::int64_t d) { return ExactComplex{BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}), {}}; };
                  t.expect_that(zeros_by_circle(linear(near(1'000'001, 1'000'000)) * linear(near(1'000'000, 1'000'001)), 2), counts(1, 0, 1), "a pair of mirror images");
                  t.expect_that(zeros_by_circle(linear(near(1'000'001, 1'000'000)) * linear(near(1'000'000, 1'000'001)) * linear(z(1)) * linear(z(1)), 2), counts(1, 1, 1), "with 1 between them");
              })
        .test("factor",
              [](TestContext& t) {
                  const auto half = ExactComplex{BigRational::make(BigInt::from_i64(1), BigInt::from_i64(2)).value_or(BigRational{}), {}};
                  t.expect_that(inside_factor(linear(half) * linear(z(3)) * poly({1, 0, 1})), [&](const std::optional<ExactComplexPoly>& f) { return f == std::optional{linear(half)}; }, "z - 1/2");
                  t.expect_that(inside_factor(poly({-1, 0, 2}) * linear(z(2)) * poly({0, 1})), [&](const std::optional<ExactComplexPoly>& f) { return f == std::optional{(poly({-1, 0, 2}) * poly({0, 1})).scaled(half)}; }, "z (z^2 - 1/2), whose zeros are not rational");
                  t.expect_that(inside_factor(lehmer()), [&](const std::optional<ExactComplexPoly>& f) { return f == std::optional<ExactComplexPoly>{}; }, "Lehmer: not rational");
                  t.expect_that(inside_factor(poly({3, 1})), [&](const std::optional<ExactComplexPoly>& f) { return f == std::optional{poly({1})}; }, "none inside: 1");
                  t.expect_error(inside_factor({}), MathError::domain_error, "0");
              })
        .run();
}
