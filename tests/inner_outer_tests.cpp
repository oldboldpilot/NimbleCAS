// Tests for nimblecas.inner_outer with known answers, worked by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.exact_complex;
import nimblecas.polynomial_zeros;
import nimblecas.testing;
import nimblecas.inner_outer;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using C = std::complex<double>;
auto poly(const std::vector<std::int64_t>& c) -> ExactComplexPoly {
    return ExactComplexPoly{c | std::views::transform([](std::int64_t v) { return exact_complex(v); }) | std::ranges::to<std::vector>()};
}
auto same(const std::optional<ExactComplexQuotient>& f, const ExactComplexQuotient& g) -> bool { return f && reduced(g) == *f; }
auto holds_number(const balls::ComplexBounded& v, std::int64_t n, std::int64_t d) -> bool {
    const balls::ComplexBall wanted = real_ball(balls::ComplexArithmetic{300}.rational(BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{})));
    return overlap(widened(balls::ComplexBall{balls::from_bigfloat(v.re), balls::from_bigfloat(v.im)}, upper_bound(balls::from_bigfloat(v.radius))), wanted) && balls::from_bigfloat(v.radius).top() < -90;
}
auto near(C a, C b) -> bool { return std::abs(a - b) < 1e-11; }
auto on_circle(double t) -> C { return {std::cos(t), std::sin(t)}; }
// |1 + r e^(it)|, by parts.
auto modulus(double r, double t) -> double { return std::hypot(1.0 + r * std::cos(t), r * std::sin(t)); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.inner_outer")
        .test("rational",
              [](TestContext& t) {
                  // (2 z - 1)(z - 3)(z^2 + 1): the zero 1/2 inside, i and -i on the circle.
                  const ExactComplexQuotient f{poly({-1, 2}) * poly({-3, 1}) * poly({1, 0, 1}), poly({1})};
                  t.expect_that(rational_inner_outer(f, 60), [](const RationalInnerOuter& r) {
                      return r.zeros.size() == 1 && r.boundary.size() == 2 && same(r.inner, {poly({-1, 2}), poly({2, -1})}) && same(r.outer, {poly({2, -1}) * poly({-3, 1}) * poly({1, 0, 1}), poly({1})});
                  }, "I = (2 z - 1) / (2 - z)");
                  // z^3 (2 z^2 - 1) / (z - 2): the zeros of 2 z^2 - 1 are not rational, the product is.
                  t.expect_that(rational_inner_outer({poly({0, 0, 0, 1}) * poly({-1, 0, 2}), poly({-2, 1})}, 60), [](const RationalInnerOuter& r) {
                      return r.zeros.size() == 3 && same(r.inner, {poly({0, 0, 0, -1, 0, 2}), poly({2, 0, -1})}) && same(r.outer, {poly({2, 0, -1}), poly({-2, 1})});
                  }, "I = z^3 (2 z^2 - 1) / (2 - z^2)");
                  t.expect_that(rational_inner_outer({poly({1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1}), poly({1})}, 60), [](const RationalInnerOuter& r) { return r.zeros.size() == 1 && r.boundary.size() == 8 && !r.inner && !r.outer; }, "the polynomial of Lehmer: not rational");
                  t.expect_that(rational_inner_outer({poly({3, 1}), poly({5})}, 60), [](const RationalInnerOuter& r) { return r.zeros.empty() && same(r.inner, {poly({1}), poly({1})}) && same(r.outer, {poly({3, 1}), poly({5})}); }, "an outer function");
                  t.expect_error(rational_inner_outer({poly({1}), poly({-1, 2})}, 60), MathError::domain_error, "a pole at 1/2");
                  t.expect_error(rational_inner_outer({poly({1}), poly({1, 1})}, 60), MathError::domain_error, "a pole on the circle");
                  t.expect_error(rational_inner_outer({{}, poly({1})}, 60), MathError::domain_error, "0");
                  t.expect_error(rational_inner_outer({poly({1}), {}}, 60), MathError::division_by_zero, "the denominator 0");
              })
        .test("values",
              [](TestContext& t) {
                  // At 1/4: I = (1/2 - 1) / (2 - 1/4) = -2/7, and F = (7/4)(-11/4)(17/16).
                  const ExactComplexQuotient f{poly({-1, 2}) * poly({-3, 1}) * poly({1, 0, 1}), poly({1})};
                  t.expect_that(inner_outer_values(f, balls::complex_ball({0.25, 0.0}), 100), [](const InnerOuterValues& v) { return holds_number(v.inner, -2, 7) && holds_number(v.outer, -1309, 256); }, "at 1/4");
                  // At the zero 1/2 of I the outer function has a value: (3/2)(-5/2)(5/4).
                  t.expect_that(inner_outer_values(f, balls::complex_ball({0.5, 0.0}), 100), [](const InnerOuterValues& v) { return holds_number(v.inner, 0, 1) && holds_number(v.outer, -75, 16); }, "at the zero");
                  t.expect_error(inner_outer_values(f, balls::complex_ball(2), 100), MathError::domain_error, "the pole 2 of I");
                  // (2 z - 1)^2 at 1/4: I = (-2/7)^2 and F = (7/4)^2.
                  t.expect_that(inner_outer_values({poly({-1, 2}) * poly({-1, 2}), poly({1})}, balls::complex_ball({0.25, 0.0}), 100), [](const InnerOuterValues& v) { return holds_number(v.inner, 4, 49) && holds_number(v.outer, 49, 16); }, "a double zero");
              })
        .test("schwarz_integral",
              [](TestContext& t) {
                  // |F| = exp(cos t): F = exp(z).
                  t.expect_that(outer_function([](double s) { return std::exp(std::cos(s)); }), [](const OuterFunction& f) {
                      return f.value({0.5, 0.0}).transform([](C v) { return near(v, std::exp(0.5)); }).value_or(false) && f.logarithm().size() < 30 && f.error() < 1e-10;
                  }, "exp(z)");
                  t.expect_that(outer_function([](double s) { return modulus(0.5, s); }), [](const OuterFunction& f) {
                      return f.value({0.0, -0.75}).transform([](C v) { return near(v, {1.0, -0.375}); }).value_or(false) && f.value(on_circle(2.0)).transform([](C v) { return near(v, 1.0 + 0.5 * on_circle(2.0)); }).value_or(false);
                  }, "1 + z / 2, also on the circle");
                  // |z + 2| and |2 z + 1| are the same on the circle: the outer one is z + 2.
                  t.expect_that(outer_function([](double s) { return 2.0 * modulus(0.5, s); }), [](const OuterFunction& f) { return f.value({0.0, 0.0}).transform([](C v) { return near(v, 2.0); }).value_or(false); }, "2 + z");
                  t.expect_error(outer_function([](double s) { return modulus(1.0, s); }), MathError::not_converged, "a zero on the circle");
                  t.expect_error(outer_function([](double s) { return s < 1.0 ? 1.0 : 2.0; }), MathError::not_converged, "a jump");
                  t.expect_error(outer_function([](double s) { return std::cos(s); }), MathError::domain_error, "a value below 0");
                  t.expect_error(outer_function([](double) { return 1.0; }, 0.0), MathError::domain_error, "the tolerance 0");
                  t.expect_error(outer_function({}), MathError::domain_error, "no function");
                  t.expect_error(OuterFunction{}.value({1.5, 0.0}), MathError::domain_error, "outside the disc");
              })
        .test("boundary",
              [](TestContext& t) {
                  // (z - 0.3) exp(z): I = (z - 0.3) / (1 - 0.3 z) = -0.3 + 0.91 z + 0.273 z^2 + .., F = (1 - 0.3 z) exp(z).
                  const auto f = [](double s) {
                      const C z = on_circle(s);
                      return (z - 0.3) * std::exp(z.real()) * on_circle(z.imag());
                  };
                  t.expect_that(boundary_inner_outer(f), [](const BoundaryInnerOuter& r) {
                      const bool inner = r.inner.size() > 3 && near(r.inner.front(), -0.3) && near(r.inner.at(1), 0.91) && near(r.inner.at(2), 0.273);
                      return inner && r.outer.value({0.5, 0.0}).transform([](C v) { return near(v, 0.85 * std::exp(0.5)); }).value_or(false);
                  }, "(z - 0.3) exp(z)");
                  t.expect_error(boundary_inner_outer([](double s) { return on_circle(-s); }), MathError::domain_error, "1 / z is not analytic in the disc");
              })
        .run();
}
