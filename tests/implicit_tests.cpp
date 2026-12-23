// Known answers for nimblecas.implicit. Sources: the Catalan numbers (OEIS A000108), the tree
// function sum n^(n-1) x^n / n! (OEIS A000169), the binomial series of sqrt(1 - x^2) and hand
// differentiation of the circle.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigpowerseries;
import nimblecas.evalnum;
import nimblecas.implicit;
import nimblecas.symbolic;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value();
}

auto num(std::int64_t v) -> Expr { return Expr::integer(v); }
auto sym(std::string name) -> Expr { return Expr::symbol(std::move(name)); }
auto sq(const Expr& e) -> Expr { return e.pow(num(2)); }
auto neg(const Expr& e) -> Expr { return num(-1).mul(e); }

auto series(std::vector<BigRational> c) -> BigPowerSeries {
    const auto n = c.size();
    return BigPowerSeries::from_coeffs(std::move(c), n).value();
}

auto expect_series(TestContext& t, const Result<BigPowerSeries>& s,
                   const std::vector<BigRational>& want, std::string_view what) -> void {
    t.expect(s && s->is_equal(series(want)),
             std::format("{}: {}", what,
                         s ? s->to_string() : std::string{to_string_view(s.error())}));
}

}  // namespace

auto main() -> int {
    const auto x = sym("x");
    const auto y = sym("y");
    const auto circle = Expr::sum({sq(x), sq(y), num(-1)});
    return TestSuite("nimblecas.implicit")
        .test("circle_derivatives",
              [&](TestContext& t) {
                  // At (3/5, 4/5): y' = -x/y = -3/4, y'' = -1/y^3 = -125/64,
                  // y''' = -3x/y^5 = -5625/1024.
                  const std::unordered_map<std::string, double> at{{"x", 0.6}, {"y", 0.8}};
                  std::size_t order = 1;
                  for (const double want : {-0.75, -125.0 / 64.0, -5625.0 / 1024.0}) {
                      const auto d = implicit_derivative(circle, "x", "y", order);
                      const auto v = d ? eval_double(*d, at)
                                       : make_error<double>(MathError::domain_error);
                      t.expect(v && std::abs(*v - want) < 1e-12,
                               std::format("derivative {}", order));
                      ++order;
                  }
                  t.expect(implicit_derivative(circle, "x", "y", 0).error() ==
                               MathError::domain_error,
                           "order 0");
                  t.expect(implicit_derivative(x, "x", "y", 1).error() == MathError::domain_error,
                           "F_y = 0");
                  t.expect(implicit_derivative(circle, "x", "y", 9).error() ==
                               MathError::not_implemented,
                           "order 9");
              })
        .test("transcendental_derivative",
              [&](TestContext& t) {
                  // y = x e^y is not polynomial: y'(0) = 1, y''(0) = 2.
                  const auto f = y.add(neg(x.mul(Expr::apply("exp", {y}))));
                  const std::unordered_map<std::string, double> at{{"x", 0.0}, {"y", 0.0}};
                  for (const auto& [order, want] : {std::pair{1U, 1.0}, std::pair{2U, 2.0},
                                                    std::pair{3U, 9.0}}) {
                      const auto d = implicit_derivative(f, "x", "y", order);
                      const auto v = d ? eval_double(*d, at)
                                       : make_error<double>(MathError::domain_error);
                      t.expect(v && std::abs(*v - want) < 1e-12,
                               std::format("tree derivative {}", order));
                  }
                  t.expect(implicit_series(f, "x", "y", q(0), q(0), 4).error() ==
                               MathError::not_implemented,
                           "series needs a polynomial");
              })
        .test("series",
              [&](TestContext& t) {
                  // y = 1 + x y^2: Catalan numbers.
                  const auto catalan = Expr::sum({y, num(-1), neg(x.mul(sq(y)))});
                  expect_series(t, implicit_series(catalan, "x", "y", q(0), q(1), 8),
                                {q(1), q(1), q(2), q(5), q(14), q(42), q(132), q(429)}, "catalan");
                  // sqrt(1 - x^2).
                  expect_series(t, implicit_series(circle, "x", "y", q(0), q(1), 7),
                                {q(1), q(0), q(-1, 2), q(0), q(-1, 8), q(0), q(-1, 16)}, "circle");
                  // Through (3/5, 4/5): slope -3/4, second coefficient -125/128.
                  expect_series(t, implicit_series(circle, "x", "y", q(3, 5), q(4, 5), 3),
                                {q(4, 5), q(-3, 4), q(-125, 128)}, "shifted");
                  t.expect(implicit_series(circle, "x", "y", q(1), q(0), 1).error() ==
                               MathError::domain_error,
                           "singular point");
                  t.expect(implicit_series(circle, "x", "y", q(0), q(2), 3).error() ==
                               MathError::domain_error,
                           "not on the curve");
                  t.expect(implicit_series(circle, "x", "y", q(0), q(1), 129).error() ==
                               MathError::not_implemented,
                           "order 129");
              })
        .test("size_limits",
              [&](TestContext& t) {
                  const auto f = Expr::sum({y, num(-1), neg(x.mul(sq(y)))});
                  t.expect(implicit_series(f, "x", "y", q(0), q(1), 113).error() ==
                               MathError::not_implemented,
                           "order^2 budget");
                  const auto g = Expr::sum(
                      {y.add(num(-2)).pow(Expr::rational(-3, 7).value()),
                       Expr::apply("sqrt", {y}).pow(x.add(y))});
                  t.expect(implicit_derivative(g, "x", "y", 6).error() ==
                               MathError::not_implemented,
                           "expression budget");
              })
        .test("sparse_high_order",
              [&](TestContext& t) {
                  // 4 x^2 y^2 + 5 y = 0 through the origin is the line y = 0.
                  const auto f = Expr::sum({num(4).mul(sq(x)).mul(sq(y)), num(5).mul(y)});
                  const auto s = implicit_series(f, "x", "y", q(0), q(0), 64);
                  t.expect(s && std::ranges::all_of(s->coefficients(),
                                                    [](const auto& c) { return c.is_zero(); }),
                           "zero branch");
              })
        .test("system",
              [&](TestContext& t) {
                  // u + v = 2 + x and u - v = x^2: u = 1 + x/2 + x^2/2, v = 1 + x/2 - x^2/2.
                  const auto u = sym("u");
                  const auto v = sym("v");
                  const ImplicitSystem linear{Expr::sum({u, v, num(-2), neg(x)}),
                                              Expr::sum({u, neg(v), neg(sq(x))})};
                  const auto s = implicit_series_system(linear, {q(0), q(1), q(1)}, 4);
                  t.expect(s && s->u.is_equal(series({q(1), q(1, 2), q(1, 2), q(0)})), "u");
                  t.expect(s && s->v.is_equal(series({q(1), q(1, 2), q(-1, 2), q(0)})), "v");
                  // u v = 1 and u = v at (0, 0, 0) is not on the curve.
                  const ImplicitSystem singular{u.mul(v).add(neg(x)), u.add(neg(v))};
                  t.expect(implicit_series_system(singular, {q(0), q(0), q(0)}, 3).error() ==
                               MathError::domain_error,
                           "singular Jacobian");
              })
        .test("lagrange",
              [](TestContext& t) {
                  // w = x exp(w): coefficients n^(n-1)/n!.
                  const auto exponential =
                      series({q(1), q(1), q(1, 2), q(1, 6), q(1, 24), q(1, 120)});
                  const auto identity = BigPowerSeries::variable(6).value();
                  expect_series(t, lagrange_inversion(exponential, identity),
                                {q(0), q(1), q(1), q(3, 2), q(8, 3), q(125, 24)}, "tree function");
                  // Reversion of x - x^2 is the Catalan generating function.
                  expect_series(t, series_reversion(series({q(0), q(1), q(-1), q(0), q(0), q(0)})),
                                {q(0), q(1), q(1), q(2), q(5), q(14)}, "reversion");
                  t.expect(series_reversion(series({q(0), q(0), q(1)})).error() ==
                               MathError::domain_error,
                           "f'(0) = 0");
                  t.expect(lagrange_inversion(identity, identity).error() ==
                               MathError::domain_error,
                           "phi(0) = 0");
              })
        .run();
}
