// Tests for nimblecas.hypercomplex with known answers.
// @author Olumuyiwa Oluwasanmi
//
// Sources: derivatives and complex values from mpmath 1.3 at 40 digits; derivatives of x^6 and
// the split-complex, bicomplex and Clifford products by hand expansion of the defining
// relations.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.hypercomplex;
import nimblecas.hypercomplex.signature;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using D = Dual<double>;
using ED = Dual<BigRational>;
using M = Multicomplex<double>;
using EM = Multicomplex<BigRational>;
using V = Multivector;

auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return *BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d));
}
auto close(double a, double b, double tolerance = 1e-14) -> bool {
    return std::abs(a - b) <= tolerance * std::max(1.0, std::abs(b));
}
auto close(const Result<double>& a, double b, double tolerance = 1e-14) -> bool {
    return a && close(*a, b, tolerance);
}
auto close(const Result<D>& a, double value, double slope) -> bool {
    return a && close(a->value(), value) && close(a->derivative(), slope);
}
auto em(std::initializer_list<std::int64_t> c) -> EM {
    std::vector<BigRational> v;
    for (const std::int64_t a : c) {
        v.push_back(r(a));
    }
    return *EM::make(std::move(v));
}
auto x_of(const std::vector<M>& a) -> const M& { return a.front(); }
auto y_of(const std::vector<M>& a) -> const M& { return a.back(); }

}  // namespace

auto main() -> int {
    constexpr double inf = std::numeric_limits<double>::infinity();
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();

    return TestSuite("nimblecas.hypercomplex")
        .test("dual_exact",
              [](TestContext& t) {
                  const ED x = *ED::variable(r(3));
                  t.expect(*x.pow(4) == *ED::make(r(81), r(108)), "x^4");
                  t.expect(*x.pow(-1) == *ED::make(r(1, 3), r(-1, 9)), "1/x");
                  t.expect(*x.reciprocal() == *x.pow(-1), "reciprocal");
                  const ED f = *x.multiply(x)->add(*ED::constant(r(1)));
                  t.expect(*x.divide(f) == *ED::make(r(3, 10), r(-2, 25)), "x/(x^2+1)");
                  t.expect(*f.subtract(x) == *ED::make(r(7), r(5)), "difference");
                  t.expect(x.negate().value() == r(-3), "negate");
                  const ED zero = *ED::variable(r(0));
                  t.expect(*zero.pow(1) == zero && *zero.pow(3) == ED{}, "powers of eps");
                  t.expect(zero.pow(-1) == std::unexpected(MathError::division_by_zero), "0^-1");
                  t.expect(x.divide(zero) == std::unexpected(MathError::division_by_zero), "by eps");
                  t.expect(x.pow(5000) == std::unexpected(MathError::not_implemented), "limit");
                  t.expect_eq(ED::make(r(2), r(-1))->to_string(), std::string{"2 - eps"}, "text");
              })
        .test("dual_functions",
              [=](TestContext& t) {
                  const auto f = [](const D& x) -> Result<D> {
                      const auto top = x.sin()->exp()->multiply(*x.add(*D::constant(2))->log());
                      return top->divide(*D::constant(1)->add(*x.multiply(x)));
                  };
                  t.expect(close(derivative(f, 0.7), 1.2695601070278926, 0.25153993248448385),
                           "composite");
                  const D x = *D::variable(0.7);
                  t.expect(close(x.tan(), 0.84228838046307945, 1.7094497158631173), "tan");
                  t.expect(close(x.asin(), 0.77539749661075306, 1.4002800840280098), "asin");
                  t.expect(close(x.acos(), 0.79539883018414356, -1.4002800840280098), "acos");
                  t.expect(close(x.atan(), 0.61072596438920862, 0.67114093959731544), "atan");
                  t.expect(close(x.sinh(), 0.7585837018395335, 1.255169005630943), "sinh");
                  t.expect(close(x.cosh(), 1.255169005630943, 0.7585837018395335), "cosh");
                  t.expect(close(x.tanh(), 0.6043677771171635, 0.63473958998245859), "tanh");
                  t.expect(close(x.sqrt(), 0.83666002653407555, 0.59761430466719682), "sqrt");
                  t.expect(close(x.cos(), 0.76484218728448843, -0.64421768723769105), "cos");
                  t.expect(D::make(nan, 0) == std::unexpected(MathError::domain_error), "nan");
                  t.expect(derivative(f, inf) == std::unexpected(MathError::domain_error), "inf");
                  t.expect(D::variable(0)->log() == std::unexpected(MathError::domain_error), "log 0");
                  t.expect(D::variable(0)->sqrt() == std::unexpected(MathError::domain_error), "sqrt 0");
                  t.expect(D::variable(1)->asin() == std::unexpected(MathError::domain_error), "asin 1");
                  t.expect(D::variable(1000)->exp() == std::unexpected(MathError::overflow), "exp");
                  t.expect(close(D::variable(1e200)->atan(), std::numbers::pi / 2, 0.0),
                           "atan far out");
                  t.expect(D::make(1000, 0)->tanh()->derivative() == 0.0, "tanh far out");
                  t.expect(D::constant(0)->pow(-2) == std::unexpected(MathError::division_by_zero), "0^-2");
                  t.expect(close(D::variable(2)->pow(10), 1024, 5120), "pow");
                  // The slope underflows but 1e300 times it does not: refused, not 0.
                  t.expect(D::make(-800, 1e300)->exp() == std::unexpected(MathError::not_implemented),
                           "exp slope lost");
                  t.expect(D::make(1e-200, 1e300)->pow(3) == std::unexpected(MathError::not_implemented),
                           "power slope lost");
                  // a / c underflows; a c' / c does not. q' = (a' - a c'/c) / c = -1e-200.
                  const auto ratio = D::make(1e-300, 0)->divide(*D::make(1e100, 1e300));
                  t.expect(ratio && std::abs(ratio->derivative() / -1e-200 - 1) < 1e-14,
                           "quotient slope");
              })
        .test("split_complex",
              [](TestContext& t) {
                  const auto z = SplitComplex::make(r(1), r(2));
                  const auto w = SplitComplex::make(r(3), r(4));
                  t.expect(z.multiply(w) == SplitComplex::make(r(11), r(10)), "product");
                  t.expect(z.add(w) == SplitComplex::make(r(4), r(6)) &&
                               w.subtract(z) == SplitComplex::make(r(2), r(2)),
                           "sum");
                  t.expect(z.modulus() == r(-3) && z.conjugate().imag() == r(-2), "modulus");
                  t.expect(*z.reciprocal() == SplitComplex::make(r(-1, 3), r(2, 3)), "inverse");
                  t.expect(w.divide(z)->multiply(z) == w, "quotient");
                  const auto null = SplitComplex::make(r(1), r(-1));
                  t.expect(null.reciprocal() == std::unexpected(MathError::division_by_zero),
                           "zero divisor");
                  t.expect(null.multiply(SplitComplex::make(r(1), r(1))) == SplitComplex{},
                           "it divides zero");
                  t.expect(z.null_components() == std::pair{r(3), r(-1)}, "components");
                  t.expect_eq(z.negate().to_string(), std::string{"-1 - 2 j"}, "text");
              })
        .test("multicomplex_exact",
              [](TestContext& t) {
                  const EM i1 = *EM::unit(2, 1);
                  const EM i2 = *EM::unit(2, 2);
                  t.expect(*i1.multiply(i1) == *EM::scalar(2, r(-1)), "i1^2");
                  t.expect(*i1.multiply(i2)->multiply(*i1.multiply(i2)) == *EM::scalar(2, r(1)),
                           "(i1 i2)^2 = 1");
                  const EM e = *EM::make({r(1, 2), r(0), r(0), r(1, 2)});
                  t.expect(*e.multiply(e) == e, "idempotent");
                  t.expect(e.multiply(*e.conjugate(2))->coefficients() == em({0, 0, 0, 0})
                                                                              .coefficients(),
                           "e times its conjugate");
                  t.expect(e.reciprocal() == std::unexpected(MathError::division_by_zero),
                           "zero divisor");
                  t.expect(EM{}.reciprocal() == std::unexpected(MathError::division_by_zero), "zero");
                  // (1+2i1) + (3+4i1) i2: the components are z1 + i z2 and z1 - i z2.
                  const EM z = em({1, 2, 3, 4});
                  const auto parts = z.idempotent_components();
                  t.expect(parts && parts->size() == 2 && parts->front().re == r(-3) &&
                               parts->front().im == r(5) && parts->back().re == r(5) &&
                               parts->back().im == r(-1),
                           "components");
                  t.expect(*EM::from_idempotent_components(*parts) == z, "and back");
                  const auto split = z.split();
                  t.expect(split && split->first == em({1, 2}) && split->second == em({3, 4}),
                           "split");
                  t.expect(*EM::join(split->first, split->second) == z, "join");
                  t.expect(*z.multiply(*z.reciprocal()) == *EM::scalar(2, r(1)), "inverse");
                  t.expect(*z.divide(z) == *EM::scalar(2, r(1)), "quotient");
                  t.expect(z.add(em({1, 2})) == std::unexpected(MathError::domain_error), "orders");
                  t.expect(EM::make({r(1), r(2), r(3)}) == std::unexpected(MathError::domain_error),
                           "size");
                  t.expect(z.coefficient(4) == std::unexpected(MathError::domain_error) &&
                               *z.coefficient(3) == r(4),
                           "coefficient");
                  t.expect(*z.scale(r(2))->subtract(z) == z, "scale");
                  t.expect_eq(em({1, 0, -1, 3}).to_string(), std::string{"1 - i2 + 3 i1i2"},
                              "text");
              })
        .test("multicomplex_double",
              [=](TestContext& t) {
                  const M z = *M::make({1, 2});
                  // mpmath exp(1+2j), sin(1+2j).
                  const auto e = z.exp();
                  t.expect(e && close(e->coefficients()[0], -1.1312043837568136) &&
                               close(e->coefficients()[1], 2.4717266720048188),
                           "exp");
                  const auto s = z.sin();
                  t.expect(s && close(s->coefficients()[0], 3.1657785132161681) &&
                               close(s->coefficients()[1], 1.9596010414216059),
                           "sin");
                  t.expect(M::make({1, 0, 0, 1})->reciprocal() ==
                               std::unexpected(MathError::not_implemented),
                           "zero divisor");
                  t.expect(M::make({0, 0, 0, 0})->reciprocal() ==
                               std::unexpected(MathError::division_by_zero),
                           "zero");
                  const auto inverse = M::make({0, 3e200})->reciprocal();
                  t.expect(inverse && close(inverse->coefficients()[1] * 3e200, -1), "large");
                  t.expect(M::make({nan}) == std::unexpected(MathError::domain_error), "nan");
                  t.expect(M::make({1e200, 0})->multiply(*M::make({1e200, 0})) ==
                               std::unexpected(MathError::overflow),
                           "overflow");
                  // e^-750 underflows while cos(700 i1) is 5e303: the product must not be 0.
                  t.expect(M::make({-750, 0, 0, 0})->exp()->coefficients()[0] == 0.0,
                           "real underflow");
                  t.expect(M::make({0, 0, 0, 700})->exp() == std::unexpected(MathError::not_implemented),
                           "out of reach");
                  const auto mixed = M::make({-750, 0, 0, 290})->exp();
                  t.expect(mixed && close(mixed->coefficients()[0] /
                                              (0.5 * std::exp(-460.0)),
                                          1.0, 1e-12),
                           "e^-750 cosh 290");
              })
        .test("multicomplex_step",
              [](TestContext& t) {
                  const MulticomplexFunction sixth = [](const std::vector<M>& a) {
                      const M& x = x_of(a);
                      const M cube = *x.multiply(x)->multiply(x);
                      return cube.multiply(cube);
                  };
                  // d^k x^6 at 2: 192, 480, 960, 1440, 1440, 720.
                  std::vector<std::size_t> wrt;
                  for (const double expected : {192.0, 480.0, 960.0, 1440.0, 1440.0, 720.0}) {
                      wrt.push_back(0);
                      t.expect(close(multicomplex_derivative(sixth, {2.0}, wrt), expected, 1e-13),
                               std::format("x^6, order {}", wrt.size()));
                  }
                  const MulticomplexFunction ratio = [](const std::vector<M>& a) {
                      const M& x = x_of(a);
                      return x.exp()->divide(*x.sin()->add(*M::scalar(x.order(), 2.0)));
                  };
                  wrt.clear();
                  for (const double expected :
                       {0.54128412048223353, 0.6339775675973937, 0.82734051153764493,
                        1.1718030107361553, 2.0366435656707782, 3.2247609474054523}) {
                      wrt.push_back(0);
                      t.expect(
                          close(multicomplex_derivative(ratio, {0.7}, wrt), expected, 1e-12),
                          std::format("exp/(sin+2), order {}", wrt.size()));
                  }
                  const MulticomplexFunction two = [](const std::vector<M>& a) {
                      const M& x = x_of(a);
                      const M& y = y_of(a);
                      return x.multiply(y)->exp()->multiply(*x.add(*y.add(y))->sin());
                  };
                  const std::vector<double> at{0.7, 1.3};
                  t.expect(close(multicomplex_derivative(two, at, {0}), -2.9626767809020986,
                                 1e-13),
                           "F_x");
                  t.expect(close(multicomplex_derivative(two, at, {0, 1}), -8.0603499976072099,
                                 1e-13),
                           "F_xy");
                  t.expect(close(multicomplex_derivative(two, at, {0, 0}), -6.648772349408348,
                                 1e-13),
                           "F_xx");
                  t.expect(close(multicomplex_derivative(two, at, {1, 0, 0}),
                                 -11.927101233598455, 1e-13),
                           "F_xxy");
                  t.expect(close(multicomplex_derivative(two, at, {0, 1, 0, 1, 0}),
                                 -4.9192303642530199, 1e-12),
                           "F_xxxyy");
                  const MulticomplexFunction hyper = [](const std::vector<M>& a) {
                      const M& x = x_of(a);
                      return x.cosh()->multiply(*x.multiply(x)->cos())->add(*x.sinh());
                  };
                  t.expect(close(multicomplex_derivative(hyper, {0.7}, {0, 0}),
                                 -2.4856496964316039, 1e-12),
                           "second");
                  t.expect(close(multicomplex_derivative(hyper, {0.7}, {0, 0, 0, 0}),
                                 -33.958052025765223, 1e-12),
                           "fourth");
                  const auto refused = [&](const Result<double>& d) {
                      return !d && d == std::unexpected(MathError::domain_error);
                  };
                  t.expect(refused(multicomplex_derivative(sixth, {2.0}, {})), "no variable");
                  t.expect(refused(multicomplex_derivative(sixth, {2.0}, {1})), "range");
                  t.expect(refused(multicomplex_derivative(sixth, {2.0}, {0}, {.step = 0})),
                           "step");
                  t.expect(refused(multicomplex_derivative(sixth, {2.0}, {0, 0, 0, 0},
                                                           {.step = 1e-100})),
                           "step^n");
                  // exp(-700) is representable, exp(-700) step^6 is not.
                  const MulticomplexFunction decay = [](const std::vector<M>& a) {
                      return x_of(a).exp();
                  };
                  t.expect(multicomplex_derivative(decay, {-700.0}, {0, 0, 0, 0, 0, 0}) ==
                               std::unexpected(MathError::not_implemented),
                           "drowned");
                  // The pole is nearer than the step: refused, not a wrong number.
                  const MulticomplexFunction pole = [](const std::vector<M>& a) {
                      return x_of(a).reciprocal();
                  };
                  t.expect(!multicomplex_derivative(pole, {1e-30}, {0, 0}), "pole");
              })
        .test("clifford",
              [](TestContext& t) {
                  const Signature space{.p = 3};
                  const auto e = [&](std::size_t k) { return *V::generator(space, k); };
                  const V e12 = *e(1).geometric(e(2));
                  const V i = *V::pseudoscalar(space);
                  t.expect(*e12.geometric(e(3)) == i, "e1 e2 e3");
                  t.expect(*i.geometric(i) == *V::scalar(space, r(-1)), "I^2 = -1");
                  t.expect(*e(2).geometric(e(1)) == e12.negate(), "anticommute");
                  const V a = *e(1).add(*e(2).add(e(2))->add(e(3)));  // e1 + 2 e2 + e3
                  const V b = *e(2).subtract(e(3));
                  t.expect(*a.geometric(b) == *a.inner(b)->add(*a.outer(b)), "ab = a.b + a^b");
                  t.expect(*a.inner(b) == *V::scalar(space, r(1)), "a.b");
                  t.expect_eq(a.outer(b)->to_string(), std::string{"e12 - e13 - 3 e23"}, "a^b");
                  t.expect(*e(1).inner(e12) == e(2) && e12.inner(e(1))->is_zero(),
                           "left contraction");
                  t.expect(e12.reverse() == e12.negate() && i.reverse() == i.negate() &&
                               e(1).reverse() == e(1),
                           "reverse");
                  t.expect(e(1).grade_involution() == e(1).negate() &&
                               e12.clifford_conjugate() == e12.negate(),
                           "involutions");
                  const V mixed = *e12.add(e(3));
                  t.expect(mixed.grade(1) == e(3) && mixed.grade(2) == e12 &&
                               mixed.grade(0).is_zero(),
                           "grade");
                  t.expect(*e(1).dual() == e(2).geometric(e(3))->negate(), "dual");
                  t.expect(e(1).complement() == *e(2).geometric(e(3)), "complement");
                  t.expect(*a.inverse() == a.scale(r(1, 6)), "inverse of a vector");
                  const V projector = *V::scalar(space, r(1))->add(e(1));
                  t.expect(projector.inverse() == std::unexpected(MathError::division_by_zero),
                           "1 + e1 divides zero");
                  t.expect(V::scalar(space, r(2))->add(e(1))->add(*e(2).geometric(e(3)))
                                   ->inverse()
                                    == std::unexpected(MathError::not_implemented),
                           "no versor");
                  const Signature degenerate{.p = 1, .r = 1};
                  const V null = *V::generator(degenerate, 2);
                  t.expect(null.geometric(null)->is_zero(), "e^2 = 0");
                  t.expect(null.inverse() == std::unexpected(MathError::division_by_zero), "no inverse");
                  t.expect(null.dual() == std::unexpected(MathError::domain_error), "no dual");
                  t.expect(null.complement() == V::generator(degenerate, 1)->negate(),
                           "complement");
                  t.expect(e(1).add(null) == std::unexpected(MathError::domain_error), "two algebras");
                  t.expect(V::make({.p = 17}, {}) == std::unexpected(MathError::domain_error), "too big");
                  t.expect(V::make(space, {{8U, r(1)}}) == std::unexpected(MathError::domain_error),
                           "mask");
                  t.expect(V::generator(space, 4) == std::unexpected(MathError::domain_error), "e4");
                  t.expect(a.coefficient(2) == r(2) && a.coefficient(4) == r(1) &&
                               a.coefficient(3).is_zero(),
                           "coefficient");
                  t.expect_eq(V::generator({.p = 10}, 10)->to_string(), std::string{"e(10)"},
                              "wide");
              })
        .run();
}
