// Tests for nimblecas.cayley_dickson with known answers.
// @author Olumuyiwa Oluwasanmi
//
// Sources: G. Moreno, The zero divisors of the Cayley-Dickson algebras over the real numbers
// (arXiv:q-alg/9710013), whose product this is: (e1 + e10)(e15 - e4) = 0 and the associator
// (e1, e15, e2) = 2 e12 in dimension 16; the article "Sedenion" of Wikipedia: (e3 + e10)(e6 - e15) = 0;
// the table of nimblecas.quaternion for octonions; exponentials summed as power series with mpmath 1.3
// at 30 digits; the rest worked by hand.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.cayley_dickson.quaternion;
import nimblecas.cayley_dickson.symbolic;
import nimblecas.quaternion;
import nimblecas.symbolic;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Algebra = CayleyDicksonAlgebra;
using E = CayleyDickson<BigRational>;
using D = CayleyDickson<double>;
using X = CayleyDickson<Expr>;
template <class S>
using Terms = std::map<std::size_t, S>;

auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto standard(std::size_t steps) -> Algebra { return Algebra::standard(steps).value_or(Algebra{}); }
auto split(std::size_t steps) -> Algebra { return Algebra::split(steps).value_or(Algebra{}); }
auto with_gammas(std::vector<BigRational> g) -> Algebra { return Algebra::make(std::move(g)).value_or(Algebra{}); }

// The element with these coefficients. A wrong index gives the number 0, which fails the test.
auto ex(const Algebra& a, const Terms<std::int64_t>& terms) -> E {
    std::vector<BigRational> c(a.dimension());
    for (const auto& [i, v] : terms) {
        if (i < c.size()) {
            c[i] = r(v);
        }
    }
    return E::make(a, std::move(c)).value_or(E{});
}
auto num(const Algebra& a, const Terms<double>& terms) -> D {
    std::vector<double> c(a.dimension());
    for (const auto& [i, v] : terms) {
        if (i < c.size()) {
            c[i] = v;
        }
    }
    return D::make(a, std::move(c)).value_or(D{});
}
auto near(const D& x, const D& y, double tolerance = 1e-14) -> bool {
    return x.algebra() == y.algebra() && std::ranges::equal(x.coefficients(), y.coefficients(), [&](double a, double b) {
               return std::abs(a - b) <= tolerance * std::max(1.0, std::abs(b));
           });
}
auto near_to(const D& y, double tolerance = 1e-14) {
    return [y, tolerance](const D& x) { return near(x, y, tolerance); };
}

}  // namespace

auto main() -> int {
    constexpr double pi = std::numbers::pi;
    constexpr double inf = std::numeric_limits<double>::infinity();
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();

    return TestSuite("nimblecas.cayley_dickson")
        .test("names_and_dimensions",
              [](TestContext& t) {
                  t.expect_eq(Algebra{}.dimension(), 1UZ, "dimension 1");
                  t.expect_eq(standard(1).name(), "complex numbers", "2");
                  t.expect_eq(standard(2).name(), "quaternions", "4");
                  t.expect_eq(standard(3).name(), "octonions", "8");
                  t.expect_eq(standard(4).name(), "sedenions", "16");
                  t.expect_eq(standard(5).name(), "trigintaduonions", "32");
                  t.expect_eq(standard(6).name(), "sexagintaquatronions", "64");
                  t.expect_eq(standard(6).dimension(), 64UZ, "dimension 64");
                  t.expect_eq(split(3).name(), "split-octonions", "split");
                  t.expect_eq(with_gammas({r(2), r(-3)}).name(), "Cayley-Dickson algebra (2, -3)", "general");
                  t.expect(standard(4).is_standard() && standard(4).is_definite(), "standard");
                  t.expect(!split(2).is_definite() && with_gammas({r(-2), r(-3)}).is_definite(), "definite");
                  t.expect_error(Algebra::make({r(-1), r(0)}), MathError::domain_error, "gamma = 0");
                  t.expect_error(Algebra::standard(13), MathError::domain_error, "13 steps");
                  t.expect_error(Algebra::standard(std::numeric_limits<std::size_t>::max()), MathError::domain_error, "too many steps");
                  t.expect_error(Algebra::split(0), MathError::domain_error, "no step to split");
              })
        .test("tables",
              [](TestContext& t) {
                  using P = BasisProduct;
                  const Algebra h = standard(2);
                  t.expect_eq(h.basis_product(1, 2), P{r(1), 3}, "i j = k");
                  t.expect_eq(h.basis_product(2, 3), P{r(1), 1}, "j k = i");
                  t.expect_eq(h.basis_product(3, 1), P{r(1), 2}, "k i = j");
                  t.expect_eq(h.basis_product(2, 1), P{r(-1), 3}, "j i = -k");
                  constexpr std::array<std::array<std::size_t, 3>, 7> kTriples{
                      {{1, 2, 3}, {1, 4, 5}, {1, 7, 6}, {2, 4, 6}, {2, 5, 7}, {3, 4, 7}, {3, 6, 5}}};
                  for (const auto& [a, b, c] : kTriples) {
                      t.expect_eq(standard(3).basis_product(a, b), P{r(1), c}, "octonions a b = c");
                      t.expect_eq(standard(3).basis_product(b, c), P{r(1), a}, "octonions b c = a");
                      t.expect_eq(standard(3).basis_product(c, b), P{r(-1), a}, "octonions c b = -a");
                  }
                  // Split-quaternions: i^2 = -1, j^2 = k^2 = 1, i j = k, j k = -i, k i = j.
                  t.expect_eq(split(2).basis_product(1, 1), P{r(-1), 0}, "split i^2");
                  t.expect_eq(split(2).basis_product(3, 3), P{r(1), 0}, "split k^2");
                  t.expect_eq(split(2).basis_product(2, 3), P{r(-1), 1}, "split j k");
                  t.expect_eq(split(2).basis_product(3, 1), P{r(1), 2}, "split k i");
                  // (a, b): i^2 = a, j^2 = b, k^2 = -a b, j k = -b i.
                  const Algebra q = with_gammas({r(2), r(-3, 5)});
                  t.expect_eq(q.basis_product(1, 1), P{r(2), 0}, "i^2 = 2");
                  t.expect_eq(q.basis_product(3, 3), P{r(6, 5), 0}, "k^2 = 6/5");
                  t.expect_eq(q.basis_product(2, 3), P{r(3, 5), 1}, "j k = 3/5 i");
                  t.expect_eq(q.basis_norm(0), r(1), "norm of 1");
                  t.expect_eq(q.basis_norm(3), r(-6, 5), "norm of k");
                  t.expect_error(h.basis_product(4, 0), MathError::domain_error, "index 4");
                  t.with(h.multiplication_table(), "table", [&](const auto& table) {
                      t.expect(table.size() == 4 && table[3][2] == P{r(-1), 1}, "k j = -i");
                  });
                  t.expect_error(standard(9).multiplication_table(), MathError::not_implemented, "table of dimension 512");
              })
        .test("sedenions",
              [](TestContext& t) {
                  const Algebra s = standard(4);
                  t.expect_eq(ex(s, {{1, 1}, {10, 1}}).multiply(ex(s, {{15, 1}, {4, -1}})), ex(s, {}), "Moreno: (e1 + e10)(e15 - e4)");
                  t.expect_eq(ex(s, {{3, 1}, {10, 1}}).multiply(ex(s, {{6, 1}, {15, -1}})), ex(s, {}), "(e3 + e10)(e6 - e15)");
                  t.expect_eq(ex(s, {{1, 1}}).associator(ex(s, {{15, 1}}), ex(s, {{2, 1}})), ex(s, {{12, 2}}), "Moreno: (e1, e15, e2) = 2 e12");
                  t.expect_eq(ex(s, {{1, 1}}).associator(ex(s, {{2, 1}}), ex(s, {{15, 1}})), ex(s, {}), "Moreno: (e1, e2, e15) = 0");
                  // x = e1 + e10: (x x) y = -2 y, but x (x y) = 0 for y = e15 - e4.
                  const E x = ex(s, {{1, 1}, {10, 1}});
                  t.expect_eq(x.left_alternator(ex(s, {{15, 1}, {4, -1}})), ex(s, {{15, -2}, {4, 2}}), "not alternative");
                  t.expect_eq(x.right_alternator(ex(s, {{15, 1}, {4, -1}})), ex(s, {{15, 2}, {4, -2}}), "nor on the right");
                  // An inverse, though left division by x is impossible.
                  t.expect_that(x.inverse().and_then([&](const E& i) { return x.multiply(i); }),
                                [&](const E& one) { return one == ex(s, {{0, 1}}); }, "x x^-1 = 1");
                  t.expect_error(ex(s, {{0, 1}}).divide_left(x), MathError::division_by_zero, "left division by a zero divisor");
                  t.expect_error(num(s, {{0, 1.0}}).divide_right(num(s, {{1, 1.0}, {10, 1.0}})), MathError::division_by_zero,
                                 "right division by a zero divisor of doubles");
                  // d x = b has a solution other than d^-1 b here.
                  const E d = ex(s, {{0, 1}, {1, 1}, {10, 1}});
                  const E b = ex(s, {{4, 1}, {7, 2}});
                  t.with(b.divide_left(d), "division", [&](const E& q) {
                      t.expect_eq(d.multiply(q), b, "d (d \\ b) = b");
                      t.expect(d.inverse().and_then([&](const E& i) { return i.multiply(b); }) != Result<E>{q}, "is not d^-1 b");
                  });
                  t.expect_that(b.divide_right(d).and_then([&](const E& q) { return q.multiply(d); }), [&](const E& v) { return v == b; },
                                "(b / d) d = b");
              })
        .test("octonions",
              [](TestContext& t) {
                  const Algebra o = standard(3);
                  t.expect_eq(ex(o, {{1, 1}}).associator(ex(o, {{2, 1}}), ex(o, {{4, 1}})), ex(o, {{7, 2}}), "(e1, e2, e4) = 2 e7");
                  t.expect_eq(ex(o, {{1, 1}}).commutator(ex(o, {{2, 1}})), ex(o, {{3, 2}}), "[e1, e2] = 2 e3");
                  const E x = ex(o, {{0, 1}, {1, -2}, {5, 3}, {7, 1}});
                  const E y = ex(o, {{0, 2}, {2, 1}, {4, -1}, {6, 5}});
                  t.expect_eq(x.norm_squared(), r(15), "norm");
                  t.expect_that(x.multiply(y), [](const E& p) { return p.norm_squared() == r(15 * 31); }, "norms multiply");
                  t.expect_that(as_octonion(x), [&](const Octonion& u) {
                      return as_octonion(y).and_then([&](const Octonion& v) { return as_cayley_dickson(u.multiply(v)); }) == x.multiply(y);
                  }, "the product of nimblecas.quaternion");
                  t.expect_eq(y.divide_left(x).and_then([&](const E& q) { return x.multiply(q); }), y, "x (x^-1 y) = y");
              })
        .test("quaternion_types",
              [](TestContext& t) {
                  t.expect_that(as_quaternion(ex(standard(2), {{0, 1}, {1, 2}, {2, 3}, {3, 4}})), [](const Quaternion<BigRational>& q) {
                      return q.to_string() == "1 + 2i + 3j + 4k" &&
                             as_cayley_dickson(q) == ex(standard(2), {{0, 1}, {1, 2}, {2, 3}, {3, 4}});
                  }, "exact");
                  t.expect_that(as_quaternion(num(standard(2), {{3, 0.5}})), [](const Quaternion<double>& q) {
                      return q.z() == 0.5 && as_cayley_dickson(q) == num(standard(2), {{3, 0.5}});
                  }, "double");
                  t.expect_error(as_quaternion(ex(split(2), {})), MathError::domain_error, "split-quaternions");
                  t.expect_error(as_octonion(ex(standard(2), {})), MathError::domain_error, "dimension 4");
              })
        .test("text",
              [](TestContext& t) {
                  t.expect_eq(E{}.to_string(), "0", "0");
                  t.expect_eq(ex(standard(3), {{0, 1}, {3, -2}, {7, 1}}).to_string(), "1 - 2 e3 + e7", "sum");
                  t.expect_eq(ex(standard(1), {{1, -1}}).to_string(), "-e1", "minus sign");
                  t.expect_that(X::make(standard(1), {Expr::integer(0), Expr::symbol("a")}), [](const X& x) { return x.to_string() == "a e1"; },
                                "symbol");
              })
        .test("doubling",
              [](TestContext& t) {
                  // By hand, split-octonions as pairs of quaternions: (i, 0)(j, 0) = (k, 0) and (0, i)(0, j) =
                  // (conj(j) i, 0) = (-j i, 0) = (k, 0).
                  const E i = ex(standard(2), {{1, 1}});
                  const E j = ex(standard(2), {{2, 1}});
                  const E zero = ex(standard(2), {});
                  t.expect_that(zip_results(E::join(zero, i, r(1)), E::join(zero, j, r(1))), [&](const auto& p) {
                      return std::get<0>(p).multiply(std::get<1>(p)) == ex(split(3), {{3, 1}});
                  }, "(0, i)(0, j) = (k, 0)");
                  t.expect_that(ex(split(3), {{1, 2}, {6, 3}}).halves(), [&](const auto& h) {
                      return h.first == ex(standard(2), {{1, 2}}) && h.second == ex(standard(2), {{2, 3}});
                  }, "halves");
                  t.expect_error(E{}.halves(), MathError::domain_error, "halves of a number");
                  t.expect_error(E::join(i, E{}, r(1)), MathError::domain_error, "different algebras");
                  t.expect_error(E::join(i, j, r(0)), MathError::domain_error, "gamma = 0");
              })
        .test("symbols",
              [](TestContext& t) {
                  const auto symbols = [](std::string_view names) {
                      std::vector<Expr> out;
                      for (const char c : names) {
                          out.push_back(Expr::symbol(std::string(1, c)));
                      }
                      return X::make(standard(2), std::move(out)).value_or(X{});
                  };
                  const X x = symbols("abcd");
                  const auto square = [](std::string_view c) { return Expr::symbol(std::string{c}).pow(Expr::integer(2)); };
                  const X sum = X::make(standard(2), {square("a").add(square("b")).add(square("c")).add(square("d")), Expr::integer(0),
                                                      Expr::integer(0), Expr::integer(0)})
                                    .value_or(X{});
                  t.expect_that(x.conjugate().and_then([&](const X& bar) { return x.multiply(bar); }), [&](const X& n) { return n == sum; },
                                "x conj(x) = a^2 + b^2 + c^2 + d^2");
                  // Euler's identity of four squares, as an identity of polynomials.
                  const X y = symbols("pqrs");
                  t.expect_that(x.multiply(y).and_then([](const X& p) { return p.norm_squared(); }), [&](const Expr& n) {
                      return zip_results(x.norm_squared(), y.norm_squared())
                          .and_then([](const auto& f) {
                              return X::make(Algebra{}, {std::get<0>(f).mul(std::get<1>(f))});
                          })
                          .transform([&](const X& product) { return product.coefficients().front() == n; })
                          .value_or(false);
                  }, "four squares");
                  t.expect_that(x.pow(2), [&](const X& s) { return x.multiply(x) == s; }, "x^2 = x x");
                  t.expect_error(symbols("abcd").inverse().and_then([](const X& i) { return i.divide_left(X{}); }), MathError::domain_error,
                                 "different algebras");
                  t.expect_error(X::make(standard(7), std::vector<Expr>(128, Expr::integer(1))).and_then([](const X& v) { return v.multiply(v); }),
                                 MathError::not_implemented, "dimension 128");
              })
        .test("powers",
              [](TestContext& t) {
                  const E x = ex(standard(5), {{0, 1}, {31, 1}});
                  t.expect_eq(x.pow(2), ex(standard(5), {{31, 2}}), "(1 + e)^2 = 2 e");
                  t.expect_eq(x.pow(8), ex(standard(5), {{0, 16}}), "(1 + e)^8 = 16");
                  t.expect_eq(x.pow(0), ex(standard(5), {{0, 1}}), "x^0");
                  t.expect_eq(x.pow(-2).and_then([](const E& p) { return p.scale(r(2)); }), ex(standard(5), {{31, -1}}), "(1 + e)^-2 = -e / 2");
                  t.expect_error(E{}.pow(-1), MathError::division_by_zero, "0^-1");
                  t.expect_error(x.pow(4097), MathError::not_implemented, "a large exponent");
                  t.expect_error(x.pow(std::numeric_limits<std::int64_t>::min()), MathError::not_implemented, "the least exponent");
                  t.expect_eq(ex(split(1), {{0, 1}, {1, 1}}).pow(5), ex(split(1), {{0, 16}, {1, 16}}), "split: (1 + j)^5 = 16 (1 + j)");
                  t.expect_error(ex(split(1), {{0, 1}, {1, 1}}).inverse(), MathError::division_by_zero, "1 + j has no inverse");
              })
        .test("exponential",
              [](TestContext& t) {
                  const D x = num(standard(4), {{0, 0.5}, {1, 1.0}, {5, -0.75}, {10, 2.0}, {15, 0.25}});
                  t.expect_that(x.exp(), near_to(num(standard(4), {{0, -1.1837672517604154863},
                                                                 {1, 0.48386902215255425172},
                                                                 {5, -0.36290176661441568879},
                                                                 {10, 0.96773804430510850345},
                                                                 {15, 0.12096725553813856293}})),
                                "sedenions");
                  const Algebra s = with_gammas({r(-1), r(-1), r(1)});
                  t.expect_that(num(s, {{0, 0.25}, {1, 0.5}, {4, 1.5}, {6, 0.5}}).exp(),
                                near_to(num(s, {{0, 3.0205537364329602686},
                                                {1, 0.91134964652425672276},
                                                {4, 2.7340489395727701683},
                                                {6, 0.91134964652425672276}})),
                                "split-octonions");
                  const Algebra g = with_gammas({r(2), r(-3), r(1, 2)});
                  t.expect_that(num(g, {{0, 0.25}, {1, 0.5}, {2, -0.5}, {4, 1.5}, {6, 0.5}}).exp(),
                                near_to(num(g, {{0, 2.1736986875554914053},
                                                {1, 0.78437806108793452145},
                                                {2, -0.78437806108793452145},
                                                {4, 2.3531341832638035643},
                                                {6, 0.78437806108793452145}})),
                                "gammas 2, -3, 1/2");
                  t.expect_that(num(split(2), {{1, 1.0}, {2, 1.0}}).exp(), near_to(num(split(2), {{0, 1.0}, {1, 1.0}, {2, 1.0}})),
                                "i + j has the square 0: exp x = 1 + x");
                  t.expect_that(num(split(2), {{0, 1.0}, {1, 1.0}, {2, 1.0}}).exp(),
                                near_to(num(split(2), {{0, std::numbers::e}, {1, std::numbers::e}, {2, std::numbers::e}})), "exp(1 + i + j) = e (1 + i + j)");
                  t.expect_error(num(split(1), {{0, 1e3}}).exp(), MathError::overflow, "e^1000");
                  // e^-900 e^900 = 1 although neither factor is a double.
                  t.expect_that(num(split(1), {{0, -900.0}, {1, 900.0}}).exp(), near_to(num(split(1), {{0, 0.5}, {1, 0.5}})), "e^-900 cosh 900");
              })
        .test("logarithm",
              [&](TestContext& t) {
                  t.expect_that(num(standard(3), {{7, 1.0}}).log(), near_to(num(standard(3), {{7, pi / 2}})), "log e7");
                  t.expect_that(num(standard(3), {{0, -1.0}}).log(), near_to(num(standard(3), {{1, pi}})), "log -1");
                  t.expect_that(num(with_gammas({r(4), r(-4)}), {{0, -1.0}}).log(), near_to(num(with_gammas({r(4), r(-4)}), {{2, pi / 2}})),
                                "log -1 where e1^2 = 4 and e2^2 = -4");
                  t.expect_error(num(split(1), {{0, -1.0}}).log(), MathError::domain_error, "split-complex numbers have no log -1");
                  t.expect_that(num(split(1), {{0, 1.25}, {1, 0.75}}).log(), near_to(num(split(1), {{1, std::numbers::ln2}})), "cosh, sinh of ln 2");
                  t.expect_error(num(split(1), {{0, 0.5}, {1, 0.75}}).log(), MathError::domain_error, "norm below 0");
                  t.expect_error(D{}.log(), MathError::domain_error, "log 0");
                  t.expect_that(num(standard(2), {{0, 1.0}, {1, 1e-200}}).log(), near_to(num(standard(2), {{1, 1e-200}}), 1e-215), "a small angle");
              })
        .test("roots_and_functions",
              [&](TestContext& t) {
                  t.expect_that(num(standard(4), {{0, 3.0}, {9, 4.0}}).power(0.5), near_to(num(standard(4), {{0, 2.0}, {9, 1.0}})),
                                "(3 + 4 e9)^(1/2) = 2 + e9");
                  t.expect_error(D{}.power(-1.0), MathError::division_by_zero, "0^-1");
                  t.expect_eq(D{}.power(2.0), D{}, "0^2");
                  t.expect_error(D{}.power(nan), MathError::domain_error, "NaN");
                  const auto square = [](std::complex<double> z) { return z * z; };
                  const D x = num(split(2), {{0, 2.0}, {1, 1.0}, {2, 3.0}});
                  t.expect_that(x.evaluate(square), [&](const D& y) { return x.multiply(x).transform(near_to(y)).value_or(false); }, "z^2");
                  const D null = num(split(2), {{0, 2.0}, {1, 3.0}, {2, 3.0}});
                  t.expect_that(null.evaluate(square), [&](const D& y) { return null.multiply(null).transform(near_to(y)).value_or(false); },
                                "z^2 with a square 0");
                  t.expect_error(x.evaluate([](std::complex<double> z) { return z * std::complex<double>{0, 1}; }), MathError::domain_error,
                                 "not real on the real axis");
                  t.expect_error(x.evaluate({}), MathError::domain_error, "no function");
              })
        .test("polar_form",
              [&](TestContext& t) {
                  t.expect_that(num(standard(3), {{0, -1.0}, {5, 1.0}}).polar(), [&](const CayleyDicksonPolar& p) {
                      return p.plane == ElementPlane::elliptic && std::abs(p.modulus - std::numbers::sqrt2) < 1e-15 &&
                             std::abs(p.angle - 0.75 * pi) < 1e-15 && p.axis == num(standard(3), {{5, 1.0}});
                  }, "-1 + e5");
                  t.expect_that(num(split(1), {{0, -5.0}, {1, 4.0}}).polar(), [&](const CayleyDicksonPolar& p) {
                      return p.plane == ElementPlane::hyperbolic && std::abs(p.modulus + 3.0) < 1e-14 && std::abs(p.angle - std::log(3.0)) < 1e-14 &&
                             near(p.axis, num(split(1), {{1, -1.0}}));
                  }, "-5 + 4 j = -3 (cosh ln 3 - j sinh ln 3)");
                  t.expect_error(num(split(1), {{0, 1.0}, {1, 1.0}}).polar(), MathError::domain_error, "norm 0");
                  t.expect_error(D{}.polar(), MathError::domain_error, "0");
                  t.expect_eq(num(split(2), {{1, 1.0}, {2, 1.0}}).plane(), ElementPlane::parabolic, "plane of i + j");
              })
        .test("doubles_out_of_range",
              [&](TestContext& t) {
                  t.expect_error(D::make(standard(1), {1.0, inf}), MathError::domain_error, "infinity");
                  t.expect_error(D::make(standard(1), {1.0}), MathError::domain_error, "one coefficient");
                  t.expect_error(num(standard(6), {{3, 1e200}}).multiply(num(standard(6), {{40, 1e200}})), MathError::overflow, "1e400");
                  // The sum of the coefficients is not a double, the product is.
                  t.expect_eq(num(standard(6), {{1, 1.7e308}, {33, 1.7e308}}).multiply(num(standard(6), {{0, 0.5}})),
                              num(standard(6), {{1, 0.85e308}, {33, 0.85e308}}), "large coefficients");
                  t.expect_that(num(standard(2), {{1, 3e200}, {2, 4e200}}).norm(), [](double v) { return std::abs(v / 5e200 - 1) < 1e-15; }, "norm 5e200");
                  t.expect_that(num(standard(2), {{1, 1e-200}}).inverse(), near_to(num(standard(2), {{1, -1e200}})), "1 / 1e-200 i");
                  t.expect_error(num(split(1), {{1, 1.0}}).norm(), MathError::domain_error, "norm of j");
              })
        .run();
}
