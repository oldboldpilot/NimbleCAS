// Tests for nimblecas.clifford_algebra with known answers.
// @author Olumuyiwa Oluwasanmi
//
// Sources: products, contractions and inverses in Cl(1,3) and Cl(5,0) from the Python package clifford 1.5.1; products for
// a form that is not diagonal from galgebra 0.6; an exponential in Cl(3,0) from the matrix of the left product with
// mpmath 1.3 at 30 digits; the rest worked by hand.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_algebra.multivector;
import nimblecas.clifford_algebra.symbolic;
import nimblecas.hypercomplex;
import nimblecas.hypercomplex.signature;
import nimblecas.symbolic;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Algebra = CliffordAlgebra;
using E = CliffordElement<BigRational>;
using D = CliffordElement<double>;
using X = CliffordElement<Expr>;

auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto cl(std::size_t p, std::size_t q = 0, std::size_t z = 0) -> Algebra { return Algebra::make({p, q, z}).value_or(Algebra{}); }
// The coefficients over a common denominator.
auto ex(const Algebra& a, const std::map<std::uint32_t, std::int64_t>& terms, std::int64_t denominator = 1) -> E {
    std::map<std::uint32_t, BigRational> exact;
    for (const auto& [m, v] : terms) {
        exact.emplace(m, r(v, denominator));
    }
    return E::from_terms(a, exact).value_or(E{});
}
auto form(const std::vector<std::vector<std::int64_t>>& g) -> Result<Algebra> {
    std::vector<std::vector<BigRational>> rows;
    for (const auto& row : g) {
        rows.emplace_back();
        std::ranges::transform(row, std::back_inserter(rows.back()), [](std::int64_t v) { return r(v); });
    }
    return Algebra::from_form(std::move(rows));
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.clifford_algebra")
        .test("algebras",
              [](TestContext& t) {
                  t.expect_eq(cl(1, 3).dimension(), 16UZ, "dimension 16");
                  t.expect_eq(cl(4, 1).signature(), Signature{4, 1, 0}, "signature");
                  t.expect_error(Algebra::make({10, 3, 0}), MathError::domain_error, "13 generators");
                  t.expect_error(Algebra::make({std::numeric_limits<std::size_t>::max(), 1, 0}), MathError::domain_error, "too many");
                  t.expect_error(form({{1, 2}, {3, 1}}), MathError::domain_error, "not symmetric");
                  t.expect_error(form({{1, 2}}), MathError::domain_error, "not square");
                  // The hyperbolic plane: 2 x y has a positive and a negative square.
                  t.expect_that(form({{0, 1}, {1, 0}}), [](const Algebra& a) { return a.signature() == Signature{1, 1, 0} && a.determinant() == r(-1) && !a.is_diagonal(); }, "2 x y");
                  t.expect_that(form({{1, 1}, {1, 1}}), [](const Algebra& a) { return a.signature() == Signature{1, 0, 1} && a.determinant() == r(0); }, "(x + y)^2");
              })
        .test("products_in_cl_1_3",
              [](TestContext& t) {
                  const Algebra a = cl(1, 3);
                  const E x = ex(a, {{0, 2}, {1, 1}, {3, -3}, {14, 1}, {8, 4}});
                  const E y = ex(a, {{0, 1}, {2, -1}, {5, 2}, {15, 1}});
                  t.expect_eq(x.multiply(y), ex(a, {{0, 2}, {1, -3}, {2, -2}, {3, -4}, {4, 2}, {5, 4}, {6, 6}, {7, 4}, {8, 4}, {10, 4}, {11, -2}, {12, -2}, {13, 8}, {14, 2}, {15, 2}}), "the product");
                  t.expect_eq(x.left_contraction(y), ex(a, {{0, 2}, {1, -1}, {2, -2}, {4, 2}, {5, 4}, {7, 4}, {12, -3}, {14, 1}, {15, 2}}), "the left contraction");
                  t.expect_eq(x.outer(y), ex(a, {{0, 2}, {1, 1}, {2, -2}, {3, -4}, {5, 4}, {8, 4}, {10, 4}, {13, 8}, {14, 1}, {15, 2}}), "the outer product");
                  t.expect_eq(x.inverse(), ex(a, {{0, 18}, {1, -9}, {3, -69}, {6, -16}, {7, 8}, {8, -116}, {10, 24}, {11, -48}, {14, 23}}, 721), "the inverse");
                  t.expect_eq(x.to_string(), "2 + e1 + 4 e4 - 3 e12 + e234", "text");
              })
        .test("an_inverse_in_cl_5",
              [](TestContext& t) {
                  const Algebra a = cl(5);
                  t.expect_eq(ex(a, {{0, 1}, {1, 1}, {6, 2}, {25, -1}, {30, 1}}).inverse(),
                              ex(a, {{0, 8}, {1, 2}, {6, -11}, {7, 1}, {24, -1}, {25, -4}, {30, 2}, {31, -7}}, 30), "the inverse");
                  t.expect_error(ex(a, {{0, 1}, {1, 1}}).inverse(), MathError::division_by_zero, "1 + e1 is a zero divisor");
                  t.expect_error(D::from_terms(a, {{0, 1.0}, {1, 1.0}}).and_then([](const D& v) { return v.inverse(); }), MathError::division_by_zero, "also in double");
              })
        .test("a_form_that_is_not_diagonal",
              [](TestContext& t) {
                  t.with(form({{2, 1, 0}, {1, -1, 3}, {0, 3, 0}}), "the form", [&](const Algebra& a) {
                      const E x = ex(a, {{0, 1}, {1, 2}, {3, -1}, {7, 1}});
                      const E y = ex(a, {{2, 1}, {6, 3}, {5, -1}});
                      t.expect_eq(x.multiply(y), ex(a, {{0, 5}, {1, 28}, {2, 2}, {4, -1}, {3, 14}, {5, 4}, {6, 5}, {7, 6}}), "A B");
                      t.expect_eq(y.multiply(x), ex(a, {{0, 5}, {1, 26}, {4, -5}, {3, -8}, {5, -4}, {6, 3}, {7, 6}}), "B A");
                      t.expect_eq(x.left_contraction(y), ex(a, {{0, 5}, {2, 1}, {4, 2}, {5, -1}, {6, 3}}), "A _| B");
                      t.expect_eq(x.right_contraction(y), ex(a, {{0, 5}, {1, 28}, {2, 1}, {4, -3}, {3, 3}, {5, 1}, {6, 1}}), "A |_ B");
                      t.expect_eq(x.pow(2), ex(a, {{0, 30}, {1, 10}, {2, -12}, {4, -6}, {3, -2}, {5, -4}, {6, 8}, {7, 2}}), "A^2");
                      t.expect_error(as_multivector(x), MathError::domain_error, "no Multivector");
                  });
                  // A null basis: n m = 1 + n ^ m, and E = n ^ m has the square 1.
                  t.with(form({{0, 1}, {1, 0}}), "null vectors", [&](const Algebra& a) {
                      t.expect_eq(ex(a, {{1, 1}}).multiply(ex(a, {{2, 1}})), ex(a, {{0, 1}, {3, 1}}), "n m");
                      t.expect_eq(ex(a, {{3, 1}}).pow(2), ex(a, {{0, 1}}), "(n ^ m)^2");
                      t.expect_eq(ex(a, {{3, 1}}).multiply(ex(a, {{1, 1}})), ex(a, {{1, 1}}), "(n ^ m) n = n");
                  });
              })
        .test("grades_and_duals",
              [](TestContext& t) {
                  const Algebra a = cl(3);
                  const E x = ex(a, {{0, 1}, {1, 2}, {3, 3}, {7, 4}});
                  t.expect_eq(x.reverse(), ex(a, {{0, 1}, {1, 2}, {3, -3}, {7, -4}}), "reverse");
                  t.expect_eq(x.grade_involution(), ex(a, {{0, 1}, {1, -2}, {3, 3}, {7, -4}}), "grade involution");
                  t.expect_eq(x.clifford_conjugate(), ex(a, {{0, 1}, {1, -2}, {3, -3}, {7, 4}}), "Clifford conjugate");
                  t.expect_eq(x.even_part(), ex(a, {{0, 1}, {3, 3}}), "even part");
                  t.expect_eq(x.grades(), std::vector<std::size_t>{0, 1, 2, 3}, "grades");
                  t.expect_eq(ex(a, {{2, 1}}).complement(), ex(a, {{5, -1}}), "e2 ^ -e13 = e123");
                  t.expect_eq(ex(a, {{3, 1}}).dual(), ex(a, {{4, 1}}), "the dual of e12 is e3");
                  t.expect_eq(ex(a, {{3, 1}}).regressive(ex(a, {{6, 1}})), ex(a, {{2, 1}}), "the planes e12 and e23 meet in e2");
                  t.expect_error(E::generator(cl(3, 0, 1), 1).and_then([](const E& e) { return e.dual(); }), MathError::domain_error, "no dual with a null vector");
                  t.expect_eq(E::vector(a, {r(1), r(2), r(3)}), ex(a, {{1, 1}, {2, 2}, {4, 3}}), "a vector");
                  t.expect_error(E::vector(a, {r(1)}), MathError::domain_error, "one component");
                  t.expect_error(x.coefficient(8), MathError::domain_error, "a blade that is not there");
                  t.expect_eq(ex(a, {{3, 1}}).commutator_product(ex(a, {{1, 1}})), ex(a, {{2, -1}}), "e12 x e1 = -e2");
                  t.expect_error(x.add(ex(cl(2), {})), MathError::domain_error, "different algebras");
              })
        .test("characteristic_polynomials",
              [](TestContext& t) {
                  // (e1)^2 = 1 in Cl(3,0), on a module of dimension 4: (x^2 - 1)^2.
                  t.expect_eq(ex(cl(3), {{1, 1}}).characteristic_polynomial(), std::vector{r(1), r(0), r(-2), r(0), r(1)}, "e1");
                  t.expect_eq(ex(cl(0, 2), {{0, 1}, {1, 2}, {2, 3}, {3, 4}}).characteristic_polynomial(), std::vector{r(30), r(-2), r(1)}, "a quaternion: x^2 - 2 x + 30");
                  t.expect_error(ex(cl(9), {{1, 1}}).characteristic_polynomial(), MathError::not_implemented, "nine generators");
                  t.expect_eq(ex(cl(9), {{1, 2}}).inverse(), ex(cl(9), {{1, 1}}, 2), "but the inverse of a vector");
                  t.expect_error(ex(cl(9), {{0, 5}, {1, 1}, {6, 1}, {24, 1}}).inverse(), MathError::not_implemented, "and not of a general element");
              })
        .test("outermorphisms",
              [](TestContext& t) {
                  const Algebra a = cl(2);
                  // e1 -> e1 + e2, e2 -> 2 e2: determinant 2.
                  const std::vector<E> images{ex(a, {{1, 1}, {2, 1}}), ex(a, {{2, 2}})};
                  t.expect_eq(ex(a, {{0, 5}, {1, 1}, {3, 1}}).outermorphism(images), ex(a, {{0, 5}, {1, 1}, {2, 1}, {3, 2}}), "a linear map");
                  t.expect_error(ex(a, {}).outermorphism({images.front()}), MathError::domain_error, "one image");
                  t.expect_error(ex(a, {}).outermorphism({ex(a, {{3, 1}}), ex(a, {{1, 1}})}), MathError::domain_error, "a bivector");
              })
        .test("exponential",
              [](TestContext& t) {
                  const auto near = [](const std::map<std::uint32_t, double>& expected, const Algebra& a) {
                      return [=](const D& e) {
                          return D::from_terms(a, expected).and_then([&](const D& v) { return v.subtract(e); }).transform([](const D& d) {
                              return std::ranges::all_of(d.coefficients(), [](double v) { return std::abs(v) < 2e-15; });
                          }) == true;
                      };
                  };
                  const auto exp_of = [](const Algebra& a, const std::map<std::uint32_t, double>& terms) { return D::from_terms(a, terms).and_then([](const D& v) { return v.exp(); }); };
                  t.expect_that(exp_of(cl(3), {{0, 0.3}, {1, 0.5}, {2, -0.7}, {3, 1.1}, {6, 0.2}, {7, -0.4}}),
                                near({{0, 0.985743963158528305}, {1, 0.666777930504244727}, {2, -0.809569673693567805}, {4, 0.486826328262901048},
                                      {3, 1.27218091580417798}, {5, -0.309798572530937031}, {6, 0.0100209263903500652}, {7, -0.282370121341332506}}, cl(3)),
                                "in Cl(3,0)");
                  t.expect_that(exp_of(cl(2), {{3, std::numbers::pi / 2}}), near({{3, 1.0}}, cl(2)), "a rotation by a half turn");
                  t.expect_that(exp_of(cl(1, 0, 1), {{2, 3.0}}), near({{0, 1.0}, {2, 3.0}}, cl(1, 0, 1)), "a null vector");
                  t.expect_error(exp_of(cl(2), {{3, 1e6}}), MathError::not_implemented, "a large angle");
                  t.expect_error(D::from_terms(cl(1), {{0, std::numeric_limits<double>::infinity()}}), MathError::domain_error, "infinity");
              })
        .test("symbols",
              [](TestContext& t) {
                  const auto s = [](std::string_view name) { return Expr::symbol(std::string{name}); };
                  t.expect_that(X::vector(cl(2), {s("a"), s("b")}).and_then([](const X& v) { return v.multiply(v); }), [&](const X& v) {
                      return X::scalar(cl(2), s("a").pow(Expr::integer(2)).add(s("b").pow(Expr::integer(2)))) == v;
                  }, "v^2 = a^2 + b^2");
              })
        .test("multivectors",
              [](TestContext& t) {
                  const E x = ex(cl(2, 1, 1), {{0, 1}, {3, 2}, {12, -5}});
                  t.expect_that(as_multivector(x), [&](const Multivector& m) { return m.to_string() == x.to_string() && as_clifford_element(m) == x; }, "there and back");
                  t.expect_error(Multivector::generator({13, 0, 0}, 1).and_then([](const Multivector& m) { return as_clifford_element(m); }), MathError::domain_error, "13 generators");
              })
        .run();
}
