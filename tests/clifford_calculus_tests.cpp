// Tests for nimblecas.clifford_calculus with known answers.
// @author Olumuyiwa Oluwasanmi
//
// Sources: divergence, curl and Laplacian of small fields by hand; the variables of Fueter z_k = x_k - x_1 e1^-1 e_k, which are the monogenic
// extensions of x_k (Brackx, Delanghe and Sommen, Clifford Analysis); Maxwell's equations of a plane wave in the space-time algebra;
// the Hodge star of nimblecas.forms for the Euclidean metric; the Pfaffian of order 4, a12 a34 - a13 a24 + a14 a23.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_algebra.symbolic;
import nimblecas.clifford_calculus;
import nimblecas.forms;
import nimblecas.symbolic;
import nimblecas.tensor_algebra.zero;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using F = CliffordElement<Expr>;
using E = CliffordElement<BigRational>;
using Terms = std::map<std::uint32_t, Expr>;

auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto cl(std::size_t p, std::size_t q = 0) -> CliffordAlgebra { return CliffordAlgebra::make({p, q, 0}).value_or(CliffordAlgebra{}); }
auto field(const CliffordAlgebra& a, const Terms& terms) -> F { return F::from_terms(a, terms).value_or(F{}); }
auto k(std::int64_t v) -> Expr { return Expr::integer(v); }
const Expr x = Expr::symbol("x");
const Expr y = Expr::symbol("y");
const Expr z = Expr::symbol("z");
const CoordinateNames xyz{"x", "y", "z"};
auto metric(const std::vector<std::int64_t>& diagonal) -> ConstantMetric {
    ConstantMetric g(diagonal.size(), std::vector<BigRational>(diagonal.size()));
    for (std::size_t i = 0; i < diagonal.size(); ++i) {
        g[i][i] = r(diagonal[i]);
    }
    return g;
}
auto dx(const std::vector<std::string>& names, const std::vector<std::size_t>& places, const Expr& c) -> DifferentialForm {
    return DifferentialForm::basis(names, places, c).value_or(DifferentialForm::zero(names, 0));
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.clifford_calculus")
        .test("vector_derivative",
              [](TestContext& t) {
                  const auto a = cl(3);
                  // f = x^2 y: the gradient 2 x y e1 + x^2 e2.
                  t.expect_eq(vector_derivative(field(a, {{0U, x.mul(x).mul(y)}}), xyz), field(a, {{1U, k(2).mul(x).mul(y)}, {2U, x.mul(x)}}), "a gradient");
                  // v = (y z, x^2, z): divergence 1, curl part (2 x - z) e12 - y e13.
                  const F v = field(a, {{1U, y.mul(z)}, {2U, x.mul(x)}, {4U, z}});
                  t.expect_that(vector_derivative_parts(v, xyz), [&](const DerivativeParts& p) {
                      return p.inner == field(a, {{0U, k(1)}}) && p.outer == field(a, {{3U, k(2).mul(x).add(k(-1).mul(z))}, {5U, k(-1).mul(y)}});
                  }, "divergence and curl");
                  // The point itself: D x = 3, and D (x a) for a vector a differs from (x a) D.
                  const F point = field(a, {{1U, x}, {2U, y}, {4U, z}});
                  t.expect_eq(vector_derivative(point, xyz), field(a, {{0U, k(3)}}), "D x = n");
                  t.expect_eq(right_vector_derivative(field(a, {{3U, x}}), xyz), field(a, {{2U, k(-1)}}), "(x e12) D = e12 e1 = -e2");
                  t.expect_eq(vector_derivative(field(a, {{3U, x}}), xyz), field(a, {{2U, k(1)}}), "D (x e12) = e1 e12 = e2");
                  t.expect_eq(clifford_laplacian(field(a, {{1U, x.mul(x).mul(x)}}), xyz), field(a, {{1U, k(6).mul(x)}}), "the Laplacian of x^3 e1");
                  t.expect_error(vector_derivative(point, {"x", "y"}), MathError::domain_error, "two names");
                  t.expect_error(vector_derivative(point, {"x", "y", "x"}), MathError::domain_error, "a name twice");
              })
        .test("another_metric",
              [](TestContext& t) {
                  // e1^2 = 4: e^1 = e1 / 4.
                  t.with(CliffordAlgebra::from_form(metric({4, -1})), "the form", [&](const CliffordAlgebra& a) {
                      t.expect_eq(vector_derivative(field(a, {{0U, x.mul(x).add(y)}}), {"x", "y"}), field(a, {{1U, Expr::rational(1, 2).value_or(k(0)).mul(x)}, {2U, k(-1)}}), "a gradient");
                  });
                  t.expect_error(vector_derivative(F::scalar(CliffordAlgebra::make({1, 0, 1}).value_or(CliffordAlgebra{}), x).value_or(F{}), {"x", "y"}), MathError::domain_error, "a null direction");
                  // Plane waves in Cl(1, 3) with e1 for time: (e1 - e4) e2 f solves D F = 0 for f = (t + z)^2, and not for f = (t - z)^2.
                  const auto s = cl(1, 3);
                  const Expr u = Expr::symbol("t").add(k(-1).mul(z));
                  const auto wave = zip_results(F::from_terms(s, {{1U, k(1)}, {8U, k(-1)}}), F::from_terms(s, {{2U, u.mul(u)}})).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); });
                  t.expect_eq(wave.and_then([](const F& f) { return is_monogenic(f, {"t", "x", "y", "z"}); }), Proof::no, "in one direction");
                  const Expr w = Expr::symbol("t").add(z);
                  const auto other = zip_results(F::from_terms(s, {{1U, k(1)}, {8U, k(-1)}}), F::from_terms(s, {{2U, w.mul(w)}})).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); });
                  t.expect_eq(other.and_then([](const F& f) { return is_monogenic(f, {"t", "x", "y", "z"}); }), Proof::yes, "in the other");
              })
        .test("monogenic_functions",
              [](TestContext& t) {
                  const auto a = cl(3);
                  t.expect_eq(monogenic_extension(field(a, {{0U, y}}), xyz), field(a, {{0U, y}, {3U, k(-1).mul(x)}}), "the variable y - x e1 e2 of Fueter");
                  t.with(monogenic_extension(field(a, {{0U, y.mul(y).mul(z)}, {4U, y}}), xyz), "of y^2 z + y e3", [&](const F& f) { t.expect_eq(is_monogenic(f, xyz), Proof::yes, "is monogenic"); });
                  t.expect_eq(is_monogenic(field(a, {{0U, y}}), xyz), Proof::no, "y is not");
                  t.expect_error(monogenic_extension(field(a, {{0U, x}}), xyz), MathError::domain_error, "a function of x");
                  t.expect_error(monogenic_extension(field(a, {{0U, Expr::apply("exp", {y})}}), xyz), MathError::not_implemented, "no polynomial");
              })
        .test("forms",
              [](TestContext& t) {
                  const auto w = dx(xyz, {0}, x.mul(y));
                  t.expect_eq(constant_metric_hodge_star(w, metric({1, 1, 1})), hodge_star_euclidean(w), "the Euclidean star");
                  t.expect_eq(constant_metric_hodge_star(dx(xyz, {0}, k(1)), metric({4, 9, 1})), dx(xyz, {1, 2}, Expr::rational(6, 4).value_or(k(0))), "g = (4, 9, 1): *dx = 6 / 4 dy ^ dz");
                  const std::vector<std::string> txyz{"t", "x", "y", "z"};
                  t.expect_eq(constant_metric_hodge_star(dx(txyz, {0}, k(1)), metric({1, -1, -1, -1})), dx(txyz, {1, 2, 3}, k(1)), "space-time: *dt = dx ^ dy ^ dz");
                  t.expect_eq(constant_metric_hodge_star(dx(txyz, {1}, k(1)), metric({1, -1, -1, -1})), dx(txyz, {0, 2, 3}, k(1)), "*dx = dt ^ dy ^ dz");
                  t.expect_error(constant_metric_hodge_star(w, metric({2, 1, 1})), MathError::not_implemented, "det g = 2");
                  t.expect_error(constant_metric_hodge_star(w, metric({0, 1, 1})), MathError::domain_error, "det g = 0");
                  // delta (x^2 dx + x y dy) = -(2 x + x).
                  const auto v = DifferentialForm::from_components(xyz, 1, {{{0}, x.mul(x)}, {{1}, x.mul(y)}});
                  t.expect_eq(v.and_then([](const DifferentialForm& f) { return constant_metric_codifferential(f, metric({1, 1, 1})); }), DifferentialForm::scalar(xyz, k(-3).mul(x)), "minus the divergence");
                  t.expect_eq(constant_metric_codifferential(DifferentialForm::scalar(xyz, x).value_or(w), metric({1, 1, 1})).transform(&DifferentialForm::is_zero), true, "of a function");
                  // dx . dx = 1 / 4: (d - delta)(x dx) = 1 / 4, where the vector derivative of x e1 is 1.
                  t.expect_that(clifford_of_form(dx(xyz, {0}, x), metric({4, 1, 1})), [&](const F& f) {
                      return kaehler_dirac_operator(f, xyz) == F::scalar(f.algebra(), Expr::rational(1, 4).value_or(k(0))) && vector_derivative(f, xyz) == F::scalar(f.algebra(), k(1));
                  }, "the operator of Kaehler and Dirac");
                  t.with(clifford_of_form(w, metric({1, 1, 1})), "as an element", [&](const F& f) {
                      t.expect_that(forms_of_clifford(f, xyz), [&](const auto& parts) { return parts.size() == 4 && parts[1] == w && parts[0].is_zero(); }, "there and back");
                  });
                  t.expect_error(clifford_of_form(w, metric({1, 1})), MathError::domain_error, "a metric of another size");
              })
        .test("grassmann_variables",
              [](TestContext& t) {
                  const auto a = CliffordAlgebra::make({0, 0, 4}).value_or(CliffordAlgebra{});
                  const E f = E::from_terms(a, {{0U, r(1)}, {3U, r(2)}, {4U, r(5)}}).value_or(E{});
                  t.expect_eq(grassmann_derivative(f, 2), E::from_terms(a, {{1U, r(-2)}}), "d/de2 of 2 e1 e2 = -2 e1");
                  t.expect_error(grassmann_derivative(f, 5), MathError::domain_error, "no fifth variable");
                  // a12 = 2, a13 = 3, a14 = 5, a23 = 7, a24 = 11, a34 = 13: 26 - 33 + 35.
                  const E m = E::from_terms(a, {{3U, r(2)}, {5U, r(3)}, {9U, r(5)}, {6U, r(7)}, {10U, r(11)}, {12U, r(13)}}).value_or(E{});
                  t.expect_eq(outer_exponential(m).and_then(berezin_integral<BigRational>), r(28), "the Pfaffian");
                  t.expect_error(outer_exponential(f), MathError::domain_error, "with a number");
              })
        .run();
}
