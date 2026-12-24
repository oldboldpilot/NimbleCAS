// Tests for nimblecas.entire_growth with known answers.
// @author Olumuyiwa Oluwasanmi
//
// The order, type and genus are those tabulated in Boas, Entire Functions (chapters 1-2) and Levin, Lectures on Entire Functions.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.symbolic;
import nimblecas.expr_operators;
import nimblecas.testing;
import nimblecas.entire_growth;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto r(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }
auto fin(std::int64_t n, std::int64_t d = 1) -> GrowthValue { return finite_growth(r(n, d)); }
auto z() -> Expr { return Expr::symbol("z"); }
auto poly(std::vector<std::int64_t> coeffs) -> BigRationalPoly {
    std::vector<BigRational> c;
    for (std::int64_t v : coeffs) {
        c.push_back(r(v));
    }
    return BigRationalPoly::from_coeffs(std::move(c));
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.entire_growth")
        .test("from_expression",
              [](TestContext& t) {
                  const auto expz = Expr::apply("exp", {z()});
                  t.expect_that(growth_of_expr(expz, "z"), [](const EntireGrowth& g) { return g.order == fin(1) && g.type == fin(1) && g.genus == 1; }, "exp(z): order 1, type 1, genus 1");
                  const auto expz2 = Expr::apply("exp", {z() * z()});
                  t.expect_that(growth_of_expr(expz2, "z"), [](const EntireGrowth& g) { return g.order == fin(2) && g.type == fin(1) && g.genus == 2; }, "exp(z^2): order 2, type 1, genus 2");
                  const auto exp3z2 = Expr::apply("exp", {Expr::integer(3) * z() * z()});
                  t.expect_that(growth_of_expr(exp3z2, "z"), [](const EntireGrowth& g) { return g.order == fin(2) && g.type == fin(3); }, "exp(3 z^2): type 3");
                  const auto sinz = Expr::apply("sin", {z()});
                  t.expect_that(growth_of_expr(sinz, "z"), [](const EntireGrowth& g) { return g.order == fin(1) && g.type == fin(1) && g.genus == 1 && g.convergence_exponent == std::optional{fin(1)}; }, "sin(z): order 1, type 1, genus 1");
                  const auto sin2z = Expr::apply("sin", {Expr::integer(2) * z()});
                  t.expect_that(growth_of_expr(sin2z, "z"), [](const EntireGrowth& g) { return g.order == fin(1) && g.type == fin(2); }, "sin(2 z): type 2");
                  // A negative leading coefficient: the type is its magnitude.
                  t.expect_that(growth_of_expr(Expr::apply("exp", {Expr::integer(-1) * z()}), "z"), [](const EntireGrowth& g) { return g.order == fin(1) && g.type == fin(1); }, "exp(-z): type 1");
                  t.expect_that(growth_of_expr(Expr::apply("sin", {Expr::integer(-3) * z()}), "z"), [](const EntireGrowth& g) { return g.order == fin(1) && g.type == fin(3); }, "sin(-3 z): type 3");
                  t.expect_that(growth_of_expr(Expr::apply("exp", {Expr::integer(-5) * z() * z()}), "z"), [](const EntireGrowth& g) { return g.order == fin(2) && g.type == fin(5); }, "exp(-5 z^2): type 5");
                  // A power of a factor: sin(z)^3 has order 1 and type 3.
                  t.expect_that(growth_of_expr(Expr::power(Expr::apply("sin", {z()}), Expr::integer(3)), "z"), [](const EntireGrowth& g) { return g.order == fin(1) && g.type == fin(3) && g.genus == 1; }, "sin(z)^3: type 3");
                  t.expect_that(growth_of_expr(Expr::apply("airy_ai", {z()}), "z"), [](const EntireGrowth& g) { return g.order == fin(3, 2) && g.type == fin(2, 3) && g.genus == 1; }, "Airy: order 3/2, type 2/3");
                  t.expect_that(growth_of_expr(Expr::apply("reciprocal_gamma", {z()}), "z"), [](const EntireGrowth& g) { return g.order == fin(1) && g.type.infinite && g.genus == 1; }, "1/Gamma: order 1, infinite type");
              })
        .test("products_and_polynomials",
              [](TestContext& t) {
                  const auto poly_f = z() * z() * z() + Expr::integer(1);
                  t.expect_that(growth_of_expr(poly_f, "z"), [](const EntireGrowth& g) { return g.order == fin(0) && g.type == fin(0) && g.genus == 0; }, "a polynomial: order 0");
                  const auto z5_sin = Expr::power(z(), Expr::integer(5)) * Expr::apply("sin", {z()});
                  t.expect_that(growth_of_expr(z5_sin, "z"), [](const EntireGrowth& g) { return g.order == fin(1) && g.type == fin(1) && g.genus == 1; }, "z^5 sin(z): the sine wins");
                  const auto p_exp = (z() + Expr::integer(2)) * Expr::apply("exp", {z()});
                  t.expect_that(growth_of_expr(p_exp, "z"), [](const EntireGrowth& g) { return g.order == fin(1) && g.type == fin(1); }, "(z + 2) exp(z)");
                  // Two factors of the same order 1 leave the type open.
                  t.expect_error(growth_of_expr(Expr::apply("exp", {z()}) * Expr::apply("sin", {z()}), "z"), MathError::not_implemented, "exp(z) sin(z): type not fixed");
                  t.expect_error(growth_of_expr(Expr::integer(0), "z"), MathError::domain_error, "the zero function");
              })
        .test("from_coefficient_ratio",
              [](TestContext& t) {
                  // exp: c_{n+1}/c_n = 1/(n+1).
                  t.expect_that(growth_from_coefficient_ratio(poly({1}), poly({1, 1})), [](const EntireGrowth& g) { return g.order == fin(1) && g.type == fin(1); }, "exp: order 1, type 1");
                  // I_0(2 sqrt z): c_n = 1/(n!)^2, ratio = 1/(n+1)^2 = 1/(n^2 + 2n + 1).
                  t.expect_that(growth_from_coefficient_ratio(poly({1}), poly({1, 2, 1})), [](const EntireGrowth& g) { return g.order == fin(1, 2) && g.type == fin(2); }, "order 1/2, type 2");
                  // cos(sqrt z): c_n = (-1)^n/(2n)!, ratio = -1/((2n+1)(2n+2)) = -1/(4n^2 + 6n + 2).
                  t.expect_that(growth_from_coefficient_ratio(poly({-1}), poly({2, 6, 4})), [](const EntireGrowth& g) { return g.order == fin(1, 2) && g.type == fin(1); }, "order 1/2, type 1");
                  // exp(2z): ratio = 2/(n+1).
                  t.expect_that(growth_from_coefficient_ratio(poly({2}), poly({1, 1})), [](const EntireGrowth& g) { return g.order == fin(1) && g.type == fin(2); }, "exp(2z): type 2");
                  t.expect_error(growth_from_coefficient_ratio(poly({1, 1}), poly({1})), MathError::domain_error, "a geometric ratio is not entire");
                  // An irrational type: order 1/2, |K| = 2 is no square.
                  t.expect_error(growth_from_coefficient_ratio(poly({2}), poly({0, 0, 1})), MathError::not_implemented, "irrational type");
              })
        .test("from_zeros",
              [](TestContext& t) {
                  // Zeros of sin: a_n ~ pi n (power 1): exponent 1, genus 1.
                  t.expect_that(growth_from_zero_power(r(3), r(1)), [](const EntireGrowth& g) { return g.convergence_exponent == std::optional{fin(1)} && g.genus == 1; }, "a_n ~ c n: exponent 1, genus 1");
                  // Zeros of Airy ~ c n^(2/3): exponent 3/2, genus 1.
                  t.expect_that(growth_from_zero_power(r(2), r(2, 3)), [](const EntireGrowth& g) { return g.convergence_exponent == std::optional{fin(3, 2)} && g.genus == 1; }, "a_n ~ c n^(2/3): exponent 3/2");
                  // Zeros growing like n^2 (sparse): exponent 1/2, genus 0.
                  t.expect_that(growth_from_zero_power(r(1), r(2)), [](const EntireGrowth& g) { return g.convergence_exponent == std::optional{fin(1, 2)} && g.genus == 0; }, "a_n ~ n^2: exponent 1/2, genus 0");
                  // Zeros ~ n^(1/2) (dense): exponent 2, genus 2.
                  t.expect_that(growth_from_zero_power(r(1), r(1, 2)), [](const EntireGrowth& g) { return g.convergence_exponent == std::optional{fin(2)} && g.genus == 2; }, "a_n ~ sqrt n: exponent 2, genus 2");
                  t.expect_error(growth_from_zero_power(r(0), r(1)), MathError::domain_error, "coefficient 0");
              })
        .run();
}
