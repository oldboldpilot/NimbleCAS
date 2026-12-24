// Tests for nimblecas.hadamard_products with known answers.
// @author Olumuyiwa Oluwasanmi
//
// The products of Euler and Weierstrass are those of Whittaker and Watson, A Course of Modern Analysis, 7.5 and 12.1; the other constants were compared with
// numerical Taylor coefficients of log f by mpmath.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.expr_operators;
import nimblecas.big_ball;
import nimblecas.bigfloat;
import nimblecas.big_complex;
import nimblecas.big_zeta;
import nimblecas.entire_growth;
import nimblecas.testing;
import nimblecas.hadamard_products;

using namespace nimblecas;
using balls::complex_ball;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto num(std::int64_t n, std::int64_t d = 1) -> Expr { return Expr::rational(n, d).value_or(Expr::integer(0)); }
auto sym(std::string_view name) -> Expr { return Expr::symbol(std::string{name}); }
auto fn(std::string_view name, std::vector<Expr> args) -> Expr { return Expr::apply(std::string{name}, std::move(args)); }
auto factorization(const Expr& f) -> Result<HadamardFactorization> { return hadamard_factorization(f, "z"); }

// Both to 200 bits.
auto same(const Expr& a, const Expr& b) -> bool {
    const balls::ComplexArithmetic k{260};
    const auto difference = k.subtract(constant_ball(a, k), constant_ball(b, k));
    return difference.usable() && difference.may_be_zero() && upper_bound(difference).top() < -200;
}
auto all_same(const std::vector<Expr>& a, const std::vector<Expr>& b) -> bool { return std::ranges::equal(a, b, same); }
struct Expected {
    Expr constant;
    std::int64_t multiplicity;
    std::vector<Expr> polynomial;
    std::vector<Expr> exponent;
};
auto is(const Expected& e) {
    return [=](const HadamardFactorization& f) { return same(f.constant, e.constant) && f.multiplicity == e.multiplicity && all_same(f.polynomial, e.polynomial) && all_same(f.exponent, e.exponent); };
}
auto value_is(const Result<balls::ComplexBounded>& v, const balls::ComplexBall& wanted) -> bool {
    return v.transform([&](const balls::ComplexBounded& b) {
        const balls::ComplexBall got = widened(balls::ComplexBall{balls::from_bigfloat(b.re), balls::from_bigfloat(b.im)}, upper_bound(balls::from_bigfloat(b.radius)));
        return overlap(got, wanted) && balls::from_bigfloat(b.radius).top() < upper_bound(got).top() - 150;
    }).value_or(false);
}

}  // namespace

auto main() -> int {
    const Expr z = sym("z");
    const Expr pi = sym("pi");
    return TestSuite("nimblecas.hadamard_products")
        .test("circular",
              [=](TestContext& t) {
                  t.expect_that(factorization(fn("sin", {pi * z})), is({pi, 1, {num(1)}, {num(0), num(0)}}), "sin(pi z) = pi z prod E_1(z / n)");
                  t.expect_that(factorization(fn("sin", {pi * z})), [](const HadamardFactorization& f) {
                      return f.families.size() == 1 && f.families.front().genus == 1 && f.families.front().left_out == 0 && f.families.front().index == ZeroIndex::all_whole && f.families.front().zero.has_value();
                  }, "over n != 0");
                  t.expect_that(factorization(fn("cos", {z})), is({num(1), 0, {num(1)}, {num(0), num(0)}}), "cos(z)");
                  t.expect_that(factorization(fn("sin", {num(2) * z + num(1)})), is({fn("sin", {num(1)}), 0, {num(1)}, {num(0), num(2) * fn("cos", {num(1)}) / fn("sin", {num(1)})}}), "sin(2 z + 1)");
                  t.expect_that(factorization(fn("sin", {z + num(2) * pi})), is({num(1), 1, {num(1)}, {num(0), num(0)}}), "sin(z + 2 pi)");
                  t.expect_that(factorization(fn("cos", {z + pi / num(2)})), is({num(-1), 1, {num(1)}, {num(0), num(0)}}), "cos(z + pi / 2) = -sin(z)");
                  t.expect_that(factorization(fn("sinh", {z})), is({num(1), 1, {num(1)}, {num(0), num(0)}}), "sinh(z)");
                  t.expect_that(factorization(fn("cos", {num(3) * z * z + z})), is({num(1), 0, {num(1)}, {num(0), num(0), num(-1, 2)}}), "cos(3 z^2 + z) has Q = -z^2 / 2");
                  // z (3 z + 1) = 0 belongs to the zero 0 of the sine.
                  t.expect_that(factorization(fn("sin", {num(3) * z * z + z})), is({num(1), 1, {num(1), num(3)}, {num(0), num(0), num(-1, 6)}}), "sin(3 z^2 + z) has the zero -1/3");
              })
        .test("gamma",
              [=](TestContext& t) {
                  const Expr euler = sym("gamma");
                  t.expect_that(factorization(fn("reciprocal_gamma", {z})), is({num(1), 1, {num(1)}, {num(0), euler}}), "1 / gamma(z), Weierstrass");
                  t.expect_that(factorization(fn("reciprocal_gamma", {num(2) * z - num(3)})), is({num(-12), 1, {num(1)}, {num(0), num(2) * euler - num(11, 3)}}), "1 / gamma(2 z - 3)");
                  t.expect_that(factorization(fn("reciprocal_gamma", {z + num(3)})), is({num(1, 2), 0, {num(1)}, {num(0), euler - num(3, 2)}}), "1 / gamma(z + 3)");
                  t.expect_that(factorization(fn("reciprocal_gamma", {z * z + z})), is({num(1), 1, {num(1), num(1)}, {num(0), euler, euler - pi * pi / num(12)}}), "1 / gamma(z^2 + z)");
                  const auto zeta = [](std::int64_t k) { return fn("zeta", {num(k)}); };
                  t.expect_that(factorization(fn("reciprocal_gamma", {z * z * z * z + z})), is({num(1), 1, {num(1), num(0), num(0), num(1)}, {num(0), euler, num(-1, 2) * zeta(2), num(1, 3) * zeta(3), euler - num(1, 4) * zeta(4)}}), "1 / gamma(z^4 + z)");
                  t.expect_that(factorization(Expr::power(fn("gamma", {z + num(1, 2)}), num(-1))), is({Expr::power(pi, num(-1, 2)), 0, {num(1)}, {num(0), euler + num(2) * fn("ln", {num(2)})}}), "1 / gamma(z + 1/2)");
              })
        .test("others",
              [=](TestContext& t) {
                  const auto third = [](std::int64_t n) { return Expr::power(num(3), num(n, 3)); };
                  const Expr g = fn("gamma", {num(2, 3)}) / fn("gamma", {num(1, 3)});
                  t.expect_that(factorization(fn("airy_ai", {z})), is({num(1) / (third(2) * fn("gamma", {num(2, 3)})), 0, {num(1)}, {num(0), -third(1) * g}}), "Ai(z)");
                  t.expect_that(factorization(fn("airy_bi", {z})), is({num(1) / (Expr::power(num(3), num(1, 6)) * fn("gamma", {num(2, 3)})), 0, {num(1)}, {num(0), third(1) * g}}), "Bi(z)");
                  t.expect_that(factorization(fn("bessel_i", {num(1), z * z})), is({num(1, 2), 2, {num(1)}, {num(0), num(0), num(0)}}), "I_1(z^2)");
                  t.expect_that(factorization(fn("bessel_j", {num(2), z * z + z})), is({num(1, 8), 2, {num(1), num(2), num(1)}, {num(0), num(0), num(-1, 12)}}), "J_2(z^2 + z)");
                  t.expect_that(factorization(fn("airy_ai", {z * z})), [&](const HadamardFactorization& f) { return all_same(f.exponent, {num(0), num(0), -third(1) * g, num(0)}) && f.families.front().genus == 3 && !f.families.front().zero; }, "Ai(z^2), with p = 3 and no formula for the zeros");
                  t.expect_that(factorization(fn("bessel_j", {num(2), z})), is({num(1, 8), 2, {num(1)}, {num(0), num(0)}}), "J_2(z)");
                  t.expect_that(factorization(fn("bessel_j", {num(-1), z})), is({num(-1, 2), 1, {num(1)}, {num(0), num(0)}}), "J_-1(z)");
                  t.expect_that(factorization(fn("erf", {z})), is({num(2) * Expr::power(pi, num(-1, 2)), 1, {num(1)}, {num(0), num(0), num(-1, 3)}}), "erf(z)");
                  t.expect_that(factorization(fn("erfc", {z})), is({num(1), 0, {num(1)}, {num(0), num(-2) * Expr::power(pi, num(-1, 2)), num(-2) / pi}}), "erfc(z)");
                  t.expect_that(factorization(fn("riemann_xi", {z})), is({num(1, 2), 0, {num(1)}, {num(0), fn("ln", {num(4) * pi}) / num(2) - sym("gamma") / num(2) - num(1)}}), "xi(z)");
              })
        .test("products",
              [=](TestContext& t) {
                  t.expect_that(factorization(num(5) * z * z * (z - num(2)) * fn("exp", {z * z + num(1)}) * Expr::power(fn("sin", {z}), num(3))), is({num(-10) * fn("exp", {num(1)}), 5, {num(1), num(-1, 2)}, {num(0), num(0), num(1)}}), "5 z^2 (z - 2) exp(z^2 + 1) sin(z)^3");
                  t.expect_error(factorization(fn("jacobi_theta", {num(3), z, num(1, 2)})), MathError::not_implemented, "theta functions");
                  t.expect_error(factorization(fn("airy_ai", {z + num(1)})), MathError::not_implemented, "Ai away from 0");
                  t.expect_error(factorization(fn("sin", {sym("a") + z})), MathError::not_implemented, "whether sin(a) is 0 depends on a");
                  t.expect_error(factorization(num(0) * z), MathError::domain_error, "0");
              })
        .test("values",
              [=](TestContext& t) {
                  const balls::ComplexArithmetic a{300};
                  const auto x = complex_ball({1.25, -0.5});
                  const auto value = [&](const Expr& f) { return factorization(f).and_then([&](const HadamardFactorization& h) { return hadamard_value(h, x, 160); }); };
                  t.expect(value_is(value(fn("sin", {pi * z})), a.sin_pi(x)), "sin(pi z)");
                  t.expect(value_is(value(fn("reciprocal_gamma", {z})), balls::reciprocal_gamma(a, x)), "1 / gamma(z)");
                  t.expect(value_is(value(fn("cosh", {num(3) * z - num(1)})), a.cos_pi(a.divide(a.multiply(a.subtract(a.multiply(x, balls::whole(3)), complex_ball(1)), complex_ball(0, 1)), a.real().pi()))), "cosh(3 z - 1) = cos(i (3 z - 1))");
                  t.expect(value_is(value(z * fn("exp", {z}) * Expr::power(fn("reciprocal_gamma", {z + num(1, 2)}), num(2))), a.multiply(a.multiply(x, a.exp(x)), a.power(balls::reciprocal_gamma(a, a.add(x, complex_ball({0.5, 0.0}))), 2))), "z exp(z) / gamma(z + 1/2)^2");
                  t.expect_error(value(fn("airy_ai", {z})), MathError::not_implemented, "no formula for the zeros");
                  t.expect_error(value(fn("sin", {z * z})), MathError::not_implemented, "a square inside");
                  t.expect_error(value(sym("a") * fn("sin", {z})), MathError::domain_error, "a parameter");
              })
        .test("constants",
              [=](TestContext& t) {
                  t.expect(same(sym("phi"), num(1, 2) + Expr::power(num(5), num(1, 2)) / num(2)) && same(sym("e"), fn("exp", {num(1)})), "phi and e");
                  t.expect(same(fn("polygamma", {num(1), num(1)}), pi * pi / num(6)) && same(fn("zeta", {num(2)}), pi * pi / num(6)) && same(fn("digamma", {num(1)}), -sym("gamma")), "special functions");
                  t.expect(constant_ball(sym("x"), balls::ComplexArithmetic{64}).failure() == MathError::domain_error && constant_ball(fn("tan", {num(1)}), balls::ComplexArithmetic{64}).failure() == MathError::domain_error, "unknown names");
              })
        .run();
}
