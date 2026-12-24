// Tests for nimblecas.entire_growth with known answers.
// @author Olumuyiwa Oluwasanmi
//
// The types of the table are measured: log M(r) / r^order at r = 10000 with mpmath, M(r) the maximum on up to 720 points of the circle. Genus and
// exponents of convergence are those of Boas, Entire Functions, chapter 2.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.symbolic;
import nimblecas.expr_operators;
import nimblecas.tensor_algebra.zero;
import nimblecas.complex_expressions;
import nimblecas.testing;
import nimblecas.entire_growth;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto num(std::int64_t n, std::int64_t d = 1) -> Expr { return Expr::rational(n, d).value_or(Expr::integer(0)); }
auto r(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }
auto sym(std::string_view name) -> Expr { return Expr::symbol(std::string{name}); }
auto fn(std::string_view name, std::vector<Expr> args) -> Expr { return Expr::apply(std::string{name}, std::move(args)); }
auto power(const Expr& a, const Expr& b) -> Expr { return Expr::power(a, b); }
auto poly(const std::vector<std::int64_t>& c) -> BigRationalPoly {
    return BigRationalPoly::from_coeffs(c | std::views::transform([](std::int64_t v) { return r(v); }) | std::ranges::to<std::vector>());
}
auto growth(const Expr& f) -> Result<EntireGrowth> { return growth_of_expr(f, "z"); }
auto same(const Expr& a, const Expr& b) -> bool { return prove_complex_zero(a - b) == Proof::yes; }

struct Expected {
    BigRational order;
    std::optional<Expr> type;  // nothing for infinity
    std::int64_t genus;
    BigRational zeros;
};
auto is(const Expected& e) {
    return [e](const EntireGrowth& g) {
        const bool type = g.type.transform([&](const GrowthType& t) { return t.infinite ? !e.type.has_value() : e.type.transform([&](const Expr& v) { return same(v, t.value); }).value_or(false); }).value_or(false);
        return g.order == GrowthOrder{false, e.order} && type && g.genus == e.genus && g.convergence_exponent == e.zeros;
    };
}
auto type_unknown(const BigRational& order, std::int64_t genus) {
    return [=](const EntireGrowth& g) { return g.order == GrowthOrder{false, order} && !g.type.has_value() && g.genus == genus; };
}
auto infinite_order(const EntireGrowth& g) -> bool { return g.order.infinite && !g.type && !g.genus && !g.convergence_exponent; }

struct Measured {
    std::string_view function;
    std::string_view argument;
    double order;
    double type;
};
auto measured() -> std::vector<Measured> {
    return {
        {"exp", "z", 1, 1.000000},
        {"exp", "2 z", 1, 2.000000},
        {"exp", "-z", 1, 1.000000},
        {"exp", "i z", 1, 1.000000},
        {"exp", "z + 1", 1, 1.000100},
        {"exp", "z^2", 2, 1.000000},
        {"exp", "3 z^2 + z", 2, 3.000100},
        {"sin", "z", 1, 0.999931},
        {"sin", "2 z", 1, 1.999931},
        {"sin", "-z", 1, 0.999931},
        {"sin", "i z", 1, 0.999931},
        {"sin", "z + 1", 1, 0.999931},
        {"sin", "z^2", 2, 1.000000},
        {"sin", "3 z^2 + z", 2, 3.000071},
        {"cos", "z", 1, 0.999931},
        {"cos", "2 z", 1, 1.999931},
        {"cos", "-z", 1, 0.999931},
        {"cos", "i z", 1, 0.999931},
        {"cos", "z + 1", 1, 0.999931},
        {"cos", "z^2", 2, 1.000000},
        {"cos", "3 z^2 + z", 2, 3.000071},
        {"sinh", "z", 1, 0.999931},
        {"sinh", "2 z", 1, 1.999931},
        {"sinh", "-z", 1, 0.999931},
        {"sinh", "i z", 1, 0.999931},
        {"sinh", "z + 1", 1, 1.000031},
        {"sinh", "z^2", 2, 1.000000},
        {"sinh", "3 z^2 + z", 2, 3.000100},
        {"cosh", "z", 1, 0.999931},
        {"cosh", "2 z", 1, 1.999931},
        {"cosh", "-z", 1, 0.999931},
        {"cosh", "i z", 1, 0.999931},
        {"cosh", "z + 1", 1, 1.000031},
        {"cosh", "z^2", 2, 1.000000},
        {"cosh", "3 z^2 + z", 2, 3.000100},
        {"airy_ai", "z", 1.5, 0.666663},
        {"airy_ai", "2 z", 1.5, 1.885614},
        {"airy_ai", "-z", 1.5, 0.666663},
        {"airy_ai", "i z", 1.5, 0.666663},
        {"airy_ai", "z + 1", 1.5, 0.666613},
        {"airy_ai", "z^2", 3, 0.666667},
        {"airy_ai", "3 z^2 + z", 3, 3.464188},
        {"airy_bi", "z", 1.5, 0.666664},
        {"airy_bi", "2 z", 1.5, 1.885615},
        {"airy_bi", "-z", 1.5, 0.666664},
        {"airy_bi", "i z", 1.5, 0.666664},
        {"airy_bi", "z + 1", 1.5, 0.666764},
        {"airy_bi", "z^2", 3, 0.666667},
        {"airy_bi", "3 z^2 + z", 3, 3.464275},
        {"bessel_j", "z", 1, 0.999448},
        {"bessel_j", "2 z", 1, 1.999413},
        {"bessel_j", "-z", 1, 0.999448},
        {"bessel_j", "i z", 1, 0.999448},
        {"bessel_j", "z + 1", 1, 0.999448},
        {"bessel_j", "z^2", 2, 1.000000},
        {"bessel_j", "3 z^2 + z", 2, 3.000071},
        {"bessel_i", "z", 1, 0.999448},
        {"bessel_i", "2 z", 1, 1.999413},
        {"bessel_i", "-z", 1, 0.999448},
        {"bessel_i", "i z", 1, 0.999448},
        {"bessel_i", "z + 1", 1, 0.999548},
        {"bessel_i", "z^2", 2, 1.000000},
        {"bessel_i", "3 z^2 + z", 2, 3.000100},
        {"erf", "z", 2, 1.000000},
        {"erf", "2 z", 2, 4.000000},
        {"erf", "-z", 2, 1.000000},
        {"erf", "i z", 2, 1.000000},
        {"erf", "z + 1", 2, 1.000000},
        {"erf", "z^2", 4, 1.000000},
        {"erf", "3 z^2 + z", 4, 9.000424},
        {"erfc", "z", 2, 1.000000},
        {"erfc", "2 z", 2, 4.000000},
        {"erfc", "-z", 2, 1.000000},
        {"erfc", "i z", 2, 1.000000},
        {"erfc", "z + 1", 2, 1.000000},
        {"erfc", "z^2", 4, 1.000000},
        {"erfc", "3 z^2 + z", 4, 9.000424},
        {"jacobi_theta", "z", 2, 1.442695},
        {"jacobi_theta", "2 z", 2, 5.770780},
        {"jacobi_theta", "-z", 2, 1.442695},
        {"jacobi_theta", "i z", 2, 1.442695},
        {"jacobi_theta", "z + 1", 2, 1.442695},
        {"jacobi_theta", "z^2", 4, 1.442695},
        {"jacobi_theta", "3 z^2 + z", 4, 12.984867},
    };
}
auto argument(std::string_view name) -> Expr {
    const Expr z = sym("z");
    const std::map<std::string_view, Expr> known{{"z", z}, {"2 z", num(2) * z}, {"-z", num(-1) * z}, {"i z", sym("i") * z}, {"z + 1", z + num(1)}, {"z^2", z * z}, {"3 z^2 + z", num(3) * z * z + z}};
    return known.at(name);
}
auto applied(std::string_view name, const Expr& w) -> Expr {
    if (name == "bessel_j" || name == "bessel_i") {
        return fn(name, {num(name == "bessel_j" ? 2 : 1), w});
    }
    return name == "jacobi_theta" ? fn(name, {num(3), w, num(1, 2)}) : fn(name, {w});
}

}  // namespace

auto main() -> int {
    const Expr z = sym("z");
    return TestSuite("nimblecas.entire_growth")
        .test("measured_types",
              [](TestContext& t) {
                  for (const Measured& m : measured()) {
                      t.expect_that(growth(applied(m.function, argument(m.argument))), [&](const EntireGrowth& g) {
                          const double type = g.type.transform([](const GrowthType& v) { return v.infinite ? -1.0 : eval_complex(v.value, {}).value_or(-1.0).real(); }).value_or(-1.0);
                          // With zeros or an exponential of the whole order the genus is the whole part of the order.
                          return !g.order.infinite && g.order.value.to_double() == m.order && std::abs(type - m.type) < 1e-3 && g.genus == static_cast<std::int64_t>(m.order);
                      }, std::format("{}({})", m.function, m.argument));
                  }
              })
        .test("infinite_type",
              [=](TestContext& t) {
                  for (const std::string_view w : {"z", "2 z", "-z", "i z", "z + 1"}) {
                      t.expect_that(growth(fn("reciprocal_gamma", {argument(w)})), is({r(1), std::nullopt, 1, r(1)}), std::format("1 / gamma({})", w));
                      t.expect_that(growth(fn("riemann_xi", {argument(w)})), is({r(1), std::nullopt, 1, r(1)}), std::format("xi({})", w));
                  }
                  t.expect_that(growth(fn("reciprocal_gamma", {z * z})), is({r(2), std::nullopt, 2, r(2)}), "1 / gamma(z^2)");
                  t.expect_that(growth(fn("riemann_xi", {num(3) * z * z + z})), is({r(2), std::nullopt, 2, r(2)}), "xi(3 z^2 + z)");
                  t.expect_that(growth(power(fn("gamma", {num(3) * z * z + z}), num(-2))), is({r(2), std::nullopt, 2, r(2)}), "gamma(3 z^2 + z)^-2");
                  t.expect_that(growth(fn("exp", {z}) * fn("reciprocal_gamma", {z})), is({r(1), std::nullopt, 1, r(1)}), "exp(z) does not change an infinite type");
              })
        .test("infinite_order",
              [=](TestContext& t) {
                  const Expr e = fn("exp", {z});
                  for (const std::string_view name : {"exp", "sin", "cos", "sinh", "cosh", "airy_ai", "airy_bi", "bessel_j", "bessel_i", "erf", "erfc", "reciprocal_gamma", "riemann_xi", "jacobi_theta"}) {
                      t.expect_that(growth(applied(name, e)), infinite_order, std::format("{}(exp(z))", name));
                  }
                  t.expect_that(growth(fn("exp", {fn("exp", {e})}) * fn("sin", {z}) * z), infinite_order, "exp(exp(exp(z))) sin(z) z");
                  t.expect_error(growth(fn("exp", {e}) * fn("cos", {e})), MathError::not_implemented, "two of infinite order");
                  t.expect_error(growth(fn("sin", {num(1) / z})), MathError::not_implemented, "not entire");
                  t.expect_error(growth(fn("sin", {e + num(1)})), MathError::not_implemented, "a sum inside");
              })
        .test("constants",
              [=](TestContext& t) {
                  for (const Expr& c : {num(5), fn("exp", {num(2)}), sym("a")}) {
                      t.expect_that(growth(c), type_unknown(r(0), 0), c.to_string());
                  }
                  t.expect_error(growth(fn("airy_ai", {num(1)})), MathError::not_implemented, "whether Ai(1) is 0 is not decided");
                  t.expect_error(growth(num(0)), MathError::domain_error, "0");
                  t.expect_error(growth(z - z), MathError::domain_error, "z - z");
                  t.expect_error(growth_of_expr(z, ""), MathError::domain_error, "no variable");
              })
        .test("products",
              [=](TestContext& t) {
                  t.expect_that(growth(z * z * z + num(1)), type_unknown(r(0), 0), "a polynomial: the type is for orders above 0");
                  t.expect_that(growth(power(z, num(5)) * fn("sin", {z})), is({r(1), num(1), 1, r(1)}), "z^5 sin(z)");
                  t.expect_that(growth(power(fn("sin", {num(-2) * z}), num(3))), is({r(1), num(6), 1, r(1)}), "sin(-2 z)^3");
                  t.expect_that(growth(fn("exp", {num(-5) * z * z}) * fn("cos", {z})), is({r(2), num(5), 2, r(1)}), "exp(-5 z^2) cos(z)");
                  t.expect_that(growth(fn("exp", {z * z}) * fn("exp", {z - z * z})), is({r(1), num(1), 1, r(0)}), "leading terms that cancel");
                  const Expr hidden = power(num(2), num(1, 2)) * power(num(3), num(1, 2)) - power(num(6), num(1, 2));
                  t.expect_that(growth(fn("exp", {hidden * z * z + z})), is({r(1), num(1), 1, r(0)}), "sqrt(2) sqrt(3) - sqrt(6) is 0");
                  t.expect_that(growth(power(fn("exp", {z}), num(-3))), is({r(1), num(3), 1, r(0)}), "exp(z)^-3");
                  t.expect_that(growth(fn("sin", {sym("pi") * z})), is({r(1), sym("pi"), 1, r(1)}), "sin(pi z)");
                  t.expect_that(growth(fn("sin", {(num(3) + num(4) * sym("i")) * z})), is({r(1), num(5), 1, r(1)}), "|3 + 4 i| = 5");
                  // The maximum of |sin a| + cos a is sqrt(2): no rule gives that.
                  t.expect_that(growth(fn("exp", {z}) * fn("sin", {z})), type_unknown(r(1), 1), "exp(z) sin(z)");
                  t.expect_that(growth(fn("airy_ai", {z}) * fn("airy_bi", {z})), type_unknown(r(3, 2), 1), "Ai(z) Bi(z)");
                  t.expect_error(growth(fn("sin", {z}) + fn("exp", {z})), MathError::not_implemented, "a sum");
                  t.expect_error(growth(fn("sin", {sym("a") * z})), MathError::not_implemented, "the type has a parameter");
                  t.expect_error(growth(power(fn("sin", {z}), num(-1))), MathError::not_implemented, "1 / sin(z)");
              })
        .test("conditions",
              [=](TestContext& t) {
                  t.expect_error(growth(fn("bessel_j", {num(1, 2), z})), MathError::domain_error, "J of order 1/2 has a branch point");
                  t.expect_error(growth(fn("bessel_j", {z, num(1)})), MathError::not_implemented, "the order is the variable");
                  t.expect_error(growth(fn("bessel_j", {sym("n"), z})), MathError::not_implemented, "a symbol for the order");
                  t.expect_that(growth(fn("bessel_j", {num(-3), z})), is({r(1), num(1), 1, r(1)}), "J of order -3 is -J of order 3");
                  t.expect_error(growth(fn("gamma", {z})), MathError::domain_error, "gamma has poles");
                  t.expect_error(growth(fn("jacobi_theta", {num(3), z, num(2)})), MathError::domain_error, "|q| > 1");
                  t.expect_error(growth(fn("jacobi_theta", {num(3), num(1), z})), MathError::not_implemented, "the nome is the variable");
                  t.expect_error(growth(fn("jacobi_theta", {num(5), z, num(1, 2)})), MathError::not_implemented, "no fifth theta function");
                  t.expect_error(growth(fn("tan", {z})), MathError::not_implemented, "a function that is not known");
                  EntireFactors bare;
                  bare.functions.push_back({EntireFunction::sine, {}, {num(1)}, 1});
                  t.expect_error(growth_of_factors(bare), MathError::domain_error, "a factor with a constant argument");
              })
        .test("factors",
              [=](TestContext& t) {
                  t.expect_that(entire_factors(num(7) * power(z, num(2)) * (z + num(1)) * fn("exp", {z}) * power(fn("sin", {num(2) * z + num(1)}), num(3)), "z"), [](const EntireFactors& f) {
                      const auto are = [](const std::vector<Expr>& a, const std::vector<Expr>& b) { return std::ranges::equal(a, b, same); };
                      return same(f.constant, num(7)) && are(f.polynomial, {num(0), num(0), num(1), num(1)}) && are(f.exponent, {num(0), num(1)}) && f.functions.size() == 1 && f.functions.front().power == 3 &&
                             are(f.functions.front().argument, {num(1), num(2)});
                  }, "7 z^2 (z + 1) exp(z) sin(2 z + 1)^3");
                  t.expect_error(entire_factors(fn("exp", {fn("exp", {z})}), "z"), MathError::not_implemented, "exp(exp(z))");
              })
        .test("coefficients",
              [](TestContext& t) {
                  const auto type = [](const Expr& v, const BigRational& order) {
                      return [=](const EntireGrowth& g) { return g.order == GrowthOrder{false, order} && g.type.transform([&](const GrowthType& s) { return !s.infinite && same(s.value, v); }).value_or(false); };
                  };
                  t.expect_that(growth_from_coefficient_ratio(poly({-2}), poly({1, 1})), type(num(2), r(1)), "exp(-2 z)");
                  t.expect_that(growth_from_coefficient_ratio(poly({-2}), poly({1, 1})), [](const EntireGrowth& g) { return !g.genus && !g.convergence_exponent; }, "whose zeros the ratio does not tell");
                  t.expect_that(growth_from_coefficient_ratio(poly({-1}), poly({2, 6, 4})), type(num(1), r(1, 2)), "cos(sqrt(z))");
                  t.expect_that(growth_from_coefficient_ratio(poly({-1}), poly({2, 6, 4})), [](const EntireGrowth& g) { return g.genus == 0 && g.convergence_exponent == r(1, 2); }, "genus 0");
                  // J of order 0 at 2 sqrt(2 z): the irrational type 2 sqrt(2).
                  t.expect_that(growth_from_coefficient_ratio(poly({-2}), poly({1, 2, 1})), type(num(2) * power(num(2), num(1, 2)), r(1, 2)), "2 sqrt(2)");
                  t.expect_error(growth_from_coefficient_ratio(poly({1, 1}), poly({2, 1})), MathError::domain_error, "a radius of convergence of 1");
                  t.expect_error(growth_from_coefficient_ratio(poly({0}), poly({2, 1})), MathError::domain_error, "0");
              })
        .test("zeros",
              [](TestContext& t) {
                  const auto zeros = [](const BigRational& order, std::int64_t genus) {
                      return [=](const EntireGrowth& g) { return g.order == GrowthOrder{false, order} && g.convergence_exponent == order && g.genus == genus && !g.type; };
                  };
                  t.expect_that(growth_from_zero_power(r(1)), zeros(r(1), 1), "n: the sum of 1/n diverges");
                  t.expect_that(growth_from_zero_power(r(2, 3)), zeros(r(3, 2), 1), "n^(2/3)");
                  t.expect_that(growth_from_zero_power(r(2)), zeros(r(1, 2), 0), "n^2");
                  t.expect_that(growth_from_zero_power(r(1, 2)), zeros(r(2), 2), "sqrt(n)");
                  t.expect_error(growth_from_zero_power(r(0)), MathError::domain_error, "0");
                  t.expect_error(growth_from_zero_power(r(1, 1'000'001)), MathError::not_implemented, "a genus above a million");
              })
        .run();
}
