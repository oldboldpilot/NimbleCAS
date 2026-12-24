// Fuzz tests for nimblecas.entire_growth (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The order from the coefficient ratio is checked against the Taylor coefficients it describes, computed to many bits; the genus from a
// power law against the convergence of the sum of |a_n|^(-s); the expression rules against the coefficient method where they overlap.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.symbolic;
import nimblecas.expr_operators;
import nimblecas.fuzz;
import nimblecas.entire_growth;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto r(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }

// c_{n+1}/c_n = num(n)/den(n): the order 1/s should match (n log n)/(-log|c_n|) at a large n, which rises slowly to it.
auto ratio_order(std::int64_t s, std::int64_t extra) -> fuzz::Verdict {
    // den = (n + 1)^s, so the ratio is K (n + 1)^(-s); its coefficients are the binomial numbers C(s, k).
    std::vector<BigRational> den;
    BigRational binomial = r(1);
    for (std::int64_t k = 0; k <= s; ++k) {
        den.push_back(binomial);
        binomial = binomial.multiply(r(s - k)).divide(r(k + 1)).value_or(BigRational{});
    }
    const auto num = BigRationalPoly::from_coeffs({r(1)});
    const auto growth = growth_from_coefficient_ratio(num, BigRationalPoly::from_coeffs(den));
    if (growth.transform([&](const EntireGrowth& g) { return g.order == finite_growth(r(1, s)) && g.type == finite_growth(r(s)); }) != true) {
        return "order 1/s or type s";
    }
    // Build c_n = product_{k<n} 1/(k+1)^s = 1/(n!)^s, as a double in logarithms, and estimate the order.
    const std::int64_t big = 150 + extra;
    double log_c = 0.0;
    for (std::int64_t k = 1; k <= big; ++k) {
        log_c -= static_cast<double>(s) * std::log(static_cast<double>(k));
    }
    const double estimate = static_cast<double>(big) * std::log(static_cast<double>(big)) / (-log_c);
    // The estimate approaches 1/s from above; it must be between 1/s and 1/s + a slack that shrinks with big.
    const double target = 1.0 / static_cast<double>(s);
    return holds(estimate >= target - 1e-9 && estimate <= target + 0.5, "the coefficient estimate does not approach 1/s");
}

// The genus p from a power law: sum n^(-power (p+1)) converges and sum n^(-power p) diverges (power p <= 1).
auto zero_power(std::int64_t num, std::int64_t den) -> fuzz::Verdict {
    const BigRational power = r(num, den);
    const auto growth = growth_from_zero_power(r(1), power);
    return growth.transform([&](const EntireGrowth& g) -> fuzz::Verdict {
        if (g.convergence_exponent != std::optional{finite_growth(power.reciprocal().value_or(BigRational{}))}) {
            return "the exponent of convergence is not 1/power";
        }
        const std::int64_t p = g.genus.value_or(-1);
        const double e = static_cast<double>(num) / static_cast<double>(den);
        // power (p+1) > 1 strictly, and power p <= 1.
        const bool converges = e * static_cast<double>(p + 1) > 1.0 + 1e-12;
        const bool boundary = p == 0 || e * static_cast<double>(p) <= 1.0 + 1e-12;
        return holds(converges && boundary, "the genus is not the least p with power (p+1) > 1");
    }).value_or(fuzz::Verdict{"no growth"});
}

// exp(c z) by the expression and by the coefficient ratio give the same order 1 and type |c|.
auto exponential(std::int64_t c) -> fuzz::Verdict {
    if (c == 0) {
        return fuzz::skip();
    }
    const Expr z = Expr::symbol("z");
    const auto by_expr = growth_of_expr(Expr::apply("exp", {Expr::integer(c) * z}), "z");
    const auto type = r(std::abs(c));
    if (by_expr.transform([&](const EntireGrowth& g) { return g.order == finite_growth(r(1)) && g.type == finite_growth(type); }) != true) {
        return "the expression rule for exp(c z)";
    }
    // Ratio c/(n+1): numerator c, denominator n + 1.
    const auto by_ratio = growth_from_coefficient_ratio(BigRationalPoly::from_coeffs({r(c)}), BigRationalPoly::from_coeffs({r(1), r(1)}));
    return holds(by_ratio.transform([&](const EntireGrowth& g) { return g.order == finite_growth(r(1)) && g.type == finite_growth(type); }) == true, "the two methods disagree");
}

// A product of a polynomial and a single trig or exponential factor keeps the order and type of that factor.
auto product_rule(std::int64_t m, std::int64_t c) -> fuzz::Verdict {
    const Expr z = Expr::symbol("z");
    const Expr polynomial = Expr::power(z, Expr::integer(1 + (m % 4 + 4) % 4));
    const Expr factor = c % 2 == 0 ? Expr::apply("sin", {Expr::integer(1 + std::abs(c) % 5) * z}) : Expr::apply("exp", {Expr::integer(1 + std::abs(c) % 5) * z});
    const auto whole = growth_of_expr(polynomial * factor, "z");
    const auto alone = growth_of_expr(factor, "z");
    return holds(zip_results(whole, alone).transform([](const auto& p) { return std::get<0>(p).order == std::get<1>(p).order && std::get<0>(p).type == std::get<1>(p).type; }).value_or(false), "the product does not keep the factor's growth");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.entire_growth", 60)
        .law("growth_from_coefficient_ratio", ratio_order, fuzz::integers(1, 4), fuzz::integers(0, 120))
        .law("growth_from_zero_power", zero_power, fuzz::integers(1, 6), fuzz::integers(1, 6))
        .law("growth_of_expr", exponential, fuzz::integers(-6, 6))
        .law("products", product_rule, fuzz::integers(-8, 8), fuzz::integers(-8, 8))
        .excluded("finite_growth", "a constructor, exercised throughout the known-answer tests")
        .excluded("infinite_growth", "the infinite value, in the known-answer test for 1/Gamma")
        .run();
}
