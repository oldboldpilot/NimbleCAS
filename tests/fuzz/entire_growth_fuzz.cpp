// Fuzz tests for nimblecas.entire_growth (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Random products of a polynomial, exp(Q) and functions of polynomials are measured: log M(r) on the circle r = 10^10, from formulas for log |g| that
// hold there. The order and the type have to agree with that, and a missing type is allowed only for several factors of the largest order.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.symbolic;
import nimblecas.expr_operators;
import nimblecas.complex_expressions;
import nimblecas.tensor_algebra;
import nimblecas.fuzz;
import nimblecas.entire_growth;

using namespace nimblecas;

namespace {

using C = std::complex<double>;
auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto r(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }
auto z() -> Expr { return Expr::symbol("z"); }

struct Gaussian {
    std::int64_t re = 0;
    std::int64_t im = 0;
};
auto expression(const std::vector<Gaussian>& c) -> Expr {
    Expr out = Expr::integer(0);
    std::int64_t k = 0;
    for (const Gaussian& a : c) {
        out = out + (Expr::integer(a.re) + Expr::integer(a.im) * Expr::symbol("i")) * Expr::power(z(), Expr::integer(k++));
    }
    return out;
}
auto value(const std::vector<Gaussian>& c, C x) -> C {
    return std::ranges::fold_left(c | std::views::reverse, C{}, [&](C sum, const Gaussian& a) { return sum * x + C{static_cast<double>(a.re), static_cast<double>(a.im)}; });
}

// log |g(w)| for a large |w|, up to terms that are small beside |w|^order.
struct Kind {
    std::string_view name;
    double order;
    std::function<double(C)> log_modulus;
};
auto kinds() -> const std::vector<Kind>& {
    static const std::vector<Kind> all{
        {"sin", 1.0, [](C w) { return std::abs(w.imag()); }},
        {"cosh", 1.0, [](C w) { return std::abs(w.real()); }},
        {"bessel_j", 1.0, [](C w) { return std::abs(w.imag()); }},
        // Ai(w) = exp(-2/3 w^(3/2)) times a power, but on the negative axis, where it is small.
        {"airy_ai", 1.5, [](C w) { return -2.0 / 3.0 * std::pow(w, 1.5).real(); }},
        // erf(w) is 1 or -1 where Re w^2 > 0, and exp(-w^2) times a power elsewhere.
        {"erf", 2.0, [](C w) { return std::max(0.0, -(w * w).real()); }}};
    return all;
}
struct Factor {
    std::size_t kind = 0;
    std::vector<Gaussian> argument;
    std::int64_t power = 1;
};
struct Case {
    std::vector<Gaussian> polynomial;
    std::vector<Gaussian> exponent;
    std::vector<Factor> factors;
    [[nodiscard]] auto formula() const -> Expr {
        Expr f = expression(polynomial) * Expr::apply("exp", {expression(exponent)});
        for (const Factor& g : factors) {
            const std::string name{kinds().at(g.kind).name};
            std::vector<Expr> args{expression(g.argument)};
            if (name == "bessel_j") {
                args.insert(args.begin(), Expr::integer(g.power));
            }
            f = f * Expr::power(Expr::apply(name, std::move(args)), Expr::integer(g.power));
        }
        return f;
    }
    [[nodiscard]] auto to_string() const -> std::string { return formula().to_string(); }
};
auto cases() -> fuzz::Domain<Case> {
    return {.draw = [](fuzz::Source& s) {
        const auto polynomial = [&](std::size_t degree) {
            std::vector<Gaussian> out(degree + 1);
            for (Gaussian& a : out) {
                a.re = static_cast<std::int64_t>(s.below(7)) - 3;
                a.im = static_cast<std::int64_t>(s.below(3)) - 1;
            }
            if (out.back().re == 0 && out.back().im == 0) {
                out.back().re = 1;
            }
            return out;
        };
        Case c;
        c.polynomial = polynomial(static_cast<std::size_t>(s.below(3)));
        c.exponent = polynomial(static_cast<std::size_t>(s.below(4)));
        const std::uint64_t count = s.below(3);
        for (std::uint64_t k = 0; k < count; ++k) {
            Factor f;
            f.kind = static_cast<std::size_t>(s.below(kinds().size()));
            f.argument = polynomial(static_cast<std::size_t>(s.below(2)) + 1);
            f.power = static_cast<std::int64_t>(s.below(3)) + 1;
            c.factors.push_back(std::move(f));
        }
        return c;
    }};
}

auto measured(const Case& c) -> fuzz::Verdict {
    const auto growth = growth_of_expr(c.formula(), "z");
    if (growth != std::unexpected(MathError::not_implemented) && !growth) {
        return "an error for an entire function";
    }
    // The same by way of the factors.
    const auto again = entire_factors(c.formula(), "z").and_then([](const EntireFactors& f) { return growth_of_factors(f); });
    if (zip_results(growth, again).transform([](const auto& p) { return std::get<0>(p).order == std::get<1>(p).order && std::get<0>(p).genus == std::get<1>(p).genus; }).value_or(!growth.has_value() && !again.has_value()) != true) {
        return "the growth of the factors";
    }
    return growth.transform([&](const EntireGrowth& g) -> fuzz::Verdict {
        const double exponential = static_cast<double>(c.exponent.size()) - 1.0;
        double order = exponential;
        double zeros = 0.0;
        for (const Factor& f : c.factors) {
            zeros = std::max(zeros, kinds().at(f.kind).order * (static_cast<double>(f.argument.size()) - 1.0));
        }
        order = std::max(order, zeros);
        if (g.order.infinite || g.order.value.to_double() != order) {
            return "the order";
        }
        if (!g.convergence_exponent || g.convergence_exponent->to_double() != zeros || g.genus != static_cast<std::int64_t>(std::max(exponential, std::floor(zeros)))) {
            return "the zeros or the genus";
        }
        // Constants alone are of order 0, without a type.
        const auto leading = std::ranges::count_if(c.factors, [&](const Factor& f) { return kinds().at(f.kind).order * (static_cast<double>(f.argument.size()) - 1.0) == order; }) + (exponential > 0.0 && exponential == order ? 1 : 0);
        if (g.type.has_value() != (leading == 1 && order > 0.0)) {
            return "when there is a type";
        }
        // An Airy function under a square leaves terms of the relative size r^(-1/2).
        const double radius = 1e10;
        double largest = -std::numeric_limits<double>::infinity();
        for (int k = 0; k < 2000; ++k) {
            const C x = std::polar(radius, 2.0 * std::numbers::pi * k / 2000.0);
            double sum = value(c.exponent, x).real();
            for (const Factor& f : c.factors) {
                sum += static_cast<double>(f.power) * kinds().at(f.kind).log_modulus(value(f.argument, x));
            }
            largest = std::max(largest, sum);
        }
        return holds(!g.type || g.type.transform([&](const GrowthType& t) {
            const double type = eval_complex(t.value, {}).value_or(-1.0).real();
            return !t.infinite && std::abs(type - largest / std::pow(radius, order)) < 1e-3 * (1.0 + type);
        }).value_or(false), "the type is not what is measured");
    }).value_or(fuzz::skip());
}

// The binomial numbers of (n + 1)^s: c_n = K^n / n!^s, whose maximum term is measured.
auto ratios(std::int64_t s, std::int64_t k) -> fuzz::Verdict {
    if (k == 0) {
        return holds(growth_from_coefficient_ratio(BigRationalPoly::zero(), BigRationalPoly::constant(r(1))) == std::unexpected(MathError::domain_error), "the ratio 0");
    }
    std::vector<BigRational> c;
    BigRational binomial = r(1);
    for (std::int64_t j = 0; j <= s; ++j) {
        c.push_back(binomial);
        binomial = binomial.multiply(r(s - j, j + 1));
    }
    return growth_from_coefficient_ratio(BigRationalPoly::constant(r(k)), BigRationalPoly::from_coeffs(c)).transform([&](const EntireGrowth& g) -> fuzz::Verdict {
        const double order = 1.0 / static_cast<double>(s);
        // log M(x) is the logarithm of the largest term up to one of the size of log x; at x = y^s the term is n (log |K| + s log y) - s log n!.
        const double y = 1e7;
        const double n = std::floor(y * std::pow(std::abs(static_cast<double>(k)), order));
        const double term = n * (std::log(std::abs(static_cast<double>(k))) + static_cast<double>(s) * std::log(y)) - static_cast<double>(s) * std::lgamma(n + 1.0);
        const double type = g.type.transform([](const GrowthType& t) { return eval_complex(t.value, {}).value_or(-1.0).real(); }).value_or(-1.0);
        return holds(g.order == GrowthOrder{false, r(1, s)} && std::abs(type - term / y) < 1e-5 * type, "the largest term");
    }).value_or(fuzz::Verdict{"an error"});
}

auto zeros(std::int64_t n, std::int64_t d) -> fuzz::Verdict {
    return growth_from_zero_power(r(n, d)).transform([&](const EntireGrowth& g) {
        // The least p with (p + 1) n / d > 1.
        const std::int64_t p = g.genus.value_or(-1);
        return holds(g.order == GrowthOrder{false, r(d, n)} && g.convergence_exponent == r(d, n) && !g.type && p >= 0 && (p + 1) * n > d && p * n <= d, "the genus");
    }).value_or(fuzz::Verdict{"an error"});
}

auto factors(const Case& c) -> fuzz::Verdict {
    const auto parts = entire_factors(c.formula(), "z");
    if (!parts) {
        return holds(parts.transform([](const EntireFactors&) { return true; }) == std::unexpected(MathError::not_implemented), "an error for an entire function");
    }
    return parts.transform([&](const EntireFactors& f) {
        const auto sum = [](const std::vector<Expr>& a, C x) {
            return std::ranges::fold_left(a | std::views::reverse, C{}, [&](C v, const Expr& e) { return v * x + eval_complex(e, {}).value_or(C{std::numeric_limits<double>::quiet_NaN(), 0.0}); });
        };
        const C x{0.7, -0.4};
        // exp(Q) may have taken a constant into the other factors.
        const C left = eval_complex(f.constant, {}).value_or(C{}) * sum(f.polynomial, x) * std::exp(sum(f.exponent, x));
        const C right = value(c.polynomial, x) * std::exp(value(c.exponent, x));
        const auto powers = std::ranges::fold_left(f.functions, std::int64_t{0}, [](std::int64_t v, const EntireFactor& g) { return v + g.power; });
        const auto wanted = std::ranges::fold_left(c.factors, std::int64_t{0}, [](std::int64_t v, const Factor& g) { return v + g.power; });
        return holds(std::abs(left - right) <= 1e-9 * (1.0 + std::abs(right)) && powers == wanted, "the factors");
    }).value_or(fuzz::pass());
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.entire_growth", 100)
        .law("growth_of_expr", measured, cases())
        .law("growth_of_factors", measured, cases())
        .law("entire_factors", factors, cases())
        .law("growth_from_coefficient_ratio", ratios, fuzz::integers(1, 5), fuzz::integers(-9, 9))
        .law("growth_from_zero_power", zeros, fuzz::integers(1, 30), fuzz::integers(1, 90))
        .run();
}
