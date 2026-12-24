// Fuzz tests for nimblecas.g_expectation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.diff;
import nimblecas.expr_operators;
import nimblecas.expr_points;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.g_expectation;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto poly(const std::vector<std::int64_t>& c) -> BigRationalPoly {
    std::vector<BigRational> out;
    std::ranges::transform(c, std::back_inserter(out), [](std::int64_t v) { return BigRational::from_int(v); });
    return BigRationalPoly::from_coeffs(out);
}
auto at(const BigRationalPoly& p, double x) -> double {
    return std::ranges::fold_left(p.coefficients() | std::views::reverse, 0.0,
                                  [&](double sum, const BigRational& c) { return c.to_double() + x * sum; });
}

// Convex, positively homogeneous, monotone, and the maximum over the variances.
auto generator(double a, double b, double lower, double width) -> fuzz::Verdict {
    const VarianceRange v{.lower = lower, .upper = lower + width};
    const auto ga = g_function(a, v);
    if (lower < 0.0 || width < 0.0) {
        return holds(ga == std::unexpected(MathError::domain_error), "bounds");
    }
    const auto gb = g_function(b, v);
    if (!gb) { return "g_function gives an error"; }
    return zip_results(g_function(a + b, v), g_function(3 * a, v)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(first <= *ga + *gb + 1e-12 && std::abs(second - 3 * *ga) < 1e-12 &&
                     std::abs(*ga - 0.5 * std::max(a * v.lower, a * v.upper)) < 1e-13 && (a > b || *ga <= *gb),
                 "sublinear"); })).value_or(fuzz::Verdict{"g_function gives an error"});
}
// The curvature against the signs of the second derivative at many points; q^2 has one sign and q^2 l has two.
auto shapes(const std::vector<std::int64_t>& c, std::int64_t root, std::int64_t sign) -> fuzz::Verdict {
    const auto integral = [](const BigRationalPoly& p) {
        std::vector<BigRational> out{BigRational{}};
        for (const auto& [i, a] : std::views::enumerate(p.coefficients())) {
            out.push_back(a.divide(BigRational::from_int(i + 1)).value_or(BigRational::from_int(-987654321)));
        }
        return BigRationalPoly::from_coeffs(out);
    };
    const auto q = poly(c);
    if (q.is_zero()) {
        return holds(curvature(q) == Curvature::linear, "0");
    }
    const auto square = q.multiply(q).scale(BigRational::from_int(sign));
    const auto one_sign = curvature(integral(integral(square)));
    const auto two_signs = curvature(integral(integral(square.multiply(poly({-root, 1})))));
    if (one_sign != (sign > 0 ? Curvature::convex : Curvature::concave) || two_signs != Curvature::mixed) {
        return "a square";
    }
    const auto shape = curvature(q);
    if (!shape) { return "curvature gives an error"; }
    const auto second = q.derivative().derivative();
    for (double x = -20.0; x <= 20.0; x += 0.25) {
        const double d = at(second, x);
        if ((*shape == Curvature::convex && d < 0.0) || (*shape == Curvature::concave && d > 0.0) || (*shape == Curvature::linear && d != 0.0)) {
            return "a sign";
        }
    }
    return fuzz::pass();
}
auto means(const std::vector<std::int64_t>& c, std::int64_t lower, std::int64_t width) -> fuzz::Verdict {
    const auto p = poly(c);
    const auto lo = BigRational::from_int(lower);
    const auto hi = BigRational::from_int(lower + width);
    const auto upper_mean = g_normal_mean(p, lo, hi);
    const auto lower_mean = g_normal_mean(p.negate(), lo, hi).transform([](const BigRational& m) { return m.negate(); });
    if (!upper_mean) {
        return holds(width > 0 && curvature(p) == Curvature::mixed && !lower_mean, "refused");
    }
    // The bounds enclose the mean for each variance between them.
    for (std::int64_t v = lower; v <= lower + width; ++v) {
        const auto classical = g_normal_mean(p, BigRational::from_int(v), BigRational::from_int(v));
        if (!classical) { return "g_normal_mean gives an error"; }
        if (*upper_mean < *classical || *classical < *lower_mean) {
            return "a mean outside the bounds";
        }
    }
    // And they are the solution of the G-heat equation.
    if (p.degree() > 4) {
        return fuzz::pass();
    }
    const auto u = solve_g_heat([&](double x) { return at(p, x); }, {.lower = static_cast<double>(lower), .upper = static_cast<double>(lower + width)}, 1.0, 0.0, {.points = 61});
    if (!u) { return "solve_g_heat gives an error"; }
    return holds(std::abs(u->value - upper_mean->to_double()) < 1e-3 * (1.0 + std::abs(upper_mean->to_double())) + u->difference, std::format("{} for {}", u->value, upper_mean->to_double()));
}
// The tail is self-similar and is carried on by the equation.
auto tails(double c, double lower, double width) -> fuzz::Verdict {
    const VarianceRange v{.lower = lower, .upper = lower + width};
    const auto here = g_normal_tail(c, v);
    const auto other = g_normal_tail(-c, v);
    if (!here || !other) { return "g_normal_tail gives an error"; }
    if (here->smallest > here->largest || here->largest > 1.0 || here->smallest < 0.0 || std::abs(here->smallest + other->largest - 1.0) > 1e-14) {
        return "the bounds";
    }
    // P(x + X > 0) at time 1 is u(1, x); continued by the equation to the time 2 it is P(X > -x / sqrt 2).
    const auto later = solve_g_heat([&](double x) { return g_normal_tail(-x, v).transform([](const auto& tail) { return tail.largest; }).value_or(std::nan("")); }, v, 1.0, c, {.points = 121});
    if (!later) { return "solve_g_heat gives an error"; }
    const auto g_normal_tail_result = g_normal_tail(-c / std::numbers::sqrt2, v);
    if (!g_normal_tail_result) { return "g_normal_tail gives an error"; }
    const double want = g_normal_tail_result->largest;
    return holds(std::abs(later->value - want) < 1e-3 + later->difference, std::format("{} +- {} for {}", later->value, later->difference, want));
}
auto formula(const Expr& f) -> fuzz::Verdict {
    const auto d = g_ito_formula(f, "x", "y");
    // Some have no derivative, or none with a value at a real point, as (-3)^x.
    const auto has_value = [](const Expr& e) { return testing::same_values(e, e); };
    if (!d || !has_value(d->noise) || !has_value(d->time) || !has_value(d->variation)) {
        return fuzz::pass();
    }
    return zip_results(differentiate(f, "y"), differentiate(f, "x"), differentiate(f, "y").and_then([&](const auto& value) { return differentiate(value, "y"); })).transform(unpacked([&](const auto& first, const auto& second, const auto& third) -> fuzz::Verdict { return holds(testing::same_values(d->noise, first) && testing::same_values(d->time, second) &&
                     testing::same_values(Expr::integer(2) * d->variation, third, 1.0, 1e-6) && !g_ito_formula(f, "x", "x"),
                 "the derivatives"); })).value_or(fuzz::Verdict{"differentiate gives an error"});
}

}  // namespace

auto main() -> int {
    const auto c = fuzz::vectors_of(fuzz::integers(-3, 3), 0, 7);
    return fuzz::Suite("fuzz: nimblecas.g_expectation", 60)
        .function("g_function", generator, fuzz::reals(-5, 5), fuzz::reals(-5, 5), fuzz::reals(-0.3, 3), fuzz::reals(-0.3, 3))
        .function("curvature", shapes, fuzz::vectors_of(fuzz::integers(-3, 3), 0, 5), fuzz::integers(-3, 3), fuzz::one_of(std::vector<std::int64_t>{-1, 1}))
        .function("g_normal_mean", means, c, fuzz::integers(0, 2), fuzz::integers(0, 3))
        .function("solve_g_heat", means, c, fuzz::integers(0, 2), fuzz::integers(0, 3))
        .function("g_normal_tail", tails, fuzz::reals(-3, 3), fuzz::reals(0.2, 2), fuzz::reals(0, 3))
        .function("g_ito_formula", formula, fuzz::expressions(3))
        .run();
}
