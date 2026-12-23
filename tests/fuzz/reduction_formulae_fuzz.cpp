// Fuzz tests for nimblecas.reduction_formulae (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.expr_operators;
import nimblecas.quadrature;
import nimblecas.fuzz;
import nimblecas.reduction_formulae;

using namespace nimblecas;

namespace {

using fuzz::Verdict;

const Expr kX = Expr::symbol("x");
auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto family(std::int64_t k) -> ReductionFamily { return static_cast<ReductionFamily>(k); }

auto close(double a, double b, double scale) -> bool { return std::abs(a - b) <= 1e-7 * (1.0 + std::abs(a) + std::abs(b) + scale); }

// The derivative of the boundary and the rest make the integrand.
auto step_law(std::int64_t kind, std::int64_t n, std::int64_t a, std::int64_t power, double x) -> Verdict {
    const bool quadratic = family(kind) == ReductionFamily::reciprocal_quadratic;
    const ReducibleIntegral integral{.family = family(kind), .order = num(n), .argument = quadratic ? num(a) : num(a) * kX + num(1), .power = num(power)};
    const auto step = reduction_step(integral, "x");
    if (!step) {
        return step == std::unexpected(MathError::division_by_zero) ? fuzz::skip() : Verdict{"refused"};
    }
    const auto slope = differentiate(step->boundary, "x").and_then([&](const Expr& e) { return eval_double(e, "x", x); });
    const auto rest = eval_double(reducible_integrand(step->rest, "x"), "x", x);
    const auto factor = eval_double(step->factor, "x", x);
    const auto want = eval_double(reducible_integrand(integral, "x"), "x", x);
    if (!slope || !rest || !factor || !want || std::abs(*slope) > 1e6) {
        return fuzz::skip();
    }
    return close(*slope + *factor * *rest, *want, std::abs(*slope)) ? fuzz::pass() : Verdict{"not the integrand"};
}

auto inverts(const Expr& f, double x) -> Verdict {
    const auto antiderivative = integrate_by_reduction(f, "x");
    if (!antiderivative) {
        return antiderivative == std::unexpected(MathError::overflow) ? fuzz::skip() : Verdict{"refused: " + f.to_string()};
    }
    const auto slope = differentiate(*antiderivative, "x").and_then([&](const Expr& e) { return eval_double(e, "x", x); });
    const auto want = eval_double(f, "x", x);
    if (!slope || !want || std::abs(*want) > 1e6) {
        return fuzz::skip();
    }
    // The terms of high powers cancel; their size is not known here, so only moderate ones are drawn.
    return close(*slope, *want, 0.0) ? fuzz::pass() : Verdict{std::format("{}: {} is not {}", f.to_string(), *slope, *want)};
}
auto circular(std::int64_t m, std::int64_t n, std::int64_t a, double x) -> Verdict {
    const Expr u = num(a) * kX + num(1);
    return inverts(Expr::power(Expr::apply("sin", {u}), num(m)) * Expr::power(Expr::apply("cos", {u}), num(n)), x);
}
auto waves(std::int64_t n, std::int64_t a, std::int64_t b, std::int64_t kind, double x) -> Verdict {
    Expr f = Expr::power(kX, num(n)) * Expr::apply("exp", {num(a) * kX});
    if (kind != 0) {
        f = f * Expr::apply(kind == 1 ? "sin" : "cos", {num(b) * kX + num(2)});
    }
    return a == 0 && kind == 0 ? fuzz::skip() : inverts(f, x);
}
auto logarithms(std::int64_t m, std::int64_t n, std::int64_t c, double x) -> Verdict {
    const Expr power = Expr::power(kX, *Expr::rational(m, 2)) * Expr::power(Expr::apply("ln", {kX}), num(n));
    return inverts(num(3) * power + Expr::power(kX * kX + num(c), num(-1 - n)), x);
}
auto wallis_law(std::int64_t m, std::int64_t n) -> Verdict {
    const auto exact = wallis_integral(static_cast<std::size_t>(m), static_cast<std::size_t>(n)).and_then([](const Expr& e) { return eval_double(e, "x", 0.0); });
    const auto numeric = integrate_adaptive([&](double x) { return std::pow(std::sin(x), static_cast<double>(m)) * std::pow(std::cos(x), static_cast<double>(n)); }, 0.0, std::numbers::pi / 2);
    return exact && numeric && std::abs(*exact - numeric->value) < 1e-10 ? fuzz::pass() : Verdict{"not the integral"};
}

}  // namespace

auto main() -> int {
    const auto slopes = fuzz::integers(1, 3);
    const auto places = fuzz::reals(0.4, 2.0);
    return fuzz::Suite("reduction_formulae", 200)
        .function("reduction_step", step_law, fuzz::integers(0, 14), fuzz::integers(-5, 7), slopes, fuzz::integers(-3, 3), places)
        .function("integrate_by_reduction", circular, fuzz::integers(-6, 7), fuzz::integers(-6, 7), slopes, places)
        .law("integrate_by_reduction, waves", waves, fuzz::integers(0, 4), fuzz::integers(-2, 2), slopes, fuzz::integers(0, 2), places)
        .law("integrate_by_reduction, logarithms", logarithms, fuzz::integers(-5, 6), fuzz::integers(0, 5), slopes, places)
        .function("wallis_integral", wallis_law, fuzz::integers(0, 20), fuzz::integers(0, 20))
        .function("reducible_integrand", [](std::int64_t k, std::int64_t n, double x) {
            return eval_double(reducible_integrand({.family = family(k), .order = num(n), .argument = kX}, "x"), "x", x); }, fuzz::integers(0, 13), fuzz::integers(-3, 5), places)
        .run();
}
