// Fuzz tests for nimblecas.risch (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The central law is the module's own promise: whenever risch_integrate returns an antiderivative F,
// differentiate(F) equals the integrand (checked here independently with nimblecas.diff and the zero
// test). solve_rde's output satisfies its differential equation. integral_class agrees with what
// integrate produced. Integrands come both from random expression trees (nimblecas.fuzz_exact) and
// from the structured families the module targets (p(x) e^{q(x)}, the special-function forms).

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.diff;
import nimblecas.simplify;
import nimblecas.expr_operators;
import nimblecas.risch;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;

using namespace nimblecas;

namespace {

using Codes = std::vector<std::int64_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

// The derivative of F equals f (identically). True when verified, false otherwise.
auto differentiates_to(const Expr& candidate, const Expr& f) -> bool {
    return differentiate(candidate, "x")
        .transform([&](const Expr& slope) { return vanishes(Expr::sum({slope, Expr::product({Expr::integer(-1), f})})); })
        .value_or(false);
}

// Whenever integrate returns, its result differentiates back to the integrand; its class is never
// `nonelementary` or `unknown` at the same time it produced a value.
auto law_integrate(const Expr& f) -> fuzz::Verdict {
    const auto got = risch_integrate(f, "x");
    if (!got) {
        return fuzz::skip();  // outside the supported classes; nothing is claimed
    }
    if (!differentiates_to(got->value, f)) {
        return "the derivative is not the integrand";
    }
    const auto kind = integral_class(f, "x").value_or(IntegralKind::unknown);
    return holds(kind == IntegralKind::elementary || kind == IntegralKind::special_function, "class disagrees with the value");
}

// x^a + c x^b, a polynomial times an exponential of a polynomial, drawn so the exponential case fires.
auto exp_integrand(const Codes& codes, std::int64_t degree) -> Expr {
    const Expr x = Expr::symbol("x");
    std::vector<Expr> terms;
    std::size_t i = 0;
    for (const std::int64_t c : codes | std::views::take(4)) {
        if (c % 5 - 2 != 0) {
            terms.push_back(Expr::product({Expr::integer(c % 5 - 2), Expr::power(x, Expr::integer(static_cast<std::int64_t>(i)))}));
        }
        ++i;
    }
    const Expr p = terms.empty() ? Expr::integer(1) : Expr::sum(std::move(terms));
    // q of the chosen degree (1, 2 or 3) with small integer coefficients.
    std::vector<Expr> q;
    q.push_back(Expr::product({Expr::integer(1 + (codes.empty() ? 0 : codes.front() % 3)), Expr::power(x, Expr::integer(degree))}));
    q.push_back(x);
    return Expr::product({p, Expr::apply("exp", {Expr::sum(std::move(q))})});
}
auto law_exponential(const Codes& codes, std::int64_t pick) -> fuzz::Verdict {
    const std::int64_t degree = 1 + (pick % 3 + 3) % 3;  // 1, 2 or 3
    const Expr f = exp_integrand(codes, degree);
    const auto got = risch_integrate(f, "x");
    const auto kind = integral_class(f, "x").value_or(IntegralKind::unknown);
    const bool integrable = got.has_value();
    // A polynomial times e^{q} with q of degree 1 or 2 ALWAYS has an antiderivative here (elementary, or an
    // error function for the quadratic): refusing is a defect. A cubic q may be genuinely non-elementary.
    if (degree <= 2 && !integrable) {
        return "a degree <= 2 exponential was refused";
    }
    if (integrable) {
        return holds(differentiates_to(got->value, f) && (kind == IntegralKind::elementary || kind == IntegralKind::special_function), "e^q value");
    }
    return holds(kind == IntegralKind::nonelementary || kind == IntegralKind::unknown, "e^q class");
}

// solve_rde's output y satisfies y' + c y = p, for polynomial c and p.
auto law_rde(const Codes& c_codes, const Codes& p_codes) -> fuzz::Verdict {
    const Expr x = Expr::symbol("x");
    const auto poly = [&](const Codes& codes) {
        std::vector<Expr> terms;
        std::size_t i = 0;
        for (const std::int64_t v : codes | std::views::take(3)) {
            if (v % 5 - 2 != 0) {
                terms.push_back(Expr::product({Expr::integer(v % 5 - 2), Expr::power(x, Expr::integer(static_cast<std::int64_t>(i)))}));
            }
            ++i;
        }
        return terms.empty() ? Expr::integer(0) : Expr::sum(std::move(terms));
    };
    const Expr c = poly(c_codes);
    const Expr p = poly(p_codes);
    const auto y = solve_rde(c, p, "x");
    if (!y) {
        return fuzz::skip();  // no polynomial solution; nothing to verify
    }
    return differentiate(*y, "x")
        .transform([&](const Expr& dy) { return vanishes(Expr::sum({dy, Expr::product({c, *y}), Expr::product({Expr::integer(-1), p})})); })
        .transform([](bool ok) -> fuzz::Verdict { return ok ? fuzz::pass() : fuzz::Verdict{"y' + c y != p"}; })
        .value_or(fuzz::Verdict{"differentiation failed"});
}

// A random rational function num(x)/den(x) with small integer coefficients; integrate and, if a
// value comes back, check it differentiates to the integrand (exercises the real logarithmic part).
auto law_rational(const Codes& num_codes, const Codes& den_codes) -> fuzz::Verdict {
    const Expr x = Expr::symbol("x");
    const auto poly = [&](const Codes& codes, std::size_t most) {
        std::vector<Expr> terms;
        std::size_t i = 0;
        for (const std::int64_t v : codes | std::views::take(most)) {
            if (v % 5 - 2 != 0) {
                terms.push_back(Expr::product({Expr::integer(v % 5 - 2), Expr::power(x, Expr::integer(static_cast<std::int64_t>(i)))}));
            }
            ++i;
        }
        return terms.empty() ? Expr::integer(0) : Expr::sum(std::move(terms));
    };
    const Expr den = poly(den_codes, 4);
    if (den == Expr::integer(0)) {
        return fuzz::skip();  // a zero denominator is not a rational function
    }
    const Expr f = Expr::product({poly(num_codes, 3), Expr::power(den, Expr::integer(-1))});
    const auto got = risch_integrate(f, "x");
    if (!got) {
        return fuzz::skip();  // a residue field beyond the real rendering (degree >= 3)
    }
    return holds(differentiates_to(got->value, f), "the derivative is not the integrand");
}

// num(x) / (a + b x + c x^2): a denominator of degree <= 2 has residue fields of degree <= 2, so the
// real logarithmic part ALWAYS renders -- a refusal here is a defect, and a wrong rendering is caught
// because it must differentiate back. This positive invariant is what detects a Rioboo/sqrt mistake.
auto law_rational_quadratic(const Codes& num_codes, std::int64_t a, std::int64_t b, std::int64_t c) -> fuzz::Verdict {
    const Expr x = Expr::symbol("x");
    const Expr den = Expr::sum({Expr::integer(a), Expr::product({Expr::integer(b), x}),
                                Expr::product({Expr::integer(c), Expr::power(x, Expr::integer(2))})});
    if (a == 0 && b == 0 && c == 0) {
        return fuzz::skip();  // a zero denominator is not a rational function
    }
    std::vector<Expr> terms;
    std::size_t i = 0;
    for (const std::int64_t v : num_codes | std::views::take(4)) {
        if (v % 5 - 2 != 0) {
            terms.push_back(Expr::product({Expr::integer(v % 5 - 2), Expr::power(x, Expr::integer(static_cast<std::int64_t>(i)))}));
        }
        ++i;
    }
    const Expr num = terms.empty() ? Expr::integer(1) : Expr::sum(std::move(terms));
    const Expr f = Expr::product({num, Expr::power(den, Expr::integer(-1))});
    const auto got = risch_integrate(f, "x");
    if (!got) {
        return "a rational function with a quadratic denominator was refused";
    }
    return holds(differentiates_to(got->value, f), "the derivative is not the integrand");
}

// int P(x) * (x^2 + c)^(half/2) dx with half = +-1 and c any small integer: the radicand has a > 0, so
// the real logarithm form always applies -- a refusal is a defect, a wrong rendering fails to
// differentiate back. This exercises the Euler square-root-of-a-quadratic path.
auto law_algebraic(const Codes& num_codes, std::int64_t c, std::int64_t pick) -> fuzz::Verdict {
    const Expr x = Expr::symbol("x");
    const Expr q = Expr::sum({Expr::power(x, Expr::integer(2)), Expr::integer(c)});  // x^2 + c, leading a = 1 > 0
    std::vector<Expr> terms;
    std::size_t i = 0;
    for (const std::int64_t v : num_codes | std::views::take(3)) {
        if (v % 5 - 2 != 0) {
            terms.push_back(Expr::product({Expr::integer(v % 5 - 2), Expr::power(x, Expr::integer(static_cast<std::int64_t>(i)))}));
        }
        ++i;
    }
    const Expr num = terms.empty() ? Expr::integer(1) : Expr::sum(std::move(terms));
    const std::int64_t half = pick % 2 == 0 ? 1 : -1;  // sqrt(q) or 1/sqrt(q)
    const Expr f = Expr::product({num, Expr::power(Expr::apply("sqrt", {q}), Expr::integer(half))});
    const auto got = risch_integrate(f, "x");
    if (!got) {
        return "a P(x) * (x^2 + c)^(+-1/2) integrand was refused";
    }
    return holds(differentiates_to(got->value, f), "the derivative is not the integrand");
}

// A named special-function integrand, so those branches are exercised.
auto law_special(std::int64_t a, std::int64_t which) -> fuzz::Verdict {
    const std::int64_t slope = 1 + (a % 4 + 4) % 4;
    const Expr x = Expr::symbol("x");
    const Expr ax = Expr::product({Expr::integer(slope), x});
    const std::array<Expr, 6> integrands{
        Expr::product({Expr::apply("exp", {ax}), Expr::power(x, Expr::integer(-1))}),          // e^{a x}/x -> Ei
        Expr::product({Expr::apply("sin", {ax}), Expr::power(x, Expr::integer(-1))}),          // sin(a x)/x -> Si
        Expr::product({Expr::apply("cos", {ax}), Expr::power(x, Expr::integer(-1))}),          // cos -> Ci
        Expr::product({Expr::apply("sinh", {ax}), Expr::power(x, Expr::integer(-1))}),         // sinh -> Shi
        Expr::product({Expr::apply("cosh", {ax}), Expr::power(x, Expr::integer(-1))}),         // cosh -> Chi
        Expr::power(Expr::apply("log", {x}), Expr::integer(-1)),                               // 1/log(x) -> li
    };
    const Expr f = integrands.at(static_cast<std::size_t>((which % 6 + 6) % 6));
    const auto got = risch_integrate(f, "x");
    if (!got) {
        return fuzz::skip();
    }
    return holds(differentiates_to(got->value, f) &&
                     integral_class(f, "x").value_or(IntegralKind::unknown) == IntegralKind::special_function,
                 "special-function value");
}

}  // namespace

auto main() -> int {
    const auto trees = [] { return fuzz::expressions(2); };
    const auto codes = [] { return fuzz::vectors_of(fuzz::integers(0, 30), 0, 5); };
    const auto small = fuzz::integers(-4, 8);
    return fuzz::Suite("fuzz: nimblecas.risch", 200)
        .function("risch_integrate", law_integrate, trees())
        .function("integral_class", law_integrate, trees())
        .law("polynomial_times_exponential", law_exponential, codes(), small)
        .law("special_integrands", law_special, small, small)
        .law("rational_integrand", law_rational, codes(), codes())
        .law("quadratic_denominator_is_never_refused", law_rational_quadratic, codes(), small, small, small)
        .law("root_of_quadratic_is_never_refused", law_algebraic, codes(), small, small)
        .function("solve_rde", law_rde, codes(), codes())
        .run();
}
