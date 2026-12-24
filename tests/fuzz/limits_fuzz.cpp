// Fuzz tests for nimblecas.limits (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is polynomial arithmetic over the big rationals, done here: an expression is
// built together with the polynomial it stands for, and the limit of a quotient of two of
// them follows from the multiplicity of a root, or from the degrees and leading coefficients.

import std;
import nimblecas.core;
import nimblecas.bigratpoly;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;
import nimblecas.limits;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

struct Built {
    Expr expr;
    BigRationalPoly poly;
};

auto number(std::int64_t v) -> Built {
    return {Expr::integer(v), BigRationalPoly::constant(BigRational::from_int(v))};
}

// A stack program: the codes push x or a number, or combine the two on top.
auto build(const std::vector<std::int64_t>& program) -> Built {
    const Built x{Expr::symbol("x"), BigRationalPoly::from_coeffs({BigRational::from_int(0),
                                                                   BigRational::from_int(1)})};
    std::vector<Built> stack{x};
    for (const std::int64_t code : program) {
        const Built top = stack.back();
        if (code < 8) {
            stack.push_back(code < 3 ? x : number(code - 5));
        } else if (code == 8 && stack.size() > 1) {
            stack.pop_back();
            const Built other = stack.back();
            stack.back() = {Expr::sum({other.expr, top.expr}), other.poly.add(top.poly)};
        } else if (code == 9 && stack.size() > 1) {
            stack.pop_back();
            const Built other = stack.back();
            if (other.poly.degree() + top.poly.degree() <= 24) {
                stack.back() = {Expr::product({other.expr, top.expr}),
                                other.poly.multiply(top.poly)};
            }
        } else if (code == 10 && top.poly.degree() <= 4) {
            const BigRationalPoly square = top.poly.multiply(top.poly);
            stack.back() = {Expr::power(top.expr, Expr::integer(3)), square.multiply(top.poly)};
        } else if (code == 11 && stack.size() > 1) {
            stack.pop_back();
            const Built other = stack.back();
            stack.back() = {
                Expr::sum({other.expr, Expr::product({Expr::integer(-1), top.expr})}),
                other.poly.subtract(top.poly)};
        }
    }
    return stack.back();
}

auto quotient(const Expr& num, const Expr& den) -> Expr {
    return Expr::product({num, Expr::power(den, Expr::integer(-1))});
}

auto is_marker(const Expr& e, bool positive) -> bool {
    return e.is_equivalent_to(Expr::apply(positive ? "inf" : "neg_inf", {}));
}

auto equals(const Expr& e, const BigRational& want) -> bool {
    const auto got = fuzz::exact_value(e, BigRational{}, BigRational{});
    return got && *got == want;
}

auto at_infinity(const std::vector<std::int64_t>& top, const std::vector<std::int64_t>& bottom,
                 bool positive) -> fuzz::Verdict {
    const Built num = build(top);
    const Built den = build(bottom);
    const Expr f = quotient(num.expr, den.expr);
    const auto got = limit_at_infinity(f, "x", positive);
    if (den.poly.is_zero()) {
        return got ? fuzz::Verdict{"a value over a zero denominator"} : fuzz::pass();
    }
    if (!got) {
        // Coefficients can outgrow 64 bits.
        return got == std::unexpected(MathError::overflow)
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("refused {}: {}", f.to_string(),
                                               to_string_view(got.error()))};
    }
    const std::int64_t gap = num.poly.degree() - den.poly.degree();
    if (num.poly.is_zero() || gap < 0) {
        return equals(*got, BigRational{}) ? fuzz::pass()
                                           : fuzz::Verdict{"not 0: " + f.to_string()};
    }
    const auto ratio = num.poly.leading_coefficient().divide(den.poly.leading_coefficient());
    if (!ratio) {
        return fuzz::skip();
    }
    if (gap == 0) {
        return equals(*got, *ratio)
                   ? fuzz::pass()
                   : fuzz::Verdict{std::format("{} for {}", got->to_string(), f.to_string())};
    }
    const int sign = !positive && gap % 2 == 1 ? -ratio->sign() : ratio->sign();
    return is_marker(*got, sign > 0)
               ? fuzz::pass()
               : fuzz::Verdict{std::format("{} for {}", got->to_string(), f.to_string())};
}

// (x - a)^m p / ((x - a)^n q) at a, with p(a) and q(a) not zero.
auto at_point(std::int64_t a, std::int64_t m, std::int64_t n, const std::vector<std::int64_t>& p,
              const std::vector<std::int64_t>& q) -> fuzz::Verdict {
    const Built top = build(p);
    const Built bottom = build(q);
    const BigRational point = BigRational::from_int(a);
    const auto pa = top.poly.evaluate(point);
    const auto qa = bottom.poly.evaluate(point);
    if (!pa || !qa || pa->is_zero() || qa->is_zero()) {
        return fuzz::skip();
    }
    const Expr shifted = Expr::sum({Expr::symbol("x"), Expr::integer(-a)});
    const Expr f = quotient(
        Expr::product({Expr::power(shifted, Expr::integer(m)), top.expr}),
        Expr::product({Expr::power(shifted, Expr::integer(n)), bottom.expr}));
    const auto got = limit(f, "x", Expr::integer(a));
    if (m < n) {
        return !got && (got == std::unexpected(MathError::domain_error) ||
                        got == std::unexpected(MathError::overflow) ||
                        got == std::unexpected(MathError::not_implemented))
                   ? fuzz::pass()
                   : fuzz::Verdict{"a value at a pole: " + f.to_string()};
    }
    if (!got) {
        return got == std::unexpected(MathError::overflow) || got == std::unexpected(MathError::not_implemented)
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("refused {}: {}", f.to_string(),
                                               to_string_view(got.error()))};
    }
    BigRational want;
    if (m == n) {
        const auto ratio = pa->divide(*qa);
        if (!ratio) {
            return fuzz::skip();
        }
        want = *ratio;
    }
    return equals(*got, want)
               ? fuzz::pass()
               : fuzz::Verdict{std::format("{} for {} at {}", got->to_string(), f.to_string(), a)};
}

// Degrees far past what can be expanded: only the leading terms matter.
auto huge(std::int64_t m, std::int64_t n, std::int64_t k) -> fuzz::Verdict {
    const Expr x = Expr::symbol("x");
    const Expr base = Expr::sum({x, Expr::integer(k)});
    const auto got = limit_at_infinity(
        quotient(Expr::power(base, Expr::integer(m)), Expr::power(x, Expr::integer(n))), "x");
    // Over the degree budget it may refuse (simplification can cancel x^m against x^n first).
    if (!got && std::max(m, n) > 4096) {
        return fuzz::pass();
    }
    if (!got) {
        return std::format("({}+x)^{} / x^{}: {}", k, m, n, to_string_view(got.error()));
    }
    const bool right = m > n ? is_marker(*got, true)
                             : equals(*got, BigRational::from_int(m == n ? 1 : 0));
    return right ? fuzz::pass() : fuzz::Verdict{std::format("({}+x)^{} / x^{}", k, m, n)};
}

auto finite(const Expr& f, const Expr& point, LimitDirection direction) -> Result<std::string> {
    return limit(f, "x", point, direction).transform(&Expr::to_string);
}

auto infinite(const Expr& f, bool positive) -> Result<std::string> {
    return limit_at_infinity(f, "x", positive).transform(&Expr::to_string);
}

}  // namespace

auto main() -> int {
    const auto expressions = fuzz::expressions(3);
    const auto points = fuzz::mixed(
        fuzz::mapped(fuzz::integers(-3, 3), [](std::int64_t v) { return Expr::integer(v); }),
        fuzz::one_of(std::vector<Expr>{Expr::apply("inf", {}), Expr::apply("neg_inf", {}),
                                       Expr::symbol("y")}),
        0.2);
    const auto direction = fuzz::one_of(std::vector<LimitDirection>{
        LimitDirection::both, LimitDirection::left, LimitDirection::right});
    const auto side = fuzz::mapped(fuzz::integers(0, 1), [](std::int64_t v) { return v == 1; });
    const auto program = fuzz::vectors_of(fuzz::integers(0, 11), 0, 12);
    const auto degree = fuzz::mixed(fuzz::integers(0, 6), fuzz::integers(60, 5000), 0.3);
    return fuzz::Suite("fuzz: nimblecas.limits", 200)
        .function("limit", finite, expressions, points, direction)
        .function("limit_at_infinity", infinite, expressions, side)
        .law("at_infinity", at_infinity, program, program, side)
        .law("at_point", at_point, fuzz::integers(-3, 3), fuzz::integers(0, 3),
             fuzz::integers(0, 3), program, program)
        .law("huge", huge, degree, degree, fuzz::integers(-3, 3))
        .run();
}
