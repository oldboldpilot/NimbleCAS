// Fuzz tests for nimblecas.ratpoly (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Rational and RationalPoly are exact over int64: an operation returns the true value or
// MathError::overflow. BigRational cannot overflow, and so is the reference for both.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.ratpoly;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto widen(const Rational& r) -> BigRational {
    return *BigRational::make(BigInt::from_i64(r.numerator()), BigInt::from_i64(r.denominator()));
}

// `r` is the exact value, in lowest terms with a positive denominator, or an overflow. An
// overflow must be real when the operands are small.
auto exact(const Result<Rational>& r, const BigRational& expected, bool small) -> fuzz::Verdict {
    if (!r) {
        return small || r.error() != MathError::overflow
                   ? fuzz::Verdict{std::format("refused: {}", to_string_view(r.error()))}
                   : fuzz::skip();
    }
    if (widen(*r) != expected) {
        return std::format("{} instead of {}", r->to_string(), expected.to_string());
    }
    return holds(r->denominator() > 0 &&
                     widen(*r).numerator() == BigInt::from_i64(r->numerator()) &&
                     r->is_zero() == expected.is_zero() &&
                     r->is_integer() == expected.is_integer(),
                 "not in lowest terms");
}

auto is_small(const Rational& r) -> bool {
    return r.numerator() > -1000 && r.numerator() < 1000 && r.denominator() < 1000;
}

// Whether both parts have a magnitude below 2^63.
auto fits(const BigRational& r) -> bool {
    const auto limit = BigInt::from_i64(std::numeric_limits<std::int64_t>::max());
    return r.numerator() <= limit && limit.negate() <= r.numerator() && r.denominator() <= limit;
}

auto arithmetic(const Rational& a, const Rational& b) -> fuzz::Verdict {
    const auto x = widen(a);
    const auto y = widen(b);
    // Products and quotients overflow only when their reduced value does not fit. from_int alone gives
    // the numerator -2^63, which has no negative, and which the others may refuse.
    const auto regular = fits(x) && fits(y);
    if (regular) {
        if ((a.multiply(b).has_value() != fits(x.multiply(y)) ||
        (!b.is_zero() && a.divide(b).has_value() != x.divide(y).transform([&](const auto& ratio) { return fits(ratio); })))) {
            return "an overflow that is not real, or one that is missed";
        }
    }
    // Equal denominators, or a difference that is 0, never overflow for a reason of their own.
    if (regular && (!a.subtract(a) || !a.subtract(a)->is_zero())) {
        return "a - a";
    }
    const bool small = is_small(a) && is_small(b);
    for (const auto& verdict :
         {exact(a.add(b), x.add(y), small), exact(a.subtract(b), x.subtract(y), small),
          exact(a.multiply(b), x.multiply(y), small), exact(a.negate(), x.negate(), small)}) {
        if (verdict && *verdict != fuzz::Suite::kSkipped) {
            return verdict;
        }
    }
    if (b.is_zero()) {
        const auto q = a.divide(b);
        return holds(!q && q == std::unexpected(MathError::division_by_zero), "divided by zero");
    }
    return exact(a.divide(b), *x.divide(y), small);
}
auto construction(std::int64_t n, std::int64_t d) -> fuzz::Verdict {
    const auto r = Rational::make(n, d);
    if (d == 0) {
        return holds(!r, "accepted a zero denominator");
    }
    return exact(r, *BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)),
                 std::max(n, d) < 1000 && std::min(n, d) > -1000);
}

auto widen(const RationalPoly& p) -> BigRationalPoly { return to_bigratpoly(p); }

auto exact(const Result<RationalPoly>& r, const BigRationalPoly& expected) -> fuzz::Verdict {
    if (!r) {
        return r == std::unexpected(MathError::overflow)
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("refused: {}", to_string_view(r.error()))};
    }
    return holds(widen(*r).is_equal(expected),
                 std::format("{} instead of {}", r->to_string(), expected.to_string()));
}

auto poly_sum(const RationalPoly& p, const RationalPoly& q) -> fuzz::Verdict {
    return exact(p.add(q), widen(p).add(widen(q)));
}
auto poly_difference(const RationalPoly& p, const RationalPoly& q) -> fuzz::Verdict {
    return exact(p.subtract(q), widen(p).subtract(widen(q)));
}
auto poly_product(const RationalPoly& p, const RationalPoly& q) -> fuzz::Verdict {
    return exact(p.multiply(q), widen(p).multiply(widen(q)));
}
auto poly_scale(const RationalPoly& p, const Rational& c) -> fuzz::Verdict {
    return exact(p.scale(c), widen(p).scale(widen(c)));
}
auto poly_derivative(const RationalPoly& p) -> fuzz::Verdict {
    return exact(p.derivative(), widen(p).derivative());
}
auto poly_monic(const RationalPoly& p) -> fuzz::Verdict {
    const auto m = p.monic();
    if (!m) {
        return p.is_zero() || m == std::unexpected(MathError::overflow) ? fuzz::skip()
                                                               : fuzz::Verdict{"refused"};
    }
    return holds(p.is_zero() || (m->leading_coefficient() == Rational::from_int(1) &&
                                 widen(*m).scale(widen(p.leading_coefficient())).is_equal(widen(p))),
                 "not the monic multiple");
}
auto poly_division(const RationalPoly& p, const RationalPoly& d) -> fuzz::Verdict {
    const auto r = p.divide(d);
    if (d.is_zero()) {
        return holds(!r, "divided by zero");
    }
    if (!r) {
        return r == std::unexpected(MathError::overflow) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    return holds(widen(r->quotient).multiply(widen(d)).add(widen(r->remainder)).is_equal(widen(p)) &&
                     r->remainder.degree() < d.degree(),
                 "p != q d + r");
}
auto poly_gcd(const RationalPoly& p, const RationalPoly& q, const RationalPoly& c)
    -> fuzz::Verdict {
    const auto pc = p.multiply(c);
    const auto qc = q.multiply(c);
    const auto g = pc && qc ? pc->gcd(*qc) : make_error<RationalPoly>(MathError::overflow);
    if (!g || g->is_zero()) {
        return fuzz::skip();
    }
    const auto divides = [](const RationalPoly& d, const RationalPoly& n) {
        const auto r = widen(n).divide(widen(d));
        return r && r->remainder.is_zero();
    };
    return holds(divides(*g, *pc) && divides(*g, *qc) && (c.is_zero() || divides(c, *g)),
                 "not a greatest common divisor");
}
auto poly_accessors(const RationalPoly& p, const Rational& c, std::int64_t n) -> fuzz::Verdict {
    const auto size = static_cast<std::int64_t>(p.coefficients().size());
    const auto m = RationalPoly::monomial(c, static_cast<std::size_t>(n));
    return holds(p.degree() == size - 1 && p.is_zero() == (size == 0) && p.is_equal(p) &&
                     p.coefficient(static_cast<std::size_t>(size)).is_zero() &&
                     (p.is_zero() || !p.leading_coefficient().is_zero()) &&
                     m.is_zero() == c.is_zero() && (c.is_zero() || m.degree() == n) &&
                     m.coefficient(static_cast<std::size_t>(n)) == c &&
                     RationalPoly::constant(c).coefficient(0) == c,
                 "an accessor is wrong");
}
// from_coeffs drops the zeros above the leading coefficient and nothing else.
auto poly_from_coefficients(std::vector<Rational> c, std::int64_t zeros) -> fuzz::Verdict {
    const auto p = RationalPoly::from_coeffs(c);
    c.resize(c.size() + static_cast<std::size_t>(zeros), Rational::from_int(0));
    const auto padded = RationalPoly::from_coeffs(c);
    return holds(p.is_equal(padded) &&
                     std::ranges::equal(padded.coefficients(),
                                        c | std::views::take(padded.coefficients().size())) &&
                     std::ranges::all_of(c | std::views::drop(padded.coefficients().size()),
                                         [](const Rational& r) { return r.is_zero(); }),
                 "from_coeffs changed the polynomial");
}
// Clearing denominators and back gives a scalar multiple.
auto poly_to_integer(const RationalPoly& p) -> fuzz::Verdict {
    const auto integer = p.to_integers();
    if (!integer) {
        return fuzz::skip();
    }
    return holds(widen(RationalPoly::from_integers(*integer)).is_equal(widen(p)),
                 "changed by to_integers");
}

}  // namespace

auto main() -> int {
    using fuzz::Arbitrary;
    const auto r = Arbitrary<Rational>::make();
    const auto p = Arbitrary<RationalPoly>::make();
    const auto low = fuzz::rational_polys(3, fuzz::small_rationals());
    return fuzz::Suite("fuzz: nimblecas.ratpoly", 1500)
        .law("arithmetic", arithmetic, r, r)
        .law("construction", construction, Arbitrary<std::int64_t>::make(),
             Arbitrary<std::int64_t>::make())
        .law("poly_sum", poly_sum, p, p)
        .law("poly_difference", poly_difference, p, p)
        .law("poly_product", poly_product, p, p)
        .law("poly_scale", poly_scale, p, r)
        .law("poly_derivative", poly_derivative, p)
        .law("poly_monic", poly_monic, p)
        .law("poly_division", poly_division, fuzz::rational_polys(6, fuzz::small_rationals()), low)
        .law("poly_gcd", poly_gcd, low, low, low)
        .law("poly_accessors", poly_accessors, p, r, fuzz::integers(0, 9))
        .law("poly_from_coefficients", poly_from_coefficients, fuzz::vectors_of(r, 0, 6),
             fuzz::integers(0, 3))
        .law("poly_to_integer", poly_to_integer,
             fuzz::rational_polys(6, fuzz::mapped(fuzz::coefficients(), [](std::int64_t v) {
                 return Rational::from_int(v);
             })))
        .run();
}
