// Fuzz tests for nimblecas.bigratpoly (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Ring operations are pinned by their values at rational points, computed with BigRational alone:
// two polynomials of degree below n that agree at n points are the same polynomial.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;
import nimblecas.fuzz_exact.bigratpoly;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto value(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

// The definition: the sum of c_i x^i.
auto at(const BigRationalPoly& p, const BigRational& x) -> BigRational {
    BigRational sum;
    BigRational power = value(1);
    for (const BigRational& c : p.coefficients()) {
        sum = sum.add(c.multiply(power));
        power = power.multiply(x);
    }
    return sum;
}

auto trimmed(const BigRationalPoly& p) -> bool {
    return p.is_zero() || !p.coefficients().back().is_zero();
}

auto ring(const BigRationalPoly& p, const BigRationalPoly& q, const BigRational& s)
    -> fuzz::Verdict {
    const auto sum = p.add(q);
    const auto difference = p.subtract(q);
    const auto product = p.multiply(q);
    const auto scaled = p.scale(s);
    const auto negated = p.negate();
    if (!trimmed(sum) || !trimmed(difference) || !trimmed(product) || !trimmed(scaled)) {
        return "not trimmed";
    }
    const auto points = std::max<std::int64_t>({p.degree() + q.degree(), p.degree(), q.degree(), 0});
    if (product.degree() != (p.is_zero() || q.is_zero() ? -1 : p.degree() + q.degree())) {
        return "degree of a product";
    }
    for (std::int64_t i = 0; i <= points; ++i) {
        const auto x = *BigRational::make(BigInt::from_i64(i - 3), BigInt::from_i64(2));
        const auto a = at(p, x);
        const auto b = at(q, x);
        const auto found = p.evaluate(x);
        if (!found || !(*found == a)) {
            return "evaluate";
        }
        if (!(at(sum, x) == a.add(b)) || !(at(difference, x) == a.subtract(b)) ||
            !(at(product, x) == a.multiply(b)) || !(at(scaled, x) == a.multiply(s)) ||
            !(at(negated, x) == a.negate())) {
            return "a ring operation";
        }
    }
    return fuzz::pass();
}

auto derivative(const BigRationalPoly& p) -> fuzz::Verdict {
    const auto d = p.derivative();
    std::int64_t i = 1;
    for (const BigRational& c : p.coefficients() | std::views::drop(1)) {
        if (!(d.coefficient(static_cast<std::size_t>(i - 1)) == c.multiply(value(i)))) {
            return "wrong coefficient";
        }
        ++i;
    }
    return holds(d.degree() == (p.degree() <= 0 ? -1 : p.degree() - 1), "wrong degree");
}

auto accessors(const BigRationalPoly& p, const BigRational& c, std::int64_t n) -> fuzz::Verdict {
    const auto size = static_cast<std::int64_t>(p.coefficients().size());
    const auto m = BigRationalPoly::monomial(c, static_cast<std::size_t>(n));
    const auto k = BigRationalPoly::constant(c);
    std::vector<BigRational> padded(p.coefficients().begin(), p.coefficients().end());
    padded.resize(padded.size() + static_cast<std::size_t>(n));
    return holds(p.degree() == size - 1 && p.is_zero() == (size == 0) && trimmed(p) &&
                     BigRationalPoly::from_coeffs(std::move(padded)).is_equal(p) &&
                     p.coefficient(static_cast<std::size_t>(size)).is_zero() &&
                     (p.is_zero() ? p.leading_coefficient().is_zero()
                                  : p.leading_coefficient() == p.coefficients().back()) &&
                     m.degree() == (c.is_zero() ? -1 : n) &&
                     m.coefficient(static_cast<std::size_t>(n)) == c &&
                     std::ranges::count_if(m.coefficients(),
                                           [](const BigRational& a) { return !a.is_zero(); }) ==
                         (c.is_zero() ? 0 : 1) &&
                     k.degree() == (c.is_zero() ? -1 : 0) && k.coefficient(0) == c &&
                     BigRationalPoly::zero().is_zero(),
                 "an accessor is wrong");
}

auto text(const BigRationalPoly& p) -> fuzz::Verdict {
    std::string expected;
    std::int64_t i = 0;
    for (const BigRational& c : p.coefficients()) {
        if (!c.is_zero()) {
            expected += expected.empty() ? "" : " + ";
            expected += i == 0   ? c.to_string()
                        : i == 1 ? std::format("({})*t", c.to_string())
                                 : std::format("({})*t^{}", c.to_string(), i);
        }
        ++i;
    }
    return holds(p.to_string("t") == (expected.empty() ? "0" : expected), "wrong text");
}

auto division(const BigRationalPoly& p, const BigRationalPoly& d) -> fuzz::Verdict {
    const auto r = p.divide(d);
    if (d.is_zero()) {
        return holds(!r && r == std::unexpected(MathError::division_by_zero), "divided by zero");
    }
    return holds(r && r->quotient.multiply(d).add(r->remainder).is_equal(p) &&
                     r->remainder.degree() < d.degree(),
                 "p != q d + r");
}

auto monic(const BigRationalPoly& p) -> fuzz::Verdict {
    const auto m = p.monic();
    return holds(m && (p.is_zero() ? m->is_zero()
                                   : m->leading_coefficient() == value(1) &&
                                         m->scale(p.leading_coefficient()).is_equal(p)),
                 "not the monic multiple");
}

auto divides(const BigRationalPoly& d, const BigRationalPoly& n) -> bool {
    const auto r = n.divide(d);
    return r && r->remainder.is_zero();
}

// gcd(pc, qc) is the monic c gcd(p, q): it divides both, c divides it, and the cofactors are
// coprime.
auto greatest_common_divisor(const BigRationalPoly& p, const BigRationalPoly& q,
                             const BigRationalPoly& c) -> fuzz::Verdict {
    const auto pc = p.multiply(c);
    const auto qc = q.multiply(c);
    const auto g = pc.gcd(qc);
    if (!g) {
        return "refused";
    }
    if (pc.is_zero() && qc.is_zero()) {
        return holds(g->is_zero(), "gcd(0, 0) is not 0");
    }
    if (g->is_zero() || !(g->leading_coefficient() == value(1)) || !divides(*g, pc) ||
        !divides(*g, qc) || !divides(c, *g)) {
        return "not a common divisor";
    }
    const auto a = pc.divide(*g);
    const auto b = qc.divide(*g);
    const auto rest = a->quotient.gcd(b->quotient);
    return holds(rest && rest->degree() == 0, "not the greatest");
}

auto fits(const BigInt& v) -> bool {
    return v >= BigInt::from_i64(std::numeric_limits<std::int64_t>::min()) &&
           v <= BigInt::from_i64(std::numeric_limits<std::int64_t>::max());
}

// to_ratpoly succeeds exactly when every coefficient fits, and to_bigratpoly undoes it.
auto narrowing(const BigRationalPoly& p) -> fuzz::Verdict {
    const bool all = std::ranges::all_of(p.coefficients(), [](const BigRational& c) {
        return fits(c.numerator()) && fits(c.denominator());
    });
    const auto narrow = to_ratpoly(p);
    if (!narrow) {
        // Rational refuses INT64_MIN, which does fit, when it cannot be normalised.
        const bool edge = std::ranges::any_of(p.coefficients(), [](const BigRational& c) {
            return c.numerator() == BigInt::from_i64(std::numeric_limits<std::int64_t>::min());
        });
        return holds(narrow == std::unexpected(MathError::overflow) && (!all || edge), "refused");
    }
    return holds(all && to_bigratpoly(*narrow).is_equal(p), "changed");
}

}  // namespace

auto main() -> int {
    using fuzz::Arbitrary;
    const auto p = Arbitrary<BigRationalPoly>::make();
    const auto s = fuzz::big_rationals(20);
    const auto low = fuzz::mapped(fuzz::vectors_of(fuzz::big_rationals(4), 0, 4),
                                  [](std::vector<BigRational> c) {
                                      return BigRationalPoly::from_coeffs(std::move(c));
                                  });
    return fuzz::Suite("fuzz: nimblecas.bigratpoly", 600)
        .law("ring", ring, p, p, s)
        .law("derivative", derivative, p)
        .law("accessors", accessors, p, s, fuzz::integers(0, 9))
        .law("text", text, p)
        .law("division", division, p, fuzz::mixed(p, low, 0.5))
        .law("monic", monic, p)
        .law("greatest_common_divisor", greatest_common_divisor, low, low, low)
        .law("to_ratpoly", narrowing, p)
        .law("to_bigratpoly", narrowing, p)
        .run();
}
