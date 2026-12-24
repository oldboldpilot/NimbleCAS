// Fuzz tests for nimblecas.roots (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is construction: a polynomial is built as a product of factors whose roots are
// known, so the roots, their multiplicities and their number in any interval are known too.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;
import nimblecas.fuzz_exact.bigratpoly;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.ratpoly;
import nimblecas.roots;
import nimblecas.roots.real_roots;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto num(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto widen(const Rational& r) -> BigRational {
    return *BigRational::make(BigInt::from_i64(r.numerator()), BigInt::from_i64(r.denominator()));
}

auto fits(const BigRational& v) -> bool {
    return to_ratpoly(BigRationalPoly::constant(v)).has_value();
}

// The product of (x - r) over `roots`, times x^2 - 2 and x^2 + 1 as often as asked, times `lead`.
struct Planted {
    BigRationalPoly poly;
    std::map<BigRational, std::int64_t> rational;
    bool surds;  // has the roots +-sqrt 2
};

auto plant(const std::vector<Rational>& roots, std::int64_t surd, std::int64_t imaginary,
           const Rational& lead) -> Planted {
    Planted out{.poly = BigRationalPoly::constant(widen(lead)), .rational = {}, .surds = surd > 0};
    for (const Rational& r : roots) {
        out.poly = out.poly.multiply(BigRationalPoly::from_coeffs({widen(r).negate(), num(1)}));
        ++out.rational[widen(r)];
    }
    for (std::int64_t i = 0; i < surd; ++i) {
        out.poly = out.poly.multiply(BigRationalPoly::from_coeffs({num(-2), num(0), num(1)}));
    }
    for (std::int64_t i = 0; i < imaginary; ++i) {
        out.poly = out.poly.multiply(BigRationalPoly::from_coeffs({num(1), num(0), num(1)}));
    }
    return out;
}

// sqrt 2 in (a, b], decided by squares.
auto surds_in(const BigRational& a, const BigRational& b) -> std::size_t {
    const auto below = [](const BigRational& t) {  // t < sqrt 2
        return t.sign() < 0 || t.multiply(t) < num(2);
    };
    const auto below_negative = [](const BigRational& t) {  // t < -sqrt 2
        return t.sign() < 0 && t.multiply(t) > num(2);
    };
    return static_cast<std::size_t>(below(a) && !below(b)) +
           static_cast<std::size_t>(below_negative(a) && !below_negative(b));
}

auto distinct_in(const Planted& p, const BigRational& a, const BigRational& b) -> std::size_t {
    std::size_t n = p.surds ? surds_in(a, b) : 0;
    for (const auto& [r, m] : p.rational) {
        n += static_cast<std::size_t>(a < r && !(b < r));
    }
    return n;
}

auto planted_roots(const std::vector<Rational>& roots, std::int64_t surd, std::int64_t imaginary,
                   const Rational& lead) -> fuzz::Verdict {
    if (lead.is_zero()) {
        return fuzz::skip();
    }
    const Planted p = plant(roots, surd, imaginary, lead);
    const auto narrow = to_ratpoly(p.poly);
    if (!narrow) {
        return fuzz::skip();
    }
    const auto found = rational_roots(*narrow);
    if (!found) {
        return std::format("refused {}: {}", narrow->to_string(), to_string_view(found.error()));
    }
    std::map<BigRational, std::int64_t> got;
    for (const auto& [r, m] : *found) {
        if (!got.emplace(widen(r), m).second) {
            return "a root listed twice";
        }
    }
    return holds(got == p.rational, std::format("wrong roots of {}", narrow->to_string()));
}

auto real_roots(const std::vector<Rational>& roots, std::int64_t surd, std::int64_t imaginary,
                const Rational& a, const Rational& b) -> fuzz::Verdict {
    const Planted p = plant(roots, surd, imaginary, Rational::from_int(1));
    if (p.poly.degree() < 1) {
        return fuzz::skip();
    }
    const auto lo = widen(a);
    const auto hi = widen(b);
    const auto count = count_real_roots(p.poly, lo, hi);
    if (lo < hi ? !(count && *count == distinct_in(p, lo, hi))
                : !(!count && count == std::unexpected(MathError::domain_error))) {
        return std::format("count in ({}, {}] of {}", lo.to_string(), hi.to_string(),
                           p.poly.to_string());
    }
    const auto intervals = isolate_real_roots(p.poly);
    const std::size_t expected = p.rational.size() + (p.surds ? 2U : 0U);
    if (!intervals || intervals->size() != expected) {
        return std::format("isolated the wrong number of roots of {}", p.poly.to_string());
    }
    const auto width = *BigRational::make(BigInt::from_i64(1), BigInt::from_u64(2).pow(80));
    std::optional<BigRational> previous;
    for (const RootInterval& iv : *intervals) {
        if (distinct_in(p, iv.lo, iv.hi) != 1 || (previous && iv.lo < *previous)) {
            return "an interval without exactly one root, or out of order";
        }
        previous = iv.hi;
        const auto fine = refine_root(p.poly, iv, width);
        if (!fine || fine->hi.subtract(fine->lo) > width || fine->lo < iv.lo || iv.hi < fine->hi) {
            return "refinement left the interval or is too wide";
        }
        const bool inside = fine->lo == fine->hi ? p.rational.contains(fine->lo)
                                                 : distinct_in(p, fine->lo, fine->hi) == 1;
        if (!inside) {
            return "refinement lost the root";
        }
    }
    return fuzz::pass();
}

// The chain is defined by p_{k-1} + p_{k+1} = q p_k, starting from the square-free part.
auto chain(const std::vector<Rational>& roots, std::int64_t surd, std::int64_t imaginary)
    -> fuzz::Verdict {
    const Planted p = plant(roots, surd, imaginary, Rational::from_int(3));
    const auto seq = sturm_sequence(p.poly);
    if (p.poly.degree() < 1) {
        return holds(!seq && seq == std::unexpected(MathError::domain_error), "a chain for a constant");
    }
    if (!seq || seq->size() < 2 || seq->back().degree() != 0) {
        return "no chain ending in a constant";
    }
    const auto distinct = static_cast<std::int64_t>(p.rational.size()) + (surd > 0 ? 2 : 0) +
                          (imaginary > 0 ? 2 : 0);
    const auto& first = seq->front();
    const auto rest = p.poly.divide(first);
    if (first.degree() != distinct || !rest || !rest->remainder.is_zero()) {
        return "the chain does not start with the square-free part";
    }
    for (const auto& [r, m] : p.rational) {
        if (!first.evaluate(r)->is_zero()) {
            return "the square-free part lost a root";
        }
    }
    const auto positive_multiple = [](const BigRationalPoly& a, const BigRationalPoly& b) {
        const auto factor = a.leading_coefficient().divide(b.leading_coefficient());
        return factor && factor->sign() > 0 && a.is_equal(b.multiply(
                                                    BigRationalPoly::constant(*factor)));
    };
    if (!positive_multiple(seq->at(1), first.derivative())) {
        return "the second member is not the derivative";
    }
    for (std::size_t k = 1; k + 1 < seq->size(); ++k) {
        const auto qr = seq->at(k - 1).divide(seq->at(k));
        if (!qr || qr->remainder.is_zero() ||
            !positive_multiple(seq->at(k + 1), qr->remainder.negate())) {
            return "not a remainder chain";
        }
    }
    return fuzz::pass();
}

auto value_of(const RationalPoly& p, const Rational& x) -> fuzz::Verdict {
    BigRational expected;
    BigRational power = num(1);
    for (const Rational& c : p.coefficients()) {
        expected = expected.add(widen(c).multiply(power));
        power = power.multiply(widen(x));
    }
    const auto got = evaluate(p, x);
    if (!got) {
        return holds(got == std::unexpected(MathError::overflow) && !fits(expected), "refused a value");
    }
    return holds(widen(*got) == expected, "wrong value");
}

// The chain as text, so that two calls can be compared.
auto chain_text(const BigRationalPoly& p) -> Result<std::vector<std::string>> {
    return sturm_sequence(p).transform([](const std::vector<BigRationalPoly>& seq) {
        std::vector<std::string> out;
        for (const BigRationalPoly& q : seq) {
            out.push_back(q.to_string());
        }
        return out;
    });
}

}  // namespace

auto main() -> int {
    const auto root = fuzz::mixed(fuzz::small_rationals(4), fuzz::rationals(), 0.3);
    const auto roots = fuzz::vectors_of(root, 0, 4);
    const auto few = fuzz::integers(0, 2);
    const auto polys = fuzz::Arbitrary<RationalPoly>::make();
    const auto small_polys = fuzz::rational_polys(6, fuzz::small_rationals(9));
    const auto big_polys = fuzz::Arbitrary<BigRationalPoly>::make();
    const auto points = fuzz::Arbitrary<BigRational>::make();
    const auto intervals = fuzz::mapped(fuzz::small_rationals(6), [](const Rational& r) {
        return RootInterval{widen(r), widen(r).add(num(2))};
    });
    return fuzz::Suite("fuzz: nimblecas.roots", 80)
        .function("evaluate", evaluate, polys, fuzz::rationals())
        .function("rational_roots", rational_roots,
                  fuzz::mixed(polys, small_polys, 0.5))
        .function("sturm_sequence", chain_text, big_polys)
        .function("count_real_roots", count_real_roots, big_polys, points, points)
        .function("isolate_real_roots", isolate_real_roots, big_polys)
        .function("refine_root", refine_root, big_polys, intervals, points)
        .law("planted_roots", planted_roots, roots, few, few, root)
        .law("real_roots", real_roots, roots, few, few, root, root)
        .law("chain", chain, roots, few, few)
        .law("value_of", value_of, polys, fuzz::rationals())
        .run();
}
