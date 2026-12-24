// Fuzz tests for nimblecas.pfd (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is the defining identity: multiplied by the denominator over BigRational, the
// summands must give back the numerator, and the factors must be square-free and coprime.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.pfd;
import nimblecas.ratpoly;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto big(const RationalPoly& p) -> BigRationalPoly { return to_bigratpoly(p); }

auto one() -> BigRationalPoly { return BigRationalPoly::constant(BigRational::from_int(1)); }

auto coprime(const BigRationalPoly& a, const BigRationalPoly& b) -> bool {
    return a.gcd(b)->degree() == 0;
}

// A product of small factors with repeats: what random coefficients never are.
auto product(const std::vector<std::int64_t>& roots, std::int64_t quadratics, const Rational& lead)
    -> Result<RationalPoly> {
    BigRationalPoly out = big(RationalPoly::constant(lead));
    for (const std::int64_t r : roots) {
        out = out.multiply(BigRationalPoly::from_coeffs(
            {BigRational::from_int(-r), BigRational::from_int(1)}));
    }
    for (std::int64_t i = 0; i < quadratics; ++i) {
        out = out.multiply(BigRationalPoly::from_coeffs(
            {BigRational::from_int(1), BigRational::from_int(1), BigRational::from_int(1)}));
    }
    return to_ratpoly(out);
}

auto square_free(const RationalPoly& f) -> fuzz::Verdict {
    const auto got = square_free_factorization(f);
    if (!got) {
        return holds(got == std::unexpected(MathError::overflow), "unexpected error");
    }
    BigRationalPoly whole = BigRationalPoly::constant(big(f).leading_coefficient());
    std::vector<BigRationalPoly> seen;
    for (const auto& [a, i] : *got) {
        const BigRationalPoly wide = big(a);
        if (a.degree() < 1 || i < 1 || !(a.leading_coefficient() == Rational::from_int(1)) ||
            !coprime(wide, wide.derivative())) {
            return "a factor is not monic and square-free";
        }
        for (const auto& other : seen) {
            if (!coprime(wide, other)) {
                return "the factors are not coprime";
            }
        }
        seen.push_back(wide);
        for (std::int64_t k = 0; k < i; ++k) {
            whole = whole.multiply(wide);
        }
    }
    if (f.degree() < 1) {
        return holds(got->empty(), "factors of a constant");
    }
    return holds(whole.is_equal(big(f)), "the factors do not multiply back");
}

// sum of numerator / base^power, times b, equals a.
struct Summand {
    BigRationalPoly base;
    std::int64_t power;
    BigRationalPoly numerator;
};

auto recombines(const BigRationalPoly& polynomial, const std::vector<Summand>& terms,
                const RationalPoly& a, const RationalPoly& b) -> bool {
    BigRationalPoly total = polynomial.multiply(big(b));
    for (const Summand& t : terms) {
        BigRationalPoly denominator = one();
        for (std::int64_t k = 0; k < t.power; ++k) {
            denominator = denominator.multiply(t.base);
        }
        const auto cofactor = big(b).divide(denominator);
        if (!cofactor || !cofactor->remainder.is_zero()) {
            return false;
        }
        total = total.add(t.numerator.multiply(cofactor->quotient));
    }
    return total.is_equal(big(a));
}

auto decomposition(const RationalPoly& a, const RationalPoly& b) -> fuzz::Verdict {
    const auto towers = square_free_partial_fractions(a, b);
    const auto terms = partial_fractions(a, b);
    if (b.is_zero()) {
        return holds(!towers && !terms && towers == std::unexpected(MathError::division_by_zero),
                     "a zero denominator was accepted");
    }
    if ((!towers && towers.error() != MathError::overflow) ||
        (!terms && terms.error() != MathError::overflow)) {
        return "unexpected error";
    }
    if (towers) {
        std::vector<Summand> list;
        for (const auto& t : towers->towers) {
            if (t.numerator.degree() >= t.exponent * t.base.degree()) {
                return "an improper tower";
            }
            list.push_back({big(t.base), t.exponent, big(t.numerator)});
        }
        if (!recombines(big(towers->polynomial_part), list, a, b)) {
            return "the towers do not add up";
        }
    }
    if (terms) {
        std::vector<Summand> list;
        for (const auto& t : terms->terms) {
            if (t.numerator.is_zero() || t.numerator.degree() >= t.factor.degree() ||
                !coprime(big(t.factor), big(t.factor).derivative())) {
                return "an improper term";
            }
            list.push_back({big(t.factor), t.power, big(t.numerator)});
        }
        if (!recombines(big(terms->polynomial_part), list, a, b)) {
            return "the terms do not add up";
        }
    }
    return fuzz::pass();
}

auto planted(const RationalPoly& a, const std::vector<std::int64_t>& roots,
             std::int64_t quadratics, const Rational& lead) -> fuzz::Verdict {
    const auto b = product(roots, quadratics, lead);
    if (!b || b->is_zero()) {
        return fuzz::skip();
    }
    if (const auto v = square_free(*b)) {
        return v;
    }
    return decomposition(a, *b);
}

// The rendering has one "/(" for each term.
auto rendering(const RationalPoly& a, const std::vector<std::int64_t>& roots) -> fuzz::Verdict {
    const auto b = product(roots, 0, Rational::from_int(1));
    const auto pf = partial_fractions(a, *b);
    if (!pf) {
        return fuzz::skip();
    }
    const std::string text = to_string(*pf, "t");
    std::size_t count = 0;
    for (std::size_t at = text.find(")/("); at != std::string::npos; at = text.find(")/(", at + 1)) {
        ++count;
    }
    if (pf->terms.empty() && pf->polynomial_part.is_zero()) {
        return holds(text == "0", "zero is not 0");
    }
    return holds(count == pf->terms.size() && text.find('x') == std::string::npos, "rendering");
}

auto factor_text(const RationalPoly& f) -> Result<std::vector<std::string>> {
    return square_free_factorization(f).transform([](const auto& list) {
        std::vector<std::string> out;
        for (const auto& [a, i] : list) {
            out.push_back(std::format("{}^{}", a.to_string(), i));
        }
        return out;
    });
}

auto tower_text(const RationalPoly& a, const RationalPoly& b) -> Result<std::vector<std::string>> {
    return square_free_partial_fractions(a, b).transform([](const SquareFreePartialFraction& s) {
        std::vector<std::string> out{s.polynomial_part.to_string()};
        for (const auto& t : s.towers) {
            out.push_back(std::format("{} / {}^{}", t.numerator.to_string(), t.base.to_string(),
                                      t.exponent));
        }
        return out;
    });
}

auto term_text(const RationalPoly& a, const RationalPoly& b) -> Result<std::string> {
    return partial_fractions(a, b).transform(
        [](const PartialFraction& pf) { return to_string(pf); });
}

}  // namespace

auto main() -> int {
    const auto polys = fuzz::mixed(fuzz::rational_polys(6, fuzz::small_rationals(9)),
                                   fuzz::Arbitrary<RationalPoly>::make(), 0.3);
    const auto roots = fuzz::vectors_of(fuzz::integers(-3, 3), 0, 6);
    return fuzz::Suite("fuzz: nimblecas.pfd", 100)
        .function("square_free_factorization", factor_text, polys)
        .function("square_free_partial_fractions", tower_text, polys, polys)
        .function("partial_fractions", term_text, polys, polys)
        .function("to_string", rendering, polys, roots)
        .law("square_free", square_free, polys)
        .law("decomposition", decomposition, polys, polys)
        .law("planted", planted, polys, roots, fuzz::integers(0, 3), fuzz::small_rationals(5))
        .run();
}
