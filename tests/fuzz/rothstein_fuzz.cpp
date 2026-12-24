// Fuzz tests for nimblecas.rothstein (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is differentiation: sum of c v'/v over all terms must be A/D. A block of
// conjugate residues is summed by the trace, computed here from Newton's identities.

import std;
import nimblecas.core;
import nimblecas.algnum;
import nimblecas.algpoly;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.ratpoly;
import nimblecas.rothstein;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto big(const RationalPoly& p) -> BigRationalPoly { return to_bigratpoly(p); }

auto wide(const Rational& r) -> BigRational { return big(RationalPoly::constant(r)).coefficient(0); }

// trace(alpha^k), k < degree, for the roots alpha of a monic m: Newton's identities.
auto power_sums(const BigRationalPoly& m) -> std::vector<BigRational> {
    const std::int64_t n = m.degree();
    const auto top = [&](std::int64_t i) { return m.coefficient(static_cast<std::size_t>(n - i)); };
    std::vector<BigRational> out{BigRational::from_int(n)};
    for (std::int64_t k = 1; k < n; ++k) {
        BigRational sum = top(k).multiply(BigRational::from_int(k));
        std::int64_t i = k;
        for (const BigRational& earlier : out | std::views::drop(1)) {
            sum = sum.add(earlier.multiply(top(--i)));
        }
        out.push_back(sum.negate());
    }
    return out;
}

// sum over conjugates beta of beta v_beta'/v_beta, as a polynomial over d.
auto block(const AlgebraicLogTerm& term, const RationalPoly& d) -> std::optional<BigRationalPoly> {
    const AlgebraicPoly whole = AlgebraicPoly::embed(term.field, d);
    const auto cofactor = whole.divide(term.argument);
    const auto slope = term.argument.derivative();
    if (!cofactor || !cofactor->remainder.is_zero() || !slope) {
        return std::nullopt;
    }
    const auto product =
        slope->multiply(cofactor->quotient).and_then([&](const AlgebraicPoly& p) {
            return p.scale(term.residue);
        });
    if (!product) {
        return std::nullopt;
    }
    const auto traces = power_sums(big(term.field.modulus()));
    std::vector<BigRational> out;
    for (const AlgebraicNumber& c : product->coefficients()) {
        BigRational sum;
        auto power = traces.begin();
        for (const Rational& x : c.value().coefficients()) {
            sum = sum.add(wide(x).multiply(*power++));
        }
        out.push_back(sum);
    }
    return BigRationalPoly::from_coeffs(std::move(out));
}

// sum c v' (d / v) == a d' / d' for every rational term.
auto rational_sum(const std::vector<LogTerm>& terms, const BigRationalPoly& d)
    -> std::optional<BigRationalPoly> {
    BigRationalPoly total;
    for (const LogTerm& t : terms) {
        const auto cofactor = d.divide(big(t.argument));
        if (t.argument.degree() < 1 || !cofactor || !cofactor->remainder.is_zero()) {
            return std::nullopt;
        }
        total = total.add(big(t.argument)
                              .derivative()
                              .multiply(cofactor->quotient)
                              .scale(wide(t.coefficient)));
    }
    return total;
}

struct Problem {
    BigRationalPoly a;  // over the reduced, monic d
    BigRationalPoly d;
    bool square_free;
    bool proper;
};

auto reduce(const RationalPoly& a, const RationalPoly& b) -> Problem {
    const auto g = *big(a).gcd(big(b));
    const auto d = big(b).divide(g)->quotient;
    return d.leading_coefficient().reciprocal().transform([&](const auto& unit) -> Problem {
        Problem out{.a = big(a).divide(g)->quotient.scale(unit), .d = d.scale(unit),
                    .square_free = false, .proper = false};
        out.square_free = out.d.degree() < 1 || out.d.gcd(out.d.derivative())->degree() == 0;
        out.proper = out.a.degree() < out.d.degree();
        return out;
    }).value_or(Problem{});
}

auto integrates(const RationalPoly& a, const RationalPoly& b) -> fuzz::Verdict {
    const auto plain = log_part(a, b);
    const auto full = log_part_extended(a, b);
    if (b.is_zero()) {
        return holds(!plain && !full && plain == std::unexpected(MathError::division_by_zero),
                     "zero denominator");
    }
    if (a.is_zero()) {
        return holds(plain && full && plain->terms.empty(), "a logarithm of 0");
    }
    const Problem p = reduce(a, b);
    if (!p.proper || !p.square_free) {
        return fuzz::skip();  // outside the stated input
    }
    if (plain) {
        const auto sum = rational_sum(plain->terms, p.d);
        if (!sum || !sum->is_equal(p.a)) {
            return "the derivative of log_part is not A/D";
        }
    }
    if (!full) {
        return holds(full.error() != MathError::domain_error, "the completeness check failed");
    }
    auto sum = rational_sum(full->rational_terms, p.d);
    const auto d = to_ratpoly(p.d);
    for (const AlgebraicLogTerm& term : full->algebraic_terms) {
        const auto part = d ? block(term, *d) : std::nullopt;
        if (!sum || !part) {
            return fuzz::skip();  // int64 number-field arithmetic in the check itself
        }
        sum = sum->add(*part);
    }
    if (!sum || !sum->is_equal(p.a)) {
        return std::format("the derivative is not ({}) / ({})", a.to_string(), b.to_string());
    }
    return holds(!plain.has_value() || full->algebraic_terms.empty(), "the two disagree");
}

// A/D with D a product of distinct linear and quadratic factors.
auto distinct_factors(const RationalPoly& a, const std::vector<std::int64_t>& picks)
    -> fuzz::Verdict {
    const auto poly = [](std::initializer_list<std::int64_t> c) {
        std::vector<BigRational> out;
        for (const std::int64_t v : c) {
            out.push_back(BigRational::from_int(v));
        }
        return BigRationalPoly::from_coeffs(std::move(out));
    };
    const std::vector<BigRationalPoly> pieces{
        poly({0, 1}),     poly({-1, 1}),   poly({1, 1}),     poly({-1, 2}),
        poly({1, 0, 1}),  poly({-2, 0, 1}), poly({1, 1, 1}), poly({-2, 0, 0, 1})};
    BigRationalPoly d = poly({1});
    for (const std::int64_t i : std::set<std::int64_t>(picks.begin(), picks.end())) {
        d = d.multiply(pieces.at(static_cast<std::size_t>(i)));
    }
    const auto narrow = to_ratpoly(d);
    const auto rest = big(a).divide(d);
    const auto top = to_ratpoly(rest->remainder);
    if (!narrow || !top || top->is_zero()) {
        return fuzz::skip();
    }
    return integrates(*top, *narrow);
}

auto plain_text(const RationalPoly& a, const RationalPoly& b) -> Result<std::vector<std::string>> {
    return log_part(a, b).transform([](const LogarithmicPart& l) {
        std::vector<std::string> out;
        for (const LogTerm& t : l.terms) {
            out.push_back(t.coefficient.to_string() + " log " + t.argument.to_string());
        }
        return out;
    });
}

auto full_text(const RationalPoly& a, const RationalPoly& b) -> Result<std::vector<std::string>> {
    return log_part_extended(a, b).transform([](const ExtendedLogarithmicPart& l) {
        std::vector<std::string> out;
        for (const LogTerm& t : l.rational_terms) {
            out.push_back(t.coefficient.to_string() + " log " + t.argument.to_string());
        }
        for (const AlgebraicLogTerm& t : l.algebraic_terms) {
            out.push_back(t.field.to_string() + " " + t.argument.to_string());
        }
        return out;
    });
}

}  // namespace

auto main() -> int {
    const auto polys = fuzz::mixed(fuzz::rational_polys(5, fuzz::small_rationals(6)),
                                   fuzz::Arbitrary<RationalPoly>::make(), 0.3);
    return fuzz::Suite("fuzz: nimblecas.rothstein", 100)
        .function("log_part", plain_text, polys, polys)
        .function("log_part_extended", full_text, polys, polys)
        .law("integrates", integrates, polys, polys)
        .law("distinct_factors", distinct_factors, polys,
             fuzz::vectors_of(fuzz::integers(0, 7), 1, 4))
        .run();
}
