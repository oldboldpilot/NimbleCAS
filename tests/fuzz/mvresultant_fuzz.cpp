// Fuzz tests for nimblecas.mvresultant (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// References: the univariate resultant and discriminant of nimblecas.bigresultant (an independent
// Sylvester-determinant implementation over Q), the defining identity of pseudo-division, the
// vanishing of the resultant on a common factor, and that S_0 is the resultant.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigresultant;
import nimblecas.mvpoly;
import nimblecas.mvresultant;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Codes = std::vector<std::int64_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto q(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

// A univariate polynomial in x with small integer coefficients (low degree first), and its mirror
// as a BigRationalPoly.
auto build(const Codes& codes, std::size_t cap) -> std::pair<MvPoly, BigRationalPoly> {
    std::vector<MvTerm> terms;
    std::vector<BigRational> coeffs;
    std::size_t i = 0;
    for (const std::int64_t c : codes | std::views::take(cap)) {
        const std::int64_t value = c % 5 - 2;
        coeffs.push_back(q(value));
        if (value != 0) {
            terms.push_back({MvPoly::variable("x", i).leading_monomial(), q(value)});
        }
        ++i;
    }
    return {MvPoly::from_terms(std::move(terms)), BigRationalPoly::from_coeffs(std::move(coeffs))};
}

// res(a, b; x) agrees with the independent univariate resultant, for coefficients free of x.
auto univariate_resultant(const Codes& a, const Codes& b) -> fuzz::Verdict {
    const auto [pa, ba] = build(a, 6);
    const auto [pb, bb] = build(b, 6);
    const auto mine = resultant_in(pa, pb, "x");
    const auto reference = resultant(ba, bb);
    if (!mine || !reference) {
        return holds(!mine == !reference, "one refused");
    }
    const bool constant = mine->is_zero() || mine->is_constant();
    return holds(constant && mine->constant_value() == *reference, "resultant");
}

// disc(a; x) agrees with the independent univariate discriminant.
auto univariate_discriminant(const Codes& a) -> fuzz::Verdict {
    const auto [pa, ba] = build(a, 6);
    const auto mine = discriminant_in(pa, "x");
    const auto reference = discriminant(ba);
    if (ba.degree() < 1) {
        return holds(mine == std::unexpected(MathError::domain_error), "free of x");
    }
    if (!mine || !reference) {
        return holds(!mine == !reference, "one refused");
    }
    return holds(mine->is_constant() && mine->constant_value() == *reference, "discriminant");
}

// A polynomial in x and y, so the eliminant is a genuine polynomial.
auto bivariate(const Codes& codes, std::size_t cap) -> MvPoly {
    std::vector<MvTerm> terms;
    std::size_t i = 0;
    for (const std::int64_t c : codes | std::views::take(cap)) {
        const std::int64_t v = c % 5 - 2;
        if (v != 0) {
            // degree i in x, and i mod 2 in y.
            Monomial m = MvPoly::variable("x", i).leading_monomial();
            if (i % 2 == 1) {
                m = m.multiply(MvPoly::variable("y").leading_monomial());
            }
            terms.push_back({m, q(v)});
        }
        ++i;
    }
    return MvPoly::from_terms(std::move(terms));
}

// lc_x(b)^power a == q b + r with deg_x r < deg_x b.
auto pseudo(const Codes& a, const Codes& b) -> fuzz::Verdict {
    const MvPoly pa = bivariate(a, 5);
    const MvPoly pb = bivariate(b, 4);
    const auto pd = pseudo_divide(pa, pb, "x");
    if (pb.is_zero()) {
        return holds(pd == std::unexpected(MathError::division_by_zero), "zero divisor");
    }
    if (!pd) {
        return holds(pd == std::unexpected(MathError::not_implemented), "refused");
    }
    const MvPoly lead = leading_coefficient_in(pb, "x");
    const MvPoly identity = pa * lead.pow(static_cast<std::size_t>(pd->power));
    const bool degree = pd->remainder.is_zero() || pd->remainder.degree_in("x") < pb.degree_in("x");
    return holds(identity == pd->quotient * pb + pd->remainder && degree, "the identity");
}

// res(f g, f h; x) == 0, and S_0 == resultant_in, for polynomials with a planted common factor.
auto common_factor(const Codes& f, const Codes& g, const Codes& h) -> fuzz::Verdict {
    const MvPoly pf = bivariate(f, 3) + MvPoly::variable("x");  // not free of x
    // A polynomial squared plus 1 is never the zero polynomial, so neither cofactor can cancel pf.
    const MvPoly a = pf * (bivariate(g, 3) * bivariate(g, 3) + MvPoly::constant(q(1)));
    const MvPoly b = pf * (bivariate(h, 3) * bivariate(h, 3) + MvPoly::constant(q(2)));
    const auto r = resultant_in(a, b, "x");
    if (!r) {
        return holds(r == std::unexpected(MathError::not_implemented), "refused");
    }
    if (!r->is_zero()) {
        return "a common factor left the resultant nonzero";
    }
    const auto s = subresultants(a, b, "x");
    if (!s) {
        return holds(s == std::unexpected(MathError::not_implemented), "subresultants refused");
    }
    return holds(s->empty() || s->front() == *r, "S_0 is the resultant");
}

}  // namespace

auto main() -> int {
    const auto small = []() { return fuzz::vectors_of(fuzz::integers(0, 40), 0, 7); };
    return fuzz::Suite("fuzz: nimblecas.mvresultant", 300)
        .function("resultant_in", univariate_resultant, small(), small())
        .function("discriminant_in", univariate_discriminant, small())
        .function("pseudo_divide", pseudo, small(), small())
        .function("subresultants", common_factor, small(), small(), small())
        .function("principal_subresultants", common_factor, small(), small(), small())
        .function("coefficients_in", univariate_resultant, small(), small())
        .function("from_coefficients", univariate_resultant, small(), small())
        .function("leading_coefficient_in", pseudo, small(), small())
        .function("replace_variable", univariate_discriminant, small())
        .function("primitive_integer", univariate_discriminant, small())
        .function("numeric_content", univariate_discriminant, small())
        .function("content_in", pseudo, small(), small())
        .function("primitive_part_in", pseudo, small(), small())
        .function("resultant_in_zero", common_factor, small(), small(), small())
        .run();
}
