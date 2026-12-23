// Rothstein-Trager logarithmic integration -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.rothstein;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigresultant;
import nimblecas.bigfactor;
import nimblecas.algnum;
import nimblecas.algpoly;

namespace nimblecas {
namespace {

using Poly = BigRationalPoly;

// A/D in lowest terms with D monic, D', and R(t) = res_x(D, A - t D').
struct ReducedProblem {
    Poly a;
    Poly d;
    Poly dprime;
    Poly r;
};

// Lagrange interpolation through (k, values[k]) for k = 0, 1, ...
[[nodiscard]] auto interpolate(const std::vector<BigRational>& values) -> Result<Poly> {
    Poly all = Poly::constant(BigRational::from_int(1));  // prod (t - k)
    const auto node = [](std::int64_t k) {
        return Poly::from_coeffs({BigRational::from_int(-k), BigRational::from_int(1)});
    };
    const auto count = static_cast<std::int64_t>(values.size());
    for (std::int64_t k = 0; k < count; ++k) {
        all = all.multiply(node(k));
    }
    Poly out;
    std::int64_t i = 0;
    for (const BigRational& value : values) {
        auto basis = all.divide(node(i));
        if (!basis) {
            return make_error<Poly>(basis.error());
        }
        BigRational denominator = BigRational::from_int(1);
        for (std::int64_t k = 0; k < count; ++k) {
            if (k != i) {
                denominator = denominator.multiply(BigRational::from_int(i - k));
            }
        }
        auto weight = value.divide(denominator);
        if (!weight) {
            return make_error<Poly>(weight.error());
        }
        out = out.add(basis->quotient.scale(*weight));
        ++i;
    }
    return out;
}

[[nodiscard]] auto build_reduced_problem(const RationalPoly& numerator,
                                         const RationalPoly& denominator)
    -> Result<ReducedProblem> {
    if (std::max(numerator.degree(), denominator.degree()) > kMaxLogDegree) {
        return make_error<ReducedProblem>(MathError::not_implemented);
    }
    const Poly top = Poly::from_ratpoly(numerator);
    const Poly bottom = Poly::from_ratpoly(denominator);
    auto g = top.gcd(bottom);
    if (!g) {
        return make_error<ReducedProblem>(g.error());
    }
    auto a = top.divide(*g);
    auto d = bottom.divide(*g);
    if (!a || !d) {
        return make_error<ReducedProblem>(MathError::domain_error);
    }
    auto unit = d->quotient.leading_coefficient().reciprocal();
    if (!unit) {
        return make_error<ReducedProblem>(unit.error());
    }
    ReducedProblem out{.a = a->quotient.scale(*unit),
                       .d = d->quotient.scale(*unit),
                       .dprime = {},
                       .r = {}};
    if (out.a.degree() >= out.d.degree()) {
        return make_error<ReducedProblem>(MathError::not_implemented);  // must be proper
    }
    out.dprime = out.d.derivative();
    // R has degree <= deg D in t: sample it at t = 0 .. deg D.
    std::vector<BigRational> values;
    for (std::int64_t k = 0; k <= out.d.degree(); ++k) {
        auto value = resultant(out.d, out.a.subtract(out.dprime.scale(BigRational::from_int(k))));
        if (!value) {
            return make_error<ReducedProblem>(value.error());
        }
        values.push_back(*std::move(value));
    }
    auto r = interpolate(values);
    if (!r) {
        return make_error<ReducedProblem>(r.error());
    }
    out.r = *std::move(r);
    return out;
}

// The term c log(gcd(A - c D', D)), or nothing for a zero residue or a constant argument.
[[nodiscard]] auto rational_log_term(const ReducedProblem& problem, const Rational& c)
    -> Result<std::optional<LogTerm>> {
    using Out = std::optional<LogTerm>;
    if (c.is_zero()) {
        return Out{};
    }
    const BigRational residue = Poly::from_ratpoly(RationalPoly::constant(c)).coefficient(0);
    auto argument = problem.a.subtract(problem.dprime.scale(residue)).gcd(problem.d);
    if (!argument) {
        return make_error<Out>(argument.error());
    }
    if (argument->degree() < 1) {
        return Out{};
    }
    auto narrow = argument->to_ratpoly();
    if (!narrow) {
        return make_error<Out>(narrow.error());
    }
    return Out{LogTerm{.coefficient = c, .argument = *std::move(narrow)}};
}

// Deterministic total order over Rationals (NOT numeric magnitude — just stable and
// overflow-free), used only to make factor_over_Q's no-particular-order output
// reproducible across runs.
[[nodiscard]] auto rational_less(const Rational& x, const Rational& y) -> bool {
    if (x.numerator() != y.numerator()) {
        return x.numerator() < y.numerator();
    }
    return x.denominator() < y.denominator();
}

// Deterministic total order over RationalPolys: degree ascending, then lexicographic by
// coefficient (constant term first).
[[nodiscard]] auto poly_less(const RationalPoly& x, const RationalPoly& y) -> bool {
    if (x.degree() != y.degree()) {
        return x.degree() < y.degree();
    }
    const std::span<const Rational> xc = x.coefficients();
    const std::span<const Rational> yc = y.coefficients();
    for (std::size_t i = 0; i < xc.size(); ++i) {
        if (!(xc[i] == yc[i])) {
            return rational_less(xc[i], yc[i]);
        }
    }
    return false;
}

// The root p/q of a degree-1 factor q t - p with integer coefficients.
[[nodiscard]] auto root_of_linear_factor(const RationalPoly& factor) -> Result<Rational> {
    return factor.coefficient(0).negate().and_then(
        [&](const Rational& p) { return p.divide(factor.coefficient(1)); });
}

}  // namespace

auto log_part(const RationalPoly& numerator, const RationalPoly& denominator)
    -> Result<LogarithmicPart> {
    using Out = LogarithmicPart;
    if (denominator.is_zero()) {
        return make_error<Out>(MathError::division_by_zero);
    }
    if (numerator.is_zero()) {
        return Out{};  // integral of 0 has no logarithmic part
    }
    auto rp = build_reduced_problem(numerator, denominator);
    if (!rp) {
        return make_error<Out>(rp.error());
    }
    auto factors = factor_over_Q(rp->r);
    if (!factors) {
        return make_error<Out>(factors.error());
    }
    // Every residue must be rational: R splits into linear factors.
    std::vector<Rational> roots;
    for (const auto& [wide, multiplicity] : *factors) {
        if (wide.degree() != 1) {
            return make_error<Out>(MathError::not_implemented);
        }
        auto narrow = wide.to_ratpoly();
        if (!narrow) {
            return make_error<Out>(narrow.error());
        }
        auto root = root_of_linear_factor(*narrow);
        if (!root) {
            return make_error<Out>(root.error());
        }
        roots.push_back(*root);
    }
    std::ranges::sort(roots, rational_less);
    Out result;
    for (const Rational& c : roots) {
        auto term = rational_log_term(*rp, c);
        if (!term) {
            return make_error<Out>(term.error());
        }
        if (*term) {
            result.terms.push_back(*std::move(*term));
        }
    }
    return result;
}

auto log_part_extended(const RationalPoly& numerator, const RationalPoly& denominator)
    -> Result<ExtendedLogarithmicPart> {
    if (denominator.is_zero()) {
        return make_error<ExtendedLogarithmicPart>(MathError::division_by_zero);
    }
    if (numerator.is_zero()) {
        return ExtendedLogarithmicPart{};  // integral of 0 has no logarithmic part
    }
    auto rp = build_reduced_problem(numerator, denominator);
    if (!rp) {
        return make_error<ExtendedLogarithmicPart>(rp.error());
    }
    // Factor R(t) completely over Q; a budget exhaustion here is an honest not_implemented.
    auto factors = factor_over_Q(rp->r);
    if (!factors) {
        return make_error<ExtendedLogarithmicPart>(factors.error());
    }
    // factor_over_Q makes no ordering guarantee; sort for a reproducible term order.
    std::vector<std::pair<RationalPoly, std::int64_t>> sorted;
    for (const auto& [wide, multiplicity] : *factors) {
        auto narrow = wide.to_ratpoly();
        if (!narrow) {
            return make_error<ExtendedLogarithmicPart>(narrow.error());
        }
        sorted.emplace_back(*std::move(narrow), multiplicity);
    }
    std::ranges::sort(sorted, [](const auto& x, const auto& y) {
        return poly_less(x.first, y.first);
    });

    ExtendedLogarithmicPart result;
    std::int64_t degree_sum = 0;  // completeness tripwire: must equal deg(D) at the end
    for (const auto& [factor, multiplicity] : sorted) {
        (void)multiplicity;  // a multiplicity m means x-degree m in the argument, not a
                              // repeated term: each DISTINCT irreducible factor contributes once
        if (factor.degree() == 1) {
            auto c = root_of_linear_factor(factor);
            if (!c) {
                return make_error<ExtendedLogarithmicPart>(c.error());
            }
            auto term = rational_log_term(*rp, *c);
            if (!term) {
                return make_error<ExtendedLogarithmicPart>(term.error());
            }
            if (*term) {
                degree_sum += (*term)->argument.degree();
                result.rational_terms.push_back(std::move(**term));
            }
            continue;
        }

        // deg >= 2: the residue lives in the extension field Q[t]/(factor).
        auto field_r = NumberField::create(factor);
        if (!field_r) {
            return make_error<ExtendedLogarithmicPart>(field_r.error());
        }
        const NumberField& field = *field_r;
        auto alpha_r = field.generator();
        if (!alpha_r) {
            return make_error<ExtendedLogarithmicPart>(alpha_r.error());
        }
        const AlgebraicNumber& alpha = *alpha_r;

        auto a = rp->a.to_ratpoly();
        auto d = rp->d.to_ratpoly();
        auto dprime = rp->dprime.to_ratpoly();
        if (!a || !d || !dprime) {
            return make_error<ExtendedLogarithmicPart>(MathError::overflow);
        }
        const AlgebraicPoly a_k = AlgebraicPoly::embed(field, *a);
        const AlgebraicPoly dprime_k = AlgebraicPoly::embed(field, *dprime);
        auto scaled = dprime_k.scale(alpha);  // alpha * D'
        if (!scaled) {
            return make_error<ExtendedLogarithmicPart>(scaled.error());
        }
        auto shifted = a_k.subtract(*scaled);  // A - alpha*D', over K
        if (!shifted) {
            return make_error<ExtendedLogarithmicPart>(shifted.error());
        }
        const AlgebraicPoly d_k = AlgebraicPoly::embed(field, *d);
        auto v = shifted->gcd(d_k);  // monic (AlgebraicPoly::gcd always normalises)
        if (!v) {
            return make_error<ExtendedLogarithmicPart>(v.error());
        }
        if (v->degree() < 1) {
            // A trivial argument here would silently drop x-degree from the completeness
            // identity with no way to account for it: an honest domain_error, not a skip.
            return make_error<ExtendedLogarithmicPart>(MathError::domain_error);
        }
        degree_sum += field.degree() * v->degree();
        result.algebraic_terms.push_back(
            AlgebraicLogTerm{.field = field, .residue = alpha, .argument = std::move(*v)});
    }

    if (degree_sum != rp->d.degree()) {
        // Rule 32 tripwire: the R-T degree identity failed. Never emit a partial result.
        return make_error<ExtendedLogarithmicPart>(MathError::domain_error);
    }
    return result;
}

}  // namespace nimblecas
