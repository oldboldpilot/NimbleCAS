// Rothstein-Trager logarithmic integration -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.rothstein;

import std;
import nimblecas.core;
import nimblecas.railway;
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
    return try_for_each(values, [&](const BigRational& value) -> Result<void> {
        return all.divide(node(i)).and_then([&](const auto& basis) -> Result<void> {
            BigRational denominator = BigRational::from_int(1);
            for (std::int64_t k = 0; k < count; ++k) {
                if (k != i) {
                    denominator = denominator.multiply(BigRational::from_int(i - k));
                }
            }
            return value.divide(denominator).transform([&](const auto& weight) {
                out = out.add(basis.quotient.scale(weight));
                ++i;
            });
        });
    }).and_then([&]() -> Result<Poly> { return std::move(out); });
}

[[nodiscard]] auto build_reduced_problem(const RationalPoly& numerator,
                                         const RationalPoly& denominator)
    -> Result<ReducedProblem> {
    if (std::max(numerator.degree(), denominator.degree()) > kMaxLogDegree) {
        return make_error<ReducedProblem>(MathError::not_implemented);
    }
    const Poly top = Poly::from_ratpoly(numerator);
    const Poly bottom = Poly::from_ratpoly(denominator);
    return top.gcd(bottom).and_then([&](const auto& g) -> Result<ReducedProblem> {
        auto a = top.divide(g);
        auto d = bottom.divide(g);
        if (!a || !d) {
            return make_error<ReducedProblem>(MathError::domain_error);
        }
        return d->quotient.leading_coefficient().reciprocal().and_then([&](const auto& unit) -> Result<ReducedProblem> {
            ReducedProblem out{.a = a->quotient.scale(unit),
                               .d = d->quotient.scale(unit),
                               .dprime = {},
                               .r = {}};
            if (out.a.degree() >= out.d.degree()) {
                return make_error<ReducedProblem>(MathError::not_implemented);  // must be proper
            }
            out.dprime = out.d.derivative();
            // R has degree <= deg D in t: sample it at t = 0 .. deg D.
            std::vector<BigRational> values;
            return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, out.d.degree() + 1)), [&](std::int64_t k) -> Result<void> {
                return resultant(out.d, out.a.subtract(out.dprime.scale(BigRational::from_int(k)))).transform([&](auto value) { values.push_back(std::move(value)); });
            }).and_then([&] { return interpolate(values); }).and_then([&](auto r) -> Result<ReducedProblem> {
                out.r = std::move(r);
                return std::move(out);
            });
        });
    });
}

// The term c log(gcd(A - c D', D)), or nothing for a zero residue or a constant argument.
[[nodiscard]] auto rational_log_term(const ReducedProblem& problem, const Rational& c)
    -> Result<std::optional<LogTerm>> {
    using Out = std::optional<LogTerm>;
    if (c.is_zero()) {
        return Out{};
    }
    const BigRational residue = Poly::from_ratpoly(RationalPoly::constant(c)).coefficient(0);
    return problem.a.subtract(problem.dprime.scale(residue)).gcd(problem.d).and_then([&](const auto& argument) -> Result<Out> {
        if (argument.degree() < 1) {
            return Out{};
        }
        return argument.to_ratpoly().and_then([&](auto narrow) -> Result<Out> { return Out{LogTerm{.coefficient = c, .argument = std::move(narrow)}}; });
    });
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
    return build_reduced_problem(numerator, denominator).and_then([&](const auto& rp) -> Result<Out> {
        return factor_over_Q(rp.r).and_then([&](const auto& factors) -> Result<Out> {
            // Every residue must be rational: R splits into linear factors.
            std::vector<Rational> roots;
            return try_for_each(factors, [&](const auto& entry) -> Result<void> {
                const auto& [wide, multiplicity] = entry;
                if (wide.degree() != 1) {
                    return make_error<void>(MathError::not_implemented);
                }
                return wide.to_ratpoly().and_then([&](const auto& narrow) { return root_of_linear_factor(narrow); }).transform([&](const auto& root) { roots.push_back(root); });
            }).and_then([&]() -> Result<Out> {
                std::ranges::sort(roots, rational_less);
                Out result;
                return try_for_each(roots, [&](const Rational& c) -> Result<void> {
                    return rational_log_term(rp, c).transform([&](auto term) {
                        if (term) {
                            result.terms.push_back(*std::move(term));
                        }
                    });
                }).and_then([&]() -> Result<Out> { return std::move(result); });
            });
        });
    });
}

auto log_part_extended(const RationalPoly& numerator, const RationalPoly& denominator)
    -> Result<ExtendedLogarithmicPart> {
    if (denominator.is_zero()) {
        return make_error<ExtendedLogarithmicPart>(MathError::division_by_zero);
    }
    if (numerator.is_zero()) {
        return ExtendedLogarithmicPart{};  // integral of 0 has no logarithmic part
    }
    return build_reduced_problem(numerator, denominator).and_then([&](const auto& rp) -> Result<ExtendedLogarithmicPart> {
        // Factor R(t) completely over Q; a budget exhaustion here is an honest not_implemented.
        return factor_over_Q(rp.r).and_then([&](const auto& factors) -> Result<ExtendedLogarithmicPart> {
            // factor_over_Q makes no ordering guarantee; sort for a reproducible term order.
            std::vector<std::pair<RationalPoly, std::int64_t>> sorted;
            return try_for_each(factors, [&](const auto& entry) -> Result<void> {
                const auto& [wide, multiplicity] = entry;
                return wide.to_ratpoly().transform([&](auto narrow) { sorted.emplace_back(std::move(narrow), multiplicity); });
            }).and_then([&]() -> Result<ExtendedLogarithmicPart> {
                std::ranges::sort(sorted, [](const auto& x, const auto& y) {
                    return poly_less(x.first, y.first);
                });

                ExtendedLogarithmicPart result;
                std::int64_t degree_sum = 0;  // completeness tripwire: must equal deg(D) at the end
                return try_for_each(sorted, [&](const auto& entry) -> Result<void> {
                    const auto& [factor, multiplicity] = entry;
                    (void)multiplicity;  // a multiplicity m means x-degree m in the argument, not a
                                          // repeated term: each DISTINCT irreducible factor contributes once
                    if (factor.degree() == 1) {
                        return root_of_linear_factor(factor).and_then([&](const auto& c) { return rational_log_term(rp, c); }).transform([&](const auto& term) {
                            if (term) {
                                degree_sum += term->argument.degree();
                                result.rational_terms.push_back(std::move(*term));
                            }
                        });
                    }

                    // deg >= 2: the residue lives in the extension field Q[t]/(factor).
                    return NumberField::create(factor).and_then([&](const auto& field_r) -> Result<void> {
                        const NumberField& field = field_r;
                        return field.generator().and_then([&](const auto& alpha_r) -> Result<void> {
                            const AlgebraicNumber& alpha = alpha_r;

                            auto a = rp.a.to_ratpoly();
                            auto d = rp.d.to_ratpoly();
                            auto dprime = rp.dprime.to_ratpoly();
                            if (!a || !d || !dprime) {
                                return make_error<void>(MathError::overflow);
                            }
                            const AlgebraicPoly a_k = AlgebraicPoly::embed(field, *a);
                            const AlgebraicPoly dprime_k = AlgebraicPoly::embed(field, *dprime);
                            // alpha * D'
                            return dprime_k.scale(alpha).and_then([&](const auto& scaled) {
                                // A - alpha*D', over K
                                return a_k.subtract(scaled);
                            }).and_then([&](const auto& shifted) -> Result<void> {
                                const AlgebraicPoly d_k = AlgebraicPoly::embed(field, *d);
                                // monic (AlgebraicPoly::gcd always normalises)
                                return shifted.gcd(d_k).and_then([&](auto v) -> Result<void> {
                                    if (v.degree() < 1) {
                                        // A trivial argument here would silently drop x-degree from the completeness
                                        // identity with no way to account for it: an honest domain_error, not a skip.
                                        return make_error<void>(MathError::domain_error);
                                    }
                                    degree_sum += field.degree() * v.degree();
                                    result.algebraic_terms.push_back(
                                        AlgebraicLogTerm{.field = field, .residue = alpha, .argument = std::move(v)});
                                    return {};
                                });
                            });
                        });
                    });
                }).and_then([&]() -> Result<ExtendedLogarithmicPart> {

                    if (degree_sum != rp.d.degree()) {
                        // Rule 32 tripwire: the R-T degree identity failed. Never emit a partial result.
                        return make_error<ExtendedLogarithmicPart>(MathError::domain_error);
                    }
                    return std::move(result);
                });
            });
        });
    });
}

}  // namespace nimblecas
