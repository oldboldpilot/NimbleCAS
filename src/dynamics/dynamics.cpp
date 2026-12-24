// The implementation of nimblecas.dynamics.
// @author Olumuyiwa Oluwasanmi

module nimblecas.dynamics;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.eigen;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.roots.real_roots;

namespace nimblecas {
namespace {

// -1, 0, +1 for a Rational's sign (denominator is kept positive in canonical form, so the
// numerator's sign is the value's sign).
[[nodiscard]] auto sign_of(const Rational& r) -> int {
    if (r.numerator() > 0) {
        return 1;
    }
    if (r.numerator() < 0) {
        return -1;
    }
    return 0;
}

}  // namespace

auto fixed_point_affine(const Matrix& a, const Matrix& b) -> Result<Matrix> {
    if (!a.is_square()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    if (b.rows() != a.rows() || b.cols() != 1) {
        return make_error<Matrix>(MathError::domain_error);
    }

    // Solve (I - A) x = b. A singular (I - A) -- a non-isolated equilibrium -- surfaces as
    // domain_error from solve, which we simply propagate.
    const Matrix id = Matrix::identity(a.rows());
    return id.subtract(a).and_then([&](const auto& shifted) -> Result<Matrix> { return shifted.solve(b); });
}

// ---------------------------------------------------------------------------
// Phase-portrait classification internals.
// ---------------------------------------------------------------------------
namespace {

// Integer square root that yields the exact root ONLY when n (>= 0) is a perfect square.
// A double sqrt seeds the search; every candidate is confirmed by exact overflow-guarded
// multiplication, so the +/-2 window around the seed makes the verdict exact regardless of
// the double's rounding.
[[nodiscard]] auto isqrt_exact(std::int64_t n) -> std::optional<std::int64_t> {
    if (n < 0) {
        return std::nullopt;
    }
    if (n == 0) {
        return std::int64_t{0};
    }
    const auto seed = static_cast<std::int64_t>(std::sqrt(static_cast<double>(n)));
    const std::int64_t lo = seed > 2 ? seed - 2 : 0;
    for (std::int64_t c = lo; c <= seed + 2; ++c) {
        std::int64_t sq = 0;
        if (__builtin_mul_overflow(c, c, &sq)) {
            continue;
        }
        if (sq == n) {
            return c;
        }
    }
    return std::nullopt;
}

// The exact square root of a rational, when it is itself rational. r = p/q in lowest terms
// (q > 0) is a rational square iff p >= 0 and both p and q are perfect squares; then
// sqrt(r) = sqrt(p)/sqrt(q). Returns nullopt otherwise (r < 0, or an irrational root).
[[nodiscard]] auto exact_sqrt(const Rational& r) -> std::optional<Rational> {
    if (r.numerator() < 0) {
        return std::nullopt;
    }
    const auto sn = isqrt_exact(r.numerator());
    const auto sd = isqrt_exact(r.denominator());
    if (!sn || !sd) {
        return std::nullopt;
    }
    auto q = Rational::make(*sn, *sd);  // *sd >= 1, so never division_by_zero
    if (!q) {
        return std::nullopt;  // a (physically unreachable) overflow in re-normalisation
    }
    return *q;
}

// The bare phase-portrait-type name (no stability adjective).
[[nodiscard]] auto phase_type_name(PhaseType t) -> std::string_view {
    switch (t) {
        case PhaseType::saddle:          return "saddle";
        case PhaseType::node:            return "node";
        case PhaseType::spiral:          return "spiral/focus";
        case PhaseType::center:          return "center";
        case PhaseType::star:            return "star";
        case PhaseType::degenerate_node: return "degenerate node";
        case PhaseType::non_isolated:    return "non-isolated equilibrium";
    }
    return "unknown";
}

}  // namespace

auto is_perfect_square(const Rational& r) -> bool {
    return exact_sqrt(r).has_value();
}

auto to_string(PhaseType t) -> std::string_view {
    return phase_type_name(t);
}

auto to_string(Stability s) -> std::string_view {
    switch (s) {
        case Stability::stable:           return "stable";
        case Stability::unstable:         return "unstable";
        case Stability::neutrally_stable: return "neutrally stable";
        case Stability::marginal:         return "marginal";
    }
    return "unknown";
}

auto to_string(LinearStability s) -> std::string_view {
    switch (s) {
        case LinearStability::sink:       return "sink (asymptotically stable)";
        case LinearStability::source:     return "source (unstable)";
        case LinearStability::saddle:     return "saddle (unstable)";
        case LinearStability::borderline:
            return "borderline (imaginary-axis / undecidable by Routh-Hurwitz alone)";
    }
    return "unknown";
}

auto classify_phase_portrait(const Matrix& a) -> Result<PhasePortrait> {
    if (!a.is_square() || a.rows() != 2) {
        return make_error<PhasePortrait>(MathError::domain_error);
    }

    return a.trace().and_then([&](const auto& tr) -> Result<PhasePortrait> {
        return a.determinant().and_then([&](const auto& det) -> Result<PhasePortrait> {
            const Rational t = tr;
            const Rational d = det;

            // delta = t^2 - 4 d, all exact over Q.
            return t.multiply(t).and_then([&](const auto& t2) -> Result<PhasePortrait> {
                return d.multiply(Rational::from_int(4)).and_then([&](const auto& four_d) { return t2.subtract(four_d); }).and_then([&](const auto& delta_r) -> Result<PhasePortrait> {
                    const Rational delta = delta_r;

                    const int s_t = sign_of(t);
                    const int s_d = sign_of(d);
                    const int s_delta = sign_of(delta);

                    PhasePortrait p{};
                    p.trace = t;
                    p.determinant = d;
                    p.discriminant = delta;
                    p.complex_eigenvalues = (s_delta < 0);
                    p.repeated_eigenvalue = (s_delta == 0);
                    p.eigenvalues_rational = false;

                    const Rational two = Rational::from_int(2);
                    const auto branch = [&]() -> Result<void> {
                        if (s_delta >= 0) {
                            // Real eigenvalues (t +/- sqrt(delta)) / 2 -- exact only when delta is a square.
                            if (auto root = exact_sqrt(delta)) {
                                return t.subtract(*root).and_then([&](const auto& lo_num) -> Result<void> {
                                    return t.add(*root).and_then([&](const auto& hi_num) -> Result<void> {
                                        return lo_num.divide(two).and_then([&](const auto& l1) -> Result<void> {
                                            return hi_num.divide(two).transform([&](const auto& l2) {
                                                p.lambda1 = l1;
                                                p.lambda2 = l2;
                                                p.eigenvalues_rational = true;
                                            });
                                        });
                                    });
                                });
                            }
                            return {};
                        } else {
                            // Complex pair t/2 +/- sqrt(-delta)/2 * i. The real part is always exact; the
                            // imaginary magnitude is exact only when -delta is a perfect square.
                            return t.divide(two).and_then([&](const auto& rp) -> Result<void> {
                                p.real_part = rp;
                                // -delta > 0
                                return delta.negate().and_then([&](const auto& neg_delta) -> Result<void> {
                                    if (auto root = exact_sqrt(neg_delta)) {
                                        return root->divide(two).transform([&](const auto& ip) {
                                            p.imag_part = ip;
                                            p.eigenvalues_rational = true;
                                        });
                                    }
                                    return {};
                                });
                            });
                        }
                        return {};
                    };
                    return branch().and_then([&]() -> Result<PhasePortrait> {

                        if (s_d < 0) {
                            // det A < 0: eigenvalues real of opposite sign (delta = t^2 - 4d > 0 automatically).
                            p.type = PhaseType::saddle;
                            p.stability = Stability::unstable;
                        } else if (s_d == 0) {
                            // det A == 0: a zero eigenvalue, so the equilibrium is non-isolated (a line, or a
                            // plane when A == 0). The eigenvalues are 0 and t; the stability of the line splits
                            // three ways, all decided exactly over Q:
                            //   - t > 0: a genuinely growing direction (the eigenvalue t > 0) -- UNSTABLE.
                            //   - t < 0: eigenvalues 0 and t are distinct, so A is diagonalizable; solutions are
                            //            bounded and relax onto the line of equilibria -- MARGINAL.
                            //   - t == 0: both eigenvalues are 0. If A == 0 every point is a fixed point and the
                            //            flow is trivially bounded (MARGINAL). Otherwise A is a defective
                            //            nilpotent Jordan block: the flow is x(t) = x0 + t*(A x0), which grows
                            //            linearly WITHOUT BOUND for any A x0 != 0, so the origin is Lyapunov
                            //            UNSTABLE. Reporting "bounded/marginal" here would be a claim the
                            //            classifier cannot justify (Rule 32), so a defective nilpotent is unstable.
                            p.type = PhaseType::non_isolated;
                            if (s_t > 0) {
                                p.stability = Stability::unstable;
                            } else if (s_t < 0) {
                                p.stability = Stability::marginal;
                            } else {
                                const bool zero_matrix = a.at(0, 0).is_zero() && a.at(0, 1).is_zero() &&
                                                         a.at(1, 0).is_zero() && a.at(1, 1).is_zero();
                                p.stability = zero_matrix ? Stability::marginal : Stability::unstable;
                            }
                        } else if (s_delta > 0) {
                            // det A > 0, delta > 0: real distinct eigenvalues of a common sign (that of t,
                            // which cannot be zero here since t^2 > 4d > 0).
                            p.type = PhaseType::node;
                            p.stability = (s_t < 0) ? Stability::stable : Stability::unstable;
                        } else if (s_delta < 0) {
                            // det A > 0, delta < 0: a complex pair with real part t/2.
                            if (s_t == 0) {
                                p.type = PhaseType::center;
                                p.stability = Stability::neutrally_stable;
                            } else {
                                p.type = PhaseType::spiral;
                                p.stability = (s_t < 0) ? Stability::stable : Stability::unstable;
                            }
                        } else {
                            // det A > 0, delta == 0: a repeated real eigenvalue t/2 (nonzero, since d > 0). A
                            // star (proper node) exactly when A is the scalar matrix lambda*I -- both
                            // off-diagonals zero and the two diagonal entries equal; otherwise A is defective
                            // (one eigenvector) and the origin is an improper/degenerate node.
                            const bool scalar = a.at(0, 1).is_zero() && a.at(1, 0).is_zero() &&
                                                (a.at(0, 0) == a.at(1, 1));
                            p.type = scalar ? PhaseType::star : PhaseType::degenerate_node;
                            p.stability = (s_t < 0) ? Stability::stable : Stability::unstable;
                        }

                        // A human-readable one-liner.
                        switch (p.type) {
                            case PhaseType::saddle:
                                p.description = "saddle (unstable)";
                                break;
                            case PhaseType::center:
                                p.description = "center (neutrally stable)";
                                break;
                            case PhaseType::non_isolated:
                                p.description = (p.stability == Stability::unstable)
                                                    ? "non-isolated equilibrium (unbounded growth, unstable)"
                                                    : "non-isolated equilibrium (bounded, marginal)";
                                break;
                            default:
                                p.description = std::string(to_string(p.stability)) + " " +
                                                std::string(phase_type_name(p.type));
                                break;
                        }

                        return std::move(p);
                    });
                });
            });
        });
    });
}

auto classify_linear_stability(const Matrix& a) -> Result<StabilityClassification> {
    if (!a.is_square() || a.rows() < 1) {
        return make_error<StabilityClassification>(MathError::domain_error);
    }
    return routh_rhp_count(a).and_then([&](const auto& rc) -> Result<StabilityClassification> {

        StabilityClassification out{};
        out.dimension = a.rows();
        if (!rc.regular) {
            out.verdict = LinearStability::borderline;
            out.rhp_count = -1;
            out.asymptotically_stable = false;
            return std::move(out);
        }

        const std::int64_t k = rc.rhp;
        const std::int64_t n = static_cast<std::int64_t>(a.rows());
        out.rhp_count = k;
        if (k == 0) {
            out.verdict = LinearStability::sink;
        } else if (k == n) {
            out.verdict = LinearStability::source;
        } else {
            out.verdict = LinearStability::saddle;
        }
        out.asymptotically_stable = (out.verdict == LinearStability::sink);
        return std::move(out);
    });
}

}  // namespace nimblecas

// ===========================================================================
// Spectral stability of even characteristic polynomials.
// ===========================================================================
namespace nimblecas {
namespace {

// A Rational is canonical, so its denominator is not zero and the quotient always exists.
[[nodiscard]] auto to_big(const Rational& r) -> BigRational {
    return BigRational::from_int(r.numerator())
        .divide(BigRational::from_int(r.denominator()))
        .value_or(BigRational{});
}

}  // namespace

auto classify_even_spectrum(const RationalPoly& charpoly) -> Result<EvenSpectrum> {
    const std::int64_t deg = charpoly.degree();
    if (deg < 2 || deg % 2 != 0) {
        return make_error<EvenSpectrum>(MathError::domain_error);
    }
    std::vector<Rational> qc;
    for (std::int64_t k = 0; k <= deg; ++k) {
        const Rational c = charpoly.coefficient(static_cast<std::size_t>(k));
        if (k % 2 == 1) {
            if (!c.is_zero()) {
                return make_error<EvenSpectrum>(MathError::domain_error);  // not even
            }
            continue;
        }
        qc.push_back(c);
    }
    EvenSpectrum out{};
    out.reduced = RationalPoly::from_coeffs(std::move(qc));
    const BigRationalPoly q = to_bigratpoly(out.reduced);
    const std::int64_t m = q.degree();

    // Cauchy bound: every root of q lies in (-B, B).
    BigRational bound = BigRational::from_int(0);
    return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, m)), [&](std::int64_t i) -> Result<void> {
        return q.coefficient(static_cast<std::size_t>(i)).divide(q.leading_coefficient()).transform([&](const auto& r) {
            const BigRational a = r.sign() < 0 ? r.negate() : r;
            if (a > bound) {
                bound = a;
            }
        });
    }).and_then([&]() -> Result<EvenSpectrum> {
        bound = bound.add(BigRational::from_int(1));

        return q.gcd(q.derivative()).and_then([&](const auto& sqf) -> Result<EvenSpectrum> {
            out.square_free = sqf.degree() == 0;
            const std::int64_t distinct = m - sqf.degree();  // degree of the square-free part

            // Distinct roots in (-B, 0]; a root AT zero (q(0) == 0) is a zero eigenvalue.
            return count_real_roots(q, bound.negate(), BigRational::from_int(0)).and_then([&](const auto& upto_zero) -> Result<EvenSpectrum> {
                const bool zero_root = out.reduced.coefficient(0).is_zero();
                out.negative_roots = upto_zero - (zero_root ? 1U : 0U);

                const auto on_axis = static_cast<std::int64_t>(upto_zero);  // roots s <= 0: λ on iR
                if (on_axis < distinct) {
                    out.verdict = SpectralStability::unstable;  // some s > 0 or complex: Re λ > 0
                } else if (out.square_free && !zero_root) {
                    out.verdict = SpectralStability::stable;
                } else {
                    out.verdict = SpectralStability::degenerate;
                }
                return std::move(out);
            });
        });
    });
}

auto classify_hamiltonian_linearisation(const Matrix& a) -> Result<EvenSpectrum> {
    if (!a.is_square() || a.rows() < 2) {
        return make_error<EvenSpectrum>(MathError::domain_error);
    }
    return characteristic_polynomial_int64(a).and_then([&](const auto& p) -> Result<EvenSpectrum> { return classify_even_spectrum(p); });
}

auto to_string(SpectralStability s) -> std::string_view {
    switch (s) {
        case SpectralStability::stable:     return "spectrally stable (linear centre)";
        case SpectralStability::unstable:   return "unstable";
        case SpectralStability::degenerate: return "degenerate (linear test inconclusive)";
    }
    return "degenerate (linear test inconclusive)";
}

}  // namespace nimblecas
