// NimbleCAS celestial mechanics and astrodynamics, symbolically.
// @author Olumuyiwa Oluwasanmi
//
// This module COMPOSES the existing engine; it does not reimplement it. Truncated series
// are PowerSeries (nimblecas.powerseries); identities are decided by expand::is_zero_modulo
// and mechanics' brackets; irrational constants are exact real algebraic numbers from
// roots' Sturm isolation and algnum's NumberField; stability verdicts come from
// nimblecas.dynamics; determinants from nimblecas.tensor; matrix exponentials from
// nimblecas.matexp; closed forms export through nimblecas.latex (to_latex / to_cpp).
//
// HONESTY (Rule 32). Every result says which of three kinds it is:
//   * EXACT closed form       -- an Expr equal to the quantity (e.g. the CW state-transition
//                                matrix, L4/L5, the Jacobi integral, Delta-v formulas);
//   * EXACT PER TERM, TRUNCATED -- a series whose every retained coefficient is an exact
//                                rational and whose omitted tail is stated (the Kepler
//                                e-series through e^N, f and g through t^N, Stumpff through
//                                z^N);
//   * EXACT ALGEBRAIC NUMBER  -- an irreducible polynomial over Q and an isolating interval
//                                with rational endpoints (never a decimal).
// Floating point appears only in clearly named numeric helpers (evaluate, the remainder
// bound), and those say so.

export module nimblecas.celestial;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.diff;
import nimblecas.ratpoly;
import nimblecas.powerseries;
import nimblecas.vectorcalc;
import nimblecas.series;
import nimblecas.tensor;
import nimblecas.matrix;
import nimblecas.matexp;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.roots;
import nimblecas.factor;
import nimblecas.algnum;
import nimblecas.dynamics;

export namespace nimblecas::celestial {

// ===========================================================================
// 1. Kepler-equation series (Lagrange inversion through Bessel coefficients).
// ===========================================================================

// sin(k M) or cos(k M) harmonics.
enum class Harmonic : std::uint8_t { sine, cosine };

// One term c * e^power * trig(harmonic * M), c an exact rational.
struct FourierTerm {
    std::size_t power{};
    std::size_t harmonic{};
    Rational coefficient;
};

// A finite eccentricity-Fourier series  Σ c_{p,k} e^p trig(k M), truncated after e^order:
// every retained coefficient is EXACT, and the omitted tail is O(e^(order+1)). The full
// e-power series converges uniformly in M exactly for e below the Laplace limit
// 0.6627434193... (the root of x exp(sqrt(1+x^2)) = 1 + sqrt(1+x^2)).
class EccentricitySeries {
public:
    EccentricitySeries(Harmonic kind, std::size_t order, std::vector<FourierTerm> terms)
        : kind_(kind), order_(order), terms_(std::move(terms)) {}

    [[nodiscard]] auto kind() const noexcept -> Harmonic { return kind_; }
    [[nodiscard]] auto order() const noexcept -> std::size_t { return order_; }
    [[nodiscard]] auto terms() const noexcept -> std::span<const FourierTerm> { return terms_; }
    // The exact coefficient of e^power trig(harmonic M) (0 when absent).
    [[nodiscard]] auto coefficient(std::size_t power, std::size_t harmonic) const -> Rational;
    // The truncated sum as an Expr in the given symbols (sin/cos applications).
    [[nodiscard]] auto to_expr(std::string_view e = "e", std::string_view M = "M") const
        -> Expr;
    // NUMERIC: the truncated sum evaluated in double (for cross-checks only).
    [[nodiscard]] auto evaluate(double e, double M) const -> double;

private:
    Harmonic kind_;
    std::size_t order_;
    std::vector<FourierTerm> terms_;
};

// J_n(s e) as an exact power series in e through e^order (order + 1 coefficients):
// J_n(x) = Σ_m (-1)^m (x/2)^(n+2m) / (m! (n+m)!), and J_{-n} = (-1)^n J_n.
[[nodiscard]] auto bessel_j_series(std::int64_t n, std::int64_t s, std::size_t order)
    -> Result<PowerSeries>;

// E - M = Σ_{s>=1} (2/s) J_s(s e) sin(s M)  (Lagrange's inversion of E - e sin E = M).
[[nodiscard]] auto eccentric_anomaly_series(std::size_t order) -> Result<EccentricitySeries>;

// The equation of the centre ν - M = 2 Σ_s (1/s) [J_s(se) + Σ_{p>=1} β^p (J_{s-p}(se) +
// J_{s+p}(se))] sin(sM), with β = (1 - sqrt(1-e^2))/e computed as an exact PowerSeries.
[[nodiscard]] auto equation_of_centre_series(std::size_t order) -> Result<EccentricitySeries>;

// r/a = 1 + e^2/2 - 2 Σ_s (1/s^2) e d/de[J_s(s e)] cos(s M).
[[nodiscard]] auto radius_series(std::size_t order) -> Result<EccentricitySeries>;

// a/r = 1 + 2 Σ_s J_s(s e) cos(s M).
[[nodiscard]] auto inverse_radius_series(std::size_t order) -> Result<EccentricitySeries>;

// NUMERIC: an upper bound on |(E - M) - S_order(e, M)| for every real M, evaluated in double
// from the exact formula
//   Σ_{s<=N} (2/s) T_s(e)  +  (2/(N+1)) q^(N+1) / (1 - q),   q = e exp(sqrt(1-e^2))/(1+sqrt(1-e^2)),
// where T_s is the first omitted term of J_s(s e) (an alternating tail whose terms decrease --
// the premise is checked, not_implemented if it fails at this order) and the second part
// bounds every omitted harmonic by Kapteyn's |J_s(s e)| <= q^s. Valid for 0 <= e < 1
// (domain_error otherwise). The e-power series itself converges uniformly in M only below
// the Laplace limit e = 0.6627434193...; past it the bound is still true but grows with N.
[[nodiscard]] auto eccentric_anomaly_remainder_bound(std::size_t order, double e)
    -> Result<double>;

// ===========================================================================
// 2. Lagrange f and g series; Stumpff functions.
// ===========================================================================

// f(t) = Σ F_n t^n / n!, g(t) = Σ G_n t^n / n! through t^order, with F_n, G_n EXACT
// polynomials in the symbols u = μ/r0^3, p = (r0·v0)/r0^2, q = v0^2/r0^2 - u. Built from
// F_0 = 1, G_0 = 0, F_{n+1} = D F_n - u G_n, G_{n+1} = F_n + D G_n, where D is the time
// derivation du/dt = -3up, dp/dt = q - 2p^2, dq/dt = -p(u + 2q).
struct FGSeries {
    std::size_t order{};
    std::vector<Expr> F;  // F_0..F_order
    std::vector<Expr> G;  // G_0..G_order
    // Σ F_n t^n/n! and Σ G_n t^n/n! as Exprs in t.
    [[nodiscard]] auto f(std::string_view t = "t") const -> Result<Expr>;
    [[nodiscard]] auto g(std::string_view t = "t") const -> Result<Expr>;
};
[[nodiscard]] auto fg_series(std::size_t order) -> Result<FGSeries>;

// The Stumpff function c_k(z) = Σ_j (-z)^j / (2j + k)! as an exact PowerSeries through z^order.
// C(z) = c_2(z), S(z) = c_3(z).
[[nodiscard]] auto stumpff_series(std::size_t k, std::size_t order) -> Result<PowerSeries>;

// Closed forms for z > 0 (elliptic):  C = (1 - cos sqrt z)/z,  S = (sqrt z - sin sqrt z)/z^(3/2);
// for z < 0 (hyperbolic, w = -z):     C = (cosh sqrt w - 1)/w,  S = (sinh sqrt w - sqrt w)/w^(3/2).
enum class StumpffBranch : std::uint8_t { elliptic, hyperbolic };
[[nodiscard]] auto stumpff_c(const Expr& z, StumpffBranch branch) -> Expr;
[[nodiscard]] auto stumpff_s(const Expr& z, StumpffBranch branch) -> Expr;

// ===========================================================================
// 3. Orbital elements <-> state, as exact symbolic transforms.
// ===========================================================================

// Classical elements: semi-latus rectum p, eccentricity e, inclination i, right ascension of
// the ascending node raan, argument of periapsis argp, true anomaly nu (all Exprs).
struct OrbitalElements {
    Expr p;
    Expr e;
    Expr i;
    Expr raan;
    Expr argp;
    Expr nu;
};

struct StateVector {
    ExprVector r;  // position (3)
    ExprVector v;  // velocity (3)
};

// The perifocal -> inertial rotation R3(-raan) R1(-i) R3(-argp), entries in sin/cos.
[[nodiscard]] auto perifocal_to_inertial(const Expr& raan, const Expr& i, const Expr& argp)
    -> ExprMatrix;

// r = R (p/(1 + e cos nu)) (cos nu, sin nu, 0),  v = R sqrt(mu/p) (-sin nu, e + cos nu, 0),
// with sqrt(mu/p) written mu^(1/2) p^(-1/2). EXACT closed form.
[[nodiscard]] auto elements_to_state(const OrbitalElements& el, const Expr& mu)
    -> Result<StateVector>;

// The round trip elements -> state -> elements, as the exact identities that make the
// inverse map well defined (each a symbolic proof by is_zero_modulo, with sin/cos of every
// angle adjoined as s^2 = 1 - c^2 and sqrt(mu), sqrt(p) adjoined as roots):
//   R^T R = I;  r·r = (p/(1 + e cos nu))^2;  h = r × v = sqrt(mu p) R e_z;
//   (v × h)/mu - r/|r| = e R e_x  (the eccentricity vector);  v·v/2 - mu/|r| = -mu(1-e^2)/(2p).
// From these the elements are read back as p = |h|^2/mu, e = |e_vec|, cos i = h_z/|h|, and
// raan, argp, nu from the directions of h, e_vec and r. That final angle extraction
// (atan2) is branch-dependent and is NOT performed symbolically here.
struct ElementsRoundTrip {
    bool rotation_orthogonal{};
    bool radius{};
    bool angular_momentum{};
    bool eccentricity_vector{};
    bool energy{};
};
[[nodiscard]] auto verify_elements_round_trip() -> Result<ElementsRoundTrip>;

// ===========================================================================
// 4. The circular restricted three-body problem (rotating frame, unit separation,
//    primaries 1 - mu at (-mu, 0, 0) and mu at (1 - mu, 0, 0), symbols x y z xd yd zd).
// ===========================================================================

// Ω = (x^2 + y^2)/2 + (1 - mu)/r1 + mu/r2, r1, r2 the distances to the primaries.
[[nodiscard]] auto cr3bp_potential(const Expr& mu) -> Expr;
// The Jacobi integral C = 2Ω - (xd^2 + yd^2 + zd^2).
[[nodiscard]] auto cr3bp_jacobi(const Expr& mu) -> Expr;
// The first-order field (xd, yd, zd, 2 yd + Ω_x, -2 xd + Ω_y, Ω_z) over (x, y, z, xd, yd, zd).
[[nodiscard]] auto cr3bp_vector_field(const Expr& mu) -> Result<ExprVector>;
// dC/dt along the field is identically zero (a symbolic proof).
[[nodiscard]] auto cr3bp_jacobi_conserved(const Expr& mu) -> Result<bool>;

// L4, L5 = (1/2 - mu, ±sqrt(3)/2, 0): EXACT for every mu (sqrt(3) is 3^(1/2)).
struct TriangularPoints {
    ExprVector l4;
    ExprVector l5;
};
[[nodiscard]] auto cr3bp_triangular_points(const Expr& mu) -> TriangularPoints;
// ∇Ω vanishes at L4 and at L5 (proof, with sqrt(3) adjoined and r1 = r2 = 1 reduced exactly).
[[nodiscard]] auto cr3bp_verify_triangular(const Expr& mu) -> Result<bool>;

// An exact real algebraic number: a polynomial over Q with an isolating interval holding
// exactly one of its distinct real roots. `irreducible` is true only when algnum's
// NumberField::create PROVED the polynomial irreducible (then it is the minimal polynomial).
struct RealAlgebraic {
    RationalPoly polynomial;
    bool irreducible{};
    RootInterval interval;
};

enum class CollinearPoint : std::uint8_t { L1, L2, L3 };

// The collinear-point quintic in x for a RATIONAL mass ratio 0 < mu <= 1/2: Ω_x = 0 on the
// x-axis, cleared of the denominators (x + mu)^2 (x - 1 + mu)^2 with the signs fixed by the
// region (L1 between the primaries, L2 beyond the smaller, L3 beyond the larger).
[[nodiscard]] auto cr3bp_collinear_polynomial(const Rational& mu, CollinearPoint which)
    -> Result<RationalPoly>;
// The collinear point as an exact algebraic number: its irreducible factor of the quintic
// (when factorisation succeeds) and an isolating interval refined to <= width.
[[nodiscard]] auto cr3bp_collinear_point(const Rational& mu, CollinearPoint which,
                                         const BigRational& width) -> Result<RealAlgebraic>;

// The planar linearisation at L4 in (x, y, xd, yd): [[0,0,1,0],[0,0,0,1],[Ω_xx,Ω_xy,0,2],
// [Ω_xy,Ω_yy,-2,0]] evaluated EXACTLY at L4 (contains sqrt(3) as 3^(1/2)).
[[nodiscard]] auto cr3bp_l4_linearisation(const Expr& mu) -> Result<ExprMatrix>;
// det(lambda I - A) at L4, reduced exactly: lambda^4 + lambda^2 + 27 mu (1 - mu)/4.
[[nodiscard]] auto cr3bp_l4_characteristic_polynomial(const Expr& mu,
                                                      std::string_view lambda = "lambda")
    -> Result<Expr>;
// With the characteristic polynomial lambda^4 + b lambda^2 + c = q(lambda^2), the
// discriminant b^2 - 4c of q: L4 is spectrally stable iff it is > 0 (and c > 0). EXACT:
// 1 - 27 mu (1 - mu), i.e. Routh's condition 27 mu (1 - mu) < 1.
[[nodiscard]] auto cr3bp_routh_discriminant(const Expr& mu) -> Result<Expr>;
// Routh's critical mass ratio mu_R = (1 - sqrt(23/27))/2 = 0.0385208965..., as the root of
// 27 mu^2 - 27 mu + 1 in (0, 1/2).
[[nodiscard]] auto routh_critical_mass_ratio(const BigRational& width) -> Result<RealAlgebraic>;
// The exact spectral verdict at L4 for a rational mu, through dynamics::classify_even_spectrum.
[[nodiscard]] auto cr3bp_l4_stability(const Rational& mu) -> Result<EvenSpectrum>;

}  // namespace nimblecas::celestial

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas::celestial {
namespace {

[[nodiscard]] auto rat(std::int64_t n, std::int64_t d = 1) -> Result<Rational> {
    return Rational::make(n, d);
}

[[nodiscard]] auto factorial(std::int64_t n) -> Result<Rational> {
    Rational acc = Rational::from_int(1);
    for (std::int64_t k = 2; k <= n; ++k) {
        auto next = acc.multiply(Rational::from_int(k));
        if (!next) {
            return next;
        }
        acc = *next;
    }
    return acc;
}

[[nodiscard]] auto rpow(const Rational& b, std::int64_t e) -> Result<Rational> {
    Rational acc = Rational::from_int(1);
    for (std::int64_t k = 0; k < e; ++k) {
        auto next = acc.multiply(b);
        if (!next) {
            return next;
        }
        acc = *next;
    }
    return acc;
}

[[nodiscard]] auto as_expr(const Rational& r) -> Expr {
    if (r.denominator() == 1) {
        return Expr::integer(r.numerator());
    }
    return Expr::rational(r.numerator(), r.denominator()).value();  // canonical, den != 0
}

// Accumulates c into the (power, harmonic) slot.
class TermTable {
public:
    auto add(std::size_t power, std::size_t harmonic, const Rational& c) -> Result<bool> {
        if (c.is_zero()) {
            return true;
        }
        const auto it = std::ranges::find_if(terms_, [&](const FourierTerm& t) {
            return t.power == power && t.harmonic == harmonic;
        });
        if (it == terms_.end()) {
            terms_.push_back({power, harmonic, c});
            return true;
        }
        auto sum = it->coefficient.add(c);
        if (!sum) {
            return make_error<bool>(sum.error());
        }
        it->coefficient = *sum;
        return true;
    }
    [[nodiscard]] auto finish(Harmonic kind, std::size_t order) && -> EccentricitySeries {
        std::erase_if(terms_, [](const FourierTerm& t) { return t.coefficient.is_zero(); });
        std::ranges::sort(terms_, [](const FourierTerm& a, const FourierTerm& b) {
            return std::pair{a.power, a.harmonic} < std::pair{b.power, b.harmonic};
        });
        return EccentricitySeries(kind, order, std::move(terms_));
    }

private:
    std::vector<FourierTerm> terms_;
};

// β = (1 - sqrt(1 - e^2))/e through e^order, via sqrt(1 - e^2) = exp(log(1 - e^2)/2).
[[nodiscard]] auto beta_series(std::size_t order) -> Result<PowerSeries> {
    const std::size_t n = order + 2;
    std::vector<Rational> c(n, Rational::from_int(0));
    c[0] = Rational::from_int(1);
    c[2] = Rational::from_int(-1);
    auto one_minus = PowerSeries::from_coeffs(std::move(c), n);
    if (!one_minus) {
        return one_minus;
    }
    auto lg = one_minus->log();
    if (!lg) {
        return lg;
    }
    auto half = lg->scale(rat(1, 2).value());
    if (!half) {
        return half;
    }
    auto root = half->exp();
    if (!root) {
        return root;
    }
    // (1 - root)/e: drop the constant (which is 1 - 1 = 0) and shift down by one power.
    std::vector<Rational> b;
    for (std::size_t k = 0; k <= order; ++k) {
        auto v = root->coefficient(k + 1).negate();
        if (!v) {
            return make_error<PowerSeries>(v.error());
        }
        b.push_back(*v);
    }
    return PowerSeries::from_coeffs(std::move(b), order + 1);
}

}  // namespace

// ---------------------------------------------------------------------------
// EccentricitySeries
// ---------------------------------------------------------------------------
auto EccentricitySeries::coefficient(std::size_t power, std::size_t harmonic) const
    -> Rational {
    const auto it = std::ranges::find_if(terms_, [&](const FourierTerm& t) {
        return t.power == power && t.harmonic == harmonic;
    });
    return it == terms_.end() ? Rational::from_int(0) : it->coefficient;
}

auto EccentricitySeries::to_expr(std::string_view e, std::string_view M) const -> Expr {
    std::vector<Expr> sum;
    sum.reserve(terms_.size());
    const Expr ee = Expr::symbol(std::string(e));
    const Expr mm = Expr::symbol(std::string(M));
    for (const FourierTerm& t : terms_) {
        std::vector<Expr> f{as_expr(t.coefficient)};
        if (t.power > 0) {
            f.push_back(Expr::power(ee, Expr::integer(static_cast<std::int64_t>(t.power))));
        }
        const Expr angle = t.harmonic == 1
                               ? mm
                               : Expr::product({Expr::integer(static_cast<std::int64_t>(t.harmonic)), mm});
        if (kind_ == Harmonic::sine) {
            f.push_back(Expr::apply("sin", {angle}));
        } else if (t.harmonic > 0) {
            f.push_back(Expr::apply("cos", {angle}));
        }
        sum.push_back(Expr::product(std::move(f)));
    }
    if (sum.empty()) {
        return Expr::integer(0);
    }
    auto s = simplify(Expr::sum(std::move(sum)));
    return s ? *s : Expr::integer(0);  // simplify of exact rational monomials cannot fail
}

auto EccentricitySeries::evaluate(double e, double M) const -> double {
    double acc = 0.0;
    for (const FourierTerm& t : terms_) {
        const double c = static_cast<double>(t.coefficient.numerator()) /
                         static_cast<double>(t.coefficient.denominator());
        const double h = static_cast<double>(t.harmonic) * M;
        acc += c * std::pow(e, static_cast<double>(t.power)) *
               (kind_ == Harmonic::sine ? std::sin(h) : std::cos(h));
    }
    return acc;
}

// ---------------------------------------------------------------------------
// Bessel coefficients and the Kepler series
// ---------------------------------------------------------------------------
auto bessel_j_series(std::int64_t n, std::int64_t s, std::size_t order) -> Result<PowerSeries> {
    const bool odd_negative = n < 0 && (-n) % 2 == 1;
    const std::int64_t nn = n < 0 ? -n : n;
    std::vector<Rational> c(order + 1, Rational::from_int(0));
    auto half_s = rat(s, 2);
    if (!half_s) {
        return make_error<PowerSeries>(half_s.error());
    }
    for (std::int64_t m = 0; nn + 2 * m <= static_cast<std::int64_t>(order); ++m) {
        auto num = rpow(*half_s, nn + 2 * m);
        auto fm = factorial(m);
        auto fnm = factorial(nn + m);
        if (!num || !fm || !fnm) {
            return make_error<PowerSeries>(!num ? num.error() : !fm ? fm.error() : fnm.error());
        }
        auto den = fm->multiply(*fnm);
        if (!den) {
            return make_error<PowerSeries>(den.error());
        }
        auto term = num->divide(*den);
        if (!term) {
            return make_error<PowerSeries>(term.error());
        }
        const bool negative = (m % 2 == 1) != odd_negative;
        if (negative) {
            auto t = term->negate();
            if (!t) {
                return make_error<PowerSeries>(t.error());
            }
            term = t;
        }
        c[static_cast<std::size_t>(nn + 2 * m)] = *term;
    }
    return PowerSeries::from_coeffs(std::move(c), order + 1);
}

auto eccentric_anomaly_series(std::size_t order) -> Result<EccentricitySeries> {
    TermTable table;
    for (std::size_t s = 1; s <= order; ++s) {
        const auto si = static_cast<std::int64_t>(s);
        auto J = bessel_j_series(si, si, order);
        if (!J) {
            return make_error<EccentricitySeries>(J.error());
        }
        for (std::size_t p = 0; p <= order; ++p) {
            auto c = J->coefficient(p).multiply(rat(2, si).value());
            if (!c) {
                return make_error<EccentricitySeries>(c.error());
            }
            if (auto ok = table.add(p, s, *c); !ok) {
                return make_error<EccentricitySeries>(ok.error());
            }
        }
    }
    return std::move(table).finish(Harmonic::sine, order);
}

auto equation_of_centre_series(std::size_t order) -> Result<EccentricitySeries> {
    auto beta = beta_series(order);
    if (!beta) {
        return make_error<EccentricitySeries>(beta.error());
    }
    TermTable table;
    for (std::size_t s = 1; s <= order; ++s) {
        const auto si = static_cast<std::int64_t>(s);
        auto acc = bessel_j_series(si, si, order);
        if (!acc) {
            return make_error<EccentricitySeries>(acc.error());
        }
        auto bp = PowerSeries::one(order + 1);
        if (!bp) {
            return make_error<EccentricitySeries>(bp.error());
        }
        for (std::size_t p = 1; p <= order; ++p) {
            const auto pi = static_cast<std::int64_t>(p);
            auto next = bp->multiply(*beta);
            if (!next) {
                return make_error<EccentricitySeries>(next.error());
            }
            bp = next;
            auto lo = bessel_j_series(si - pi, si, order);
            auto hi = bessel_j_series(si + pi, si, order);
            if (!lo || !hi) {
                return make_error<EccentricitySeries>(!lo ? lo.error() : hi.error());
            }
            auto inner = lo->add(*hi);
            if (!inner) {
                return make_error<EccentricitySeries>(inner.error());
            }
            auto term = bp->multiply(*inner);
            if (!term) {
                return make_error<EccentricitySeries>(term.error());
            }
            auto sum = acc->add(*term);
            if (!sum) {
                return make_error<EccentricitySeries>(sum.error());
            }
            acc = sum;
        }
        for (std::size_t p = 0; p <= order; ++p) {
            auto c = acc->coefficient(p).multiply(rat(2, si).value());
            if (!c) {
                return make_error<EccentricitySeries>(c.error());
            }
            if (auto ok = table.add(p, s, *c); !ok) {
                return make_error<EccentricitySeries>(ok.error());
            }
        }
    }
    return std::move(table).finish(Harmonic::sine, order);
}

auto radius_series(std::size_t order) -> Result<EccentricitySeries> {
    TermTable table;
    (void)table.add(0, 0, Rational::from_int(1));
    if (order >= 2) {
        (void)table.add(2, 0, rat(1, 2).value());
    }
    for (std::size_t s = 1; s <= order; ++s) {
        const auto si = static_cast<std::int64_t>(s);
        auto J = bessel_j_series(si, si, order);
        if (!J) {
            return make_error<EccentricitySeries>(J.error());
        }
        // e d/de J_s(se) has coefficient p c_p at e^p; times -2/s^2.
        auto scale = rat(-2, si * si);
        if (!scale) {
            return make_error<EccentricitySeries>(scale.error());
        }
        for (std::size_t p = 1; p <= order; ++p) {
            auto c = J->coefficient(p)
                         .multiply(Rational::from_int(static_cast<std::int64_t>(p)))
                         .and_then([&](const Rational& v) { return v.multiply(*scale); });
            if (!c) {
                return make_error<EccentricitySeries>(c.error());
            }
            if (auto ok = table.add(p, s, *c); !ok) {
                return make_error<EccentricitySeries>(ok.error());
            }
        }
    }
    return std::move(table).finish(Harmonic::cosine, order);
}

auto inverse_radius_series(std::size_t order) -> Result<EccentricitySeries> {
    TermTable table;
    (void)table.add(0, 0, Rational::from_int(1));
    for (std::size_t s = 1; s <= order; ++s) {
        const auto si = static_cast<std::int64_t>(s);
        auto J = bessel_j_series(si, si, order);
        if (!J) {
            return make_error<EccentricitySeries>(J.error());
        }
        for (std::size_t p = 0; p <= order; ++p) {
            auto c = J->coefficient(p).multiply(Rational::from_int(2));
            if (!c) {
                return make_error<EccentricitySeries>(c.error());
            }
            if (auto ok = table.add(p, s, *c); !ok) {
                return make_error<EccentricitySeries>(ok.error());
            }
        }
    }
    return std::move(table).finish(Harmonic::cosine, order);
}

auto eccentric_anomaly_remainder_bound(std::size_t order, double e) -> Result<double> {
    if (!(e >= 0.0) || order == 0) {
        return make_error<double>(MathError::domain_error);
    }
    const double w = std::sqrt(1.0 - e * e);
    const double q = e * std::exp(w) / (1.0 + w);
    if (!(e < 1.0) || !(q < 1.0)) {
        return make_error<double>(MathError::domain_error);  // e >= 1: not an ellipse
    }
    const auto N = static_cast<std::int64_t>(order);
    double bound = 0.0;
    for (std::int64_t s = 1; s <= N; ++s) {
        // First omitted Bessel term: smallest m with s + 2m > N.
        const std::int64_t m = (N - s) / 2 + 1;
        const double x = static_cast<double>(s) * e / 2.0;
        // Alternating tail with decreasing terms needs ratio x^2/((m+1)(s+m+1)) < 1 from m on.
        if (!(x * x < static_cast<double>((m + 1) * (s + m + 1)))) {
            return make_error<double>(MathError::not_implemented);
        }
        const double term =
            std::exp(static_cast<double>(s + 2 * m) * std::log(x) - std::lgamma(m + 1.0) -
                     std::lgamma(static_cast<double>(s + m) + 1.0));
        bound += 2.0 / static_cast<double>(s) * (x > 0.0 ? term : 0.0);
    }
    bound += 2.0 / static_cast<double>(N + 1) * std::pow(q, static_cast<double>(N + 1)) / (1.0 - q);
    return bound;
}

// ---------------------------------------------------------------------------
// f and g series; Stumpff functions
// ---------------------------------------------------------------------------
auto FGSeries::f(std::string_view t) const -> Result<Expr> {
    std::vector<Expr> terms;
    for (std::size_t n = 0; n < F.size(); ++n) {
        auto fact = factorial(static_cast<std::int64_t>(n));
        if (!fact) {
            return make_error<Expr>(fact.error());
        }
        terms.push_back(Expr::product(
            {F[n], Expr::power(Expr::symbol(std::string(t)), Expr::integer(static_cast<std::int64_t>(n))),
             Expr::power(as_expr(*fact), Expr::integer(-1))}));
    }
    return expand(Expr::sum(std::move(terms)));
}

auto FGSeries::g(std::string_view t) const -> Result<Expr> {
    std::vector<Expr> terms;
    for (std::size_t n = 0; n < G.size(); ++n) {
        auto fact = factorial(static_cast<std::int64_t>(n));
        if (!fact) {
            return make_error<Expr>(fact.error());
        }
        terms.push_back(Expr::product(
            {G[n], Expr::power(Expr::symbol(std::string(t)), Expr::integer(static_cast<std::int64_t>(n))),
             Expr::power(as_expr(*fact), Expr::integer(-1))}));
    }
    return expand(Expr::sum(std::move(terms)));
}

auto fg_series(std::size_t order) -> Result<FGSeries> {
    const Expr u = Expr::symbol("u");
    const Expr p = Expr::symbol("p");
    const Expr q = Expr::symbol("q");
    const std::vector<std::string> vars{"u", "p", "q"};
    // The time derivation of the invariants along the two-body flow.
    const ExprVector field{
        Expr::product({Expr::integer(-3), u, p}),
        Expr::sum({q, Expr::product({Expr::integer(-2), Expr::power(p, Expr::integer(2))})}),
        Expr::product({Expr::integer(-1), p, Expr::sum({u, Expr::product({Expr::integer(2), q})})})};
    FGSeries out{.order = order, .F = {Expr::integer(1)}, .G = {Expr::integer(0)}};
    for (std::size_t n = 0; n < order; ++n) {
        auto dF = directional_derivative(out.F[n], vars, field);
        auto dG = directional_derivative(out.G[n], vars, field);
        if (!dF || !dG) {
            return make_error<FGSeries>(!dF ? dF.error() : dG.error());
        }
        auto Fn = expand(Expr::sum({*dF, Expr::product({Expr::integer(-1), u, out.G[n]})}));
        auto Gn = expand(Expr::sum({out.F[n], *dG}));
        if (!Fn || !Gn) {
            return make_error<FGSeries>(!Fn ? Fn.error() : Gn.error());
        }
        out.F.push_back(std::move(*Fn));
        out.G.push_back(std::move(*Gn));
    }
    return out;
}

auto stumpff_series(std::size_t k, std::size_t order) -> Result<PowerSeries> {
    std::vector<Rational> c;
    for (std::size_t j = 0; j <= order; ++j) {
        auto f = factorial(static_cast<std::int64_t>(2 * j + k));
        if (!f) {
            return make_error<PowerSeries>(f.error());
        }
        auto v = Rational::from_int(j % 2 == 0 ? 1 : -1).divide(*f);
        if (!v) {
            return make_error<PowerSeries>(v.error());
        }
        c.push_back(*v);
    }
    return PowerSeries::from_coeffs(std::move(c), order + 1);
}

auto stumpff_c(const Expr& z, StumpffBranch branch) -> Expr {
    const Expr half = Expr::rational(1, 2).value();
    if (branch == StumpffBranch::elliptic) {
        // (1 - cos sqrt z) / z
        return Expr::product(
            {Expr::sum({Expr::integer(1),
                        Expr::product({Expr::integer(-1), Expr::apply("cos", {Expr::power(z, half)})})}),
             Expr::power(z, Expr::integer(-1))});
    }
    const Expr w = Expr::product({Expr::integer(-1), z});
    // (cosh sqrt w - 1) / w
    return Expr::product({Expr::sum({Expr::apply("cosh", {Expr::power(w, half)}), Expr::integer(-1)}),
                          Expr::power(w, Expr::integer(-1))});
}

auto stumpff_s(const Expr& z, StumpffBranch branch) -> Expr {
    const Expr half = Expr::rational(1, 2).value();
    const Expr m32 = Expr::rational(-3, 2).value();
    if (branch == StumpffBranch::elliptic) {
        // (sqrt z - sin sqrt z) / z^(3/2)
        return Expr::product(
            {Expr::sum({Expr::power(z, half),
                        Expr::product({Expr::integer(-1), Expr::apply("sin", {Expr::power(z, half)})})}),
             Expr::power(z, m32)});
    }
    const Expr w = Expr::product({Expr::integer(-1), z});
    // (sinh sqrt w - sqrt w) / w^(3/2)
    return Expr::product(
        {Expr::sum({Expr::apply("sinh", {Expr::power(w, half)}),
                    Expr::product({Expr::integer(-1), Expr::power(w, half)})}),
         Expr::power(w, m32)});
}

}  // namespace nimblecas::celestial

// ===========================================================================
// Shared symbolic helpers (elements, CR3BP, perturbations, relative motion).
// ===========================================================================
namespace nimblecas::celestial {
namespace {

[[nodiscard]] auto I(std::int64_t n) -> Expr { return Expr::integer(n); }
[[nodiscard]] auto Q(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value(); }
[[nodiscard]] auto S(std::string n) -> Expr { return Expr::symbol(std::move(n)); }
[[nodiscard]] auto neg(const Expr& a) -> Expr { return Expr::product({I(-1), a}); }
[[nodiscard]] auto sub(const Expr& a, const Expr& b) -> Expr { return Expr::sum({a, neg(b)}); }
[[nodiscard]] auto sq(const Expr& a) -> Expr { return Expr::power(a, I(2)); }
[[nodiscard]] auto inv(const Expr& a) -> Expr { return Expr::power(a, I(-1)); }
[[nodiscard]] auto sin_(const Expr& a) -> Expr { return Expr::apply("sin", {a}); }
[[nodiscard]] auto cos_(const Expr& a) -> Expr { return Expr::apply("cos", {a}); }

[[nodiscard]] auto cross3(const ExprVector& a, const ExprVector& b) -> ExprVector {
    return {sub(Expr::product({a[1], b[2]}), Expr::product({a[2], b[1]})),
            sub(Expr::product({a[2], b[0]}), Expr::product({a[0], b[2]})),
            sub(Expr::product({a[0], b[1]}), Expr::product({a[1], b[0]}))};
}

[[nodiscard]] auto dot3(const ExprVector& a, const ExprVector& b) -> Expr {
    return Expr::sum({Expr::product({a[0], b[0]}), Expr::product({a[1], b[1]}),
                      Expr::product({a[2], b[2]})});
}

[[nodiscard]] auto matvec(const ExprMatrix& m, const ExprVector& v) -> ExprVector {
    ExprVector out;
    for (const auto& row : m) {
        std::vector<Expr> terms;
        for (std::size_t j = 0; j < v.size(); ++j) {
            terms.push_back(Expr::product({row[j], v[j]}));
        }
        out.push_back(Expr::sum(std::move(terms)));
    }
    return out;
}

[[nodiscard]] auto column(const ExprMatrix& m, std::size_t j) -> ExprVector {
    ExprVector out;
    for (const auto& row : m) {
        out.push_back(row[j]);
    }
    return out;
}

// sin(angle), cos(angle) adjoined as symbols with sin^2 = 1 - cos^2, and named radicals
// (radicand^(k/2) -> symbol^k). atomise() rewrites an expression into that ring.
class Adjoined {
public:
    auto angle(const Expr& a, const std::string& tag) -> Adjoined& {
        angles_.push_back({a, "sin_" + tag, "cos_" + tag});
        relations_.push_back(
            {"sin_" + tag, sub(I(1), sq(S("cos_" + tag)))});
        return *this;
    }
    auto radical(const Expr& radicand, const std::string& name) -> Adjoined& {
        radicals_.push_back({name, radicand});
        relations_.push_back({name, radicand});
        return *this;
    }
    [[nodiscard]] auto atomise(const Expr& u) const -> Expr {
        Expr w = u;
        for (const auto& [a, s, c] : angles_) {
            w = substitute(w, sin_(a), S(s));
            w = substitute(w, cos_(a), S(c));
        }
        for (const SquareRelation& r : radicals_) {
            w = substitute_radical(w, r.square, r.symbol);
        }
        return w;
    }
    [[nodiscard]] auto vanishes(const Expr& u) const -> Result<bool> {
        return is_zero_modulo(atomise(u), relations_);
    }
    [[nodiscard]] auto relations() const -> std::span<const SquareRelation> { return relations_; }

private:
    struct Angle {
        Expr a;
        std::string s;
        std::string c;
    };
    std::vector<Angle> angles_;
    std::vector<SquareRelation> radicals_;
    std::vector<SquareRelation> relations_;
};

// All of `items` vanish; the first failure (false or an error) is returned.
[[nodiscard]] auto all_vanish(const Adjoined& adj, const std::vector<Expr>& items)
    -> Result<bool> {
    for (const Expr& u : items) {
        auto ok = adj.vanishes(u);
        if (!ok || !*ok) {
            return ok;
        }
    }
    return true;
}

// The exact rational value of a constant Expr (int64 or rational), else domain_error.
[[nodiscard]] auto to_rational(const Expr& e) -> Result<Rational> {
    auto c = as<ConstantNode>(e.node().value);
    if (!c) {
        return make_error<Rational>(MathError::domain_error);
    }
    return std::visit(
        []<typename V>(const V& v) -> Result<Rational> {
            if constexpr (std::is_same_v<V, std::int64_t>) {
                return Rational::from_int(v);
            } else if constexpr (std::is_same_v<V, std::pair<std::int64_t, std::int64_t>>) {
                return Rational::make(v.first, v.second);
            } else {
                return make_error<Rational>(MathError::domain_error);  // never a double
            }
        },
        (*c)->value);
}

[[nodiscard]] auto rational_expr(const Rational& r) -> Expr {
    return r.denominator() == 1 ? Expr::integer(r.numerator())
                                : Expr::rational(r.numerator(), r.denominator()).value();
}

[[nodiscard]] auto big_of(const Rational& r) -> BigRational {
    return BigRational::from_int(r.numerator())
        .divide(BigRational::from_int(r.denominator()))
        .value();  // a canonical Rational never has a zero denominator
}

// The CR3BP distances squared.
[[nodiscard]] auto r1_squared(const Expr& mu) -> Expr {
    return Expr::sum({sq(Expr::sum({S("x"), mu})), sq(S("y")), sq(S("z"))});
}
[[nodiscard]] auto r2_squared(const Expr& mu) -> Expr {
    return Expr::sum({sq(Expr::sum({S("x"), I(-1), mu})), sq(S("y")), sq(S("z"))});
}

// The L4 / L5 point with sqrt(3) written as the adjoined symbol "sqrt3".
[[nodiscard]] auto triangular_with_symbol(const Expr& mu, int sign) -> ExprVector {
    return {sub(Q(1, 2), mu), Expr::product({Q(sign, 2), S("sqrt3")}), I(0)};
}

[[nodiscard]] auto at_point(const Expr& u, const ExprVector& pt) -> Expr {
    Expr w = substitute(u, S("x"), pt[0]);
    w = substitute(w, S("y"), pt[1]);
    return substitute(w, S("z"), pt[2]);
}

[[nodiscard]] auto sqrt3_relation() -> std::vector<SquareRelation> { return {{"sqrt3", I(3)}}; }

// Replace the adjoined sqrt3 symbol by the exact 3^(1/2) for output.
[[nodiscard]] auto with_sqrt3(const Expr& u) -> Result<Expr> {
    return simplify(substitute(u, S("sqrt3"), Expr::power(I(3), Q(1, 2))));
}

}  // namespace

// ---------------------------------------------------------------------------
// Elements <-> state
// ---------------------------------------------------------------------------
auto perifocal_to_inertial(const Expr& raan, const Expr& i, const Expr& argp) -> ExprMatrix {
    const Expr cO = cos_(raan), sO = sin_(raan), ci = cos_(i), si = sin_(i), cw = cos_(argp),
               sw = sin_(argp);
    return {
        {sub(Expr::product({cO, cw}), Expr::product({sO, sw, ci})),
         neg(Expr::sum({Expr::product({cO, sw}), Expr::product({sO, cw, ci})})),
         Expr::product({sO, si})},
        {Expr::sum({Expr::product({sO, cw}), Expr::product({cO, sw, ci})}),
         sub(Expr::product({cO, cw, ci}), Expr::product({sO, sw})),
         neg(Expr::product({cO, si}))},
        {Expr::product({sw, si}), Expr::product({cw, si}), ci},
    };
}

auto elements_to_state(const OrbitalElements& el, const Expr& mu) -> Result<StateVector> {
    const ExprMatrix R = perifocal_to_inertial(el.raan, el.i, el.argp);
    const Expr radius = Expr::product({el.p, inv(Expr::sum({I(1), Expr::product({el.e, cos_(el.nu)})}))});
    const Expr speed = Expr::product({Expr::power(mu, Q(1, 2)), Expr::power(el.p, Q(-1, 2))});
    const ExprVector r_pf{Expr::product({radius, cos_(el.nu)}), Expr::product({radius, sin_(el.nu)}), I(0)};
    const ExprVector v_pf{neg(Expr::product({speed, sin_(el.nu)})),
                          Expr::product({speed, Expr::sum({el.e, cos_(el.nu)})}), I(0)};
    StateVector out;
    for (const Expr& c : matvec(R, r_pf)) {
        auto sc = simplify(c);
        if (!sc) {
            return make_error<StateVector>(sc.error());
        }
        out.r.push_back(std::move(*sc));
    }
    for (const Expr& c : matvec(R, v_pf)) {
        auto sc = simplify(c);
        if (!sc) {
            return make_error<StateVector>(sc.error());
        }
        out.v.push_back(std::move(*sc));
    }
    return out;
}

auto verify_elements_round_trip() -> Result<ElementsRoundTrip> {
    const Expr p = S("p"), e = S("e"), i = S("i"), raan = S("raan"), argp = S("argp"), nu = S("nu"),
               mu = S("mu");
    auto st = elements_to_state({p, e, i, raan, argp, nu}, mu);
    if (!st) {
        return make_error<ElementsRoundTrip>(st.error());
    }
    const ExprMatrix R = perifocal_to_inertial(raan, i, argp);
    Adjoined adj;
    adj.angle(raan, "raan").angle(i, "i").angle(argp, "argp").angle(nu, "nu");
    adj.radical(mu, "sqrt_mu").radical(p, "sqrt_p");
    ElementsRoundTrip out{};

    // R^T R = I.
    std::vector<Expr> orth;
    for (std::size_t a = 0; a < 3; ++a) {
        for (std::size_t b = 0; b < 3; ++b) {
            orth.push_back(sub(dot3(column(R, a), column(R, b)), I(a == b ? 1 : 0)));
        }
    }
    auto o = all_vanish(adj, orth);
    if (!o) return make_error<ElementsRoundTrip>(o.error());
    out.rotation_orthogonal = *o;

    const Expr one_plus = Expr::sum({I(1), Expr::product({e, cos_(nu)})});
    const Expr radius = Expr::product({p, inv(one_plus)});
    auto rr = adj.vanishes(sub(dot3(st->r, st->r), sq(radius)));
    if (!rr) return make_error<ElementsRoundTrip>(rr.error());
    out.radius = *rr;

    const ExprVector h = cross3(st->r, st->v);
    const Expr sqrt_mu_p = Expr::product({Expr::power(mu, Q(1, 2)), Expr::power(p, Q(1, 2))});
    const ExprVector w = column(R, 2);
    std::vector<Expr> hk;
    for (std::size_t k = 0; k < 3; ++k) {
        hk.push_back(sub(h[k], Expr::product({sqrt_mu_p, w[k]})));
    }
    auto hv = all_vanish(adj, hk);
    if (!hv) return make_error<ElementsRoundTrip>(hv.error());
    out.angular_momentum = *hv;

    const ExprVector vxh = cross3(st->v, h);
    const ExprVector P = column(R, 0);
    std::vector<Expr> ek;
    for (std::size_t k = 0; k < 3; ++k) {
        ek.push_back(Expr::sum({Expr::product({vxh[k], inv(mu)}),
                                neg(Expr::product({st->r[k], one_plus, inv(p)})),
                                neg(Expr::product({e, P[k]}))}));
    }
    auto ev = all_vanish(adj, ek);
    if (!ev) return make_error<ElementsRoundTrip>(ev.error());
    out.eccentricity_vector = *ev;

    const Expr energy = Expr::sum(
        {Expr::product({Q(1, 2), dot3(st->v, st->v)}), neg(Expr::product({mu, one_plus, inv(p)})),
         Expr::product({Q(1, 2), mu, sub(I(1), sq(e)), inv(p)})});
    auto en = adj.vanishes(energy);
    if (!en) return make_error<ElementsRoundTrip>(en.error());
    out.energy = *en;
    return out;
}

// ---------------------------------------------------------------------------
// CR3BP
// ---------------------------------------------------------------------------
auto cr3bp_potential(const Expr& mu) -> Expr {
    return Expr::sum({Expr::product({Q(1, 2), Expr::sum({sq(S("x")), sq(S("y"))})}),
                      Expr::product({sub(I(1), mu), Expr::power(r1_squared(mu), Q(-1, 2))}),
                      Expr::product({mu, Expr::power(r2_squared(mu), Q(-1, 2))})});
}

auto cr3bp_jacobi(const Expr& mu) -> Expr {
    return sub(Expr::product({I(2), cr3bp_potential(mu)}),
               Expr::sum({sq(S("xd")), sq(S("yd")), sq(S("zd"))}));
}

auto cr3bp_vector_field(const Expr& mu) -> Result<ExprVector> {
    auto grad = gradient(cr3bp_potential(mu), {"x", "y", "z"});
    if (!grad) {
        return make_error<ExprVector>(grad.error());
    }
    return ExprVector{S("xd"), S("yd"), S("zd"),
                      Expr::sum({Expr::product({I(2), S("yd")}), (*grad)[0]}),
                      Expr::sum({Expr::product({I(-2), S("xd")}), (*grad)[1]}), (*grad)[2]};
}

auto cr3bp_jacobi_conserved(const Expr& mu) -> Result<bool> {
    auto field = cr3bp_vector_field(mu);
    if (!field) {
        return make_error<bool>(field.error());
    }
    auto dC = directional_derivative(cr3bp_jacobi(mu), {"x", "y", "z", "xd", "yd", "zd"}, *field);
    if (!dC) {
        return make_error<bool>(dC.error());
    }
    Adjoined adj;
    adj.radical(r1_squared(mu), "r1").radical(r2_squared(mu), "r2");
    return adj.vanishes(*dC);
}

auto cr3bp_triangular_points(const Expr& mu) -> TriangularPoints {
    const Expr half_root3 = Expr::product({Q(1, 2), Expr::power(I(3), Q(1, 2))});
    const auto canon = [](const Expr& u) {
        auto s = simplify(u);
        return s ? *s : u;  // rational folding of these few terms cannot overflow
    };
    return {.l4 = {canon(sub(Q(1, 2), mu)), canon(half_root3), I(0)},
            .l5 = {canon(sub(Q(1, 2), mu)), canon(neg(half_root3)), I(0)}};
}

auto cr3bp_verify_triangular(const Expr& mu) -> Result<bool> {
    auto grad = gradient(cr3bp_potential(mu), {"x", "y", "z"});
    if (!grad) {
        return make_error<bool>(grad.error());
    }
    const auto rel = sqrt3_relation();
    for (const int sign : {1, -1}) {
        const ExprVector pt = triangular_with_symbol(mu, sign);
        for (const Expr& g : *grad) {
            auto ok = is_zero_modulo(at_point(g, pt), rel);
            if (!ok || !*ok) {
                return ok;
            }
        }
    }
    return true;
}

auto cr3bp_collinear_polynomial(const Rational& mu, CollinearPoint which) -> Result<RationalPoly> {
    if (mu.numerator() <= 0 || !(mu.denominator() >= 2 * mu.numerator())) {
        return make_error<RationalPoly>(MathError::domain_error);  // need 0 < mu <= 1/2
    }
    auto one_minus = Rational::from_int(1).subtract(mu);
    auto mu_minus_one = mu.subtract(Rational::from_int(1));
    if (!one_minus || !mu_minus_one) {
        return make_error<RationalPoly>(MathError::overflow);
    }
    const RationalPoly x = RationalPoly::monomial(Rational::from_int(1), 1);
    const RationalPoly a = RationalPoly::from_coeffs({mu, Rational::from_int(1)});             // x + mu
    const RationalPoly b = RationalPoly::from_coeffs({*mu_minus_one, Rational::from_int(1)});  // x - 1 + mu
    // Signs of (x + mu) and (x - 1 + mu) in the region.
    const int s1 = which == CollinearPoint::L3 ? -1 : 1;
    const int s2 = which == CollinearPoint::L1 ? -1 : which == CollinearPoint::L2 ? 1 : -1;
    auto a2 = a.multiply(a);
    auto b2 = b.multiply(b);
    if (!a2 || !b2) {
        return make_error<RationalPoly>(MathError::overflow);
    }
    // x a^2 b^2 - s1 (1 - mu) b^2 - s2 mu a^2.
    auto t1 = x.multiply(*a2).and_then([&](const RationalPoly& v) { return v.multiply(*b2); });
    auto t2 = b2->scale(Rational::from_int(-s1).multiply(*one_minus).value());
    auto t3 = a2->scale(Rational::from_int(-s2).multiply(mu).value());
    if (!t1 || !t2 || !t3) {
        return make_error<RationalPoly>(MathError::overflow);
    }
    return t1->add(*t2).and_then([&](const RationalPoly& v) { return v.add(*t3); });
}

auto cr3bp_collinear_point(const Rational& mu, CollinearPoint which, const BigRational& width)
    -> Result<RealAlgebraic> {
    auto quintic = cr3bp_collinear_polynomial(mu, which);
    if (!quintic) {
        return make_error<RealAlgebraic>(quintic.error());
    }
    const BigRational m = big_of(mu);
    const BigRational one = BigRational::from_int(1);
    const BigRational two = BigRational::from_int(2);
    // Regions (a, b]: every collinear point lies within |x| < 2 of the barycentre.
    RootInterval region{};
    switch (which) {
        case CollinearPoint::L1: region = {m.negate(), one.subtract(m)}; break;
        case CollinearPoint::L2: region = {one.subtract(m), two}; break;
        case CollinearPoint::L3: region = {two.negate(), m.negate()}; break;
    }
    // Prefer the irreducible factor that carries the root (the minimal polynomial).
    RationalPoly poly = *quintic;
    bool irreducible = false;
    if (auto factors = factor_over_Q(*quintic); factors) {
        for (const auto& [f, mult] : *factors) {
            auto c = count_real_roots(BigRationalPoly::from_ratpoly(f), region.lo, region.hi);
            if (c && *c == 1) {
                poly = f;
                irreducible = NumberField::create(f).has_value();  // algnum proves it
                break;
            }
        }
    }
    const BigRationalPoly bp = BigRationalPoly::from_ratpoly(poly);
    auto count = count_real_roots(bp, region.lo, region.hi);
    if (!count) {
        return make_error<RealAlgebraic>(count.error());
    }
    if (*count != 1) {
        return make_error<RealAlgebraic>(MathError::domain_error);
    }
    auto iv = refine_root(bp, region, width);
    if (!iv) {
        return make_error<RealAlgebraic>(iv.error());
    }
    return RealAlgebraic{.polynomial = poly, .irreducible = irreducible, .interval = *iv};
}

auto cr3bp_l4_linearisation(const Expr& mu) -> Result<ExprMatrix> {
    auto H = hessian(cr3bp_potential(mu), {"x", "y"});
    if (!H) {
        return make_error<ExprMatrix>(H.error());
    }
    const ExprVector pt = triangular_with_symbol(mu, 1);
    const auto rel = sqrt3_relation();
    std::array<std::array<Expr, 2>, 2> h{{{I(0), I(0)}, {I(0), I(0)}}};
    for (std::size_t a = 0; a < 2; ++a) {
        for (std::size_t b = 0; b < 2; ++b) {
            auto reduced = expand_modulo(at_point((*H)[a][b], pt), rel);
            if (!reduced) {
                return make_error<ExprMatrix>(reduced.error());
            }
            auto out = with_sqrt3(*reduced);
            if (!out) {
                return make_error<ExprMatrix>(out.error());
            }
            h[a][b] = *out;
        }
    }
    return ExprMatrix{{I(0), I(0), I(1), I(0)},
                      {I(0), I(0), I(0), I(1)},
                      {h[0][0], h[0][1], I(0), I(2)},
                      {h[1][0], h[1][1], I(-2), I(0)}};
}

auto cr3bp_l4_characteristic_polynomial(const Expr& mu, std::string_view lambda) -> Result<Expr> {
    auto A = cr3bp_l4_linearisation(mu);
    if (!A) {
        return make_error<Expr>(A.error());
    }
    const Expr lam = Expr::symbol(std::string(lambda));
    ExprMatrix M = *A;
    for (std::size_t r = 0; r < 4; ++r) {
        for (std::size_t c = 0; c < 4; ++c) {
            // sqrt(3) back to the adjoined symbol so the determinant reduces exactly.
            const Expr a = substitute(M[r][c], Expr::power(I(3), Q(1, 2)), S("sqrt3"));
            M[r][c] = r == c ? sub(lam, a) : neg(a);
        }
    }
    auto det = expr_determinant(M);
    if (!det) {
        return det;
    }
    auto reduced = expand_modulo(*det, sqrt3_relation());
    if (!reduced) {
        return reduced;
    }
    if (!free_of(*reduced, S("sqrt3"))) {
        return make_error<Expr>(MathError::not_implemented);  // must be rational in mu
    }
    return reduced;
}

auto cr3bp_routh_discriminant(const Expr& mu) -> Result<Expr> {
    auto p = cr3bp_l4_characteristic_polynomial(mu, "lambda");
    if (!p) {
        return p;
    }
    auto c = taylor_coefficients(*p, "lambda", I(0), 4);
    if (!c) {
        return make_error<Expr>(c.error());
    }
    // lambda^4 + b lambda^2 + c0, monic: b = c[2], c0 = c[0]; disc = b^2 - 4 c0.
    return expand(sub(sq((*c)[2]), Expr::product({I(4), (*c)[0]})));
}

auto routh_critical_mass_ratio(const BigRational& width) -> Result<RealAlgebraic> {
    const RationalPoly q = RationalPoly::from_coeffs(
        {Rational::from_int(1), Rational::from_int(-27), Rational::from_int(27)});
    const BigRationalPoly bq = BigRationalPoly::from_ratpoly(q);
    const RootInterval region{BigRational::from_int(0), BigRational::from_int(1).divide(BigRational::from_int(2)).value()};
    auto count = count_real_roots(bq, region.lo, region.hi);
    if (!count) {
        return make_error<RealAlgebraic>(count.error());
    }
    if (*count != 1) {
        return make_error<RealAlgebraic>(MathError::domain_error);
    }
    auto iv = refine_root(bq, region, width);
    if (!iv) {
        return make_error<RealAlgebraic>(iv.error());
    }
    return RealAlgebraic{.polynomial = q, .irreducible = NumberField::create(q).has_value(), .interval = *iv};
}

auto cr3bp_l4_stability(const Rational& mu) -> Result<EvenSpectrum> {
    auto p = cr3bp_l4_characteristic_polynomial(S("mu"), "lambda");
    if (!p) {
        return make_error<EvenSpectrum>(p.error());
    }
    auto at = simplify(substitute(*p, S("mu"), rational_expr(mu)));
    if (!at) {
        return make_error<EvenSpectrum>(at.error());
    }
    auto c = taylor_coefficients(*at, "lambda", I(0), 4);
    if (!c) {
        return make_error<EvenSpectrum>(c.error());
    }
    std::vector<Rational> coeffs;
    for (const Expr& e : *c) {
        auto r = to_rational(e);
        if (!r) {
            return make_error<EvenSpectrum>(r.error());
        }
        coeffs.push_back(*r);
    }
    return classify_even_spectrum(RationalPoly::from_coeffs(std::move(coeffs)));
}

}  // namespace nimblecas::celestial
