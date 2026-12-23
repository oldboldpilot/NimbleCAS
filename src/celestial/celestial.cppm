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
import nimblecas.mechanics;
import nimblecas.latex;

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

// ===========================================================================
// 5. Perturbations: averaging, the J2 secular rates, Lagrange's planetary equations,
//    Delaunay variables.
// ===========================================================================

// The EXACT mean over a full period of theta of an expression polynomial in cos(theta),
// sin(theta) (other symbols, and sin/cos of other angles, are coefficients):
// <cos^k> = C(k, k/2)/2^k for even k, 0 for odd k, and <sin · cos^k> = 0 after sin^2 = 1 - cos^2.
// theta appearing any other way (theta itself, sin(2 theta), a denominator) is not_implemented.
[[nodiscard]] auto mean_over_angle(const Expr& u, const Expr& theta) -> Result<Expr>;

// The J2 disturbing function R = (mu J2 Re^2 / r^3) (1/2 - (3/2) sin^2 i sin^2(argp + nu)),
// averaged over the mean anomaly with dM = (r/a)^2 (1 - e^2)^(-1/2) dnu and
// r = a (1 - e^2)/(1 + e cos nu):  <R> = mu J2 Re^2 (1/2 - (3/4) sin^2 i) / (a^3 (1-e^2)^(3/2)).
// Symbols mu, J2, Re, a, e, i, argp. EXACT (first order in J2; the averaging is exact).
[[nodiscard]] auto j2_averaged_disturbing_function() -> Result<Expr>;

// The rates of the six elements from Lagrange's planetary equations for a disturbing
// function R(a, e, i, raan, argp, M), with n = mu^(1/2) a^(-3/2). EXACT symbolic derivatives.
struct ElementRates {
    Expr a;
    Expr e;
    Expr i;
    Expr raan;
    Expr argp;
    Expr M;
};
[[nodiscard]] auto lagrange_planetary_equations(const Expr& R) -> Result<ElementRates>;

// Delaunay actions of the elements: L = (mu a)^(1/2), G = L (1 - e^2)^(1/2), H = G cos i.
// (The action-angle derivation of L as the radial action plus |ℓ| is classical; NimbleCAS's
// mechanics::action_integral returns the radial integrand but not its contour integral, so
// these are stated as definitions, and checked through Hamilton's equations below.)
struct DelaunayActions {
    Expr L;
    Expr G;
    Expr H;
};
[[nodiscard]] auto delaunay_actions() -> DelaunayActions;

// The averaged J2 Hamiltonian in Delaunay variables (l, g, h; L, G, H):
// K = -mu^2/(2 L^2) - mu^4 J2 Re^2 (3 H^2/G^2 - 1)/(4 L^3 G^3); its canonical equations
// come from mechanics::hamilton_equations.
[[nodiscard]] auto delaunay_j2_hamiltonian() -> Expr;
[[nodiscard]] auto delaunay_coordinates() -> Coordinates;

// ===========================================================================
// 6. Relative motion: the Clohessy-Wiltshire equations.
// ===========================================================================

// State (x radial, y along-track, z cross-track, xd, yd, zd); mean motion n.
// A = [[0,I],[K,W]] with x'' = 3 n^2 x + 2 n y', y'' = -2 n x', z'' = -n^2 z.
[[nodiscard]] auto clohessy_wiltshire_matrix(const Expr& n) -> ExprMatrix;
// Φ(t) = exp(A t) in closed form (sin(n t), cos(n t), t): EXACT.
[[nodiscard]] auto clohessy_wiltshire_stm(const Expr& n, const Expr& t) -> ExprMatrix;
// Proofs: Φ' = A Φ and Φ(0) = I symbolically; and, for a rational n and step tau, the exact
// Taylor polynomial of Φ through tau^(terms-1) equals matexp::matrix_exp_taylor(A tau, terms).
struct CWVerification {
    bool satisfies_ode{};
    bool identity_at_zero{};
    bool matches_matexp{};
};
[[nodiscard]] auto verify_clohessy_wiltshire(const Rational& n, const Rational& tau,
                                             std::int64_t terms) -> Result<CWVerification>;
// The secular along-track drift rate of y(t) (the coefficient of t): -6 n x0 - 3 yd0, in the
// symbols x0, yd0. No drift <=> yd0 = -2 n x0.
[[nodiscard]] auto cw_along_track_drift(const Expr& n) -> Result<Expr>;

// ===========================================================================
// 7. Manoeuvres (Delta-v normalised by the circular speed sqrt(mu/r1); R = r2/r1).
// ===========================================================================
[[nodiscard]] auto hohmann_delta_v(const Expr& R) -> Expr;
[[nodiscard]] auto bielliptic_delta_v(const Expr& R, const Expr& Rb) -> Expr;  // Rb = rb/r1
[[nodiscard]] auto biparabolic_delta_v(const Expr& R) -> Expr;                  // Rb -> infinity
[[nodiscard]] auto plane_change_delta_v(const Expr& v, const Expr& di) -> Expr;  // 2 v sin(di/2)
[[nodiscard]] auto tsiolkovsky_delta_v(const Expr& ve, const Expr& m0, const Expr& mf) -> Expr;

// The two classical crossover ratios as EXACT algebraic numbers. Each defining polynomial is
// DERIVED here: the numerator of the condition (Delta-v_H = Delta-v_biparabolic, resp.
// d Delta-v_H/dR = 0) with sqrt(R), sqrt(1 + R), sqrt(2) adjoined is multiplied by all its
// sign conjugates, which eliminates the radicals exactly; the textbook polynomial is then
// checked to DIVIDE that norm (exact RationalPoly division), proven irreducible by algnum,
// and its root isolated by Sturm in the stated interval:
//   11.9387654727...  root of (R^3 - 7R^2 + 3R - 1)^2 - 32 (R^2 - R)^2 in (11, 12]
//                     (the norm of R^3 - (7 + 4 sqrt 2) R^2 + (3 + 4 sqrt 2) R - 1);
//   15.5817187845...  root of R^3 - 15 R^2 - 9 R - 1 in (15, 16].
// WHICH root of the norm is the crossover is fixed by the sign change of the condition at
// the interval's rational endpoints, evaluated in double with a margin far above rounding.
struct Crossover {
    RealAlgebraic value;
    RationalPoly norm;   // the radical-free condition polynomial in R
    bool divides_norm{};  // value.polynomial | norm, exactly
};
[[nodiscard]] auto hohmann_biparabolic_crossover(const BigRational& width) -> Result<Crossover>;
[[nodiscard]] auto hohmann_bielliptic_crossover(const BigRational& width) -> Result<Crossover>;

// ===========================================================================
// 8. Attitude: torque-free rigid body (principal moments I1, I2, I3; rates w1, w2, w3).
// ===========================================================================

// Euler's equations I1 w1' = (I2 - I3) w2 w3 (cyclic), solved for the rates.
[[nodiscard]] auto euler_rates(const Expr& I1, const Expr& I2, const Expr& I3) -> ExprVector;
// The integrals T = (I1 w1^2 + I2 w2^2 + I3 w3^2)/2 and |L|^2 = I1^2 w1^2 + ... .
[[nodiscard]] auto rigid_body_energy(const Expr& I1, const Expr& I2, const Expr& I3) -> Expr;
[[nodiscard]] auto rigid_body_momentum_squared(const Expr& I1, const Expr& I2, const Expr& I3)
    -> Expr;
// dT/dt = 0 and d|L|^2/dt = 0 along Euler's equations (symbolic proof).
[[nodiscard]] auto rigid_body_integrals_conserved() -> Result<bool>;
// The 2x2 linearisation of the two transverse rates about steady spin Omega about `axis`
// (0, 1, 2), and its characteristic polynomial lambda^2 + k Omega^2, with
// k = (I_axis - I_j)(I_axis - I_l)/(I_j I_l): stable (k > 0) about the largest and the
// smallest axis, unstable (k < 0) about the intermediate one.
[[nodiscard]] auto spin_linearisation(std::size_t axis) -> Result<ExprMatrix>;
[[nodiscard]] auto spin_characteristic_polynomial(std::size_t axis,
                                                  std::string_view lambda = "lambda")
    -> Result<Expr>;
// The exact verdict for rational moments and spin rate, through dynamics.
[[nodiscard]] auto spin_stability(std::size_t axis, const Rational& I1, const Rational& I2,
                                  const Rational& I3, const Rational& omega)
    -> Result<EvenSpectrum>;

// ===========================================================================
// 9. Export: the closed forms as C++ and LaTeX (through nimblecas.latex).
// ===========================================================================

// A named closed form with its parameter list (the symbols it is a function of).
struct NamedFormula {
    std::string name;
    std::vector<std::string> params;
    Expr value;
    std::string note;  // its honesty class: "exact", or "truncated through e^4", ...
};

// The module's reference closed forms: the Delta-v formulas, Stumpff C and S, the CR3BP
// Jacobi integral, the averaged J2 rates, and the E - M and nu - M series through e^4.
[[nodiscard]] auto reference_formulas() -> Result<std::vector<NamedFormula>>;
// "inline auto name(double p1, ...) -> double { return <to_cpp>; }" per formula, each preceded
// by a comment carrying its note. The code evaluates in double (see latex::to_cpp).
[[nodiscard]] auto export_cpp(std::span<const NamedFormula> formulas) -> Result<std::string>;
// "name(p1, ...) = <to_latex>" lines.
[[nodiscard]] auto export_latex(std::span<const NamedFormula> formulas) -> std::string;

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
    return try_fold(std::views::iota(std::int64_t{2}, std::max<std::int64_t>(n, 1) + 1), Rational::from_int(1),
                    [](const Rational& acc, std::int64_t k) { return acc.multiply(Rational::from_int(k)); });
}

// b^e, e >= 0.
[[nodiscard]] auto rpow(const Rational& b, std::int64_t e) -> Result<Rational> {
    return try_fold(std::views::iota(std::int64_t{0}, e), Rational::from_int(1),
                    [&](const Rational& acc, std::int64_t) { return acc.multiply(b); });
}

// n / d as one number. For d = 0, which no caller asks for, it stays the quotient n * d^-1.
[[nodiscard]] auto Q(std::int64_t n, std::int64_t d) -> Expr {
    auto q = Expr::rational(n, d);
    return q ? *std::move(q) : Expr::product({Expr::integer(n), Expr::power(Expr::integer(d), Expr::integer(-1))});
}

[[nodiscard]] auto as_expr(const Rational& r) -> Expr {
    return r.denominator() == 1 ? Expr::integer(r.numerator()) : Q(r.numerator(), r.denominator());
}

// Accumulates c into the (power, harmonic) slot.
class TermTable {
public:
    auto add(std::size_t power, std::size_t harmonic, const Rational& c) -> Result<void> {
        if (c.is_zero()) {
            return {};
        }
        const auto it = std::ranges::find_if(terms_, [&](const FourierTerm& t) {
            return t.power == power && t.harmonic == harmonic;
        });
        if (it == terms_.end()) {
            terms_.push_back({power, harmonic, c});
            return {};
        }
        return it->coefficient.add(c).transform(assign_to(it->coefficient));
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
    // 1 - e^2; the second term falls away for order 0.
    std::vector<Rational> c(std::max<std::size_t>(n, 3), Rational::from_int(0));
    c[0] = Rational::from_int(1);
    c[2] = Rational::from_int(-1);
    // (1 - root)/e: drop the constant (which is 1 - 1 = 0) and shift down by one power.
    const auto shifted = [order](const PowerSeries& root) {
        return try_transform(std::views::iota(0UZ, order + 1), [&](std::size_t k) { return root.coefficient(k + 1).negate(); });
    };
    return PowerSeries::from_coeffs(std::move(c), n)
        .and_then([](const PowerSeries& one_minus) { return one_minus.log(); })
        .and_then([](const PowerSeries& lg) { return rat(1, 2).and_then([&](const Rational& half) { return lg.scale(half); }); })
        .and_then([](const PowerSeries& half) { return half.exp(); })
        .and_then(shifted)
        .and_then([order](std::vector<Rational> b) { return PowerSeries::from_coeffs(std::move(b), order + 1); });
}

// The sum over the harmonics s = 1 .. order, each with the terms e^p of series(s), whose
// coefficients are replaced by term(coefficient, s, p). `table` holds what was there before.
template <typename Series, typename Term>
[[nodiscard]] auto over_harmonics(TermTable table, Harmonic kind, std::size_t order, const Series& series,
                                  const Term& term) -> Result<EccentricitySeries> {
    return try_for_each(std::views::iota(1UZ, order + 1), [&](std::size_t s) {
        const auto si = static_cast<std::int64_t>(s);
        return series(si).and_then([&](const PowerSeries& J) {
            return try_for_each(std::views::iota(0UZ, order + 1), [&](std::size_t p) {
                return term(J.coefficient(p), si, static_cast<std::int64_t>(p)).and_then([&](const Rational& c) {
                    return table.add(p, s, c);
                });
            });
        });
    }).transform([&] { return std::move(table).finish(kind, order); });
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
    const Expr raw = Expr::sum(std::move(sum));
    return simplify(raw).value_or(raw);  // on a (theoretical) simplify failure keep the exact, unsimplified sum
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
    const auto last = static_cast<std::int64_t>(order);
    const auto term = [&](const Rational& half_s, std::int64_t m) -> Result<Rational> {
        const auto size = rpow(half_s, nn + 2 * m) / (factorial(m) * factorial(nn + m));
        return (m % 2 == 1) != odd_negative ? -size : size;
    };
    std::vector<Rational> c(order + 1, Rational::from_int(0));
    return rat(s, 2)
        .and_then([&](const Rational& half_s) {
            return try_for_each(std::views::iota(std::int64_t{0}, nn > last ? 0 : (last - nn) / 2 + 1), [&](std::int64_t m) {
                return term(half_s, m).transform(assign_to(c[static_cast<std::size_t>(nn + 2 * m)]));
            });
        })
        .and_then([&] { return PowerSeries::from_coeffs(std::move(c), order + 1); });
}

auto eccentric_anomaly_series(std::size_t order) -> Result<EccentricitySeries> {
    return over_harmonics({}, Harmonic::sine, order, [order](std::int64_t s) { return bessel_j_series(s, s, order); },
                          [](const Rational& c, std::int64_t s, std::int64_t) { return c * rat(2, s); });
}

namespace {

// J_s(s e) + sum over p >= 1 of beta^p (J_(s-p)(s e) + J_(s+p)(s e)).
[[nodiscard]] auto centre_harmonic(const PowerSeries& beta, std::int64_t s, std::size_t order) -> Result<PowerSeries> {
    struct Partial {
        PowerSeries sum;
        PowerSeries power;  // of beta
    };
    const auto step = [&](const Partial& x, std::int64_t p) {
        return x.power.multiply(beta).and_then([&](PowerSeries power) {
            const auto pair = bessel_j_series(s - p, s, order) + bessel_j_series(s + p, s, order);
            return (x.sum + power * pair).transform([&](PowerSeries sum) { return Partial{std::move(sum), std::move(power)}; });
        });
    };
    return zip_results(bessel_j_series(s, s, order), PowerSeries::one(order + 1))
        .and_then(unpacked([&](PowerSeries first, PowerSeries one) {
            return try_fold(std::views::iota(std::int64_t{1}, static_cast<std::int64_t>(order) + 1),
                            Partial{std::move(first), std::move(one)}, step);
        }))
        .transform([](Partial x) { return std::move(x.sum); });
}

}  // namespace

auto equation_of_centre_series(std::size_t order) -> Result<EccentricitySeries> {
    return beta_series(order).and_then([&](const PowerSeries& beta) {
        return over_harmonics({}, Harmonic::sine, order, [&](std::int64_t s) { return centre_harmonic(beta, s, order); },
                              [](const Rational& c, std::int64_t s, std::int64_t) { return c * rat(2, s); });
    });
}

auto radius_series(std::size_t order) -> Result<EccentricitySeries> {
    TermTable table;
    return table.add(0, 0, Rational::from_int(1))
        .and_then([&] {
            return order < 2 ? Result<void>{} : rat(1, 2).and_then([&](const Rational& half) { return table.add(2, 0, half); });
        })
        .and_then([&] {
            // e d/de J_s(se) has coefficient p c_p at e^p; times -2/s^2.
            return over_harmonics(std::move(table), Harmonic::cosine, order,
                                  [order](std::int64_t s) { return bessel_j_series(s, s, order); },
                                  [](const Rational& c, std::int64_t s, std::int64_t p) {
                                      return c.multiply(Rational::from_int(p)) * rat(-2, s * s);
                                  });
        });
}

auto inverse_radius_series(std::size_t order) -> Result<EccentricitySeries> {
    TermTable table;
    return table.add(0, 0, Rational::from_int(1)).and_then([&] {
        return over_harmonics(std::move(table), Harmonic::cosine, order,
                              [order](std::int64_t s) { return bessel_j_series(s, s, order); },
                              [](const Rational& c, std::int64_t, std::int64_t) { return c.multiply(Rational::from_int(2)); });
    });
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
namespace {

// The sum of c_n t^n / n!, expanded.
[[nodiscard]] auto exponential_sum(const std::vector<Expr>& c, std::string_view t) -> Result<Expr> {
    return try_transform(std::views::iota(0UZ, c.size()), [&](std::size_t k) {
        const auto n = static_cast<std::int64_t>(k);
        return factorial(n).transform([&](const Rational& fact) {
            return Expr::product({c[k], Expr::power(Expr::symbol(std::string(t)), Expr::integer(n)),
                                  Expr::power(as_expr(fact), Expr::integer(-1))});
        });
    }).and_then([](std::vector<Expr> terms) { return expand(Expr::sum(std::move(terms))); });
}

}  // namespace

auto FGSeries::f(std::string_view t) const -> Result<Expr> { return exponential_sum(F, t); }

auto FGSeries::g(std::string_view t) const -> Result<Expr> { return exponential_sum(G, t); }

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
    const auto rate = [&](const Expr& x) { return directional_derivative(x, vars, field); };
    const FGSeries start{.order = order, .F = {Expr::integer(1)}, .G = {Expr::integer(0)}};
    return try_fold(std::views::iota(0UZ, order), start, [&](FGSeries out, std::size_t n) {
        return zip_results(rate(out.F[n]), rate(out.G[n]))
            .and_then(unpacked([&](const Expr& dF, const Expr& dG) {
                return zip_results(expand(Expr::sum({dF, Expr::product({Expr::integer(-1), u, out.G[n]})})),
                                   expand(Expr::sum({out.F[n], dG})));
            }))
            .transform(unpacked([&](Expr Fn, Expr Gn) {
                out.F.push_back(std::move(Fn));
                out.G.push_back(std::move(Gn));
                return std::move(out);
            }));
    });
}

auto stumpff_series(std::size_t k, std::size_t order) -> Result<PowerSeries> {
    return try_transform(std::views::iota(0UZ, order + 1), [k](std::size_t j) {
        return Rational::from_int(j % 2 == 0 ? 1 : -1) / factorial(static_cast<std::int64_t>(2 * j + k));
    }).and_then([order](std::vector<Rational> c) { return PowerSeries::from_coeffs(std::move(c), order + 1); });
}

auto stumpff_c(const Expr& z, StumpffBranch branch) -> Expr {
    const Expr half = Q(1, 2);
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
    const Expr half = Q(1, 2);
    const Expr m32 = Q(-3, 2);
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
// Whether test(x), a Result<bool>, holds for every x; the first failure (false or an error) decides.
template <typename Range, typename Test>
[[nodiscard]] auto holds_for_all(const Range& items, const Test& test) -> Result<bool> {
    return try_find_first(items, [&](const auto& x) {
        return test(x).transform([](bool holds) { return holds ? std::nullopt : std::optional{false}; });
    }).transform([](const std::optional<bool>& failed) { return !failed; });
}

[[nodiscard]] auto all_vanish(const Adjoined& adj, const std::vector<Expr>& items) -> Result<bool> {
    return holds_for_all(items, [&](const Expr& u) { return adj.vanishes(u); });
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

// A Rational is canonical, so its denominator is not zero and the quotient always exists.
[[nodiscard]] auto big_of(const Rational& r) -> BigRational {
    return BigRational::from_int(r.numerator())
        .divide(BigRational::from_int(r.denominator()))
        .value_or(BigRational{});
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
    return zip_results(try_transform(matvec(R, r_pf), simplify), try_transform(matvec(R, v_pf), simplify))
        .transform(unpacked([](ExprVector r, ExprVector v) { return StateVector{.r = std::move(r), .v = std::move(v)}; }));
}

auto verify_elements_round_trip() -> Result<ElementsRoundTrip> {
    const Expr p = S("p"), e = S("e"), i = S("i"), raan = S("raan"), argp = S("argp"), nu = S("nu"),
               mu = S("mu");
    const ExprMatrix R = perifocal_to_inertial(raan, i, argp);
    Adjoined adj;
    adj.angle(raan, "raan").angle(i, "i").angle(argp, "argp").angle(nu, "nu");
    adj.radical(mu, "sqrt_mu").radical(p, "sqrt_p");

    // R^T R = I.
    std::vector<Expr> orth;
    for (std::size_t a = 0; a < 3; ++a) {
        for (std::size_t b = 0; b < 3; ++b) {
            orth.push_back(sub(dot3(column(R, a), column(R, b)), I(a == b ? 1 : 0)));
        }
    }
    const Expr one_plus = Expr::sum({I(1), Expr::product({e, cos_(nu)})});
    const Expr radius = Expr::product({p, inv(one_plus)});
    const Expr sqrt_mu_p = Expr::product({Expr::power(mu, Q(1, 2)), Expr::power(p, Q(1, 2))});
    const ExprVector w = column(R, 2);
    const ExprVector P = column(R, 0);
    return elements_to_state({p, e, i, raan, argp, nu}, mu).and_then([&](const StateVector& st) {
        const ExprVector h = cross3(st.r, st.v);
        const ExprVector vxh = cross3(st.v, h);
        std::vector<Expr> hk;
        std::vector<Expr> ek;
        for (std::size_t k = 0; k < 3; ++k) {
            hk.push_back(sub(h[k], Expr::product({sqrt_mu_p, w[k]})));
            ek.push_back(Expr::sum({Expr::product({vxh[k], inv(mu)}),
                                    neg(Expr::product({st.r[k], one_plus, inv(p)})),
                                    neg(Expr::product({e, P[k]}))}));
        }
        const Expr energy = Expr::sum(
            {Expr::product({Q(1, 2), dot3(st.v, st.v)}), neg(Expr::product({mu, one_plus, inv(p)})),
             Expr::product({Q(1, 2), mu, sub(I(1), sq(e)), inv(p)})});
        return zip_results(all_vanish(adj, orth), adj.vanishes(sub(dot3(st.r, st.r), sq(radius))), all_vanish(adj, hk),
                           all_vanish(adj, ek), adj.vanishes(energy))
            .transform(unpacked([](bool rotation, bool distance, bool momentum, bool eccentricity, bool total) {
                return ElementsRoundTrip{.rotation_orthogonal = rotation,
                                         .radius = distance,
                                         .angular_momentum = momentum,
                                         .eccentricity_vector = eccentricity,
                                         .energy = total};
            }));
    });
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
    return gradient(cr3bp_potential(mu), {"x", "y", "z"}).transform([](const ExprVector& grad) {
        return ExprVector{S("xd"), S("yd"), S("zd"),
                          Expr::sum({Expr::product({I(2), S("yd")}), grad[0]}),
                          Expr::sum({Expr::product({I(-2), S("xd")}), grad[1]}), grad[2]};
    });
}

auto cr3bp_jacobi_conserved(const Expr& mu) -> Result<bool> {
    Adjoined adj;
    adj.radical(r1_squared(mu), "r1").radical(r2_squared(mu), "r2");
    return cr3bp_vector_field(mu)
        .and_then([&](const ExprVector& field) {
            return directional_derivative(cr3bp_jacobi(mu), {"x", "y", "z", "xd", "yd", "zd"}, field);
        })
        .and_then([&](const Expr& dC) { return adj.vanishes(dC); });
}

auto cr3bp_triangular_points(const Expr& mu) -> TriangularPoints {
    const Expr half_root3 = Expr::product({Q(1, 2), Expr::power(I(3), Q(1, 2))});
    const auto canon = [](const Expr& u) { return simplify(u).value_or(u); };
    return {.l4 = {canon(sub(Q(1, 2), mu)), canon(half_root3), I(0)},
            .l5 = {canon(sub(Q(1, 2), mu)), canon(neg(half_root3)), I(0)}};
}

auto cr3bp_verify_triangular(const Expr& mu) -> Result<bool> {
    const auto rel = sqrt3_relation();
    return gradient(cr3bp_potential(mu), {"x", "y", "z"}).and_then([&](const ExprVector& grad) {
        return holds_for_all(std::array{1, -1}, [&](int sign) {
            const ExprVector pt = triangular_with_symbol(mu, sign);
            return holds_for_all(grad, [&](const Expr& g) { return is_zero_modulo(at_point(g, pt), rel); });
        });
    });
}

auto cr3bp_collinear_polynomial(const Rational& mu, CollinearPoint which) -> Result<RationalPoly> {
    if (mu.numerator() <= 0 || mu.numerator() > mu.denominator() / 2) {
        return make_error<RationalPoly>(MathError::domain_error);  // need 0 < mu <= 1/2
    }
    const RationalPoly x = RationalPoly::monomial(Rational::from_int(1), 1);
    // Signs of (x + mu) and (x - 1 + mu) in the region.
    const int s1 = which == CollinearPoint::L3 ? -1 : 1;
    const int s2 = which == CollinearPoint::L1 ? -1 : which == CollinearPoint::L2 ? 1 : -1;
    const auto scaled = [](const RationalPoly& p, const Result<Rational>& factor) {
        return factor.and_then([&](const Rational& f) { return p.scale(f); });
    };
    return zip_results(Rational::from_int(1).subtract(mu), mu.subtract(Rational::from_int(1)))
        .and_then(unpacked([&](const Rational& one_minus, const Rational& mu_minus_one) {
            const RationalPoly a = RationalPoly::from_coeffs({mu, Rational::from_int(1)});            // x + mu
            const RationalPoly b = RationalPoly::from_coeffs({mu_minus_one, Rational::from_int(1)});  // x - 1 + mu
            return zip_results(a.multiply(a), b.multiply(b)).and_then(unpacked([&](const RationalPoly& a2, const RationalPoly& b2) {
                // x a^2 b^2 - s1 (1 - mu) b^2 - s2 mu a^2.
                return x.multiply(a2) * b2 + scaled(b2, Rational::from_int(-s1).multiply(one_minus)) +
                       scaled(a2, Rational::from_int(-s2).multiply(mu));
            }));
        }))
        .transform_error([](MathError) { return MathError::overflow; });
}

namespace {

// The root of p in the region (a, b], which must be the only one there.
[[nodiscard]] auto isolated_root(const RationalPoly& p, bool irreducible, const RootInterval& region,
                                 const BigRational& width) -> Result<RealAlgebraic> {
    const BigRationalPoly bp = BigRationalPoly::from_ratpoly(p);
    return count_real_roots(bp, region.lo, region.hi)
        .and_then([&](std::size_t count) {
            return count == 1 ? refine_root(bp, region, width) : make_error<RootInterval>(MathError::domain_error);
        })
        .transform([&](RootInterval iv) {
            return RealAlgebraic{.polynomial = p, .irreducible = irreducible, .interval = std::move(iv)};
        });
}

// The irreducible factor of p with exactly one root in the region; empty when none was found.
[[nodiscard]] auto factor_with_root(const RationalPoly& p, const RootInterval& region) -> std::optional<RationalPoly> {
    return factor_over_Q_int64(p).transform([&](const auto& factors) -> std::optional<RationalPoly> {
        for (const auto& [f, mult] : factors) {
            if (count_real_roots(BigRationalPoly::from_ratpoly(f), region.lo, region.hi) == std::size_t{1}) {
                return f;
            }
        }
        return std::nullopt;
    }).value_or(std::nullopt);
}

}  // namespace

auto cr3bp_collinear_point(const Rational& mu, CollinearPoint which, const BigRational& width)
    -> Result<RealAlgebraic> {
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
    return cr3bp_collinear_polynomial(mu, which).and_then([&](const RationalPoly& quintic) {
        // Prefer the irreducible factor that carries the root (the minimal polynomial).
        const auto minimal = factor_with_root(quintic, region);
        return minimal ? isolated_root(*minimal, NumberField::create(*minimal).has_value(), region, width)  // algnum proves it
                       : isolated_root(quintic, false, region, width);
    });
}

auto cr3bp_l4_linearisation(const Expr& mu) -> Result<ExprMatrix> {
    const ExprVector pt = triangular_with_symbol(mu, 1);
    const auto rel = sqrt3_relation();
    const auto at_l4 = [&](const Expr& u) { return expand_modulo(at_point(u, pt), rel).and_then(with_sqrt3); };
    return hessian(cr3bp_potential(mu), {"x", "y"})
        .and_then([&](const ExprMatrix& H) { return zip_results(at_l4(H[0][0]), at_l4(H[0][1]), at_l4(H[1][0]), at_l4(H[1][1])); })
        .transform(unpacked([](const Expr& xx, const Expr& xy, const Expr& yx, const Expr& yy) {
            return ExprMatrix{{I(0), I(0), I(1), I(0)},
                              {I(0), I(0), I(0), I(1)},
                              {xx, xy, I(0), I(2)},
                              {yx, yy, I(-2), I(0)}};
        }));
}

auto cr3bp_l4_characteristic_polynomial(const Expr& mu, std::string_view lambda) -> Result<Expr> {
    const Expr lam = Expr::symbol(std::string(lambda));
    return cr3bp_l4_linearisation(mu)
        .and_then([&](ExprMatrix M) {
            for (std::size_t r = 0; r < 4; ++r) {
                for (std::size_t c = 0; c < 4; ++c) {
                    // sqrt(3) back to the adjoined symbol so the determinant reduces exactly.
                    const Expr a = substitute(M[r][c], Expr::power(I(3), Q(1, 2)), S("sqrt3"));
                    M[r][c] = r == c ? sub(lam, a) : neg(a);
                }
            }
            return expr_determinant(M);
        })
        .and_then([](const Expr& det) { return expand_modulo(det, sqrt3_relation()); })
        .and_then([](Expr reduced) {
            // It must be rational in mu.
            return free_of(reduced, S("sqrt3")) ? Result<Expr>{std::move(reduced)} : make_error<Expr>(MathError::not_implemented);
        });
}

auto cr3bp_routh_discriminant(const Expr& mu) -> Result<Expr> {
    return cr3bp_l4_characteristic_polynomial(mu, "lambda")
        .and_then([](const Expr& p) { return taylor_coefficients(p, "lambda", I(0), 4); })
        .and_then([](const std::vector<Expr>& c) {
            // lambda^4 + b lambda^2 + c0, monic: b = c[2], c0 = c[0]; disc = b^2 - 4 c0.
            return expand(sub(sq(c[2]), Expr::product({I(4), c[0]})));
        });
}

auto routh_critical_mass_ratio(const BigRational& width) -> Result<RealAlgebraic> {
    const RationalPoly q = RationalPoly::from_coeffs(
        {Rational::from_int(1), Rational::from_int(-27), Rational::from_int(27)});
    return BigRational::from_int(1).divide(BigRational::from_int(2)).and_then([&](const BigRational& half) {
        return isolated_root(q, NumberField::create(q).has_value(), {BigRational::from_int(0), half}, width);
    });
}

auto cr3bp_l4_stability(const Rational& mu) -> Result<EvenSpectrum> {
    return cr3bp_l4_characteristic_polynomial(S("mu"), "lambda")
        .and_then([&](const Expr& p) { return simplify(substitute(p, S("mu"), as_expr(mu))); })
        .and_then([](const Expr& at) { return taylor_coefficients(at, "lambda", I(0), 4); })
        .and_then([](const std::vector<Expr>& c) { return try_transform(c, to_rational); })
        .and_then([](std::vector<Rational> coeffs) { return classify_even_spectrum(RationalPoly::from_coeffs(std::move(coeffs))); });
}

}  // namespace nimblecas::celestial

// ===========================================================================
// Perturbations, relative motion, manoeuvres, attitude.
// ===========================================================================
namespace nimblecas::celestial {
namespace {

[[nodiscard]] auto terms_of(const Expr& u) -> std::vector<Expr> {
    if (auto a = as<AddNode>(u.node().value)) {
        return (*a)->terms;
    }
    return {u};
}

[[nodiscard]] auto factors_of(const Expr& u) -> std::vector<Expr> {
    if (auto m = as<MulNode>(u.node().value)) {
        return (*m)->factors;
    }
    return {u};
}

// The integer exponent with which the symbol `name` appears as a direct factor (0 if absent);
// nullopt if it appears non-integrally.
[[nodiscard]] auto symbol_degree(const Expr& f, const std::string& name)
    -> std::optional<std::int64_t> {
    if (auto sy = as<SymbolNode>(f.node().value); sy && (*sy)->name == name) {
        return 1;
    }
    if (auto pw = as<PowerNode>(f.node().value)) {
        if (auto sy = as<SymbolNode>((*pw)->base.node().value); sy && (*sy)->name == name) {
            auto k = to_rational((*pw)->exponent);
            if (!k || k->denominator() != 1) {
                return std::nullopt;
            }
            return k->numerator();
        }
    }
    return 0;
}

[[nodiscard]] auto central_binomial_over_power(std::int64_t k) -> Result<Rational> {
    // C(k, k/2) / 2^k for even k >= 0.
    return try_fold(std::views::iota(std::int64_t{1}, k / 2 + 1), Rational::from_int(1),
                    [k](const Rational& acc, std::int64_t j) { return acc * Rational::make(k / 2 + j, j); })
        .and_then([k](const Rational& binomial) {
            return try_fold(std::views::iota(std::int64_t{0}, k), binomial,
                            [](const Rational& acc, std::int64_t) { return acc.divide(Rational::from_int(2)); });
        });
}

[[nodiscard]] auto at_zero_trig(const Expr& u) -> Result<Expr> {
    return simplify(u).and_then([](const Expr& canon) {  // sin(1*0) -> sin(0) before matching
        const Expr w = substitute(canon, Expr::apply("sin", {I(0)}), I(0));
        return simplify(substitute(w, Expr::apply("cos", {I(0)}), I(1)));
    });
}

[[nodiscard]] auto sqrt_(const Expr& a) -> Expr { return Expr::power(a, Q(1, 2)); }
[[nodiscard]] auto rsqrt(const Expr& a) -> Expr { return Expr::power(a, Q(-1, 2)); }

// The radical-free polynomial in R of a condition built from sqrt(R), sqrt(1 + R), sqrt(2):
// clear the monomial denominators, then multiply by every sign conjugate (u, q, s2 -> ±).
// u times the powers of u, q and R that clear its denominators u^-a q^-b R^-c (each nonzero for R > 0).
[[nodiscard]] auto without_denominators(const Expr& expanded) -> Result<Expr> {
    std::vector<std::pair<std::string, std::int64_t>> need{{"u", 0}, {"q", 0}, {"R", 0}};
    for (const Expr& t : terms_of(expanded)) {
        for (const Expr& f : factors_of(t)) {
            for (auto& [name, k] : need) {
                const auto d = symbol_degree(f, name);
                if (!d) {
                    return make_error<Expr>(MathError::not_implemented);
                }
                k = std::max(k, -*d);
            }
        }
    }
    return try_transform(terms_of(expanded), [&](const Expr& t) {
        std::vector<Expr> f{t};
        for (const auto& [name, k] : need) {
            f.push_back(Expr::power(S(name), I(k)));
        }
        return simplify(Expr::product(std::move(f)));
    }).transform([](std::vector<Expr> cleared) { return Expr::sum(std::move(cleared)); });
}

// The polynomial in the symbol R that u is, read off by Taylor at 0, generously bounded.
[[nodiscard]] auto polynomial_in_R(const Expr& u) -> Result<RationalPoly> {
    return taylor_coefficients(u, "R", I(0), 48)
        .and_then([](const std::vector<Expr>& coeffs) { return try_transform(coeffs, to_rational); })
        .and_then([&](std::vector<Rational> rc) {
            auto poly = RationalPoly::from_coeffs(std::move(rc));
            // The bound must have been enough: u minus its read-off polynomial is zero.
            std::vector<Expr> back;
            for (std::int64_t k = 0; k <= poly.degree(); ++k) {
                back.push_back(Expr::product({as_expr(poly.coefficient(static_cast<std::size_t>(k))), Expr::power(S("R"), I(k))}));
            }
            const bool complete = expand(sub(u, Expr::sum(std::move(back))))
                                      .transform([](const Expr& rest) { return rest.is_equivalent_to(I(0)); })
                                      .value_or(false);
            return complete ? Result<RationalPoly>{std::move(poly)} : make_error<RationalPoly>(MathError::not_implemented);
        });
}

[[nodiscard]] auto radical_norm(const Expr& cond) -> Result<RationalPoly> {
    const Expr R = S("R");
    Adjoined adj;
    adj.radical(R, "u").radical(Expr::sum({I(1), R}), "q").radical(I(2), "s2");
    const auto reduced = [&](const Expr& u) { return expand_modulo(u, adj.relations()); };
    return expand(adj.atomise(cond))
        .and_then(without_denominators)
        .and_then(reduced)
        .and_then([&](const Expr& P) {
            // Norm over the 2^3 sign conjugates.
            return try_fold(std::views::iota(0, 8), I(1), [&](const Expr& norm, int mask) {
                Expr c = P;
                if (mask & 1) c = substitute(c, S("u"), neg(S("u")));
                if (mask & 2) c = substitute(c, S("q"), neg(S("q")));
                if (mask & 4) c = substitute(c, S("s2"), neg(S("s2")));
                return reduced(Expr::product({norm, c}));
            });
        })
        .and_then([](const Expr& norm) {
            return free_of(norm, S("u")) && free_of(norm, S("q")) && free_of(norm, S("s2"))
                       ? polynomial_in_R(norm)
                       : make_error<RationalPoly>(MathError::not_implemented);
        });
}

[[nodiscard]] auto make_crossover(const Expr& condition, const RationalPoly& claimed,
                                  std::int64_t lo, std::int64_t hi,
                                  const std::function<double(double)>& numeric,
                                  const BigRational& width) -> Result<Crossover> {
    const RootInterval region{BigRational::from_int(lo), BigRational::from_int(hi)};
    const auto roots_of = [&](const RationalPoly& p) {
        return count_real_roots(BigRationalPoly::from_ratpoly(p), region.lo, region.hi);
    };
    return radical_norm(condition).and_then([&](const RationalPoly& norm) {
        return zip_results(norm.divide(claimed), roots_of(claimed), roots_of(norm))
            .and_then(unpacked([&](const auto& division, std::size_t of_claimed, std::size_t of_norm) -> Result<Crossover> {
                // The condition changes sign on the region (numeric, large margin), the norm has exactly
                // one root there, and the claimed polynomial has it: so that root IS the crossover.
                const double flo = numeric(static_cast<double>(lo));
                const double fhi = numeric(static_cast<double>(hi));
                if (of_claimed != 1 || of_norm != 1 || !((flo < 0.0) != (fhi < 0.0))) {
                    return make_error<Crossover>(MathError::domain_error);
                }
                return isolated_root(claimed, NumberField::create(claimed).has_value(), region, width)
                    .transform([&](RealAlgebraic root) {
                        return Crossover{.value = std::move(root), .norm = norm, .divides_norm = division.remainder.is_zero()};
                    });
            }));
    });
}

// The mean over an angle of one expanded term with the sine and the cosine as symbols; empty when it is 0.
[[nodiscard]] auto mean_of_term(const Expr& term, const std::string& c_name, const std::string& s_name)
    -> Result<std::optional<Expr>> {
    std::int64_t kc = 0;
    std::int64_t ks = 0;
    std::vector<Expr> rest;
    for (const Expr& f : factors_of(term)) {
        const auto dc = symbol_degree(f, c_name);
        const auto ds = symbol_degree(f, s_name);
        if (!dc || !ds || *dc < 0 || *ds < 0) {
            return make_error<std::optional<Expr>>(MathError::not_implemented);
        }
        if (*dc > 0) {
            kc += *dc;
        } else if (*ds > 0) {
            ks += *ds;
        } else {
            if (!free_of(f, S(c_name)) || !free_of(f, S(s_name))) {
                return make_error<std::optional<Expr>>(MathError::not_implemented);  // e.g. inside a sum
            }
            rest.push_back(f);
        }
    }
    if (ks % 2 == 1 || kc % 2 == 1) {
        return std::nullopt;  // odd in sin (after reduction ks <= 1) or in cos
    }
    return central_binomial_over_power(kc).transform([&](const Rational& weight) {
        rest.push_back(as_expr(weight));
        return std::optional{Expr::product(std::move(rest))};
    });
}

}  // namespace

// ---------------------------------------------------------------------------
// Averaging, J2, Lagrange's planetary equations, Delaunay
// ---------------------------------------------------------------------------
auto mean_over_angle(const Expr& u, const Expr& theta) -> Result<Expr> {
    Adjoined adj;
    adj.angle(theta, "mean_angle");
    const Expr w = adj.atomise(u);
    if (!free_of(w, theta)) {
        return make_error<Expr>(MathError::not_implemented);  // theta outside sin/cos
    }
    return expand_modulo(w, adj.relations())
        .and_then([](const Expr& red) {
            return try_transform(terms_of(red), [](const Expr& term) { return mean_of_term(term, "cos_mean_angle", "sin_mean_angle"); });
        })
        .and_then([](const std::vector<std::optional<Expr>>& means) {
            std::vector<Expr> out;
            for (const auto& mean : means) {
                if (mean) {
                    out.push_back(*mean);
                }
            }
            return out.empty() ? Result<Expr>{I(0)} : expand(Expr::sum(std::move(out)));
        });
}

auto j2_averaged_disturbing_function() -> Result<Expr> {
    const Expr mu = S("mu"), J2 = S("J2"), Re = S("Re"), a = S("a"), e = S("e"), i = S("i"),
               argp = S("argp"), nu = S("nu");
    const Expr one_minus_e2 = sub(I(1), sq(e));
    const Expr one_plus = Expr::sum({I(1), Expr::product({e, cos_(nu)})});
    // r = a (1 - e^2)/(1 + e cos nu): r^-3 and (r/a)^2 written factor by factor.
    const Expr r_m3 = Expr::product({Expr::power(a, I(-3)), Expr::power(one_minus_e2, I(-3)),
                                     Expr::power(one_plus, I(3))});
    const Expr r_over_a_2 = Expr::product({Expr::power(one_minus_e2, I(2)), Expr::power(one_plus, I(-2))});
    const Expr sin_phi = Expr::product(
        {sin_(i), Expr::sum({Expr::product({sin_(argp), cos_(nu)}), Expr::product({cos_(argp), sin_(nu)})})});
    const Expr R = Expr::product({mu, J2, sq(Re), r_m3,
                                  sub(Q(1, 2), Expr::product({Q(3, 2), sq(sin_phi)}))});
    // sin^2 argp + cos^2 argp = 1 removes argp.
    Adjoined adj;
    adj.angle(argp, "argp");
    // dM = (r/a)^2 (1 - e^2)^(-1/2) dnu.
    return simplify(Expr::product({R, r_over_a_2, Expr::power(one_minus_e2, Q(-1, 2))}))
        .and_then([&](const Expr& integrand) { return mean_over_angle(integrand, nu); })
        .and_then([&](const Expr& mean) { return expand_modulo(adj.atomise(mean), adj.relations()); })
        .and_then([](Expr red) {
            return free_of(red, S("sin_argp")) && free_of(red, S("cos_argp")) ? Result<Expr>{std::move(red)}
                                                                              : make_error<Expr>(MathError::not_implemented);
        });
}

auto lagrange_planetary_equations(const Expr& R) -> Result<ElementRates> {
    const Expr a = S("a"), e = S("e"), i = S("i"), mu = S("mu");
    const Expr n = Expr::product({sqrt_(mu), Expr::power(a, Q(-3, 2))});
    const Expr eta = sqrt_(sub(I(1), sq(e)));
    const std::array<std::string_view, 6> names{"a", "e", "i", "raan", "argp", "M"};
    const Expr na = Expr::product({n, a});
    const Expr na2e = Expr::product({n, sq(a), e});
    const Expr na2eta_si = Expr::product({n, sq(a), eta, sin_(i)});
    return try_transform(names, [&](std::string_view name) { return differentiate(R, name); })
        .and_then([&](const std::vector<Expr>& d) {
            const std::array<Expr, 6> raw{
                Expr::product({I(2), inv(na), d[5]}),
                sub(Expr::product({sub(I(1), sq(e)), inv(na2e), d[5]}), Expr::product({eta, inv(na2e), d[4]})),
                sub(Expr::product({cos_(i), inv(na2eta_si), d[4]}), Expr::product({inv(na2eta_si), d[3]})),
                Expr::product({inv(na2eta_si), d[2]}),
                sub(Expr::product({eta, inv(na2e), d[1]}), Expr::product({cos_(i), inv(na2eta_si), d[2]})),
                Expr::sum({n, neg(Expr::product({sub(I(1), sq(e)), inv(na2e), d[1]})),
                           neg(Expr::product({I(2), inv(na), d[0]}))}),
            };
            return try_transform(raw, simplify);
        })
        .transform([](const std::vector<Expr>& out) { return ElementRates{out[0], out[1], out[2], out[3], out[4], out[5]}; });
}

auto delaunay_actions() -> DelaunayActions {
    const Expr L = Expr::product({sqrt_(S("mu")), sqrt_(S("a"))});
    const Expr G = Expr::product({L, sqrt_(sub(I(1), sq(S("e"))))});
    return {.L = L, .G = G, .H = Expr::product({G, cos_(S("i"))})};
}

auto delaunay_j2_hamiltonian() -> Expr {
    const Expr mu = S("mu"), L = S("L"), G = S("G"), H = S("H");
    return Expr::sum(
        {neg(Expr::product({Q(1, 2), Expr::power(mu, I(2)), Expr::power(L, I(-2))})),
         neg(Expr::product({Q(1, 4), Expr::power(mu, I(4)), S("J2"), sq(S("Re")), Expr::power(L, I(-3)),
                            Expr::power(G, I(-3)),
                            sub(Expr::product({I(3), sq(H), Expr::power(G, I(-2))}), I(1))}))});
}

auto delaunay_coordinates() -> Coordinates {
    return {.q = {"l", "g", "h"}, .qdot = {"ld", "gd", "hd"}, .p = {"L", "G", "H"}, .time = "t"};
}

// ---------------------------------------------------------------------------
// Clohessy-Wiltshire
// ---------------------------------------------------------------------------
auto clohessy_wiltshire_matrix(const Expr& n) -> ExprMatrix {
    ExprMatrix A(6, std::vector<Expr>(6, I(0)));
    A[0][3] = I(1);
    A[1][4] = I(1);
    A[2][5] = I(1);
    A[3][0] = Expr::product({I(3), sq(n)});
    A[3][4] = Expr::product({I(2), n});
    A[4][3] = Expr::product({I(-2), n});
    A[5][2] = neg(sq(n));
    for (auto& row : A) {
        for (auto& x : row) {
            x = simplify(x).value_or(x);
        }
    }
    return A;
}

auto clohessy_wiltshire_stm(const Expr& n, const Expr& t) -> ExprMatrix {
    const Expr nt = simplify(Expr::product({n, t})).value_or(Expr::product({n, t}));
    const Expr s = sin_(nt), c = cos_(nt), in = inv(n);
    ExprMatrix P(6, std::vector<Expr>(6, I(0)));
    // x
    P[0][0] = sub(I(4), Expr::product({I(3), c}));
    P[0][3] = Expr::product({s, in});
    P[0][4] = Expr::product({I(2), in, sub(I(1), c)});
    // y
    P[1][0] = Expr::product({I(6), sub(s, nt)});
    P[1][1] = I(1);
    P[1][3] = Expr::product({I(-2), in, sub(I(1), c)});
    P[1][4] = Expr::product({in, sub(Expr::product({I(4), s}), Expr::product({I(3), nt}))});
    // z
    P[2][2] = c;
    P[2][5] = Expr::product({s, in});
    // xd
    P[3][0] = Expr::product({I(3), n, s});
    P[3][3] = c;
    P[3][4] = Expr::product({I(2), s});
    // yd
    P[4][0] = Expr::product({I(-6), n, sub(I(1), c)});
    P[4][3] = Expr::product({I(-2), s});
    P[4][4] = sub(Expr::product({I(4), c}), I(3));
    // zd
    P[5][2] = neg(Expr::product({n, s}));
    P[5][5] = c;
    for (auto& row : P) {
        for (auto& x : row) {
            x = simplify(x).value_or(x);
        }
    }
    return P;
}

namespace {

// Whether every entry of dP/dt - A P vanishes.
[[nodiscard]] auto solves_ode(const Adjoined& adj, const ExprMatrix& A, const ExprMatrix& P) -> Result<bool> {
    const auto residual = [&](std::size_t i, std::size_t j) {
        return differentiate(P[i][j], "t").transform([&](const Expr& dP) {
            std::vector<Expr> ap;
            for (std::size_t k = 0; k < 6; ++k) {
                ap.push_back(Expr::product({A[i][k], P[k][j]}));
            }
            return sub(dP, Expr::sum(std::move(ap)));
        });
    };
    return try_transform(std::views::iota(0UZ, 36UZ), [&](std::size_t entry) { return residual(entry / 6, entry % 6); })
        .and_then([&](const std::vector<Expr>& ode) { return all_vanish(adj, ode); });
}

[[nodiscard]] auto is_identity_at_zero(const ExprMatrix& P) -> Result<bool> {
    return try_fold(std::views::iota(0UZ, 36UZ), true, [&](bool so_far, std::size_t entry) {
        const std::size_t i = entry / 6;
        const std::size_t j = entry % 6;
        return at_zero_trig(substitute(P[i][j], S("t"), I(0))).transform([&](const Expr& z) {
            return so_far && z.is_equivalent_to(I(i == j ? 1 : 0));
        });
    });
}

// The Taylor polynomial of u about t = 0 with `terms` terms, at t = tau.
[[nodiscard]] auto taylor_value(const Expr& u, const Rational& tau, std::int64_t terms) -> Result<Rational> {
    struct Partial {
        Expr derivative;
        Rational sum;
        Rational power;  // tau^k
    };
    return try_fold(std::views::iota(std::int64_t{0}, terms), Partial{u, Rational::from_int(0), Rational::from_int(1)},
                    [&](const Partial& x, std::int64_t k) {
                        const auto term = at_zero_trig(substitute(x.derivative, S("t"), I(0))).and_then(to_rational) * x.power / factorial(k);
                        return term.and_then([&](const Rational& t) {
                            return zip_results(differentiate(x.derivative, "t"), x.sum.add(t), x.power.multiply(tau));
                        }).transform(unpacked([](Expr derivative, const Rational& sum, const Rational& power) {
                            return Partial{std::move(derivative), sum, power};
                        }));
                    })
        .transform([](const Partial& x) { return x.sum; });
}

// The Taylor polynomial of P at tau against matrix_exp_taylor(A tau, terms), for n = n_value.
[[nodiscard]] auto agrees_with_matexp(const ExprMatrix& A, const ExprMatrix& P, const Rational& n_value,
                                      const Rational& tau, std::int64_t terms) -> Result<bool> {
    const Expr nv = as_expr(n_value);
    std::vector<std::vector<Rational>> rows(6, std::vector<Rational>(6, Rational::from_int(0)));
    std::vector<std::vector<Rational>> arows(6, std::vector<Rational>(6, Rational::from_int(0)));
    return try_for_each(std::views::iota(0UZ, 36UZ), [&](std::size_t entry) {
        const std::size_t i = entry / 6;
        const std::size_t j = entry % 6;
        return (simplify(substitute(A[i][j], S("n"), nv)).and_then(to_rational) * tau)
            .transform(assign_to(arows[i][j]))
            .and_then([&] { return taylor_value(substitute(P[i][j], S("n"), nv), tau, terms); })
            .transform(assign_to(rows[i][j]));
    }).and_then([&] {
        return zip_results(Matrix::from_rows(std::move(rows)), Matrix::from_rows(std::move(arows)));
    }).and_then(unpacked([&](const Matrix& taylor, const Matrix& atau) {
        return matrix_exp_taylor(atau, terms).transform([&](const Matrix& expm) { return expm.is_equal(taylor); });
    }));
}

}  // namespace

auto verify_clohessy_wiltshire(const Rational& n_value, const Rational& tau, std::int64_t terms)
    -> Result<CWVerification> {
    if (n_value.is_zero() || terms < 1) {
        return make_error<CWVerification>(MathError::domain_error);
    }
    const Expr n = S("n"), t = S("t");
    const ExprMatrix A = clohessy_wiltshire_matrix(n);
    const ExprMatrix P = clohessy_wiltshire_stm(n, t);
    CWVerification out{};
    return simplify(Expr::product({n, t}))
        .and_then([&](const Expr& nt) {
            Adjoined adj;
            adj.angle(nt, "nt");
            return solves_ode(adj, A, P);
        })
        .transform(assign_to(out.satisfies_ode))
        .and_then([&] { return is_identity_at_zero(P); })
        .transform(assign_to(out.identity_at_zero))
        .and_then([&] { return agrees_with_matexp(A, P, n_value, tau, terms); })
        .transform(assign_to(out.matches_matexp))
        .transform([&] { return out; });
}

auto cw_along_track_drift(const Expr& n) -> Result<Expr> {
    const Expr t = S("t");
    const ExprMatrix P = clohessy_wiltshire_stm(n, t);
    const std::array<std::string, 6> init{"x0", "y0", "z0", "xd0", "yd0", "zd0"};
    std::vector<Expr> yt;
    for (std::size_t j = 0; j < 6; ++j) {
        yt.push_back(Expr::product({P[1][j], S(init[j])}));
    }
    // The periodic part must have t-free coefficients for "secular part" to be well defined.
    const auto steady = [&](const Expr& coefficient) {
        return free_of(coefficient, t) ? Result<void>{} : make_error<void>(MathError::not_implemented);
    };
    return simplify(Expr::product({n, t}))
        .and_then([&](const Expr& nt) {
            Adjoined adj;
            adj.angle(nt, "nt");
            return expand(adj.atomise(Expr::sum(std::move(yt))));
        })
        .and_then([&](const Expr& y) {
            return try_for_each(std::array<std::string_view, 2>{"sin_nt", "cos_nt"},
                                [&](std::string_view atom) { return differentiate(y, atom).and_then(steady); })
                .and_then([&] { return differentiate(substitute(substitute(y, S("sin_nt"), I(0)), S("cos_nt"), I(0)), "t"); });
        })
        .and_then(expand);
}

// ---------------------------------------------------------------------------
// Manoeuvres
// ---------------------------------------------------------------------------
auto hohmann_delta_v(const Expr& R) -> Expr {
    const Expr s2 = sqrt_(I(2));
    const Expr opr = Expr::sum({I(1), R});
    return Expr::sum({Expr::product({s2, sqrt_(R), rsqrt(opr)}), I(-1), rsqrt(R),
                      neg(Expr::product({s2, rsqrt(R), rsqrt(opr)}))});
}

auto bielliptic_delta_v(const Expr& R, const Expr& Rb) -> Expr {
    const Expr s2 = sqrt_(I(2));
    const Expr opb = Expr::sum({I(1), Rb});
    const Expr rpb = Expr::sum({R, Rb});
    return Expr::sum({Expr::product({s2, sqrt_(Rb), rsqrt(opb)}), I(-1),
                      Expr::product({s2, sqrt_(R), rsqrt(Rb), rsqrt(rpb)}),
                      neg(Expr::product({s2, rsqrt(Rb), rsqrt(opb)})),
                      Expr::product({s2, sqrt_(Rb), rsqrt(R), rsqrt(rpb)}), neg(rsqrt(R))});
}

auto biparabolic_delta_v(const Expr& R) -> Expr {
    return Expr::product({sub(sqrt_(I(2)), I(1)), Expr::sum({I(1), rsqrt(R)})});
}

auto plane_change_delta_v(const Expr& v, const Expr& di) -> Expr {
    return Expr::product({I(2), v, sin_(Expr::product({Q(1, 2), di}))});
}

auto tsiolkovsky_delta_v(const Expr& ve, const Expr& m0, const Expr& mf) -> Expr {
    return Expr::product({ve, Expr::apply("ln", {Expr::product({m0, inv(mf)})})});
}

auto hohmann_biparabolic_crossover(const BigRational& width) -> Result<Crossover> {
    const Expr R = S("R");
    const auto cond = [](double r) {
        const double h = std::sqrt(2 * r / (1 + r)) - 1 + 1 / std::sqrt(r) - std::sqrt(2 / (r * (1 + r)));
        return h - (std::sqrt(2.0) - 1) * (1 + 1 / std::sqrt(r));
    };
    // (R^3 - 7R^2 + 3R - 1)^2 - 32 (R^2 - R)^2 = R^6 - 14R^5 + 23R^4 + 20R^3 - 9R^2 - 6R + 1.
    const auto Z = [](std::int64_t v) { return Rational::from_int(v); };
    const RationalPoly sextic = RationalPoly::from_coeffs({Z(1), Z(-6), Z(-9), Z(20), Z(23), Z(-14), Z(1)});
    return make_crossover(sub(hohmann_delta_v(R), biparabolic_delta_v(R)), sextic, 11, 12, cond, width);
}

auto hohmann_bielliptic_crossover(const BigRational& width) -> Result<Crossover> {
    const auto cond = [](double r) {
        const auto f = [](double x) {
            return std::sqrt(2 * x / (1 + x)) - 1 + 1 / std::sqrt(x) - std::sqrt(2 / (x * (1 + x)));
        };
        return (f(r + 1e-4) - f(r - 1e-4)) / 2e-4;  // the slope's sign, far from rounding at 15, 16
    };
    const auto Z = [](std::int64_t v) { return Rational::from_int(v); };
    const RationalPoly cubic = RationalPoly::from_coeffs({Z(-1), Z(-9), Z(-15), Z(1)});
    return differentiate(hohmann_delta_v(S("R")), "R").and_then([&](const Expr& slope) {
        return make_crossover(slope, cubic, 15, 16, cond, width);
    });
}

// ---------------------------------------------------------------------------
// Attitude
// ---------------------------------------------------------------------------
auto euler_rates(const Expr& I1, const Expr& I2, const Expr& I3) -> ExprVector {
    const Expr w1 = S("w1"), w2 = S("w2"), w3 = S("w3");
    return {Expr::product({sub(I2, I3), w2, w3, inv(I1)}),
            Expr::product({sub(I3, I1), w3, w1, inv(I2)}),
            Expr::product({sub(I1, I2), w1, w2, inv(I3)})};
}

auto rigid_body_energy(const Expr& I1, const Expr& I2, const Expr& I3) -> Expr {
    return Expr::product({Q(1, 2), Expr::sum({Expr::product({I1, sq(S("w1"))}),
                                              Expr::product({I2, sq(S("w2"))}),
                                              Expr::product({I3, sq(S("w3"))})})});
}

auto rigid_body_momentum_squared(const Expr& I1, const Expr& I2, const Expr& I3) -> Expr {
    return Expr::sum({Expr::product({sq(I1), sq(S("w1"))}), Expr::product({sq(I2), sq(S("w2"))}),
                      Expr::product({sq(I3), sq(S("w3"))})});
}

auto rigid_body_integrals_conserved() -> Result<bool> {
    const Expr I1 = S("I1"), I2 = S("I2"), I3 = S("I3");
    const ExprVector rates = euler_rates(I1, I2, I3);
    const std::vector<std::string> vars{"w1", "w2", "w3"};
    const std::vector<SquareRelation> none{};
    return holds_for_all(std::array{rigid_body_energy(I1, I2, I3), rigid_body_momentum_squared(I1, I2, I3)}, [&](const Expr& f) {
        return directional_derivative(f, vars, rates).and_then([&](const Expr& d) { return is_zero_modulo(d, none); });
    });
}

auto spin_linearisation(std::size_t axis) -> Result<ExprMatrix> {
    if (axis > 2) {
        return make_error<ExprMatrix>(MathError::domain_error);
    }
    const ExprVector rates = euler_rates(S("I1"), S("I2"), S("I3"));
    const std::array<std::string, 3> w{"w1", "w2", "w3"};
    const auto at_spin = [&](const Expr& u) -> Result<Expr> {
        Expr v = u;
        for (std::size_t k = 0; k < 3; ++k) {
            v = substitute(v, S(w[k]), k == axis ? S("Omega") : I(0));
        }
        return simplify(v);
    };
    const std::array<std::size_t, 2> idx{(axis + 1) % 3, (axis + 2) % 3};
    return jacobian(rates, {"w1", "w2", "w3"}).and_then([&](const ExprMatrix& J) {
        return try_transform(idx, [&](std::size_t r) {
            return try_transform(idx, [&](std::size_t c) { return at_spin(J[r][c]); });
        });
    });
}

auto spin_characteristic_polynomial(std::size_t axis, std::string_view lambda) -> Result<Expr> {
    const Expr lam = Expr::symbol(std::string(lambda));
    return spin_linearisation(axis)
        .and_then([&](ExprMatrix L) {
            for (std::size_t r = 0; r < 2; ++r) {
                for (std::size_t c = 0; c < 2; ++c) {
                    L[r][c] = r == c ? sub(lam, L[r][c]) : neg(L[r][c]);
                }
            }
            return expr_determinant(L);
        })
        .and_then(expand);
}

auto spin_stability(std::size_t axis, const Rational& I1, const Rational& I2, const Rational& I3,
                    const Rational& omega) -> Result<EvenSpectrum> {
    const auto value = [&](const Expr& u) {
        Expr v = substitute(u, S("I1"), as_expr(I1));
        v = substitute(v, S("I2"), as_expr(I2));
        v = substitute(v, S("I3"), as_expr(I3));
        v = substitute(v, S("Omega"), as_expr(omega));
        return simplify(v).and_then(to_rational);
    };
    return spin_linearisation(axis)
        .and_then([&](const ExprMatrix& M) {
            return try_transform(M, [&](const ExprVector& row) { return try_transform(row, value); });
        })
        .and_then([](std::vector<std::vector<Rational>> rows) { return Matrix::from_rows(std::move(rows)); })
        .and_then([](const Matrix& m) { return classify_hamiltonian_linearisation(m); });
}

}  // namespace nimblecas::celestial

// ===========================================================================
// Export.
// ===========================================================================
namespace nimblecas::celestial {

auto reference_formulas() -> Result<std::vector<NamedFormula>> {
    const Expr R = Expr::symbol("R");
    std::vector<NamedFormula> out{
        {"hohmann_delta_v", {"R"}, hohmann_delta_v(R), "exact; normalised by sqrt(mu/r1), R = r2/r1"},
        {"bielliptic_delta_v", {"R", "Rb"}, bielliptic_delta_v(R, Expr::symbol("Rb")), "exact"},
        {"biparabolic_delta_v", {"R"}, biparabolic_delta_v(R), "exact"},
        {"plane_change_delta_v", {"v", "di"}, plane_change_delta_v(Expr::symbol("v"), Expr::symbol("di")), "exact"},
        {"tsiolkovsky_delta_v", {"ve", "m0", "mf"},
         tsiolkovsky_delta_v(Expr::symbol("ve"), Expr::symbol("m0"), Expr::symbol("mf")), "exact"},
        {"stumpff_c", {"z"}, stumpff_c(Expr::symbol("z"), StumpffBranch::elliptic), "exact; z > 0"},
        {"stumpff_s", {"z"}, stumpff_s(Expr::symbol("z"), StumpffBranch::elliptic), "exact; z > 0"},
        {"cr3bp_jacobi", {"mu", "x", "y", "z", "xd", "yd", "zd"}, cr3bp_jacobi(Expr::symbol("mu")), "exact"},
    };
    return j2_averaged_disturbing_function()
        .and_then(lagrange_planetary_equations)
        .and_then([&](const ElementRates& rates) {
            const std::vector<std::string> j2p{"mu", "J2", "Re", "a", "e", "i"};
            out.push_back({"j2_raan_rate", j2p, rates.raan, "exact secular rate, first order in J2"});
            out.push_back({"j2_argp_rate", j2p, rates.argp, "exact secular rate, first order in J2"});
            out.push_back({"j2_mean_anomaly_rate", j2p, rates.M, "exact secular rate, first order in J2"});
            return zip_results(eccentric_anomaly_series(4), equation_of_centre_series(4));
        })
        .transform(unpacked([&](const EccentricitySeries& em, const EccentricitySeries& nu) {
            out.push_back({"eccentric_minus_mean_anomaly", {"e", "M"}, em.to_expr(),
                           "exact coefficients, truncated through e^4"});
            out.push_back({"equation_of_centre", {"e", "M"}, nu.to_expr(),
                           "exact coefficients, truncated through e^4"});
            return std::move(out);
        }));
}

auto export_cpp(std::span<const NamedFormula> formulas) -> Result<std::string> {
    return try_fold(formulas, std::string{}, [](std::string out, const NamedFormula& f) {
        std::string params;
        for (std::size_t k = 0; k < f.params.size(); ++k) {
            params += (k == 0 ? "double " : ", double ") + f.params[k];
        }
        return to_cpp(f.value).transform([&](const std::string& body) {
            out += std::format("// {}: {}\ninline auto {}({}) -> double {{ return {}; }}\n", f.name, f.note,
                               f.name, params, body);
            return std::move(out);
        });
    });
}

auto export_latex(std::span<const NamedFormula> formulas) -> std::string {
    std::string out;
    for (const NamedFormula& f : formulas) {
        std::string params;
        for (std::size_t k = 0; k < f.params.size(); ++k) {
            params += (k == 0 ? "" : ", ") + f.params[k];
        }
        out += std::format("{}({}) = {}\n", f.name, params, to_latex(f.value));
    }
    return out;
}

}  // namespace nimblecas::celestial
