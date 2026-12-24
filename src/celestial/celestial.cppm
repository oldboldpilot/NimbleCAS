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
import nimblecas.ratpoly;
import nimblecas.powerseries;
import nimblecas.vectorcalc;
import nimblecas.tensor;
import nimblecas.bigrational;
import nimblecas.roots;
import nimblecas.roots.real_roots;
import nimblecas.dynamics;
import nimblecas.mechanics;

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

// The largest order of the series here: beyond it they are refused with not_implemented. The
// coefficients leave the fractions of 64-bit integers (overflow) long before that.
inline constexpr std::size_t kMaxSeriesOrder = 1000;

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
// not_implemented for an order above a million.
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
