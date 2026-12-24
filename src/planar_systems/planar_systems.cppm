// Planar autonomous systems x' = P(x, y), y' = Q(x, y): equilibria, indices, the criteria of
// Bendixson, Dulac, Poincare-Bendixson and Lienard, behaviour at infinity and first integrals.
// @author Olumuyiwa Oluwasanmi
//
// For polynomial fields with rational coefficients the answers are computed in exact arithmetic.
// A DynamicsVerdict of `proved` or `refuted` is a proof; `undecided` says nothing either way.
// The functions marked "numerical" are double precision and prove nothing.
//
// Errors:
//   domain_error     bad input: variables other than x and y, a degenerate polygon or rectangle,
//                    a curve through an equilibrium
//   not_implemented  equilibria that are not isolated, or a degree above max_planar_degree
//   not_converged    an exact decision or a numerical iteration did not finish within its budget

export module nimblecas.planar_systems;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.mvpoly;
import nimblecas.roots.real_roots;
import nimblecas.odesolve;
import nimblecas.floquet;

export namespace nimblecas {

inline constexpr std::size_t max_planar_degree = 8;

enum class DynamicsVerdict : std::uint8_t { proved, refuted, undecided };

// x' = p, y' = q, polynomials in the variables "x" and "y".
struct PlanarField {
    MvPoly p;
    MvPoly q;
};

struct PlanarPoint {
    BigRational x;
    BigRational y;
};

enum class EquilibriumType : std::uint8_t {
    saddle,
    stable_node,
    unstable_node,
    stable_focus,
    unstable_focus,
    center,
    saddle_node,
    centre_or_focus,  // purely imaginary linear part, not settled
    degenerate,       // not settled
};

[[nodiscard]] auto to_string(EquilibriumType type) -> std::string_view;

struct PlanarEquilibrium {
    // Each coordinate is the only root of its eliminant in (lo, hi]; lo == hi when it is rational.
    RootInterval x;
    RootInterval y;
    double x_value;
    double y_value;
    EquilibriumType type;
    bool proved;  // the type is a theorem; false for centre_or_focus and degenerate
};

// Every real equilibrium, each proved to exist and to be alone in its box. not_converged when some
// candidate could not be settled (a degenerate equilibrium with irrational coordinates).
[[nodiscard]] auto planar_equilibria(const PlanarField& field)
    -> Result<std::vector<PlanarEquilibrium>>;

// --- Weak foci ----------------------------------------------------------------

struct FocalValues {
    // eta_1, eta_2, ... with dV/dt = sum of eta_k V2^(k+1) for a formal V = V2 + ..., V2 the
    // quadratic invariant of the linear part. Only the first nonzero one has an invariant sign,
    // and the list ends there.
    std::vector<BigRational> values;
    DynamicsVerdict asymptotically_stable;  // undecided when every value computed is zero
};

// At an equilibrium with rational coordinates, trace 0 and positive determinant (domain_error
// otherwise). order in [1, 6].
[[nodiscard]] auto lyapunov_quantities(const PlanarField& field, const PlanarPoint& point,
                                       std::size_t order = 4) -> Result<FocalValues>;

// --- Index theory --------------------------------------------------------------

// The winding number of the field round the closed polygon, counted exactly: the sum of the
// indices of the equilibria inside, if the polygon is simple and counter-clockwise.
// domain_error for fewer than 3 vertices or an equilibrium on the polygon.
[[nodiscard]] auto winding_number(const PlanarField& field, std::span<const PlanarPoint> polygon)
    -> Result<int>;

// The index of the equilibrium with that number in planar_equilibria.
[[nodiscard]] auto equilibrium_index(const PlanarField& field, std::size_t which) -> Result<int>;

// --- Absence of periodic orbits -------------------------------------------------

struct PlanarRectangle {
    BigRational x_low;
    BigRational x_high;
    BigRational y_low;
    BigRational y_high;
};

struct DulacCertificate {
    DynamicsVerdict no_periodic_orbit;  // proved or undecided
    int sign;                           // of div(weight F) when proved
    // The boxes of the subdivision on each of which every Bernstein coefficient has that sign.
    std::vector<PlanarRectangle> boxes;
};

// Bendixson (weight 1) and Dulac: if div(weight * F) is not identically zero and does not change
// sign on the rectangle, no periodic orbit lies inside it.
[[nodiscard]] auto dulac_test(const PlanarField& field, const MvPoly& weight,
                              const PlanarRectangle& region) -> Result<DulacCertificate>;

// The same on the whole plane, by the one sum of squares that needs no search: every monomial of
// div(weight F) has even exponents and all coefficients have the same sign.
[[nodiscard]] auto dulac_global(const PlanarField& field, const MvPoly& weight)
    -> Result<DynamicsVerdict>;

// --- Existence of periodic orbits -----------------------------------------------

struct TrappingResult {
    DynamicsVerdict periodic_orbit;  // proved or undecided
    bool backward;                   // the field points out: the region traps backward time
    std::string reason;
};

// Poincare-Bendixson. The region is inside `outer` and, if `inner` is not empty, outside it.
// Proved when the flux through every edge is strictly inward (or strictly outward on every edge),
// which is decided exactly, and the region holds no equilibrium, or is a disc whose only
// equilibrium repels in that direction of time. Polygons must be simple, `inner` inside `outer`.
[[nodiscard]] auto poincare_bendixson(const PlanarField& field, std::span<const PlanarPoint> outer,
                                      std::span<const PlanarPoint> inner = {})
    -> Result<TrappingResult>;

// A polygon with rational vertices close to the regular one. 3 <= sides <= 512, radius > 0.
[[nodiscard]] auto regular_polygon(const PlanarPoint& centre, const BigRational& radius,
                                   std::size_t sides) -> Result<std::vector<PlanarPoint>>;

struct LienardResult {
    DynamicsVerdict unique_limit_cycle;  // proved (and it is stable) or undecided
    std::string reason;
};

// Lienard's theorem for x' = y - f_big(x), y' = -g(x): F and g odd, x g(x) > 0 for x != 0, F with
// exactly one positive zero a, negative before it and increasing to infinity after it.
[[nodiscard]] auto lienard_theorem(const BigRationalPoly& f_big, const BigRationalPoly& g)
    -> Result<LienardResult>;

// --- Infinity ------------------------------------------------------------------

struct InfinitePoint {
    // The direction (1, u) when chart is 1, (0, 1) when chart is 2. The opposite direction is an
    // equilibrium too, of the type `antipode`.
    int chart;
    RootInterval u;
    double u_value;
    EquilibriumType type;
    EquilibriumType antipode;
    bool proved;
};

struct InfinityAnalysis {
    bool all_points;  // the whole equator consists of equilibria
    std::vector<InfinitePoint> points;
};

// The equilibria on the equator of the Poincare compactification.
[[nodiscard]] auto equilibria_at_infinity(const PlanarField& field) -> Result<InfinityAnalysis>;

// --- Integrals -------------------------------------------------------------------

// H with p = dH/dy and q = -dH/dx, if the divergence vanishes; else empty.
[[nodiscard]] auto hamiltonian_of(const PlanarField& field) -> Result<std::optional<MvPoly>>;
// V with (p, q) = grad V, if the curl vanishes; else empty.
[[nodiscard]] auto potential_of(const PlanarField& field) -> Result<std::optional<MvPoly>>;
// A basis of the polynomials H of degree 1 to max_degree <= 8, without constant term, with
// p dH/dx + q dH/dy = 0. Empty when there is none of that degree.
[[nodiscard]] auto first_integrals(const PlanarField& field, std::size_t max_degree)
    -> Result<std::vector<MvPoly>>;

// --- Numerical ----------------------------------------------------------------

// The field in double precision, for nimblecas.odesolve.
[[nodiscard]] auto planar_rhs(const PlanarField& field) -> Result<OdeRhs>;

struct PlanarSample {
    double x;
    double y;
};

// `samples` + 1 points of the orbit at equal times from 0 to t, which may be negative.
[[nodiscard]] auto planar_orbit(const PlanarField& field, PlanarSample start, double t,
                                std::size_t samples) -> Result<std::vector<PlanarSample>>;

// Points of the nullcline p = 0 (first) and q = 0 (second) on the vertical lines of a grid of
// `lines` abscissae across the rectangle.
struct Nullclines {
    std::vector<PlanarSample> p_zero;
    std::vector<PlanarSample> q_zero;
};
[[nodiscard]] auto nullclines(const PlanarField& field, const PlanarRectangle& region,
                              std::size_t lines) -> Result<Nullclines>;

// The four branches of the invariant manifolds of saddle number `which`: two unstable (followed
// forward) and two stable (backward), each for the time `duration` or until it leaves the disc of
// radius `radius`.
struct Separatrix {
    bool unstable;
    std::vector<PlanarSample> points;
};
[[nodiscard]] auto separatrices(const PlanarField& field, std::size_t which, double duration,
                                double radius) -> Result<std::vector<Separatrix>>;

// The first return to the segment's line in the same direction, from from + s (to - from).
struct PoincareReturn {
    double s;
    double time;
};
[[nodiscard]] auto poincare_return(const PlanarField& field, PlanarSample from, PlanarSample to,
                                   double s, double max_time = 1000.0) -> Result<PoincareReturn>;

// A limit cycle reached from `start`: integrate for `transient` (negative follows backward time,
// which finds repelling cycles), take a return time, and refine by Newton's method. The multiplier
// of the result is that of the Poincare map in forward time.
[[nodiscard]] auto find_limit_cycle(const PlanarField& field, PlanarSample start,
                                    double transient) -> Result<PeriodicOrbit>;

// An equilibrium of a smooth field near the guess by Newton's method with difference quotients.
struct SmoothEquilibrium {
    PlanarSample point;
    EquilibriumType type;  // centre_or_focus or degenerate when rounding cannot separate
    double trace;
    double determinant;
};
[[nodiscard]] auto smooth_equilibrium(const OdeRhs& f, PlanarSample guess)
    -> Result<SmoothEquilibrium>;

}  // namespace nimblecas
