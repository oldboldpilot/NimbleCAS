// Bifurcations of equilibria, fixed points of maps and periodic orbits: pseudo-arclength and
// natural continuation, detection and location of the bifurcation points, normal form
// coefficients, branch switching and the codimension-2 points cusp and Bogdanov-Takens.
// @author Olumuyiwa Oluwasanmi
//
// Double precision. The derivatives of the system are formed symbolically, so the coefficients are
// as accurate as the point; a located bifurcation is a numerical finding, not a proof, and a
// bifurcation that happens twice between two points of a branch is missed.
//
// Periodic orbits are integrated with a bounded number of steps and must keep every state below
// 1e6 in size; very long, stiff or large orbits end in not_converged or overflow.
//
// Errors:
//   domain_error     bad input: sizes, names, a point where the asked bifurcation does not occur
//   undefined_value  the system or a derivative is not finite
//   not_converged    Newton's method or an integration failed
//   not_implemented  more than max_bifurcation_dimension states

export module nimblecas.bifurcation;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.floquet;

export namespace nimblecas {

inline constexpr std::size_t max_bifurcation_dimension = 8;

// x' = f(x, p), or x -> f(x, p) for a map. The expressions may use the state and parameter names.
struct SymbolicSystem {
    std::vector<Expr> equations;
    std::vector<std::string> state;
    std::vector<std::string> parameters;
};

enum class SystemKind : std::uint8_t { flow, map };

enum class BifurcationType : std::uint8_t {
    fold,             // saddle-node; for a map a multiplier 1
    transcritical,
    pitchfork,
    branch_point,     // a simple branch point not settled further
    hopf,             // flows: a pair +-i omega
    flip,             // maps and orbits: multiplier -1 (period doubling)
    neimark_sacker,   // maps and orbits: a pair e^{+-i theta}
    cusp,             // a fold whose quadratic coefficient vanishes
    bogdanov_takens,  // flows: a double zero with one eigenvector
    bautin,           // flows: a Hopf point whose first Lyapunov coefficient vanishes
    resonance_1_1,    // maps: the strong resonances, a double multiplier 1 or -1, or e^{+-i theta}
    resonance_1_2,    // with theta = 2 pi / 3 or pi / 2; named only, no coefficients
    resonance_1_3,
    resonance_1_4,
};

[[nodiscard]] auto to_string(BifurcationType type) -> std::string_view;

// The coefficients, with q and p right and left critical vectors, |q| = 1 and <p, q> = 1
// (Kuznetsov, Elements of Applied Bifurcation Theory):
//   fold             a = <p, B(q,q)> / 2, b = <p, f_par>
//   transcritical    a = <p, B(q,q)>, b = the mixed term: (a s^2 / 2 + b s mu) on the manifold
//   pitchfork        a = the cubic coefficient, b = the mixed term: s' = b mu s + a s^3
//   hopf             a = the first Lyapunov coefficient l1, frequency = omega
//   flip             a = the cubic coefficient c of s -> -s + c s^3 (positive is supercritical)
//   neimark_sacker   a = the real part d of the cubic coefficient, frequency = theta
//   cusp             a = the cubic coefficient
//   bogdanov_takens  a, b of  u' = v, v' = beta1 + beta2 u + a u^2 + b u v
//   bautin           a = the second Lyapunov coefficient l2 = Re c2 / omega, where
//                    z' = i omega z + c1 z |z|^2 + c2 z |z|^4 and x = z q + conj(z q) + ..., |q| = 1
struct NormalForm {
    BifurcationType type;
    double a;
    double b;
    double frequency;
    // -1 supercritical (the new object is stable within the centre manifold), +1 subcritical,
    // 0 where the notion does not apply or the coefficient vanishes to rounding.
    int criticality;
};

// The bifurcation at an equilibrium or fixed point, in the parameter with that index.
// domain_error if the point is not one, or no eigenvalue is critical there.
[[nodiscard]] auto analyze_bifurcation(const SymbolicSystem& system, std::span<const double> x,
                                       std::span<const double> parameters, std::size_t which,
                                       SystemKind kind = SystemKind::flow) -> Result<NormalForm>;

struct ContinuationOptions {
    SystemKind kind = SystemKind::flow;
    bool arclength = true;  // else natural: steps in the parameter, which stops at a fold
    double step = 0.05;
    double min_step = 1e-6;
    double max_step = 0.2;
    std::size_t max_points = 200;
    double parameter_low = -1e6;
    double parameter_high = 1e6;
    int direction = 1;  // the initial sign of the parameter change
};

struct BranchPoint {
    std::vector<double> x;
    double parameter;
    std::vector<std::complex<double>> eigenvalues;  // for orbits, the multipliers
    bool stable;
};

struct LocatedBifurcation {
    NormalForm form;
    std::vector<double> x;
    double parameter;
};

enum class ContinuationStop : std::uint8_t { max_points, left_range, step_failed };

struct ContinuationBranch {
    std::vector<BranchPoint> points;
    std::vector<LocatedBifurcation> bifurcations;
    ContinuationStop stop;
};

// Follow the equilibrium (or fixed point) near x0 as parameter `which` varies.
[[nodiscard]] auto continue_equilibria(const SymbolicSystem& system, std::span<const double> x0,
                                       std::span<const double> parameters, std::size_t which,
                                       const ContinuationOptions& options = {})
    -> Result<ContinuationBranch>;

struct SwitchedPoint {
    std::vector<double> x;
    double parameter;
};

// At a transcritical or pitchfork point: equilibria at about `distance` from it on the branch that
// crosses (and not along the branch of steepest parameter change), one on each side.
[[nodiscard]] auto switch_branch(const SymbolicSystem& system, std::span<const double> x,
                                 std::span<const double> parameters, std::size_t which,
                                 double distance, SystemKind kind = SystemKind::flow)
    -> Result<std::vector<SwitchedPoint>>;

struct CodimensionTwo {
    NormalForm form;
    std::vector<double> x;
    std::vector<double> parameters;  // all of them
};

// Newton's method from a guess for a cusp, Bogdanov-Takens or Bautin point in the parameters
// `first` and `second`.
[[nodiscard]] auto locate_codimension_two(const SymbolicSystem& system, std::span<const double> x,
                                          std::span<const double> parameters, std::size_t first,
                                          std::size_t second, BifurcationType type)
    -> Result<CodimensionTwo>;

// The small periodic orbit born at the Hopf point (x, parameters), at the parameter value
// parameters[which] + offset. domain_error if the orbit is on the other side, or if the predicted
// amplitude exceeds 1 + |x|, where the local normal form says nothing.
[[nodiscard]] auto periodic_orbit_from_hopf(const SymbolicSystem& system, std::span<const double> x,
                                            std::span<const double> parameters, std::size_t which,
                                            double offset) -> Result<PeriodicOrbit>;

struct OrbitPoint {
    std::vector<double> point;
    double period;
    double parameter;
    std::vector<std::complex<double>> multipliers;  // without the trivial one
    bool stable;
};

struct LocatedOrbitBifurcation {
    BifurcationType type;  // fold, flip, neimark_sacker or branch_point; no coefficients
    std::vector<double> point;
    double period;
    double parameter;
};

struct OrbitBranch {
    std::vector<OrbitPoint> points;
    std::vector<LocatedOrbitBifurcation> bifurcations;
    ContinuationStop stop;
};

// The normal form coefficients of a fold, flip or Neimark-Sacker point of a periodic orbit, from
// the Taylor expansion to third order of its Poincare map on the hyperplane normal to the field at
// `point`; parameters holds the value at the bifurcation. a and frequency are as for maps, in
// orthonormal coordinates of that hyperplane. domain_error unless the orbit closes to 1e-3 and has
// a multiplier within 1e-2 of the critical value; not_implemented for more than 6 states, or a multiplier
// above 10^6, where the expansion means nothing.
[[nodiscard]] auto orbit_normal_form(const SymbolicSystem& system, std::span<const double> point,
                                     double period, std::span<const double> parameters,
                                     std::size_t which, BifurcationType type) -> Result<NormalForm>;

struct DoubledOrbit {
    std::vector<double> point;
    double period;
    double parameter;
};

// At a period doubling of the orbit (point, period): an orbit of about twice the period, `amplitude`
// away from `point` along the critical eigenvector.
// domain_error if |amplitude| exceeds 1 + |point|.
[[nodiscard]] auto switch_to_doubled_orbit(const SymbolicSystem& system, std::span<const double> point,
                                           double period, std::span<const double> parameters,
                                           std::size_t which, double amplitude)
    -> Result<DoubledOrbit>;

// Follow a periodic orbit of the flow by shooting in (point, period, parameter).
[[nodiscard]] auto continue_periodic_orbits(const SymbolicSystem& system,
                                            std::span<const double> point, double period,
                                            std::span<const double> parameters, std::size_t which,
                                            const ContinuationOptions& options = {})
    -> Result<OrbitBranch>;

}  // namespace nimblecas
