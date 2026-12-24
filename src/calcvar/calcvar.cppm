// NimbleCAS calculus of variations: Euler-Lagrange equations, the Beltrami first
// integral, holonomic / non-holonomic (Pfaffian) constraints, and Lagrange
// multipliers -- all EXACT symbolic manipulation over the Expr layer (ROADMAP 7.19).
// @author Olumuyiwa Oluwasanmi
//
// Everything here is a thin, exact composition over the symbolic differentiation
// engine (nimblecas.diff) and automatic simplification (nimblecas.simplify). A
// functional J[y] = integral F(x, y, y') dx has stationary paths characterised by the
// Euler-Lagrange equation  dF/dy - d/dx(dF/dy') = 0, where dF/dy and dF/dy' are ordinary
// partials (y, y' treated as independent symbols) and d/dx is the TOTAL derivative that
// chains through the jet  x -> (explicit),  y -> y',  y' -> y''. Mechanics Lagrangians
// L(q, q', t) use the same machinery with the sign convention  d/dt(dL/dq') - dL/dq = 0
// and t as the independent variable. Several dependent variables / generalized
// coordinates are supported: the total derivative chains through EVERY coordinate's jet
// so coupled systems are handled exactly.
//
// HONESTY BOUNDARY. This module produces the GOVERNING equations exactly; it does NOT
// solve the resulting ODEs/PDEs (that is the job of nimblecas.ode / nimblecas.pde).
// Integrability classification of a Pfaffian form is symbolic and best-effort: exactness
// (closedness) and the Frobenius condition are checked by structural zero-testing after
// simplification, which is a sound-but-incomplete decision procedure -- when a Frobenius
// obstruction neither reduces to zero nor is a provably nonzero constant, the form is
// reported as not_determinable rather than guessed. No floating-point heuristics are used.

export module nimblecas.calcvar;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.simplify;

export namespace nimblecas {

using ExprVector = std::vector<Expr>;

// ---------------------------------------------------------------------------
// A generalized coordinate expressed as a jet of independent symbols: the value
// q, its velocity q' (= dq/dt), and its acceleration q'' (= d^2 q/dt^2). The
// three are distinct symbols in the Expr layer; the total-derivative machinery
// links them by the chain rule  q -> q' -> q''.
// ---------------------------------------------------------------------------
struct Coordinate {
    std::string value;         // q  (or y)
    std::string velocity;      // q' (or y')
    std::string acceleration;  // q'' (or y''), introduced by the total d/dt
};

// Convenience: the primed jet of a base name -- {"q", "q'", "q''"}.
[[nodiscard]] auto coordinate(std::string_view base) -> Coordinate;

// Classification of a Pfaffian (differential-form) constraint.
enum class ConstraintClass : std::uint8_t {
    holonomic,        // integrable: equivalent to g(q, t) = const (exact or Frobenius-integrable)
    non_holonomic,    // a provable Frobenius obstruction (a nonzero-constant ω ∧ dω term)
    not_determinable, // an obstruction that could not be proven zero or nonzero here
};

// A Pfaffian 1-form constraint  sum_i coeffs[i] dq_i + time_coeff dt = 0.
// coeffs.size() must equal the number of coordinates; time_coeff is the dt term
// (use Expr::integer(0) when absent).
struct PfaffianConstraint {
    ExprVector coeffs;
    Expr time_coeff;
};

// The augmented equations of a constrained variational / mechanics problem: one
// Euler-Lagrange equation per coordinate (each == 0) plus the constraint equations
// (each == 0).
struct ConstrainedSystem {
    ExprVector equations;
    ExprVector constraints;
};

// The finite-dimensional Lagrange-multiplier stationarity system: one equation per
// variable  df/dx_i - sum_k lambda_k dg_k/dx_i = 0  plus the constraints g_k = 0.
struct MultiplierSystem {
    ExprVector stationarity;
    ExprVector constraints;
};

// ---------------------------------------------------------------------------
// Euler-Lagrange (variational / functional form): dF/dy_i - d/dx(dF/dy_i') for
// each coordinate, one equation (== 0) per dependent variable.
// ---------------------------------------------------------------------------
[[nodiscard]] auto euler_lagrange(const Expr& F, std::string_view indep,
                                  const std::vector<Coordinate>& coords) -> Result<ExprVector>;

// Single dependent-variable convenience overload. `y`, `yp`, `ypp` name the value,
// first-, and second-derivative symbols; `x` is the independent variable. Returns the
// scalar EL expression  dF/dy - d/dx(dF/dyp).
[[nodiscard]] auto euler_lagrange(const Expr& F, std::string_view y, std::string_view yp,
                                  std::string_view ypp, std::string_view x) -> Result<Expr>;

// Mechanics form: d/dt(dL/dq_i') - dL/dq_i for each generalized coordinate. This is the
// variational EL negated, i.e. the Newtonian sign convention (e.g. q'' + w^2 q = 0).
[[nodiscard]] auto lagrange_equations(const Expr& L, std::string_view indep,
                                      const std::vector<Coordinate>& coords) -> Result<ExprVector>;

// The first variation delta-J of J[y] = integral F dx is
//   delta-J = integral sum_i (dF/dy_i - d/dx dF/dy_i') eta_i dx,
// and the extremal condition delta-J = 0 (for arbitrary variations eta_i vanishing at the
// endpoints) is exactly EL_i = 0. This returns the variational derivatives dJ/dy_i (the
// EL integrand factors); the extremal condition is that every entry equals zero.
[[nodiscard]] auto variational_derivative(const Expr& F, std::string_view indep,
                                          const std::vector<Coordinate>& coords)
    -> Result<ExprVector>;

// Beltrami first integral: when F has no EXPLICIT dependence on the independent variable,
// F - sum_i y_i' dF/dy_i' is constant along extremals (a first-order first integral). Fails
// with MathError::domain_error if F depends explicitly on `indep` (Beltrami does not apply).
[[nodiscard]] auto beltrami_identity(const Expr& F, std::string_view indep,
                                     const std::vector<Coordinate>& coords) -> Result<Expr>;

// Single-variable convenience: `y`, `yp` name the value / first-derivative symbols and
// `x` the independent variable.
[[nodiscard]] auto beltrami_identity(const Expr& F, std::string_view y, std::string_view yp,
                                     std::string_view x) -> Result<Expr>;

// ---------------------------------------------------------------------------
// Constrained Euler-Lagrange via Lagrange multipliers.
// ---------------------------------------------------------------------------

// Holonomic constraints g_k(q, t) = 0: forms L* = L + sum_k lambda_k g_k and returns the
// augmented mechanics EL equations  d/dt(dL*/dq_i') - dL*/dq_i = 0  together with the
// echoed constraints g_k = 0. `multipliers` names the lambda_k (size == holonomic.size()).
[[nodiscard]] auto constrained_euler_lagrange(const Expr& L, std::string_view indep,
                                              const std::vector<Coordinate>& coords,
                                              const ExprVector& holonomic,
                                              const std::vector<std::string>& multipliers)
    -> Result<ConstrainedSystem>;

// Non-holonomic (Pfaffian) constraints: each coordinate equation becomes
//   d/dt(dL/dq_i') - dL/dq_i - sum_k lambda_k a_{k,i} = 0,
// and the returned constraint equations are the velocity forms  sum_i a_{k,i} q_i' + a_{k,t} = 0.
[[nodiscard]] auto constrained_euler_lagrange(const Expr& L, std::string_view indep,
                                              const std::vector<Coordinate>& coords,
                                              const std::vector<PfaffianConstraint>& constraints,
                                              const std::vector<std::string>& multipliers)
    -> Result<ConstrainedSystem>;

// Finite-dimensional Lagrange multipliers: stationary points of f subject to g_k = 0 via
// grad f = sum_k lambda_k grad g_k. Returns the multiplier system (stationarity per
// variable + the constraints). `multipliers` names lambda_k (size == constraints.size()).
[[nodiscard]] auto lagrange_multipliers(const Expr& f, const std::vector<std::string>& vars,
                                        const ExprVector& constraints,
                                        const std::vector<std::string>& multipliers)
    -> Result<MultiplierSystem>;

// ---------------------------------------------------------------------------
// Constraint classification.
// ---------------------------------------------------------------------------

// Classify a Pfaffian 1-form  sum_i coeffs[i] d(vars[i]) = 0  as holonomic (integrable) or
// non-holonomic. Exact/closed forms and forms in fewer than three variables are holonomic;
// otherwise the Frobenius condition ω ∧ dω = 0 is tested symbolically. coeffs.size() must
// equal vars.size().
[[nodiscard]] auto classify_pfaffian(const ExprVector& coeffs,
                                     const std::vector<std::string>& vars)
    -> Result<ConstraintClass>;

}  // namespace nimblecas
