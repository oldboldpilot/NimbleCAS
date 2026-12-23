// Numerical solution of initial and boundary value problems of ordinary differential equations.
// @author Olumuyiwa Oluwasanmi
//
// Everything here is double precision and approximate. A solver returns a solution that reaches the
// end of the interval (or a terminal event), or an error. It never returns a part of a solution.
// The tolerances control an estimate of the local error of each step, not the error at the end,
// which also depends on the stability of the problem.
//
// Errors of every solver below:
//   domain_error     bad input: sizes, a non-finite time, state or option, a method that does not
//                    fit the problem, or initial values that do not satisfy the algebraic equations
//   undefined_value  the right-hand side, an event function or the state is not finite, and a
//                    smaller step does not help
//   not_converged    max_steps or max_events is exhausted, the step is below min_step or the
//                    resolution of t, events accumulate, or a nonlinear iteration fails
//   not_implemented  a differential-algebraic system of index above 1
//   any other        returned by a function of the caller, which stops the solve

export module nimblecas.odesolve;

import std;
import nimblecas.core;

export namespace nimblecas {

// dydt = f(t, y). Both spans have the size of the state.
using OdeRhs =
    std::function<Result<void>(double t, std::span<const double> y, std::span<double> dydt)>;

// J = df/dy, row by row, n * n values.
using OdeJacobian =
    std::function<Result<void>(double t, std::span<const double> y, std::span<double> jacobian)>;

// An event is a zero of g(t, y) along the solution. It is located on the continuous output.
//
// A crossing is a change of g from a strictly nonzero sign to zero or to the other sign.
// `direction` counts in the direction of integration: +1 only from negative to positive, -1 only
// from positive to negative, 0 both. Where g is zero to rounding at the start, or just after an
// event, the sign it is leaving with (its derivative along the flow) is taken as its sign, so that
// the same zero is not reported twice. g is sampled 8 times in each step; where the samples show it turning back
// from zero between them, or in the first or last interval, its extremum on the continuous output
// is searched, so that a pair of crossings is found. A pair that leaves no such trace in the
// samples, narrower than their spacing, is still not seen. Events that follow each other within 1000 units of rounding of
// t, as a bouncing ball does at rest, are not_converged.
struct OdeEvent {
    std::function<Result<double>(double t, std::span<const double> y)> g;
    int direction = 0;
    bool terminal = false;
    // Replaces the state at the event; the integration restarts from it.
    std::function<Result<void>(double t, std::span<double> y)> reset = {};
    // How often g is looked at in each step, 1 to 8, and whether a turn back from zero between two
    // looks is searched. Fewer looks cost less and can miss more crossings.
    std::size_t samples = 8;
    bool dips = true;
};

enum class OdeMethod : std::uint8_t {
    automatic,         // dormand_prince54, and radau5 while the problem is stiff
    dormand_prince54,  // explicit, order 5, continuous extension of order 4
    dop853,            // explicit, order 8, continuous extension of order 7
    rk4,               // classical Runge-Kutta, fixed step, cubic Hermite output
    adams,             // Adams-Bashforth-Moulton, variable step and order 1 to 8
    radau5,            // Radau IIA, order 5, L-stable; mass matrix
    bdf,               // NDF/BDF, variable step and order 1 to 5; mass matrix
    rodas4,            // Rosenbrock, order 4, L-stable; mass matrix
    implicit_midpoint,  // fixed step, order 2, symplectic
    gauss4,             // Gauss-Legendre, 2 stages, fixed step, symplectic
    gauss6,             // Gauss-Legendre, 3 stages, fixed step, symplectic
    // For solve_separable only, fixed step, symplectic:
    verlet,    // Stoermer-Verlet, order 2
    yoshida4,  // Yoshida compositions of Verlet
    yoshida6,
    yoshida8,
};

struct OdeOptions {
    OdeMethod method = OdeMethod::dormand_prince54;
    // The local error of component i is held near absolute_i + relative * |y_i|.
    double relative = 1e-6;
    double absolute = 1e-9;  // positive
    std::vector<double> absolute_by_component = {};  // if not empty, one per component instead
    // The first step, or 0 to have it chosen. The fixed-step methods require it, and shorten it so
    // that a whole number of equal steps reaches the end.
    double initial_step = 0.0;
    double min_step = 0.0;
    double max_step = 0.0;  // 0: no limit
    std::size_t max_steps = 100'000;  // attempted steps, rejected ones included
    OdeJacobian jacobian = {};        // else forward differences
    // M of M y' = f(t, y), row by row, or empty for the identity. It may be singular (a
    // differential-algebraic system of index 1). Only radau5, bdf and rodas4 take it.
    std::vector<double> mass = {};
    std::vector<OdeEvent> events = {};
    std::size_t max_events = 1000;
    // false: at() is asked for only at nodes, and answers domain_error between them. The Runge-Kutta
    // methods then skip the work of the continuous output, a quarter of the evaluations of dop853.
    // The nodes and states are the same. With events the output is formed, to locate them, but not kept.
    bool continuous = true;
};

struct OdeStatistics {
    std::size_t steps = 0;  // accepted
    std::size_t rejected = 0;
    std::size_t evaluations = 0;  // of the right-hand side, differencing included
    std::size_t jacobians = 0;
    std::size_t factorizations = 0;
    std::size_t method_switches = 0;  // automatic only
};

enum class OdeStop : std::uint8_t { end_reached, terminal_event };

struct OdeEventRecord {
    std::size_t event;  // index into OdeOptions::events
    double t;
    std::vector<double> before;  // the state at the event
    std::vector<double> after;   // after its reset; equal to before without one
};

class OdeSolution;

}  // namespace nimblecas

// Internal: the builder of a solution.
namespace nimblecas::odesolve_detail {
struct Recorder;
}

export namespace nimblecas {

class OdeSolution {
public:
    [[nodiscard]] auto dimension() const -> std::size_t { return dimension_; }
    // The ends of the accepted steps, from the start, in the order of integration. An event with a
    // reset appears once, with the state after it.
    [[nodiscard]] auto times() const -> std::span<const double> { return times_; }
    // The state at times()[node]; domain_error for another index.
    [[nodiscard]] auto state(std::size_t node) const -> Result<std::vector<double>>;
    [[nodiscard]] auto final_time() const -> double { return times_.back(); }
    [[nodiscard]] auto final_state() const -> std::vector<double>;
    // The continuous output at any t between the start and final_time(), domain_error outside. At a
    // node it is that node's state, so at an event with a reset it is the state after it.
    [[nodiscard]] auto at(double t) const -> Result<std::vector<double>>;
    [[nodiscard]] auto statistics() const -> const OdeStatistics& { return statistics_; }
    [[nodiscard]] auto stop_reason() const -> OdeStop { return stop_; }
    [[nodiscard]] auto events() const -> std::span<const OdeEventRecord> { return events_; }

private:
    friend struct odesolve_detail::Recorder;
    std::size_t dimension_ = 0;
    std::vector<double> times_;
    std::vector<double> states_;  // one row of dimension_ per node
    // Step k joins node k and k + 1: y = sum of c_j * s^j, s = (t - times_[k]) / width_[k].
    std::vector<double> widths_;
    std::vector<std::vector<double>> polynomials_;
    OdeStatistics statistics_;
    OdeStop stop_ = OdeStop::end_reached;
    std::vector<OdeEventRecord> events_;
};

// y' = f(t, y), or M y' = f(t, y), from (t0, y0) to t1, which may lie before t0.
[[nodiscard]] auto solve_ivp(const OdeRhs& f, double t0, std::span<const double> y0, double t1,
                             const OdeOptions& options = {}) -> Result<OdeSolution>;

// q' = velocity(t, p), p' = force(t, q): a separable Hamiltonian H = T(p) + V(q) has velocity
// dT/dp and force -dV/dq. The spans have the size of q.
struct SeparableSystem {
    OdeRhs velocity;
    OdeRhs force;
};

// The state of the solution is q followed by p. options.method must be verlet, yoshida4, yoshida6
// or yoshida8 (domain_error otherwise, the default included), and initial_step is required.
[[nodiscard]] auto solve_separable(const SeparableSystem& system, double t0,
                                   std::span<const double> q0, std::span<const double> p0,
                                   double t1, const OdeOptions& options) -> Result<OdeSolution>;

// --- Forward sensitivities ---------------------------------------------------

using ParametricRhs = std::function<Result<void>(
    double t, std::span<const double> y, std::span<const double> parameters, std::span<double> dydt)>;

class SensitivitySolution {
public:
    SensitivitySolution(OdeSolution augmented, std::size_t dimension, std::size_t parameters)
        : augmented_(std::move(augmented)), dimension_(dimension), parameters_(parameters) {}
    // The solution of the augmented system: y, then dy/dp_0, then dy/dp_1 and so on.
    [[nodiscard]] auto augmented() const -> const OdeSolution& { return augmented_; }
    [[nodiscard]] auto state(double t) const -> Result<std::vector<double>>;
    // dy_i/dp_j at t, row i, column j.
    [[nodiscard]] auto sensitivity(double t) const -> Result<std::vector<double>>;

private:
    OdeSolution augmented_;
    std::size_t dimension_;
    std::size_t parameters_;
};

// y and dy/dp for y' = f(t, y, p), y(t0) = y0 independent of p. The directional derivatives of f
// are central differences at two steps, h and h / 2, extrapolated. h starts near 6e-6 max(|p_j|, 1e-3) and
// shrinks until the two agree, so f may vary on a much smaller scale than p_j. For p_j = 0 a peak much
// narrower than the first h, and flat beyond, is not seen: scale such a parameter. Their error is about
// 1e-10 of the derivative, plus 1e-16 |f| / h of rounding: do not ask for more than that. The
// tolerances apply to the sensitivities too. Events and a mass matrix are domain_error, as are
// options.jacobian and absolute_by_component, whose sizes are those of the state alone.
[[nodiscard]] auto solve_sensitivities(const ParametricRhs& f, double t0, std::span<const double> y0,
                                       std::span<const double> parameters, double t1,
                                       const OdeOptions& options = {}) -> Result<SensitivitySolution>;

// --- Boundary value problems --------------------------------------------------

// n residuals of the boundary conditions, zero at a solution.
using BoundaryResidual = std::function<Result<void>(
    std::span<const double> ya, std::span<const double> yb, std::span<double> residual)>;

struct BvpOptions {
    double tolerance = 1e-6;  // on the scaled residual of the equation and on the boundary residual
    std::size_t initial_intervals = 10;
    std::size_t max_intervals = 5000;
    std::size_t max_newton = 40;  // for each mesh
    OdeOptions ode = {.relative = 1e-10, .absolute = 1e-12};  // of the shooting method
};

class BvpSolution {
public:
    // The cubic pieces of the collocation: states and slopes at the mesh points, a row each.
    BvpSolution(std::vector<double> mesh, std::vector<double> states, std::vector<double> slopes,
                double residual)
        : mesh_(std::move(mesh)),
          states_(std::move(states)),
          slopes_(std::move(slopes)),
          residual_(residual) {}
    [[nodiscard]] auto mesh() const -> std::span<const double> { return mesh_; }
    // The largest scaled residual of the equation over the intervals.
    [[nodiscard]] auto residual() const -> double { return residual_; }
    [[nodiscard]] auto at(double t) const -> Result<std::vector<double>>;

private:
    std::vector<double> mesh_;
    std::vector<double> states_;
    std::vector<double> slopes_;
    double residual_;
};

using BvpGuess = std::function<std::vector<double>(double t)>;

// Collocation with the 3-point Lobatto IIIA formula (order 4) on a mesh refined until the residual
// is within tolerance, from a guess, whose size at a is the size of the system. a < b. A solution
// of a nonlinear problem depends on the guess, and there may be others. not_converged where a change
// of the equations by the residual that is left would change the solution by more than a tenth: the
// problem is then singular, or too close to that for the tolerance. Of a problem with many solutions
// it may still return one.
[[nodiscard]] auto solve_bvp_collocation(const OdeRhs& f, const BoundaryResidual& boundary, double a,
                                         double b, const BvpGuess& guess,
                                         const BvpOptions& options = {}) -> Result<BvpSolution>;

// Single shooting: Newton's method on the initial value y(a). It fails for problems whose initial
// value problem grows fast; use collocation for those. a != b.
[[nodiscard]] auto solve_bvp_shooting(const OdeRhs& f, const BoundaryResidual& boundary, double a,
                                      double b, std::span<const double> initial_guess,
                                      const BvpOptions& options = {}) -> Result<OdeSolution>;

// --- Tableaux -----------------------------------------------------------------

// A coefficient as a quotient, so that a rational one can be checked exactly. A coefficient that is
// not rational, or is only known in decimals, has denominator 1.
struct TableauEntry {
    double numerator = 0.0;
    double denominator = 1.0;
    [[nodiscard]] auto value() const -> double { return numerator / denominator; }
};

struct ButcherTableau {
    std::size_t stages = 0;  // all of them, those only used by the continuous output included
    std::vector<TableauEntry> c;            // stages
    std::vector<TableauEntry> a;            // stages * stages, row by row
    std::vector<TableauEntry> b;            // stages
    std::vector<TableauEntry> b_embedded;   // stages, or empty
    std::vector<TableauEntry> b_embedded_low;  // the third-order one of dop853, else empty
    // The continuous output y + h sum b_i(s) k_i with b_i(s) = sum over k of dense[i, k] s^(k+1),
    // row by row, `degree` columns; empty if the method does not form it this way.
    std::vector<TableauEntry> dense;
    std::size_t degree = 0;
    int order = 0;
    int embedded_order = 0;
    int embedded_low_order = 0;
    int dense_order = 0;
};

// The tableau of dormand_prince54, dop853, rk4, implicit_midpoint, gauss4, gauss6 or radau5;
// domain_error for the other methods.
[[nodiscard]] auto butcher_tableau(OdeMethod method) -> Result<ButcherTableau>;

// The Rosenbrock method in the form k_i = h f(y + sum alpha_ij k_j) + h J sum gamma_ij k_j,
// y1 = y + sum b_i k_i, derived from the coefficients that rodas4 uses.
struct RosenbrockTableau {
    std::size_t stages = 0;
    double gamma = 0.0;
    std::vector<double> alpha;  // stages * stages, strictly lower
    std::vector<double> gammas;  // stages * stages, lower, gamma on the diagonal
    std::vector<double> b;
    std::vector<double> b_embedded;
    std::vector<double> c;  // the times of the stages
    std::vector<double> d;  // the coefficients of h df/dt
};
[[nodiscard]] auto rodas4_tableau() -> RosenbrockTableau;

}  // namespace nimblecas

// ---------------------------------------------------------------------------
// Internal to the module: shared by its implementation units.
// ---------------------------------------------------------------------------
namespace nimblecas::odesolve_detail {

inline constexpr double kRound = std::numeric_limits<double>::epsilon();

template <class T>
class Dense {
public:
    Dense() = default;
    Dense(std::size_t rows, std::size_t cols) : rows_(rows), cols_(cols), data_(rows * cols) {}
    [[nodiscard]] auto rows() const -> std::size_t { return rows_; }
    [[nodiscard]] auto cols() const -> std::size_t { return cols_; }
    [[nodiscard]] auto row(std::size_t i) -> std::span<T> {
        return std::span<T>{data_}.subspan(i * cols_, cols_);
    }
    [[nodiscard]] auto row(std::size_t i) const -> std::span<const T> {
        return std::span<const T>{data_}.subspan(i * cols_, cols_);
    }
    [[nodiscard]] auto operator[](std::size_t i, std::size_t j) -> T& { return data_.at(i * cols_ + j); }
    [[nodiscard]] auto operator[](std::size_t i, std::size_t j) const -> const T& {
        return data_.at(i * cols_ + j);
    }

private:
    std::size_t rows_ = 0;
    std::size_t cols_ = 0;
    std::vector<T> data_;
};

// LU with partial pivoting, kept so that one factorization serves many right-hand sides.
template <class T>
class Lu {
public:
    // Nothing when the matrix is singular or not finite.
    [[nodiscard]] static auto factor(Dense<T> a) -> std::optional<Lu> {
        const std::size_t n = a.rows();
        std::vector<std::size_t> pivots(n);
        for (std::size_t k = 0; k < n; ++k) {
            std::size_t best = k;
            for (std::size_t i = k + 1; i < n; ++i) {
                if (std::abs(a[i, k]) > std::abs(a[best, k])) {
                    best = i;
                }
            }
            pivots[k] = best;
            std::ranges::swap_ranges(a.row(k), a.row(best));
            const T pivot = a[k, k];
            const double size = std::abs(pivot);
            if (!(size > 0.0) || !std::isfinite(size)) {
                return std::nullopt;
            }
            const auto top = a.row(k).subspan(k + 1);
            for (std::size_t i = k + 1; i < n; ++i) {
                const T factor_i = a[i, k] / pivot;
                a[i, k] = factor_i;
                if (factor_i == T{}) {
                    continue;
                }
                auto rest = a.row(i).subspan(k + 1);
                std::ranges::transform(rest, top, rest.begin(),
                                       [factor_i](const T& x, const T& u) { return x - factor_i * u; });
            }
        }
        return Lu{std::move(a), std::move(pivots)};
    }
    // The same, with this error for a matrix that has no factorization.
    [[nodiscard]] static auto factor_or(Dense<T> a, MathError error) -> Result<Lu> {
        auto lu = factor(std::move(a));
        return lu ? Result<Lu>{*std::move(lu)} : make_error<Lu>(error);
    }

    auto solve(std::span<T> b) const -> void {
        const std::size_t n = lu_.rows();
        for (std::size_t k = 0; k < n; ++k) {
            std::swap(b[k], b[pivots_[k]]);
        }
        for (std::size_t i = 1; i < n; ++i) {
            const auto row = lu_.row(i).first(i);
            T value = b[i];
            for (std::size_t j = 0; j < i; ++j) {
                value -= row[j] * b[j];
            }
            b[i] = value;
        }
        for (std::size_t i = n; i-- > 0;) {
            const auto row = lu_.row(i);
            T value = b[i];
            for (std::size_t j = i + 1; j < n; ++j) {
                value -= row[j] * b[j];
            }
            b[i] = value / row[i];
        }
    }

private:
    Lu(Dense<T> lu, std::vector<std::size_t> pivots) : lu_(std::move(lu)), pivots_(std::move(pivots)) {}
    Dense<T> lu_;
    std::vector<std::size_t> pivots_;
};

using Vector = std::vector<double>;

[[nodiscard]] auto all_finite(std::span<const double> values) -> bool;

// y = y + weight k. A plain loop: this is where an integration spends its time, and in a build
// without optimization the algorithms of <algorithm> take several times as long.
auto add_scaled(std::span<double> y, double weight, std::span<const double> k) -> void;
// y = y s + c.
auto scale_and_add(std::span<double> y, double s, std::span<const double> c) -> void;

// The problem as the steppers see it, with the counts and the limits.
struct System {
    const OdeRhs& f;
    const OdeOptions& options;
    std::size_t n = 0;
    OdeStatistics statistics = {};
    std::size_t attempts = 0;

    // false: f returned a value that is not finite. An error is f's own.
    [[nodiscard]] auto rhs(double t, std::span<const double> y, std::span<double> out) -> Result<bool>;
    // The same, a non-finite value being undefined_value.
    [[nodiscard]] auto rhs_at(double t, std::span<const double> y, std::span<double> out) -> Result<void>;
    [[nodiscard]] auto jacobian(double t, std::span<const double> y, std::span<const double> f0)
        -> Result<Dense<double>>;
    // df/dt from f at t + step and t + 2 step, with an error of order step^2.
    [[nodiscard]] auto time_derivative(double t, std::span<const double> y, std::span<const double> f0,
                                       double step) -> Result<Vector>;
    // Counts an attempted step.
    [[nodiscard]] auto attempt() -> Result<void>;
    // not_converged if h is below min_step or cannot move t.
    [[nodiscard]] auto resolve(double t, double h) const -> Result<void>;
    [[nodiscard]] auto absolute(std::size_t i) const -> double;
    // Whether the steps come with a polynomial.
    [[nodiscard]] auto continuous() const -> bool { return options.continuous || !options.events.empty(); }
    // The root mean square of error_i / (absolute_i + relative * max(|y0_i|, |y1_i|)).
    [[nodiscard]] auto error_norm(std::span<const double> error, std::span<const double> y0,
                                  std::span<const double> y1) const -> double;
    [[nodiscard]] auto limit(double h) const -> double;  // |h| within max_step
    // The first step of Hairer, Norsett and Wanner for a method of this order, or the one set.
    [[nodiscard]] auto first_step(double t, std::span<const double> y, std::span<const double> f0,
                                  int order, double t_end) -> Result<double>;
};

// One accepted step: its ends and the polynomial in s = (t - t0) / (t1 - t0) between them.
struct Segment {
    double t0 = 0.0;
    double t1 = 0.0;
    Vector y1;
    Dense<double> polynomial;  // a row of n for each power of s; empty without continuous output
};

// The cubic with these values and derivatives at the ends.
[[nodiscard]] auto hermite(double t0, double t1, std::span<const double> y0, std::span<const double> y1,
                           std::span<const double> f0, std::span<const double> f1) -> Segment;
// The polynomial in s through (nodes[i], values row i).
[[nodiscard]] auto interpolating(std::span<const double> nodes, const Dense<double>& values)
    -> Dense<double>;
auto evaluate(const Dense<double>& polynomial, double s, std::span<double> out) -> void;

class Stepper {
public:
    Stepper() = default;
    Stepper(const Stepper&) = delete;
    Stepper(Stepper&&) = delete;
    auto operator=(const Stepper&) -> Stepper& = delete;
    auto operator=(Stepper&&) -> Stepper& = delete;
    virtual ~Stepper() = default;
    // Starts, or starts again after an event, at (t, y) towards t_end.
    [[nodiscard]] virtual auto start(double t, std::span<const double> y, double t_end) -> Result<void> = 0;
    // One accepted step, not beyond t_end; a step that reaches it ends exactly there.
    [[nodiscard]] virtual auto step() -> Result<Segment> = 0;
};

// The end of the next step from t towards `end`, and its length.
struct Target {
    double t1;
    double size;
};
// h within the limits; undefined_value instead of not_converged for a step that has become too
// small after a value that was not finite (`broken`).
[[nodiscard]] auto target(const System& system, double t, double end, double h, bool broken) -> Result<Target>;

// What the attempts at one step have met so far.
struct Trial {
    bool rejected = false;
    bool broken = false;  // the last rejection was a value that was not finite
    int failures = 0;     // rejections for the size of the error
};

// Repeats try_step, a Result<std::optional<T>>, until it gives a value.
template <typename T, typename Step>
[[nodiscard]] auto until_found(const Step& try_step) -> Result<T> {
    return try_while(std::optional<T>{}, [](const std::optional<T>& x) { return !x.has_value(); },
                     [&](std::optional<T>) -> Result<std::optional<T>> { return try_step(); })
        .transform([](std::optional<T> x) { return *std::move(x); });
}

[[nodiscard]] auto make_explicit(System& system, OdeMethod method) -> std::unique_ptr<Stepper>;
[[nodiscard]] auto make_radau(System& system) -> std::unique_ptr<Stepper>;
[[nodiscard]] auto make_bdf(System& system) -> std::unique_ptr<Stepper>;
[[nodiscard]] auto make_rodas(System& system) -> std::unique_ptr<Stepper>;
[[nodiscard]] auto make_adams(System& system) -> std::unique_ptr<Stepper>;
[[nodiscard]] auto make_collocation(System& system, OdeMethod method) -> Result<std::unique_ptr<Stepper>>;
[[nodiscard]] auto make_composition(System& system, const SeparableSystem& separable, OdeMethod method)
    -> std::unique_ptr<Stepper>;
[[nodiscard]] auto make_automatic(System& system) -> std::unique_ptr<Stepper>;

// For the choice between methods: after each step, h times an estimate (dormand_prince54) or a bound
// (radau5) of the largest eigenvalue of the Jacobian.
struct Stiffness {
    double step_times_eigenvalue = 0.0;
};
struct Probed {
    std::unique_ptr<Stepper> stepper;
    std::shared_ptr<const Stiffness> stiffness;
    std::shared_ptr<double> next_step;  // written after a step, and taken at a start if positive
};
[[nodiscard]] auto make_probed_explicit(System& system) -> Probed;
[[nodiscard]] auto make_probed_radau(System& system) -> Probed;

// y' at (t, y): f itself, or for M y' = f the slope of the solution, after checking that y satisfies
// the algebraic equations to within tolerance.
[[nodiscard]] auto initial_slope(System& system, double t, std::span<const double> y, double t_end)
    -> Result<Vector>;

// Runs a stepper over the interval, with the events.
[[nodiscard]] auto integrate(System& system, Stepper& stepper, double t0, std::span<const double> y0,
                             double t1) -> Result<OdeSolution>;

// Fixed steps: t_end - t in a whole number of steps no longer than h.
struct Grid {
    double start = 0.0;
    double end = 0.0;
    double h = 0.0;
    std::size_t count = 0;
    std::size_t taken = 0;
    [[nodiscard]] static auto over(double t0, double t1, double h) -> Result<Grid>;
    [[nodiscard]] auto node(std::size_t k) const -> double {
        return k >= count ? end : start + static_cast<double>(k) * h;
    }
};

}  // namespace nimblecas::odesolve_detail
