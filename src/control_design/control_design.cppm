// Controller and observer design: Riccati equations, pole placement, linear quadratic and
// H-infinity synthesis, classical tuning, predictive control, nonlinear design methods, robustness
// tests and identification. Built on nimblecas.linear_systems.
// @author Olumuyiwa Oluwasanmi
//
// Numerical parts are double precision. A design is returned only after it is checked: a Riccati
// solution has a small residual and stabilizes, a controller of a synthesis closes the loop stably.
//
// Errors:
//   domain_error     bad shapes or values, or no solution of the problem as posed
//   not_converged    an iteration did not converge, or its result failed the check
//   undefined_value  a value that is not finite
//   not_implemented  a case outside what is computed, stated at the function

export module nimblecas.control_design;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.linear_systems;

// Internal, shared by the implementation units.
namespace nimblecas::design::detail {

using lti::Complex;
using lti::RealMatrix;

auto mm(const RealMatrix& a, const RealMatrix& b) -> RealMatrix;
auto ms(const RealMatrix& a, const RealMatrix& b, double f) -> RealMatrix;  // a + f b
auto tr(const RealMatrix& a) -> RealMatrix;
auto scaled(const RealMatrix& a, double f) -> RealMatrix;
auto norm(const RealMatrix& a) -> double;
auto good(const RealMatrix& a, std::size_t rows, std::size_t cols) -> bool;  // that shape, finite
auto part(const RealMatrix& a, std::size_t row, std::size_t col, std::size_t rows, std::size_t cols)
    -> RealMatrix;
auto put(RealMatrix& into, std::size_t row, std::size_t col, const RealMatrix& a) -> void;
auto symmetric(const RealMatrix& a) -> RealMatrix;
auto is_symmetric(const RealMatrix& a) -> bool;
auto semidefinite(const RealMatrix& a) -> bool;
auto definite(const RealMatrix& a) -> bool;
auto least_squares(const RealMatrix& a, const RealMatrix& b) -> std::optional<RealMatrix>;
auto unstable(const std::vector<Complex>& poles, bool discrete) -> bool;

}  // namespace nimblecas::design::detail

export namespace nimblecas::design {

using lti::Complex;
using lti::RealMatrix;
using lti::StateSpace;
using lti::TransferFunction;

// --- Riccati equations ----------------------------------------------------------

struct RiccatiSolution {
    RealMatrix x;
    RealMatrix gain;  // u = -gain x stabilizes
    std::vector<Complex> closed_loop_poles;
    double residual = 0.0;  // norm of the equation's left side over the norm of its terms
};
// a' x + x a - (x b + s) r^-1 (b' x + s') + q = 0, gain r^-1 (b' x + s'). r symmetric positive
// definite, q symmetric. domain_error when there is no stabilizing solution. s may be empty.
[[nodiscard]] auto care(const RealMatrix& a, const RealMatrix& b, const RealMatrix& q,
                        const RealMatrix& r, const RealMatrix& s = {}) -> Result<RiccatiSolution>;
// a' x a - x - (a' x b + s)(r + b' x b)^-1 (b' x a + s') + q = 0, by structure-preserving
// doubling. The doubling needs q - s r^-1 s' positive semidefinite (domain_error).
[[nodiscard]] auto dare(const RealMatrix& a, const RealMatrix& b, const RealMatrix& q,
                        const RealMatrix& r, const RealMatrix& s = {}) -> Result<RiccatiSolution>;
// a' x + x a - x g x + q = 0 with g symmetric but of any sign, the form of H-infinity synthesis:
// the stabilizing x, by the matrix sign function of the Hamiltonian matrix.
[[nodiscard]] auto riccati(const RealMatrix& a, const RealMatrix& g, const RealMatrix& q)
    -> Result<RealMatrix>;

// --- State feedback and observers -----------------------------------------------

// The gain with eig(a - b k) = poles, one input. Poles closed under conjugation. Ackermann's
// formula: ill-conditioned beyond a few states. domain_error if (a, b) is not controllable.
[[nodiscard]] auto ackermann(const RealMatrix& a, const RealMatrix& b,
                             std::span<const Complex> poles) -> Result<RealMatrix>;
// The same for any number of inputs, choosing among the gains by the iteration of Kautsky, Nichols
// and Van Dooren (method 0) for well-conditioned eigenvectors. No pole may occur more often than
// the rank of b.
struct Placement {
    RealMatrix gain;
    double eigenvector_condition = 0.0;  // of the closed loop: smaller is less sensitive
};
[[nodiscard]] auto place(const RealMatrix& a, const RealMatrix& b, std::span<const Complex> poles)
    -> Result<Placement>;
// The observer gain l with eig(a - l c) = poles.
[[nodiscard]] auto observer_gain(const RealMatrix& a, const RealMatrix& c,
                                 std::span<const Complex> poles) -> Result<RealMatrix>;
// The controller from y to u of an observer with gain l and feedback -k: connect it to the plant
// with feedback(plant, controller, +1).
[[nodiscard]] auto observer_controller(const StateSpace& plant, const RealMatrix& k,
                                       const RealMatrix& l) -> Result<StateSpace>;

// --- Linear quadratic design ------------------------------------------------------

// Minimizes the integral (sum in discrete time) of x'qx + u'ru.
[[nodiscard]] auto lqr(const StateSpace& plant, const RealMatrix& q, const RealMatrix& r)
    -> Result<RiccatiSolution>;
// The steady-state Kalman filter for process noise covariance w entering through g and measurement
// noise covariance v: the gain l of the predictor x' = (a - l c) x + ... (the next state in discrete time).
struct KalmanGain {
    RealMatrix gain;
    RealMatrix covariance;  // of the estimation error (one step ahead in discrete time)
};
[[nodiscard]] auto kalman_gain(const RealMatrix& a, const RealMatrix& c, const RealMatrix& g,
                               const RealMatrix& w, const RealMatrix& v, bool discrete = false)
    -> Result<KalmanGain>;
// Integral action: states of the plant followed by the integrals of r - y; u = -gain [x; z].
// q weighs that augmented state.
[[nodiscard]] auto lqi(const StateSpace& plant, const RealMatrix& q, const RealMatrix& r)
    -> Result<RiccatiSolution>;
// The LQG controller from y to u, to be connected with feedback(plant, controller, +1).
[[nodiscard]] auto lqg(const StateSpace& plant, const RealMatrix& q, const RealMatrix& r,
                       const RealMatrix& w, const RealMatrix& v) -> Result<StateSpace>;

// --- H2 and H-infinity synthesis ----------------------------------------------------

// x' = A x + B1 w + B2 u, z = C1 x + D12 u, y = C2 x + D21 w. Continuous time. D11 = 0 and
// D22 = 0 (not_implemented otherwise). D12 of full column rank, D21 of full row rank.
struct GeneralizedPlant {
    RealMatrix a, b1, b2, c1, c2, d12, d21;
};
struct Synthesis {
    StateSpace controller;  // u = K y
    StateSpace closed_loop;  // from w to z
    double norm = 0.0;  // of the closed loop: H2 or H-infinity
    double gamma = 0.0;  // the level of the central controller (H-infinity)
};
[[nodiscard]] auto h2_synthesis(const GeneralizedPlant& p) -> Result<Synthesis>;
// The central controller at a given level gamma; domain_error if none achieves it.
[[nodiscard]] auto hinf_central(const GeneralizedPlant& p, double gamma) -> Result<Synthesis>;
// The smallest level, by bisection to the relative tolerance, and its central controller.
[[nodiscard]] auto hinf_synthesis(const GeneralizedPlant& p, double tolerance = 1e-4)
    -> Result<Synthesis>;

// --- PID and compensators ------------------------------------------------------------

// u = kp e + ki int e + kd de/dt, the derivative filtered by 1 / (1 + tf s).
struct Pid {
    double kp = 0.0;
    double ki = 0.0;
    double kd = 0.0;
    double tf = 0.0;
};
// domain_error for kd != 0 with tf = 0 (improper).
[[nodiscard]] auto pid_transfer(const Pid& pid) -> Result<TransferFunction>;
// First order plus dead time: gain exp(-delay s) / (1 + time s).
struct Fopdt {
    double gain = 0.0;
    double time = 0.0;
    double delay = 0.0;
};
// From a step response of the given input step, by the times of 28.3% and 63.2% of the change.
// The samples must have settled.
[[nodiscard]] auto fit_fopdt(std::span<const double> times, std::span<const double> output,
                             double input_step) -> Result<Fopdt>;
enum class TuningRule : std::uint8_t {
    ziegler_nichols,  // reaction curve
    cohen_coon,
    amigo,
    simc,  // Skogestad, with closed-loop time constant equal to the delay (PI)
};
enum class PidKind : std::uint8_t { p, pi, pid };
// domain_error where a rule has no such controller (amigo p, simc p and pid) or delay <= 0.
[[nodiscard]] auto tune_step(const Fopdt& model, TuningRule rule, PidKind kind) -> Result<Pid>;
enum class UltimateRule : std::uint8_t { ziegler_nichols, tyreus_luyben };
// From the ultimate gain and period of sustained oscillation. tyreus_luyben has no p.
[[nodiscard]] auto tune_ultimate(double ku, double tu, UltimateRule rule, PidKind kind)
    -> Result<Pid>;
// A PI or PID (with ti = 4 td) giving the loop the phase margin at the crossover frequency.
// domain_error when that shape cannot supply the phase. tf is 0: choose a filter before
// pid_transfer, which moves the phase a little.
[[nodiscard]] auto design_pid(const TransferFunction& plant, double crossover,
                              double phase_margin_deg, PidKind kind) -> Result<Pid>;
// A lead (phase > 0) or lag (phase < 0) section gain (1 + s/zero) / (1 + s/pole) whose phase at
// `frequency` is the given one, with magnitude `magnitude` there. |phase| < 90 degrees.
[[nodiscard]] auto lead_lag(double phase_deg, double frequency, double magnitude = 1.0)
    -> Result<TransferFunction>;
// Smith predictor for a plant model g exp(-delay s) with g = plant without its delay.
struct SmithPredictor {
    StateSpace controller;  // from the error r - y to u, the internal model's delay by Pade
    TransferFunction nominal;  // r to y when the model is exact: C g / (1 + C g), delayed
};
[[nodiscard]] auto smith_predictor(const TransferFunction& plant, const TransferFunction& c,
                                   std::size_t pade_order = 6) -> Result<SmithPredictor>;

// --- Quadratic programs and predictive control ------------------------------------------

// minimize x'hx/2 + f'x subject to g x <= bound and e x = value. h symmetric positive
// semidefinite. Empty matrices mean no constraints.
struct QuadraticProgram {
    RealMatrix h;
    std::vector<double> f;
    RealMatrix g;
    std::vector<double> bound;
    RealMatrix e;
    std::vector<double> value;
};
struct QpSolution {
    std::vector<double> x;
    std::vector<double> inequality_multipliers;  // not negative
    std::vector<double> equality_multipliers;
    double objective = 0.0;
    double kkt_residual = 0.0;  // largest violation of the optimality conditions, scaled
};
// Primal-dual interior point in units in which the data are of size one, then the constraints
// found active held with equality. A solution is returned only if the optimality conditions hold
// to 1e-7, each row and component against the size of its own terms; infeasible and unbounded
// programs are not_converged, and so is a program that rounding keeps from that accuracy.
[[nodiscard]] auto solve_qp(const QuadraticProgram& program) -> Result<QpSolution>;

struct Limits {
    std::vector<double> lower;  // empty, or one per component; infinite entries mean no limit
    std::vector<double> upper;
};
struct MpcProblem {
    StateSpace model;  // discrete
    RealMatrix q, r;
    RealMatrix terminal;  // empty: the solution of the Riccati equation
    std::size_t horizon = 10;
    Limits input;
    Limits state;
    Limits input_rate = {};
};
struct MpcStep {
    std::vector<double> input;  // the first move
    RealMatrix inputs;  // horizon rows
    RealMatrix states;  // horizon + 1 rows
    double cost = 0.0;
};
// Regulation to the origin from the state x, with the previous input for the rate limits.
[[nodiscard]] auto mpc(const MpcProblem& problem, std::span<const double> x,
                       std::span<const double> previous_input = {}) -> Result<MpcStep>;

// --- Nonlinear design (symbolic) ---------------------------------------------------------

// x' = f(x) + g(x) u, y = h(x), single input and output.
struct AffineSystem {
    std::vector<std::string> states;
    std::vector<Expr> f;
    std::vector<Expr> g;
    Expr h;
};
// The derivative of h along f.
[[nodiscard]] auto lie_derivative(const Expr& h, std::span<const Expr> f,
                                  std::span<const std::string> states) -> Result<Expr>;
struct RelativeDegree {
    std::size_t degree = 0;
    std::vector<Expr> lie;  // h, Lf h, ..., Lf^degree h
    Expr decoupling;  // Lg Lf^(degree-1) h: the law is valid where it is not zero
};
// domain_error if the input never appears. A coefficient that does not simplify to zero but
// vanishes at every sample point is not_implemented.
[[nodiscard]] auto relative_degree(const AffineSystem& system) -> Result<RelativeDegree>;
// u with y^(degree) = v: (v - Lf^r h) / (Lg Lf^(r-1) h). The zero dynamics, of dimension
// states - degree, are not examined.
[[nodiscard]] auto feedback_linearization(const AffineSystem& system, const Expr& v)
    -> Result<Expr>;
struct SlidingMode {
    Expr surface;  // s = sum of c_i Lf^i h, the last coefficient 1
    Expr input;  // gives s' = -gain tanh(s / width)
};
// coefficients are c_0 .. c_(r-2) of the surface; they set the motion on it.
[[nodiscard]] auto sliding_mode(const AffineSystem& system, std::span<const double> coefficients,
                                double gain, double width) -> Result<SlidingMode>;
// x_i' = f_i(x_1..x_i) + g_i(x_1..x_i) x_(i+1), the last driven by g_n u.
struct StrictFeedback {
    std::vector<std::string> states;
    std::vector<Expr> f;
    std::vector<Expr> g;
};
struct Backstepping {
    std::vector<Expr> z;  // the error coordinates
    std::vector<Expr> virtual_inputs;
    Expr input;
    Expr lyapunov;  // V = sum of z_i^2 / 2, with V' = -sum of gain_i z_i^2
};
[[nodiscard]] auto backstepping(const StrictFeedback& system, std::span<const double> gains)
    -> Result<Backstepping>;

// --- Adaptive control -------------------------------------------------------------------

// Plant x' = a x + b u with b known up to a positive scale and matched uncertainty in a;
// reference model xm' = am xm + bm r. u = kx' x + kr r, the gains adapted by the Lyapunov rule
// with p from am' p + p am + q = 0.
struct Mrac {
    RealMatrix a, b, am, bm, q;
    double state_rate = 10.0;
    double reference_rate = 10.0;
};
struct MracResult {
    std::vector<double> times;
    RealMatrix states;  // plant
    RealMatrix model_states;
    RealMatrix gains;  // kx then kr
    double final_error = 0.0;  // |x - xm| at the end
};
[[nodiscard]] auto simulate_mrac(const Mrac& design,
                                 const std::function<double(double)>& reference, double end,
                                 std::size_t samples) -> Result<MracResult>;

// --- Describing functions and absolute stability --------------------------------------------

// The first harmonic of y(t) = f(a sin t), over a: real part in phase, imaginary in quadrature.
// For static f (no memory); by quadrature, accurate to about 1e-8 for piecewise smooth f.
[[nodiscard]] auto describing_function(const std::function<double(double)>& f, double amplitude)
    -> Result<Complex>;
[[nodiscard]] auto df_saturation(double slope, double limit, double amplitude) -> Result<double>;
[[nodiscard]] auto df_dead_zone(double slope, double width, double amplitude) -> Result<double>;
[[nodiscard]] auto df_relay(double height, double amplitude) -> Result<double>;
// Relay switching at +-width: needs amplitude >= width.
[[nodiscard]] auto df_hysteresis_relay(double height, double width, double amplitude)
    -> Result<Complex>;
struct LimitCycle {
    double amplitude = 0.0;
    double frequency = 0.0;
};
// Solutions of 1 + n(a) g(i w) = 0 for a real describing function n, searched over amplitudes in
// [low, high]. A prediction of the method, not a proof that a cycle exists.
[[nodiscard]] auto limit_cycles(const TransferFunction& g,
                                const std::function<Result<double>(double)>& n, double low,
                                double high) -> Result<std::vector<LimitCycle>>;

// Sufficient tests for absolute stability of g in negative feedback with a nonlinearity in the
// sector [low, high] (circle, 0 <= low < high) or [0, high] (Popov, stable g). true: proven by the
// criterion, exactly for the given doubles. false: the criterion does not apply; it says nothing.
[[nodiscard]] auto circle_criterion(const TransferFunction& g, double low, double high)
    -> Result<bool>;
struct Popov {
    bool satisfied = false;
    double multiplier = 0.0;  // the q that was found
};
// q is searched over 0 and 10^-4 .. 10^4.
[[nodiscard]] auto popov_criterion(const TransferFunction& g, double high) -> Result<Popov>;

// --- Structured singular value ---------------------------------------------------------------

// Bounds on mu for full complex uncertainty blocks of the given sizes on the diagonal; m square of
// size sum of the blocks. Lower: a perturbation found. Upper: the smallest scaled norm found.
struct MuBounds {
    double lower = 0.0;
    double upper = 0.0;
};
[[nodiscard]] auto mu_bounds(const std::vector<std::vector<Complex>>& m,
                             std::span<const std::size_t> blocks) -> Result<MuBounds>;

// --- Gain scheduling ---------------------------------------------------------------------------

struct GainSchedule {
    std::vector<double> points;  // increasing
    std::vector<RealMatrix> gains;
};
// LQR at each value of the scheduling variable.
[[nodiscard]] auto schedule_lqr(const std::function<Result<StateSpace>(double)>& plant,
                                std::span<const double> points, const RealMatrix& q,
                                const RealMatrix& r) -> Result<GainSchedule>;
// Linear between the points, constant outside.
[[nodiscard]] auto scheduled_gain(const GainSchedule& schedule, double at) -> Result<RealMatrix>;

// --- Identification ----------------------------------------------------------------------------

// y(k) + a1 y(k-1) + ... = b1 u(k-d) + ... + e(k) + c1 e(k-1) + ...
struct PolynomialModel {
    std::vector<double> a;  // a1 ..
    std::vector<double> b;  // b1 ..
    std::vector<double> c;  // c1 .., empty for ARX
    double residual_variance = 0.0;
};
[[nodiscard]] auto arx(std::span<const double> u, std::span<const double> y, std::size_t na,
                       std::size_t nb, std::size_t delay = 1) -> Result<PolynomialModel>;
// Extended least squares, then Gauss-Newton on the prediction error. A local minimum.
[[nodiscard]] auto armax(std::span<const double> u, std::span<const double> y, std::size_t na,
                         std::size_t nb, std::size_t nc, std::size_t delay = 1)
    -> Result<PolynomialModel>;
struct SubspaceModel {
    StateSpace system;  // discrete, up to a change of coordinates
    std::vector<double> singular_values;  // a gap after `order` of them supports the order
};
// MOESP with past inputs and outputs as instruments. u and y: one row for each sample.
[[nodiscard]] auto subspace_identify(const RealMatrix& u, const RealMatrix& y, std::size_t order,
                                     std::size_t block_rows, double dt = 1.0)
    -> Result<SubspaceModel>;
// A rational function of the given degrees from frequency response samples (Levy's method with the
// reweighting of Sanathanan and Koerner).
[[nodiscard]] auto fit_frequency_response(std::span<const double> omegas,
                                          std::span<const Complex> values, std::size_t num_degree,
                                          std::size_t den_degree) -> Result<TransferFunction>;

}  // namespace nimblecas::design
