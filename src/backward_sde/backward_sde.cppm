// Backward stochastic differential equations in one dimension: closed forms, the link with semilinear parabolic
// equations, a scheme on a grid and least-squares Monte Carlo.
// @author Olumuyiwa Oluwasanmi
//
//     dX = drift dt + noise dW,  X_0 = x0,      - dY = driver(t, X, Y, Z) dt - Z dW,  Y_T = terminal(X_T).
//
// The unknowns are Y and Z. When u solves u_t + drift u_x + noise^2 u_xx / 2 + driver(t, x, u, noise u_x) = 0 with
// u(T, x) = terminal(x), then Y = u(t, X) and Z = noise u_x(t, X). Existence, uniqueness and integrability are the
// caller's: they hold for Lipschitz drivers, and for quadratic ones with a bounded terminal value.

export module nimblecas.backward_sde;

import std;
import nimblecas.core;
import nimblecas.rng;
import nimblecas.symbolic;

export namespace nimblecas {

// --- Symbolic ----------------------------------------------------------------------------------

// The names of the time, of X, of Y and of Z in the expressions.
struct BackwardNames {
    std::string time = "t";
    std::string state = "x";
    std::string value = "y";
    std::string control = "z";
};
struct BackwardEquation {
    Expr drift;   // in the time and the state
    Expr noise;
    Expr driver;  // in all four
    BackwardNames names{};
};
// The left side of the equation for u above: 0 for a solution. domain_error for names that are empty or equal.
[[nodiscard]] auto semilinear_residual(const BackwardEquation& equation, const Expr& u) -> Result<Expr>;
// Z = noise u_x.
[[nodiscard]] auto backward_control(const BackwardEquation& equation, const Expr& u) -> Result<Expr>;

// drift and noise constant, driver = a y + b z + source(x), with a, b free of the names. The source and the terminal value
// are sums of terms c x^n exp(k x); so the case of a geometric Brownian motion is reached with x = ln X.
struct LinearBackward {
    Expr drift;
    Expr noise;
    Expr a;
    Expr b;
    Expr source;
    Expr terminal;
    Expr horizon;  // T
    BackwardNames names{};
};
// u(t, x) = the mean of exp(a (T - t)) terminal(X_T) + the integral of exp(a (s - t)) source(X_s) ds with the drift
// drift + b noise. domain_error for a source or a terminal value of another form, or a constant that depends on the time
// or the state. A rate of growth in the time that is not proved to be 0 is taken to be different from 0.
[[nodiscard]] auto solve_linear_backward(const LinearBackward& equation) -> Result<Expr>;
// driver = gamma z^2 / 2, whose solution is u = ln(E exp(gamma terminal(X_T))) / gamma: minus the entropic risk measure
// for gamma < 0. `a`, `b` and `source` must be 0. domain_error unless exp(gamma terminal) is a sum of such terms, as it
// is for a linear terminal value; undefined_value for gamma = 0.
[[nodiscard]] auto solve_quadratic_backward(const LinearBackward& equation, const Expr& gamma) -> Result<Expr>;

// --- Numerical ---------------------------------------------------------------------------------

struct BackwardProblem {
    std::function<double(double t, double x)> drift;
    std::function<double(double t, double x)> noise;
    std::function<double(double t, double x, double y, double z)> driver;
    std::function<double(double x)> terminal;
    double start = 0.0;
    double horizon = 1.0;
};

struct BackwardValue {
    double value;    // Y_0
    double control;  // Z_0
    double value_error;    // estimates from the runs that were combined, not bounds
    double control_error;
};
struct BackwardGrid {
    std::size_t steps = 16;     // 1 .. 10000
    std::size_t points = 201;   // 5 .. 100000
    double width = 8.0;         // of the grid, in deviations of X_T by the noise at the start; 1 .. 100
};
// The explicit Euler scheme in the time, with the conditional means by the rule of Gauss and Hermite with 8 points and
// cubic interpolation on a grid of x around the start. Runs with a half and a quarter of the step, twice the points and a wider grid give the
// extrapolated value and the error estimates. Outside the grid the solution is continued by a line.
// domain_error for a horizon that is not positive, an option out of range or an empty function; undefined_value when a
// function or the solution is not finite; not_implemented for steps * points above 10^7.
[[nodiscard]] auto solve_backward_grid(const BackwardProblem& problem, const BackwardGrid& grid) -> Result<BackwardValue>;

struct BackwardSample {
    double value;
    double control;
    double value_error;    // the standard errors, from the spread of the batches
    double control_error;
};
struct BackwardRegression {
    std::size_t paths = 2048;  // in each batch, 50 .. 10^6
    std::size_t batches = 16;  // 2 .. 1000
    std::size_t steps = 20;    // 1 .. 1000
    std::size_t degree = 3;    // of the regression polynomials, 0 .. 10
};
// Least-squares Monte Carlo (Gobet, Lemor and Warin): Euler paths, and the conditional means by regression on polynomials
// in X. The standard errors measure the noise of the simulation only: the bias of the time step, of order 1 / steps, and
// of the regression is not in them. The errors are those of the grid; not_implemented for paths * steps * batches above 10^8.
[[nodiscard]] auto solve_backward_regression(const BackwardProblem& problem, const BackwardRegression& options, Rng& rng) -> Result<BackwardSample>;

}  // namespace nimblecas
