// Low-thrust transfers: Petropoulos's Q-law feedback between classical elements, and a direct
// method, minimum-energy control by Radau collocation (the nodes and differentiation matrices of
// nimblecas.collocation).
// @author Olumuyiwa Oluwasanmi
//
// Q-law is a feedback law, not an optimum: it reaches a target or fails. The collocation result is
// a local solution of the discretised problem; its error against the continuous one is not
// estimated beyond the defect reported.
//
// Errors:
//   domain_error     bad input, or elements where the law is singular
//   not_converged    the target was not reached, or the iteration did not settle
//   overflow         a result is not finite

export module nimblecas.low_thrust;

import std;
import nimblecas.core;
export import nimblecas.astrodynamics;

export namespace nimblecas::astro {

// The elements to reach; those left empty are free. a > 0, 0 <= e < 1, angles in radians. A target
// raan or argp needs an orbit inclined, and a target argp one eccentric, all the way.
struct ElementTargets {
    std::optional<double> a;
    std::optional<double> e;
    std::optional<double> i;
    std::optional<double> raan;
    std::optional<double> argp;
};

struct QLawOptions {
    double tolerance = 1e-3;  // reached when |a - target| / target and the other errors are below it
    double max_time = 0.0;    // required: the transfer fails beyond it
    std::array<double, 5> weights{1.0, 1.0, 1.0, 1.0, 1.0};  // of a, e, i, raan, argp
    std::size_t max_steps = 20'000;
};

// The unit thrust of the law in radial, transverse and normal components. Each element's largest
// rate over the orbit is taken from 360 true anomalies. domain_error at the target itself.
[[nodiscard]] auto q_law_direction(const State& state, const ElementTargets& targets, double mu,
                                   const std::array<double, 5>& weights = {1.0, 1.0, 1.0, 1.0, 1.0})
    -> Result<Vec3>;

struct LowThrustArrival {
    State state;
    ClassicalElements elements;
    double time = 0.0;
    double delta_v = 0.0;  // acceleration times time
};

// Constant thrust acceleration steered by the law until every targeted element is within
// tolerance.
[[nodiscard]] auto q_law_transfer(const State& start, const ElementTargets& targets, double acceleration,
                                  double mu, const QLawOptions& options) -> Result<LowThrustArrival>;

// dx/dt = f(t, x, u).
using ControlDynamics = std::function<Result<void>(double t, std::span<const double> x, std::span<const double> u,
                                                   std::span<double> dxdt)>;

struct TranscriptionOptions {
    std::size_t segments = 4;  // 1 to 40
    std::size_t degree = 5;    // Radau points in each, 2 to 12
    std::size_t iterations = 60;  // at most 10000
    double tolerance = 1e-9;  // of the defects and of the optimality condition
};

struct ControlSolution {
    std::vector<double> times;                  // of the collocation points, then the end
    std::vector<std::vector<double>> states;    // one for each time
    std::vector<std::vector<double>> controls;  // one for each collocation point
    double cost = 0.0;                          // half the integral of |u|^2
    double defect = 0.0;                        // the largest violation of a collocation equation
    std::size_t iterations = 0;
};

// The control of least (1/2) integral |u|^2 dt that takes x0 to x1 in the time `duration`, with no
// bounds on u or x. `guess` gives the states at a time in [0, duration]; empty for a straight line.
// Sequential quadratic steps with the constraint curvature left out. At most 2000 unknowns.
[[nodiscard]] auto minimum_energy_control(const ControlDynamics& f, std::span<const double> x0,
                                          std::span<const double> x1, double duration, std::size_t controls,
                                          const TranscriptionOptions& options = {},
                                          const std::function<std::vector<double>(double)>& guess = {})
    -> Result<ControlSolution>;

}  // namespace nimblecas::astro
