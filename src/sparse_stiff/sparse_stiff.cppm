// Large stiff systems of ordinary differential equations whose Jacobian has few nonzero elements.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.sparse_stiff;

import std;
import nimblecas.core;
import nimblecas.odesolve;
import nimblecas.sparse_newton;
import nimblecas.stationary;

export namespace nimblecas {

struct SparseStiffOptions {
    // The local error of component i is held near absolute + relative * |y_i|, in the mean over the components.
    double relative = 1e-6;
    double absolute = 1e-9;  // positive
    double initial_step = 0.0;  // 0: chosen
    double max_step = 0.0;      // 0: no limit
    std::size_t max_steps = 100'000;  // attempted ones
    // df/dy with the pattern given or less, else differences.
    std::function<Result<SparseRows>(double t, std::span<const double> y)> jacobian = {};
    // M for M y' = f(t, y): square, constant, and possibly singular. The columns of a row ascend. No rows stand for the unit matrix.
    SparseRows mass = {};
};
struct SparseStiffSolution {
    std::vector<std::vector<double>> states;  // at each time asked for
    OdeStatistics statistics;
};
// y' = f(t, y) from (times.front(), y0) to the last of the times, which ascend or descend: the states at all of them. By
// a singly diagonally implicit Runge-Kutta method of order 4 with an embedded one of order 3 (Kennedy and Carpenter,
// ARK4(3)6L[2]SA), L-stable. A step ends at each of the times, so many of them cost steps. Each step solves sparse systems with one matrix, which is
// kept as long as it serves. With a singular mass matrix some of the equations have no derivative (a differential-algebraic
// system). They must determine the rest of y once the other part is given (index 1), and y0 must satisfy them:
// domain_error when it is further from that than the tolerances. domain_error too for times that are not in order, sizes that do not match, numbers that are not
// finite, and an f that has no value at the start; not_converged for a step below rounding or too many steps.
[[nodiscard]] auto solve_sparse_stiff(const OdeRhs& f, std::span<const double> times, std::span<const double> y0,
                                      const SparsityPattern& pattern, const SparseStiffOptions& options) -> Result<SparseStiffSolution>;

}  // namespace nimblecas
