// The port for systems of linear equations with a dense matrix.
// @author Olumuyiwa Oluwasanmi
//
// Modules that need x with a x = b import this, not a solver, and get one from service<ILinearSolver>(). The
// implementation of the library is nimblecas.dense_solvers; a program can register another one under the same key.

export module nimblecas.port.linear_solver;

import std;
import nimblecas.core;
import nimblecas.plugin;

export namespace nimblecas::ports {

struct LinearSolution {
    std::vector<double> x;
    // The smallest pivot, each relative to the largest entry of its row of a. Around n times the machine epsilon
    // or below, a is singular as far as double precision can tell, and x means nothing. The reverse does not hold: a
    // singular matrix that is also close to losing a second rank can pass.
    double smallest_pivot = 0.0;

    // x, or domain_error when a is singular in that sense.
    [[nodiscard]] constexpr auto unless_singular() const -> Result<std::vector<double>> {
        const double rounding = 8.0 * static_cast<double>(x.size()) * std::numeric_limits<double>::epsilon();
        return smallest_pivot > rounding ? Result<std::vector<double>>{x} : make_error<std::vector<double>>(MathError::domain_error);
    }
};

class ILinearSolver : public IPlugin {
public:
    static constexpr std::string_view kKey = "nimblecas.service.linear_solver";
    static constexpr std::string_view kLibrary = "nimblecas_linear_solver_plugin";

    // x with a x = b for a square matrix a, row by row: a.size() is the square of b.size(). The result is that of a
    // matrix which differs from a by rounding. domain_error for other sizes, no equations, entries that are not
    // finite, and a pivot of exactly 0; overflow when x does not fit into doubles.
    [[nodiscard]] virtual auto solve(std::span<const double> a, std::span<const double> b) const
        -> Result<LinearSolution> = 0;
};

}  // namespace nimblecas::ports
