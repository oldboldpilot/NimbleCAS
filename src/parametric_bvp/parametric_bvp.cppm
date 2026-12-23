// Boundary value problems with unknown parameters, among them eigenvalues, and with conditions at inner points.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.parametric_bvp;

import std;
import nimblecas.core;
import nimblecas.odesolve;

export namespace nimblecas {

// residual = 0 at a solution. `states` holds y at the points of the problem, a row for each; the residual has as many
// elements as y and the parameters together.
using MultipointResidual = std::function<Result<void>(
    std::span<const double> states, std::span<const double> parameters, std::span<double> residual)>;

struct ParametricBvp {
    ParametricRhs rhs;             // y' = f(t, y, parameters)
    MultipointResidual conditions;
    std::vector<double> points;    // at least two, ascending: the ends, and between them where conditions refer to y or f jumps;
                                   // f is not evaluated at the inner ones, only beside them
    BvpGuess guess;                // of y at any t between the ends; its size is the size of the system
    std::vector<double> parameters;  // a guess of each, may be empty
};

class ParametricBvpSolution {
public:
    [[nodiscard]] auto parameters() const -> std::span<const double> { return parameters_; }
    // How much each parameter, and any element of y at a mesh point, changed when the tolerance was made 16 times smaller. The
    // solution is the one with the smaller tolerance, so these are cautious estimates of its errors.
    [[nodiscard]] auto parameter_errors() const -> std::span<const double> { return parameter_errors_; }
    [[nodiscard]] auto error() const -> double { return error_; }
    // y at t; domain_error outside the interval. y is continuous at the inner points.
    [[nodiscard]] auto at(double t) const -> Result<std::vector<double>>;

private:
    friend auto solve_parametric_bvp(const ParametricBvp& problem, const BvpOptions& options) -> Result<ParametricBvpSolution>;
    ParametricBvpSolution(std::vector<double> points, std::size_t dimension, BvpSolution pieces)
        : points_(std::move(points)), dimension_(dimension), pieces_(std::move(pieces)) {}

    std::vector<double> points_;
    std::size_t dimension_;
    BvpSolution pieces_;  // on [0, 1]: y on each interval between two points, then the parameters
    std::vector<double> parameters_;
    std::vector<double> parameter_errors_;
    double error_ = 0.0;
};

// By collocation (solve_bvp_collocation). A solution depends on the guess: an eigenvalue problem has one for every
// eigenvalue, and needs a condition that fixes the size of y. domain_error for points that do not ascend, numbers that are not
// finite and an empty system; not_converged as there, and where the two tolerances give solutions that differ by more than
// 1000 * tolerance * (1 + largest |y| or |parameter|).
[[nodiscard]] auto solve_parametric_bvp(const ParametricBvp& problem, const BvpOptions& options) -> Result<ParametricBvpSolution>;

}  // namespace nimblecas
