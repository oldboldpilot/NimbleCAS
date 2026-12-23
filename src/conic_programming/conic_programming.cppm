// Linear objectives over linear, norm and matrix inequalities: linear, second-order cone and semidefinite programs.
// @author Olumuyiwa Oluwasanmi
//
// A result is optimal only with a feasible point and a dual point whose objectives agree, infeasible only with a
// certificate, unbounded only with a ray and a feasible point; everything else is not_converged. All of this holds to
// a tolerance. Where no point lies inside all inequalities, an optimum may move by far more than the violation.

export module nimblecas.conic_programming;

import std;
import nimblecas.core;
import nimblecas.statbase;

export namespace nimblecas {

// |a x + b| <= c . x + d in the Euclidean norm. An empty c means 0.
struct NormConstraint {
    RealMatrix a;
    std::vector<double> b;
    std::vector<double> c;
    double d = 0.0;
};
// constant + x_0 coefficients[0] + x_1 coefficients[1] + ... is positive semidefinite. All matrices symmetric, exactly.
struct MatrixInequality {
    RealMatrix constant;
    std::vector<RealMatrix> coefficients;
};
// Minimize objective . x subject to g x <= bound, e x = value and the other constraints. The unknowns may have any
// sign. An empty matrix or list means no such constraints.
struct ConicProgram {
    std::vector<double> objective;
    RealMatrix g;
    std::vector<double> bound;
    RealMatrix e;
    std::vector<double> value;
    std::vector<NormConstraint> norms;
    std::vector<MatrixInequality> matrices;
};

enum class ConicStatus : std::uint8_t { optimal, infeasible, unbounded };

// With z, y, (t_k, u_k) and Z_k for the multipliers below, the dual objective is
// -bound . z - value . y - sum (d_k t_k + b_k . u_k) - sum trace(constant_k Z_k), and the objective minus it is the gap.
struct ConicSolution {
    ConicStatus status = ConicStatus::optimal;
    std::vector<double> x;   // empty unless optimal
    double objective = 0.0;  // 0 unless optimal
    // For an infeasible program they are a certificate: the combination of the constraints with these weights reads
    // 0 <= -1. Empty for an unbounded one.
    std::vector<double> inequality_multipliers;  // not negative
    std::vector<double> equality_multipliers;
    std::vector<std::vector<double>> norm_multipliers;  // t_k first, then u_k; |u_k| <= t_k
    std::vector<RealMatrix> matrix_multipliers;         // positive semidefinite
    // For an unbounded program a direction with objective . ray = -1 that no constraint ends. Empty otherwise.
    std::vector<double> ray;
    double gap = 0.0;             // |objective - dual objective|
    double violation = 0.0;       // the largest by which x, or the ray, misses a constraint
    double dual_violation = 0.0;  // the largest element of the derivative of the Lagrangian; of its part without the objective when infeasible
    std::size_t iterations = 0;
};

struct ConicOptions {
    // Of the violation of each constraint relative to its terms, of the gap relative to the terms of the objective. Most
    // results are far better, but where the optimum is flat x has only half as many digits as the objective.
    double tolerance = 1e-8;
    std::size_t max_iterations = 100;
};
// The largest number of multiplications of one iteration that is accepted. With n unknowns, p equations, m numbers in
// all inequalities and matrices of orders k they are about n (n + p) (m + p) and (n + 20) times the sum of k^3.
inline constexpr double kMaxConicWork = 1e9;

// An interior-point method on the homogeneous self-dual embedding with the scaling of Nesterov and Todd.
// domain_error for shapes that do not match, a matrix that is not symmetric, numbers that are not finite and a
// program without unknowns; not_implemented above kMaxConicWork; not_converged when neither an optimum nor a
// certificate is found, which happens for programs whose optimum exists only as a limit.
[[nodiscard]] auto solve_conic(const ConicProgram& program, const ConicOptions& options = {}) -> Result<ConicSolution>;

// Minimize trace(cost X) over the positive semidefinite X with trace(constraints[i] X) = values[i].
struct TraceProgram {
    RealMatrix cost;
    std::vector<RealMatrix> constraints;
    std::vector<double> values;
};
struct TraceSolution {
    ConicStatus status = ConicStatus::optimal;
    RealMatrix x;  // empty unless optimal
    double objective = 0.0;
    std::vector<double> multipliers;  // y: cost - sum y_i constraints[i] is positive semidefinite, values . y the dual objective
    double gap = 0.0;
    double violation = 0.0;  // the largest |trace(constraints[i] x) - values[i]|
    std::size_t iterations = 0;
};
// The same method on the dual program. Errors as for solve_conic.
[[nodiscard]] auto minimize_trace(const TraceProgram& program, const ConicOptions& options = {}) -> Result<TraceSolution>;

}  // namespace nimblecas
