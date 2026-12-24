// What the iterative solvers of nimblecas.krylov and nimblecas.sparse_solvers take and give.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.krylov.iteration;

import std;

export namespace nimblecas {

// --- NUMERICAL: a matrix-free operator y <- A x over doubles ------------------
// The iterative solvers never see the matrix, only its action. Build one from a dense
// buffer with dense_matvec, or supply any std::function (e.g. a sparse/stencil apply).
using MatVec = std::function<void(std::span<const double> x, std::span<double> y)>;

// --- NUMERICAL: outcome of an iterative double solver -------------------------
// residual is the TRUE ||b - A x||_2 recomputed at return (not merely the recursive
// estimate). converged == (residual <= tol * ||b||); false simply means "ran out of
// iterations / stalled", which is a legitimate outcome, not an error.
struct IterativeResult {
    std::vector<double> x;
    std::size_t iterations{0};
    double residual{0.0};
    bool converged{false};
};

}  // namespace nimblecas
