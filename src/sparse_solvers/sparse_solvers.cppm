// Sparse linear systems of discretized differential equations: assembly, a direct factorization,
// preconditioned Krylov methods and multigrid, geometric or algebraic.
// @author Olumuyiwa Oluwasanmi
//
// A matrix is a SparseRows of nimblecas.stationary. Every function here takes rows whose columns increase
// strictly, as assemble_rows makes them, with finite entries; a square matrix has one row for each column. The
// iterations of nimblecas.krylov do the work; this module adds what they need to converge fast.
//
// Errors:
//   domain_error      sizes that do not match, columns that are out of range or not increasing, an entry that is
//                     not finite, or an option outside its range
//   division_by_zero  a zero pivot: a singular matrix, or a zero diagonal where a method divides by it
//   not_converged     a direct solution with a large residual: the matrix is singular to rounding

export module nimblecas.sparse_solvers;

import std;
import nimblecas.core;
import nimblecas.krylov.iteration;
import nimblecas.stationary;

export namespace nimblecas {

// --- Assembly and products ---------------------------------------------------------

struct MatrixEntry {
    std::size_t row = 0;
    std::size_t column = 0;
    double value = 0.0;
};
// Entries at the same place are added.
[[nodiscard]] auto assemble_rows(std::size_t rows, std::size_t columns, std::span<const MatrixEntry> entries) -> Result<SparseRows>;
[[nodiscard]] auto apply_rows(const SparseRows& a, std::span<const double> x) -> Result<std::vector<double>>;
[[nodiscard]] auto transpose_rows(const SparseRows& a, std::size_t columns) -> Result<SparseRows>;
// a b, where b has b_columns columns.
[[nodiscard]] auto multiply_rows(const SparseRows& a, const SparseRows& b, std::size_t b_columns) -> Result<SparseRows>;
// alpha a + beta b, both with `columns` columns.
[[nodiscard]] auto add_rows(double alpha, const SparseRows& a, double beta, const SparseRows& b, std::size_t columns) -> Result<SparseRows>;
// A square matrix as the operator that the iterations of nimblecas.krylov take.
[[nodiscard]] auto as_matvec(SparseRows a) -> Result<MatVec>;

// --- Direct solution ------------------------------------------------------------------

// The reverse Cuthill-McKee order of the pattern of a + a^T: entry k is the row that comes k-th.
[[nodiscard]] auto bandwidth_order(const SparseRows& a) -> Result<std::vector<std::size_t>>;

// L U = P A Q by columns in the order Q of bandwidth_order, with threshold pivoting: the diagonal entry is
// kept while it is at least `threshold` times the largest candidate.
class SparseLu {
public:
    [[nodiscard]] static auto factorize(const SparseRows& a, double threshold = 0.1) -> Result<SparseLu>;
    [[nodiscard]] auto solve(std::span<const double> b) const -> Result<std::vector<double>>;
    [[nodiscard]] auto nonzeros() const -> std::size_t;  // of L and U

private:
    using Entries = std::vector<SparseRows::Entry>;  // `column` holds a row here
    std::vector<Entries> lower_;                     // by original rows, the unit diagonal left out
    std::vector<Entries> upper_;                     // by pivot positions, the diagonal last
    std::vector<std::size_t> pivot_row_;
    std::vector<std::size_t> column_;
};
// Factorizes, solves and refines once. The residual is at most 1e-10 (|A| |x| + |b|) in the maximum norm.
[[nodiscard]] auto solve_sparse(const SparseRows& a, std::span<const double> b) -> Result<std::vector<double>>;

// --- Preconditioners: operators r -> z that approximate z = A^-1 r -------------------------

[[nodiscard]] auto jacobi_preconditioner(const SparseRows& a) -> Result<MatVec>;
// Symmetric successive over-relaxation, 0 < omega < 2. Symmetric when a is.
[[nodiscard]] auto ssor_preconditioner(SparseRows a, double omega = 1.0) -> Result<MatVec>;
// The incomplete factorization on the pattern of a. Symmetric when a is.
[[nodiscard]] auto ilu0_preconditioner(SparseRows a) -> Result<MatVec>;

// Conjugate gradients for a and m symmetric and positive definite. As in nimblecas.krylov the residual is computed
// from x, and `converged` tells whether it is at most tolerance |b|; an indefinite matrix ends with converged false.
[[nodiscard]] auto preconditioned_cg(const SparseRows& a, std::span<const double> b, const MatVec& m, double tolerance = 1e-10,
                                     std::size_t max_iterations = 1000) -> Result<IterativeResult>;
// Preconditioned from the right, so the residual that is tested is that of a x = b.
[[nodiscard]] auto preconditioned_gmres(const SparseRows& a, std::span<const double> b, const MatVec& m, double tolerance = 1e-10,
                                        std::size_t max_iterations = 1000, std::size_t restart = 30) -> Result<IterativeResult>;
[[nodiscard]] auto preconditioned_bicgstab(const SparseRows& a, std::span<const double> b, const MatVec& m, double tolerance = 1e-10,
                                           std::size_t max_iterations = 1000) -> Result<IterativeResult>;

// --- Multigrid --------------------------------------------------------------------------------

// The values on a fine level from those on the next coarser one.
struct Prolongation {
    SparseRows rows;
    std::size_t columns = 0;
};
struct MultigridOptions {
    std::size_t before = 1;       // forward Gauss-Seidel sweeps before the correction, 1 to 10
    std::size_t after = 1;        // backward sweeps after it
    std::size_t recursion = 1;    // 1 for V cycles, 2 for W cycles
    double strength = 0.08;       // algebraic: a_ij couples when a_ij^2 > strength^2 |a_ii a_jj|
    std::size_t coarsest = 100;   // algebraic: a level this small is solved directly
};
// Coarse matrices are P^T A P, and the coarsest is factorized. For a symmetric positive definite matrix and
// before == after a cycle is a symmetric positive definite preconditioner.
class Multigrid {
public:
    // Geometric: prolongations from the finest level down.
    [[nodiscard]] static auto make(SparseRows a, std::vector<Prolongation> prolongations, const MultigridOptions& options = {}) -> Result<Multigrid>;
    // Algebraic, by smoothed aggregation with constants as the near kernel: for scalar equations of second order.
    [[nodiscard]] static auto algebraic(SparseRows a, const MultigridOptions& options = {}) -> Result<Multigrid>;
    [[nodiscard]] auto levels() const -> std::size_t { return levels_.size() + 1; }
    // The entries of all level matrices over those of the finest.
    [[nodiscard]] auto operator_complexity() const -> double { return complexity_; }
    // One cycle from zero. domain_error when the size is wrong.
    [[nodiscard]] auto cycle(std::span<const double> b) const -> Result<std::vector<double>>;
    [[nodiscard]] auto preconditioner() const -> MatVec;

private:
    struct Level {
        SparseRows matrix;
        std::vector<double> diagonal;
        SparseRows prolongation;
        SparseRows restriction;
    };
    auto descend(std::size_t level, std::span<const double> b, std::span<double> x) const -> void;
    std::vector<Level> levels_;
    SparseLu coarsest_;
    MultigridOptions options_;
    std::size_t size_ = 0;
    double complexity_ = 1.0;
};
// Cycles until the residual is at most tolerance |b|, or for max_cycles cycles at most. The result's
// converged flag says whether the residual met the tolerance.
[[nodiscard]] auto solve_multigrid(const SparseRows& a, const Multigrid& multigrid, std::span<const double> b, double tolerance = 1e-10,
                                   std::size_t max_cycles = 100) -> Result<IterativeResult>;

}  // namespace nimblecas
