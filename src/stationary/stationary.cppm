// Classical stationary iterations for a linear system A x = b.
// @author Olumuyiwa Oluwasanmi
//
// They converge slowly, if at all. Their use is as smoothers, as preconditioners and for teaching;
// for solving prefer nimblecas.krylov or a factorization.

export module nimblecas.stationary;

import std;
import nimblecas.core;

export namespace nimblecas {

// A square sparse matrix by rows. Entries of one row with the same column add up.
struct SparseRows {
    struct Entry {
        std::size_t column;
        double value;
    };
    std::vector<std::vector<Entry>> rows;
};

// The values on a fine level from those on the next coarser one.
struct Prolongation {
    SparseRows rows;
    std::size_t columns = 0;
};

struct StationaryOptions {
    double tolerance = 1e-10;  // stop when ||b - A x|| <= tolerance ||b||, in the maximum norm
    std::size_t max_iterations = 10'000;
    std::vector<double> start = {};  // empty: zero
};

struct StationaryResult {
    std::vector<double> x;
    std::size_t iterations;
    double residual;  // ||b - A x|| in the maximum norm, computed from x
};

// Each returns domain_error when the sizes do not match, an entry is out of range or not finite,
// or the tolerance is negative or NaN; division_by_zero for a zero on the diagonal; not_converged
// when the tolerance is not met, or the iteration grows beyond double precision.

// x_i = (b_i - sum over j != i of a_ij x_j) / a_ii, all from the previous x. With 0 < weight <= 1
// the step is damped by it.
[[nodiscard]] auto jacobi_iteration(const SparseRows& a, std::span<const double> b,
                                    const StationaryOptions& options = {}, double weight = 1.0)
    -> Result<StationaryResult>;

// The same with each new x_i used at once.
[[nodiscard]] auto gauss_seidel(const SparseRows& a, std::span<const double> b,
                                const StationaryOptions& options = {}) -> Result<StationaryResult>;

// Successive over-relaxation: each Gauss-Seidel step is multiplied by omega. domain_error unless
// 0 < omega < 2, outside of which it cannot converge (Kahan).
[[nodiscard]] auto sor(const SparseRows& a, std::span<const double> b, double omega,
                       const StationaryOptions& options = {}) -> Result<StationaryResult>;

// Symmetric SOR: a forward sweep and then a backward one.
[[nodiscard]] auto ssor(const SparseRows& a, std::span<const double> b, double omega,
                        const StationaryOptions& options = {}) -> Result<StationaryResult>;

// The best omega for a consistently ordered matrix whose Jacobi iteration has the spectral radius
// rho: 2 / (1 + sqrt(1 - rho^2)) (Young). domain_error unless 0 <= rho < 1.
[[nodiscard]] auto optimal_sor_weight(double rho) -> Result<double>;

}  // namespace nimblecas
