// Dense linear systems and least-squares problems in double precision, with error estimates.
// @author Olumuyiwa Oluwasanmi
//
// Every function returns domain_error for shapes that do not match, an empty matrix and numbers that are not
// finite, and overflow when a result is too large for a double.

export module nimblecas.dense_solvers;

import std;
import nimblecas.core;
import nimblecas.port.linear_solver;
import nimblecas.statbase;

export namespace nimblecas {

// --- Square systems ----------------------------------------------------------------------------------------

struct DenseSolution {
    std::vector<double> x;
    double error = 0.0;  // an estimate of the largest error of an element of x, for exactly these a and b
    // An estimate of how much a relative change of the elements of a and b is amplified in the largest element of x
    // (Skeel). With data known to 6 digits and a condition of 1000, three digits of x mean something.
    double condition = 0.0;
};

// x with a x = b by one elimination with partial pivoting, without the refinement and the estimates of RealLu: for
// small systems that are solved very often. Conditions, errors and result as for ports::ILinearSolver::solve.
[[nodiscard]] auto solve_by_elimination(std::span<const double> a, std::span<const double> b) -> Result<ports::LinearSolution>;

// P a = L U with partial pivoting.
class RealLu {
public:
    // domain_error when a column has no pivot other than 0.
    [[nodiscard]] static auto factorize(RealMatrix a) -> Result<RealLu>;
    // Refined with residuals in twice the precision, so x is good to nearly all digits as long as the condition
    // is below about 1e14. domain_error when a is singular to working precision.
    [[nodiscard]] auto solve(std::span<const double> b) const -> Result<DenseSolution>;
    [[nodiscard]] auto solve_transposed(std::span<const double> b) const -> Result<DenseSolution>;
    [[nodiscard]] auto inverse() const -> Result<RealMatrix>;
    // The logarithm of |det a|, and the sign of det a.
    [[nodiscard]] auto log_determinant() const -> std::pair<double, int>;
    // An estimate of |a|_1 |a^-1|_1 from below, seldom less than a third of it (Hager, Higham).
    [[nodiscard]] auto condition() const -> double;

private:
    RealLu() = default;
    [[nodiscard]] auto substitute(std::span<const double> b) const -> std::vector<double>;
    [[nodiscard]] auto substitute_transposed(std::span<const double> b) const -> std::vector<double>;

    RealMatrix a_;
    RealMatrix transposed_;
    RealMatrix lu_;
    std::vector<std::size_t> order_;  // row i of L U is row order_[i] of a
    int sign_ = 1;
};

// How many eigenvalues are positive, negative and zero.
struct MatrixInertia {
    std::size_t positive = 0;
    std::size_t negative = 0;
    std::size_t zero = 0;
    auto operator==(const MatrixInertia&) const -> bool = default;
};

// P a P' = L D L' for a symmetric matrix that need not be definite, with blocks of order 1 and 2 in D (Bunch and
// Kaufman): half the work of LU.
class SymmetricFactors {
public:
    // domain_error unless a is symmetric, exactly.
    [[nodiscard]] static auto factorize(RealMatrix a) -> Result<SymmetricFactors>;
    // As RealLu::solve.
    [[nodiscard]] auto solve(std::span<const double> b) const -> Result<DenseSolution>;
    // By the law of Sylvester. An eigenvalue within rounding of 0 may be counted on any side.
    [[nodiscard]] auto inertia() const -> MatrixInertia;
    // The diagonal of a^-1, in about the time of the factorization. Not refined: its relative errors are those of the condition.
    [[nodiscard]] auto inverse_diagonal() const -> Result<std::vector<double>>;

private:
    SymmetricFactors() = default;
    [[nodiscard]] auto substitute(std::span<const double> b) const -> std::vector<double>;
    // x = L^-1 x for an x whose elements before `from`, the start of a block, are 0.
    auto forward(std::vector<double>& x, std::size_t from) const -> void;
    // part = D^-1 part for the block at k.
    auto divide(std::span<double> part, std::size_t k) const -> void;

    RealMatrix a_;
    RealMatrix factors_;  // the lower triangle: D in its blocks, L below them
    std::vector<std::size_t> order_;
    std::vector<std::size_t> blocks_;  // the sizes, 1 or 2
};

// L with L L' = l l' + x x', or l l' - x x' for `downdate`, in O(n^2) steps. domain_error unless l is lower
// triangular with a positive diagonal, and when the difference is not positive definite.
[[nodiscard]] auto cholesky_update(RealMatrix l, std::vector<double> x, bool downdate) -> Result<RealMatrix>;

// --- Least squares -----------------------------------------------------------------------------------------

struct LeastSquares {
    std::vector<double> x;
    double residual = 0.0;  // |a x - b|
    std::size_t rank = 0;
    // What decided the rank: the last pivot kept and the first one dropped, relative to the longest column. The
    // rank is safe when they are far apart. 0 for none.
    double smallest_kept = 0.0;
    double largest_dropped = 0.0;
};

// Of all x with the least |a x - b| the shortest, for a of any shape and rank. Pivots of the QR factorization below
// `tolerance` times the longest column count as 0; a tolerance of 0 stands for max(rows, columns) times the
// machine epsilon.
[[nodiscard]] auto minimum_norm_least_squares(const RealMatrix& a, std::span<const double> b, double tolerance)
    -> Result<LeastSquares>;

// Constraints that hold exactly: c x = d.
struct EqualityConstraints {
    RealMatrix c;
    std::vector<double> d;
};
// Of all x with c x = d and the least |a x - b| the shortest. domain_error when no x satisfies the constraints. The
// rank is that of c and of a on the solutions of c x = 0 together.
[[nodiscard]] auto equality_least_squares(const RealMatrix& a, std::span<const double> b,
                                          const EqualityConstraints& constraints) -> Result<LeastSquares>;

// lower <= x <= upper. Bounds may be infinite; an empty list means none.
struct Bounds {
    std::vector<double> lower;
    std::vector<double> upper;
};
struct BoundedLeastSquares {
    std::vector<double> x;
    double residual = 0.0;
    // a' (b - a x): 0 for an element of x between its bounds, at most 0 at a lower bound, at least 0 at an upper one, up
    // to rounding. These are the conditions for the minimum.
    std::vector<double> gradient;
    std::size_t iterations = 0;
};
// The least |a x - b| within bounds, by an active set (Lawson and Hanson; Stark and Parker). not_converged after
// 10 (columns + 10) changes of the set.
[[nodiscard]] auto bounded_least_squares(const RealMatrix& a, std::span<const double> b, const Bounds& bounds)
    -> Result<BoundedLeastSquares>;

}  // namespace nimblecas
