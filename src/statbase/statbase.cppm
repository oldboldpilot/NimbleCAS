// NimbleCAS numerics shared by the floating-point statistics modules: a dense real matrix, the
// few decompositions they need, sample summaries and the tail probabilities of the test
// distributions.
// @author Olumuyiwa Oluwasanmi
//
// Everything here is IEEE double arithmetic, not exact. A function returns a finite result or a
// MathError: domain_error for arguments outside its domain (including non-finite input and a
// matrix that is singular or not positive definite to working precision), overflow when a finite
// input has no finite result, not_converged when an iteration runs out.

export module nimblecas.statbase;

import std;
import nimblecas.core;

export namespace nimblecas {

// A dense rows x cols matrix of doubles, stored by rows.
class RealMatrix {
public:
    RealMatrix() = default;
    // A matrix of zeros.
    RealMatrix(std::size_t rows, std::size_t cols)
        : rows_(rows), cols_(cols), data_(rows * cols, 0.0) {}

    // domain_error for rows of unequal length or a non-finite entry.
    [[nodiscard]] static auto from_rows(const std::vector<std::vector<double>>& rows)
        -> Result<RealMatrix>;

    [[nodiscard]] auto rows() const noexcept -> std::size_t { return rows_; }
    [[nodiscard]] auto cols() const noexcept -> std::size_t { return cols_; }
    // Row i, and entry (i, j). The indices must be in range.
    [[nodiscard]] auto row(std::size_t i) const -> std::span<const double> {
        return std::span<const double>{data_}.subspan(i * cols_, cols_);
    }
    [[nodiscard]] auto row(std::size_t i) -> std::span<double> {
        return std::span<double>{data_}.subspan(i * cols_, cols_);
    }
    [[nodiscard]] auto at(std::size_t i, std::size_t j) const -> double { return row(i)[j]; }
    auto set(std::size_t i, std::size_t j, double value) -> void { row(i)[j] = value; }
    [[nodiscard]] auto column(std::size_t j) const -> std::vector<double>;
    [[nodiscard]] auto finite() const -> bool;

    [[nodiscard]] auto operator==(const RealMatrix&) const -> bool = default;

private:
    std::size_t rows_{};
    std::size_t cols_{};
    std::vector<double> data_;
};

[[nodiscard]] auto real_transpose(const RealMatrix& a) -> RealMatrix;
// a b; domain_error when the shapes do not match.
[[nodiscard]] auto real_product(const RealMatrix& a, const RealMatrix& b) -> Result<RealMatrix>;
// `x` with a leading column of ones: the intercept of a design matrix.
[[nodiscard]] auto with_intercept(const RealMatrix& x) -> RealMatrix;

struct LeastSquaresFit {
    std::vector<double> coefficients;
    RealMatrix unscaled_covariance;  // (X'X)^-1
    double residual_sum_squares{};
};
// Minimizes ||y - X b|| by Householder QR. domain_error when there are fewer rows than columns or
// a column is a linear combination of the ones before it (its part orthogonal to them is below
// 1e-10 of its length).
[[nodiscard]] auto householder_least_squares(const RealMatrix& x, std::span<const double> y)
    -> Result<LeastSquaresFit>;

// The lower-triangular L with L L' = a. `a` must be square, symmetric and positive definite.
[[nodiscard]] auto spd_cholesky(const RealMatrix& a) -> Result<RealMatrix>;
// The x with L L' x = b, for an L of spd_cholesky: for several b with one matrix.
[[nodiscard]] auto cholesky_solve(const RealMatrix& factor, std::span<const double> b)
    -> Result<std::vector<double>>;
[[nodiscard]] auto spd_solve(const RealMatrix& a, std::span<const double> b)
    -> Result<std::vector<double>>;
[[nodiscard]] auto spd_inverse(const RealMatrix& a) -> Result<RealMatrix>;
[[nodiscard]] auto spd_log_determinant(const RealMatrix& a) -> Result<double>;

struct SymmetricEigen {
    std::vector<double> values;  // decreasing
    RealMatrix vectors;          // column j belongs to values[j]; largest entry positive
};
// Eigen-decomposition of a symmetric matrix by cyclic Jacobi rotations.
[[nodiscard]] auto symmetric_eigen(const RealMatrix& a) -> Result<SymmetricEigen>;

// Neumaier summation. domain_error for an empty or non-finite sample (all of these).
[[nodiscard]] auto real_mean(std::span<const double> x) -> Result<double>;
// Sum of squared deviations from the mean divided by n - ddof; needs n > ddof. Exactly 0 for equal
// numbers.
[[nodiscard]] auto real_variance(std::span<const double> x, std::size_t ddof = 1)
    -> Result<double>;
[[nodiscard]] auto sample_median(std::span<const double> x) -> Result<double>;
// Ranks 1..n; tied values share the average of their ranks.
[[nodiscard]] auto average_ranks(std::span<const double> x) -> Result<std::vector<double>>;

// Upper and two-sided tail probabilities, computed directly so that small ones keep their
// relative accuracy.
[[nodiscard]] auto normal_two_sided(double z) -> Result<double>;                // P(|Z| >= |z|)
[[nodiscard]] auto student_t_two_sided(double t, double df) -> Result<double>;  // P(|T| >= |t|)
[[nodiscard]] auto chi_square_sf(double x, double df) -> Result<double>;        // P(X >= x)
[[nodiscard]] auto f_sf(double x, double df1, double df2) -> Result<double>;    // P(F >= x)

}  // namespace nimblecas
