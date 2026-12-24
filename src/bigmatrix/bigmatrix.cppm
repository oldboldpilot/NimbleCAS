// NimbleCAS big-backed dense matrix over BigRational (exact determinant, no overflow).
// @author Olumuyiwa Oluwasanmi
//
// This is the unbounded, overflow-free counterpart to nimblecas.matrix. That module holds
// its entries as the int64 Rational, so a determinant whose intermediate products or final
// value exceed int64 surfaces as MathError::overflow (Rule 32). BigMatrix removes that
// ceiling entirely: entries are BigRational (an arbitrary-precision BigInt fraction), so a
// determinant is the exact element of Q it mathematically is — no rounding, no overflow, no
// ceiling on dimension or magnitude. The cost is heap-allocating BigInt arithmetic on every
// entry operation, which makes this the slow-but-exact tier; values that comfortably fit
// int64 belong in nimblecas.matrix.
//
// HONESTY: exact and UNBOUNDED over Q. Where Matrix::determinant of diag(10^10, 10^10,
// 10^10) overflows int64 (the answer 10^30 dwarfs the ~9.2e18 int64 ceiling), this returns
// the exact 10^30. The trade-off is speed: BigInt limbs on the heap are far slower than a
// register-width int64 multiply.
//
// The headline determinant uses the FRACTION-FREE BAREISS algorithm: integer-preserving
// Gaussian elimination that divides each updated entry by the *previous* pivot with EXACT
// division. On integer inputs every intermediate stays an integer (no fraction ever
// appears); over Q it is still exact and keeps intermediate magnitudes far smaller than the
// fraction explosion of naive Gaussian elimination. Because BigRational is a field, that
// division is always exact and only the by-zero case could fail — and the divisor is always
// a prior nonzero pivot (or the seed 1), so it never does.
//
// Storage is dense row-major: entry (i, j) lives at data_[i * cols_ + j].

module;
#include <cassert>  // assert is a macro, which import std does not have

export module nimblecas.bigmatrix;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.matrix;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// BigMatrix — a dense rows_ x cols_ grid of exact BigRational entries.
// ---------------------------------------------------------------------------
// The default-constructed matrix is the empty 0x0 matrix (a valid, if degenerate, value:
// its determinant is the empty product 1). Every fallible operation returns Result; the
// only infallible observers are the accessors below.
class BigMatrix {
public:
    BigMatrix() = default;  // the empty 0x0 matrix

    // Build from a list of rows. Every row must have the same length, otherwise the matrix
    // is ragged and construction fails with domain_error. Unlike the empty-tolerant int64
    // Matrix, an empty row list is also rejected with domain_error (a 0x0 BigMatrix is still
    // reachable via the default constructor or identity(0)/zero(0, 0)).
    [[nodiscard]] static auto from_rows(std::vector<std::vector<BigRational>> rows)
        -> Result<BigMatrix>;

    // The n x n identity (1 on the diagonal, 0 elsewhere). identity(0) is the 0x0 matrix.
    [[nodiscard]] static auto identity(std::size_t n) -> BigMatrix;

    // The rows x cols all-zero matrix.
    [[nodiscard]] static auto zero(std::size_t rows, std::size_t cols) -> BigMatrix;

    // PROMOTE an int64-Rational Matrix into the unbounded tier, mapping each entry
    // a.at(i, j) to BigRational::make(from_i64(num), from_i64(den)). A Rational is always
    // canonical (den >= 1), so the promotion never fails; the Result surface is uniform.
    [[nodiscard]] static auto from_matrix(const Matrix& a) -> Result<BigMatrix>;

    [[nodiscard]] constexpr auto rows() const noexcept -> std::size_t { return rows_; }
    [[nodiscard]] constexpr auto cols() const noexcept -> std::size_t { return cols_; }
    [[nodiscard]] constexpr auto is_square() const noexcept -> bool { return rows_ == cols_; }

    // Entry (i, j). Asserted in-range: callers hold indices below rows()/cols().
    [[nodiscard]] constexpr auto at(std::size_t i, std::size_t j) const -> const BigRational& {
        assert(i < rows_ && j < cols_ && "BigMatrix::at out of range");
        return data_[i * cols_ + j];
    }

    [[nodiscard]] constexpr auto operator==(const BigMatrix& o) const noexcept -> bool {
        return rows_ == o.rows_ && cols_ == o.cols_ && data_ == o.data_;
    }
    [[nodiscard]] constexpr auto is_equal(const BigMatrix& o) const noexcept -> bool { return *this == o; }

    // --- arithmetic (all Result; dimension errors propagate as domain_error) ---
    // BigRational add/subtract/multiply/negate cannot overflow, so these never fail on the
    // arithmetic itself — only a dimension violation surfaces (as domain_error).

    // Entrywise sum / difference; dimensions must match, else domain_error.
    [[nodiscard]] auto add(const BigMatrix& o) const -> Result<BigMatrix>;
    [[nodiscard]] auto subtract(const BigMatrix& o) const -> Result<BigMatrix>;

    // Multiply every entry by a scalar. Never fails, but returns Result for a uniform surface.
    [[nodiscard]] auto scale(const BigRational& s) const -> Result<BigMatrix>;

    // Matrix product (this is m x k, o is k x n). Fails with domain_error when the inner
    // dimensions disagree (cols() != o.rows()).
    [[nodiscard]] auto multiply(const BigMatrix& o) const -> Result<BigMatrix>;

    // The cols_ x rows_ transpose. Never fails, but returns Result for a uniform surface.
    [[nodiscard]] auto transpose() const -> Result<BigMatrix>;

    // --- determinant (the headline) ---

    // The exact determinant via the fraction-free Bareiss algorithm (see the module note).
    // Requires a square matrix (domain_error otherwise); the 0x0 determinant is 1. A zero
    // pivot is resolved by a row swap (tracking the sign); a fully-zero column below the
    // pivot means the matrix is singular and the determinant is 0. Exact and unbounded: it
    // NEVER overflows, in contrast to the int64 Matrix::determinant.
    [[nodiscard]] auto determinant() const -> Result<BigRational>;

    // --- solve / rank ---

    // Solve A·X = B for X, where A is *this (square, invertible) and B has the same number
    // of rows as A (B may carry several right-hand-side columns). Uses Gauss-Jordan
    // elimination over the exact BigRational field, selecting the FIRST row with a nonzero
    // pivot entry — exact arithmetic needs no numerical pivoting. Fails with domain_error
    // when A is not square or the row counts disagree, and with division_by_zero when A is
    // singular (a pivot column with no nonzero entry). Exact and unbounded: unlike the
    // int64 Matrix::solve it NEVER overflows, and it never returns a plausible-wrong
    // solution.
    [[nodiscard]] auto solve(const BigMatrix& b) const -> Result<BigMatrix>;

    // The exact rank (number of linearly independent rows) via Gaussian row reduction to
    // echelon form over BigRational, counting the nonzero pivot rows. Infallible: bignum
    // arithmetic cannot overflow, so the rank is always well-defined and returned directly.
    [[nodiscard]] auto rank() const -> std::int64_t;

    [[nodiscard]] auto to_string() const -> std::string;

private:
    constexpr BigMatrix(std::size_t rows, std::size_t cols, std::vector<BigRational> data)
        : rows_(rows), cols_(cols), data_(std::move(data)) {}

    std::size_t rows_{0};
    std::size_t cols_{0};
    std::vector<BigRational> data_;  // row-major, size rows_ * cols_
};

}  // namespace nimblecas
