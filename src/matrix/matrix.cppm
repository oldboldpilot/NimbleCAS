// NimbleCAS dense matrices over the rationals, Q^{m x n} (ROADMAP 7.2).
// @author Olumuyiwa Oluwasanmi
//
// Linear algebra done *exactly*. Entries are Rational (a reduced int64 fraction), so
// determinants, solutions of linear systems, and inverses are computed with no rounding
// error at all — a 3x3 determinant is the integer/fraction it mathematically is, not a
// double that happens to be close. Elimination is performed over the field Q, which is
// why plain Gaussian / Gauss-Jordan elimination suffices (no fraction-free Bareiss step
// is needed to stay in a ring — Rational already reduces every intermediate).
//
// Following the rest of the engine, arithmetic is overflow-checked (Rule 32): every
// entry operation flows through Rational's checked add/subtract/multiply/divide, so an
// int64 numerator or denominator that would overflow surfaces as MathError::overflow
// rather than silently wrapping. Dimension violations surface as MathError::domain_error,
// and a singular system (no inverse / no unique solution) surfaces as domain_error too.
//
// Storage is dense row-major: entry (i, j) lives at data_[i * cols_ + j].

module;
#include <cassert>  // assert macro (unavailable via `import std`); active when !NDEBUG

export module nimblecas.matrix;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Matrix — a dense rows_ x cols_ grid of exact Rational entries.
// ---------------------------------------------------------------------------
// The default-constructed matrix is the empty 0x0 matrix (a valid, if degenerate,
// value: its determinant is the empty product 1). Every fallible operation returns
// Result; the only infallible observers are the accessors below.
class Matrix {
public:
    Matrix() = default;  // the empty 0x0 matrix

    // Build from a list of rows. Every row must have the same length, otherwise the
    // matrix is ragged and construction fails with domain_error. An empty list yields
    // the 0x0 matrix; a list of empty rows yields an r x 0 matrix.
    [[nodiscard]] static auto from_rows(std::vector<std::vector<Rational>> rows) -> Result<Matrix>;

    // The rows x cols matrix with these entries, row by row; domain_error for another number of them. The vector
    // becomes the matrix: the entries of a moved argument are not copied.
    [[nodiscard]] static auto from_entries(std::size_t rows, std::size_t cols, std::vector<Rational> entries) -> Result<Matrix>;

    // The n x n identity (1 on the diagonal, 0 elsewhere). identity(0) is the 0x0 matrix.
    [[nodiscard]] static auto identity(std::size_t n) -> Matrix;

    // The rows x cols all-zero matrix.
    [[nodiscard]] static auto zero(std::size_t rows, std::size_t cols) -> Matrix;

    [[nodiscard]] constexpr auto rows() const noexcept -> std::size_t { return rows_; }
    [[nodiscard]] constexpr auto cols() const noexcept -> std::size_t { return cols_; }
    [[nodiscard]] constexpr auto is_square() const noexcept -> bool { return rows_ == cols_; }

    // Entry (i, j). Asserted in-range: callers hold indices below rows()/cols().
    [[nodiscard]] constexpr auto at(std::size_t i, std::size_t j) const -> const Rational& {
        assert(i < rows_ && j < cols_ && "Matrix::at out of range");
        return data_[i * cols_ + j];
    }

    [[nodiscard]] constexpr auto operator==(const Matrix& o) const noexcept -> bool {
        return rows_ == o.rows_ && cols_ == o.cols_ && data_ == o.data_;
    }
    [[nodiscard]] constexpr auto is_equal(const Matrix& o) const noexcept -> bool { return *this == o; }

    // --- arithmetic (all Result; dimension / overflow errors propagate) ---

    // Entrywise sum / difference; dimensions must match, else domain_error.
    [[nodiscard]] auto add(const Matrix& o) const -> Result<Matrix>;
    [[nodiscard]] auto subtract(const Matrix& o) const -> Result<Matrix>;

    // Multiply every entry by a scalar.
    [[nodiscard]] auto scale(const Rational& s) const -> Result<Matrix>;

    // Matrix product (this is m x k, o is k x n). Fails with domain_error when the inner
    // dimensions disagree (cols() != o.rows()).
    [[nodiscard]] auto multiply(const Matrix& o) const -> Result<Matrix>;

    // The cols_ x rows_ transpose. Never fails, but returns Result for a uniform surface.
    [[nodiscard]] auto transpose() const -> Result<Matrix>;

    // Sum of the diagonal entries; requires a square matrix (domain_error otherwise).
    [[nodiscard]] auto trace() const -> Result<Rational>;

    // --- decompositions / solving ---

    // The exact determinant via Gaussian elimination with pivoting on nonzero pivots.
    // Requires a square matrix (domain_error otherwise); the 0x0 determinant is 1.
    [[nodiscard]] auto determinant() const -> Result<Rational>;

    // Solve A x = b for x, where A is this (square, nonsingular) and b has the same
    // number of rows as A (b may carry several right-hand-side columns). Uses Gauss-
    // Jordan elimination with partial pivoting on nonzero pivots. Fails with domain_error
    // when A is not square, the row counts disagree, or A is singular.
    [[nodiscard]] auto solve(const Matrix& b) const -> Result<Matrix>;

    // The multiplicative inverse (A A^{-1} = I). Requires a square, nonsingular matrix;
    // a singular or non-square matrix yields domain_error.
    [[nodiscard]] auto inverse() const -> Result<Matrix>;

    // The rank (number of linearly independent rows), exact for every matrix: row reduction
    // over Q and, when an intermediate entry would overflow int64, reduction modulo enough
    // primes that no non-zero minor can vanish modulo all of them.
    [[nodiscard]] auto rank() const -> std::int64_t;

    [[nodiscard]] auto to_string() const -> std::string;

private:
    constexpr Matrix(std::size_t rows, std::size_t cols, std::vector<Rational> data)
        : rows_(rows), cols_(cols), data_(std::move(data)) {}

    std::size_t rows_{0};
    std::size_t cols_{0};
    std::vector<Rational> data_;  // row-major, size rows_ * cols_
};

}  // namespace nimblecas
