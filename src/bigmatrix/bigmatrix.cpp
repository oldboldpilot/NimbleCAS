// Implementation of nimblecas.bigmatrix.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>  // assert is a macro, which import std does not have

module nimblecas.bigmatrix;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly;
import nimblecas.matrix;

namespace nimblecas {
namespace {

// Guard a rows*cols allocation size against std::size_t wrap before reserving.
[[nodiscard]] auto fits_size(std::size_t rows, std::size_t cols) -> bool {
    return rows == 0 || cols <= std::numeric_limits<std::size_t>::max() / rows;
}

// Swap two rows of a row-major buffer that has `total` columns.
auto swap_rows(std::vector<BigRational>& m, std::size_t total, std::size_t a, std::size_t b)
    -> void {
    for (std::size_t j = 0; j < total; ++j) {
        std::swap(m[a * total + j], m[b * total + j]);
    }
}

// Reduce the leading n columns of a row-major augmented matrix (n rows, `total` columns,
// total >= n) to the identity via Gauss-Jordan elimination, selecting the first nonzero
// pivot at or below the diagonal (exact BigRational arithmetic needs no numerical
// pivoting). Any trailing columns are carried along, so on success they hold A^{-1} times
// the original trailing block. A pivot column with no nonzero entry means the leading block
// is singular, reported as division_by_zero. Over Q every division is exact and the pivot
// is always nonzero, so the divide never actually fails — the Result is threaded only for a
// uniform, defensive surface.
[[nodiscard]] auto gauss_jordan(std::vector<BigRational>& m, std::size_t n, std::size_t total)
    -> Result<void> {
    for (std::size_t col = 0; col < n; ++col) {
        // Locate the first nonzero pivot at or below the diagonal in this column.
        std::size_t pivot_row = col;
        bool found = false;
        for (std::size_t r = col; r < n; ++r) {
            if (!m[r * total + col].is_zero()) {
                pivot_row = r;
                found = true;
                break;
            }
        }
        if (!found) {
            return make_error<void>(MathError::division_by_zero);  // singular leading block
        }
        if (pivot_row != col) {
            swap_rows(m, total, col, pivot_row);
        }
        // Normalise the pivot row so the pivot becomes 1.
        const BigRational pivot = m[col * total + col];
        for (std::size_t j = col; j < total; ++j) {
            auto q = m[col * total + j].divide(pivot);  // exact; pivot is nonzero
            if (!q) {
                return make_error<void>(q.error());
            }
            m[col * total + j] = std::move(*q);
        }
        // Clear the pivot column in every other row.
        for (std::size_t r = 0; r < n; ++r) {
            if (r == col) {
                continue;
            }
            const BigRational factor = m[r * total + col];
            if (factor.is_zero()) {
                continue;
            }
            for (std::size_t j = col; j < total; ++j) {
                const BigRational prod = m[col * total + j].multiply(factor);  // infallible
                m[r * total + j] = m[r * total + j].subtract(prod);            // infallible
            }
        }
    }
    return {};
}

}  // namespace

// --- construction -----------------------------------------------------------

auto BigMatrix::from_rows(std::vector<std::vector<BigRational>> rows) -> Result<BigMatrix> {
    if (rows.empty()) {
        return make_error<BigMatrix>(MathError::domain_error);  // empty list rejected
    }
    const std::size_t nrows = rows.size();
    const std::size_t ncols = rows.front().size();
    for (const auto& row : rows) {
        if (row.size() != ncols) {
            return make_error<BigMatrix>(MathError::domain_error);  // ragged
        }
    }
    std::vector<BigRational> data;
    data.reserve(nrows * ncols);  // nrows*ncols already realised by the caller's rows
    for (auto& row : rows) {
        for (auto& e : row) {
            data.push_back(std::move(e));
        }
    }
    return BigMatrix{nrows, ncols, std::move(data)};
}

auto BigMatrix::identity(std::size_t n) -> BigMatrix {
    assert(fits_size(n, n) && "BigMatrix::identity dimension too large");
    std::vector<BigRational> data(n * n);  // BigRational{} default is 0/1
    const BigRational one = BigRational::from_int(1);
    for (std::size_t i = 0; i < n; ++i) {
        data[i * n + i] = one;
    }
    return BigMatrix{n, n, std::move(data)};
}

auto BigMatrix::zero(std::size_t rows, std::size_t cols) -> BigMatrix {
    assert(fits_size(rows, cols) && "BigMatrix::zero dimension too large");
    return BigMatrix{rows, cols, std::vector<BigRational>(rows * cols)};
}

auto BigMatrix::from_matrix(const Matrix& a) -> Result<BigMatrix> {
    const std::size_t nrows = a.rows();
    const std::size_t ncols = a.cols();
    std::vector<BigRational> data;
    data.reserve(nrows * ncols);
    for (std::size_t i = 0; i < nrows; ++i) {
        for (std::size_t j = 0; j < ncols; ++j) {
            const Rational& e = a.at(i, j);
            // Rational is canonical (den >= 1), so make() cannot divide by zero here; the
            // Result is threaded through only for a uniform, defensive surface.
            auto promoted =
                BigRational::make(BigInt::from_i64(e.numerator()), BigInt::from_i64(e.denominator()));
            if (!promoted) {
                return make_error<BigMatrix>(promoted.error());
            }
            data.push_back(std::move(*promoted));
        }
    }
    return BigMatrix{nrows, ncols, std::move(data)};
}

// --- arithmetic -------------------------------------------------------------

auto BigMatrix::add(const BigMatrix& o) const -> Result<BigMatrix> {
    if (rows_ != o.rows_ || cols_ != o.cols_) {
        return make_error<BigMatrix>(MathError::domain_error);
    }
    std::vector<BigRational> data(data_.size());
    for (std::size_t i = 0; i < data_.size(); ++i) {
        data[i] = data_[i].add(o.data_[i]);  // infallible
    }
    return BigMatrix{rows_, cols_, std::move(data)};
}

auto BigMatrix::subtract(const BigMatrix& o) const -> Result<BigMatrix> {
    if (rows_ != o.rows_ || cols_ != o.cols_) {
        return make_error<BigMatrix>(MathError::domain_error);
    }
    std::vector<BigRational> data(data_.size());
    for (std::size_t i = 0; i < data_.size(); ++i) {
        data[i] = data_[i].subtract(o.data_[i]);  // infallible
    }
    return BigMatrix{rows_, cols_, std::move(data)};
}

auto BigMatrix::scale(const BigRational& s) const -> Result<BigMatrix> {
    std::vector<BigRational> data(data_.size());
    for (std::size_t i = 0; i < data_.size(); ++i) {
        data[i] = data_[i].multiply(s);  // infallible
    }
    return BigMatrix{rows_, cols_, std::move(data)};
}

auto BigMatrix::multiply(const BigMatrix& o) const -> Result<BigMatrix> {
    if (cols_ != o.rows_) {
        return make_error<BigMatrix>(MathError::domain_error);
    }
    const std::size_t n = o.cols_;
    const std::size_t k = cols_;  // == o.rows_
    std::vector<BigRational> data(rows_ * n);
    for (std::size_t i = 0; i < rows_; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            BigRational acc;  // 0/1
            for (std::size_t p = 0; p < k; ++p) {
                acc = acc.add(data_[i * cols_ + p].multiply(o.data_[p * n + j]));  // infallible
            }
            data[i * n + j] = std::move(acc);
        }
    }
    return BigMatrix{rows_, n, std::move(data)};
}

auto BigMatrix::transpose() const -> Result<BigMatrix> {
    std::vector<BigRational> data(data_.size());
    for (std::size_t i = 0; i < rows_; ++i) {
        for (std::size_t j = 0; j < cols_; ++j) {
            data[j * rows_ + i] = data_[i * cols_ + j];
        }
    }
    return BigMatrix{cols_, rows_, std::move(data)};
}

// --- determinant ------------------------------------------------------------

auto BigMatrix::determinant() const -> Result<BigRational> {
    if (!is_square()) {
        return make_error<BigRational>(MathError::domain_error);
    }
    const std::size_t n = rows_;
    if (n == 0) {
        return BigRational::from_int(1);  // empty product
    }
    // Fraction-free Bareiss elimination. `prev` is the pivot of the PREVIOUS step, seeded
    // with 1 to stand in for the notional M[-1][-1]; each interior entry is updated to
    //   M[i][j] <- (M[k][k] * M[i][j] - M[i][k] * M[k][j]) / prev
    // with exact division. `prev` is always a prior nonzero pivot (or the seed 1), so the
    // division never divides by zero; over Q it is exact regardless.
    std::vector<BigRational> m = data_;  // working copy
    BigRational prev = BigRational::from_int(1);
    int sign = 1;  // flipped by every row swap
    for (std::size_t k = 0; k < n; ++k) {
        // Ensure a nonzero pivot at (k, k), swapping up a lower row when needed.
        if (m[k * n + k].is_zero()) {
            std::size_t swap_row = k;
            bool found = false;
            for (std::size_t i = k + 1; i < n; ++i) {
                if (!m[i * n + k].is_zero()) {
                    swap_row = i;
                    found = true;
                    break;
                }
            }
            if (!found) {
                return BigRational{};  // an all-zero column below => singular => det 0
            }
            swap_rows(m, n, k, swap_row);
            sign = -sign;  // a row swap flips the determinant's sign
        }
        const BigRational pivot = m[k * n + k];
        for (std::size_t i = k + 1; i < n; ++i) {
            for (std::size_t j = k + 1; j < n; ++j) {
                // numerator = pivot*M[i][j] - M[i][k]*M[k][j]; both terms are infallible.
                const BigRational numerator =
                    pivot.multiply(m[i * n + j]).subtract(m[i * n + k].multiply(m[k * n + j]));
                auto quotient = numerator.divide(prev);  // exact; prev is a nonzero pivot
                if (!quotient) {
                    return make_error<BigRational>(quotient.error());
                }
                m[i * n + j] = std::move(*quotient);
            }
            m[i * n + k] = BigRational{};  // the column below the pivot is now cleared
        }
        prev = pivot;  // this pivot becomes the divisor for the next elimination step
    }
    // After the sweep the determinant's magnitude is the final (bottom-right) pivot.
    const BigRational& det = m[(n - 1) * n + (n - 1)];
    return sign < 0 ? det.negate() : det;
}

// --- solve / rank -----------------------------------------------------------

auto BigMatrix::solve(const BigMatrix& b) const -> Result<BigMatrix> {
    if (!is_square() || b.rows_ != rows_) {
        return make_error<BigMatrix>(MathError::domain_error);
    }
    const std::size_t n = rows_;
    const std::size_t rhs = b.cols_;
    const std::size_t total = n + rhs;
    // Assemble the augmented matrix [A | B].
    std::vector<BigRational> m(n * total);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            m[i * total + j] = data_[i * cols_ + j];
        }
        for (std::size_t j = 0; j < rhs; ++j) {
            m[i * total + n + j] = b.data_[i * b.cols_ + j];
        }
    }
    auto reduced = gauss_jordan(m, n, total);  // singular => division_by_zero
    if (!reduced) {
        return make_error<BigMatrix>(reduced.error());
    }
    // The trailing rhs columns now hold the solution X.
    std::vector<BigRational> data(n * rhs);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < rhs; ++j) {
            data[i * rhs + j] = m[i * total + n + j];
        }
    }
    return BigMatrix{n, rhs, std::move(data)};
}

auto BigMatrix::rank() const -> std::int64_t {
    if (rows_ == 0 || cols_ == 0) {
        return 0;
    }
    std::vector<BigRational> m = data_;  // working copy
    std::size_t rank = 0;
    for (std::size_t col = 0; col < cols_ && rank < rows_; ++col) {
        // Find the first nonzero pivot at or below the current rank row in this column.
        std::size_t pivot_row = rank;
        bool found = false;
        for (std::size_t r = rank; r < rows_; ++r) {
            if (!m[r * cols_ + col].is_zero()) {
                pivot_row = r;
                found = true;
                break;
            }
        }
        if (!found) {
            continue;  // free column, move on without consuming a rank
        }
        if (pivot_row != rank) {
            swap_rows(m, cols_, rank, pivot_row);
        }
        const BigRational pivot = m[rank * cols_ + col];
        for (std::size_t r = rank + 1; r < rows_; ++r) {
            const BigRational below = m[r * cols_ + col];
            if (below.is_zero()) {
                continue;
            }
            // pivot is a found-nonzero entry, so the quotient always exists.
            const BigRational factor = below.divide(pivot).value_or(BigRational{});
            for (std::size_t j = col; j < cols_; ++j) {
                const BigRational prod = m[rank * cols_ + j].multiply(factor);  // infallible
                m[r * cols_ + j] = m[r * cols_ + j].subtract(prod);             // infallible
            }
        }
        ++rank;
    }
    return static_cast<std::int64_t>(rank);
}

auto BigMatrix::to_string() const -> std::string {
    std::string out = "[";
    for (std::size_t i = 0; i < rows_; ++i) {
        out += (i == 0) ? "[" : ", [";
        for (std::size_t j = 0; j < cols_; ++j) {
            if (j != 0) {
                out += ", ";
            }
            out += data_[i * cols_ + j].to_string();
        }
        out += ']';
    }
    out += ']';
    return out;
}

}  // namespace nimblecas
