// The implementation of nimblecas.kronprod.
// @author Olumuyiwa Oluwasanmi

module nimblecas.kronprod;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;

namespace nimblecas {
namespace {

// Multiply two std::size_t dimensions, reporting overflow rather than wrapping. A product
// that would exceed SIZE_MAX (so the flat buffer could not be addressed) is an honest
// overflow, mirroring the int64 overflow discipline used for entry arithmetic.
[[nodiscard]] auto checked_mul(std::size_t a, std::size_t b) -> Result<std::size_t> {
    if (a != 0 && b > std::numeric_limits<std::size_t>::max() / a) {
        return make_error<std::size_t>(MathError::overflow);
    }
    return a * b;
}

// Add two std::size_t dimensions, reporting overflow rather than wrapping.
[[nodiscard]] auto checked_add(std::size_t a, std::size_t b) -> Result<std::size_t> {
    if (b > std::numeric_limits<std::size_t>::max() - a) {
        return make_error<std::size_t>(MathError::overflow);
    }
    return a + b;
}

// f(row, column) for each entry, row by row.
template <typename F>
[[nodiscard]] auto filled(std::size_t rows, std::size_t cols, F f) -> Result<Matrix> {
    std::vector<Rational> entries;
    if (rows == 0 || cols == 0) {
        return Matrix::zero(rows, cols);
    }
    entries.reserve(rows * cols);
    for (const std::size_t i : std::views::iota(0UZ, rows)) {
        for (const std::size_t j : std::views::iota(0UZ, cols)) {
            entries.push_back(f(i, j));
        }
    }
    return Matrix::from_entries(rows, cols, std::move(entries));
}

}  // namespace

// --- Kronecker product ------------------------------------------------------

auto kronecker_product(const Matrix& a, const Matrix& b) -> Result<Matrix> {
    return zip_results(checked_mul(a.rows(), b.rows()), checked_mul(a.cols(), b.cols())).and_then(unpacked([&](std::size_t rows, std::size_t cols) -> Result<Matrix> {
        if (rows == 0 || cols == 0) {
            return Matrix::zero(rows, cols);  // no entries, and the shape is kept
        }
        std::vector<Rational> entries;
        entries.reserve(rows * cols);
        const auto below = [](std::size_t n) { return std::views::iota(0UZ, n); };
        // Row by row: i and k name the row, j and l the column.
        return try_for_each(below(a.rows()), [&](std::size_t i) {
            return try_for_each(below(b.rows()), [&](std::size_t k) {
                return try_for_each(below(a.cols()), [&](std::size_t j) {
                    const Rational& aij = a.at(i, j);
                    return try_for_each(below(b.cols()), [&](std::size_t l) {
                        return aij.multiply(b.at(k, l)).transform([&](const Rational& v) { entries.push_back(v); });
                    });
                });
            });
        }).and_then([&] { return Matrix::from_entries(rows, cols, std::move(entries)); });
    }));
}

// --- Kronecker sum ----------------------------------------------------------

auto kronecker_sum(const Matrix& a, const Matrix& b) -> Result<Matrix> {
    if (!a.is_square() || !b.is_square()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    // A (x) I_n + I_m (x) B, both (m*n) x (m*n)
    return kronecker_product(a, Matrix::identity(b.rows())) + kronecker_product(Matrix::identity(a.rows()), b);
}

// --- direct sum -------------------------------------------------------------

auto direct_sum(const Matrix& a, const Matrix& b) -> Result<Matrix> {
    return zip_results(checked_add(a.rows(), b.rows()), checked_add(a.cols(), b.cols())).and_then(unpacked([&](std::size_t rows, std::size_t cols) {
        return filled(rows, cols, [&](std::size_t i, std::size_t j) {
            const bool top = i < a.rows();
            const bool left = j < a.cols();
            return top != left ? Rational{} : top ? a.at(i, j) : b.at(i - a.rows(), j - a.cols());
        });
    }));
}

// --- Hadamard product -------------------------------------------------------

auto hadamard_product(const Matrix& a, const Matrix& b) -> Result<Matrix> {
    if (a.rows() != b.rows() || a.cols() != b.cols()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    std::vector<Rational> entries;
    entries.reserve(a.rows() * a.cols());
    return try_for_each(std::views::iota(0UZ, a.rows()), [&](std::size_t i) {
        return try_for_each(std::views::iota(0UZ, a.cols()), [&](std::size_t j) {
            return a.at(i, j).multiply(b.at(i, j)).transform([&](const Rational& v) { entries.push_back(v); });
        });
    }).and_then([&] { return Matrix::from_entries(a.rows(), a.cols(), std::move(entries)); });
}

// --- vec / unvec ------------------------------------------------------------

auto vec(const Matrix& a) -> Result<Matrix> {
    return checked_mul(a.rows(), a.cols()).and_then([&](std::size_t length) {
        std::vector<Rational> entries;
        entries.reserve(length);
        for (std::size_t j = 0; j < a.cols(); ++j) {
            for (std::size_t i = 0; i < a.rows(); ++i) {
                entries.push_back(a.at(i, j));  // column-major stacking
            }
        }
        return Matrix::from_entries(length, 1, std::move(entries));  // 0 x 1 for an empty operand
    });
}

auto unvec(const Matrix& v, std::size_t rows) -> Result<Matrix> {
    if (v.cols() != 1) {
        return make_error<Matrix>(MathError::domain_error);  // vec() output is a single column
    }
    const std::size_t len = v.rows();
    if (len != 0 && (rows == 0 || len % rows != 0)) {
        return make_error<Matrix>(MathError::domain_error);
    }
    // The inverse of the column-major stacking; an empty column reshapes to rows x 0.
    return filled(rows, len == 0 ? 0 : len / rows, [&](std::size_t i, std::size_t j) { return v.at(j * rows + i, 0); });
}

}  // namespace nimblecas
