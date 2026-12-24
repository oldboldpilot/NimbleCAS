// The implementation of nimblecas.cmatrix.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>  // assert macro (unavailable via `import std`); active when !NDEBUG

module nimblecas.cmatrix;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;   // Rational (real/imag parts of a Complex)
import nimblecas.complex;   // Complex — the entry type

namespace nimblecas {
namespace {

// Guard a rows*cols allocation size against std::size_t wrap before reserving.
[[nodiscard]] auto fits_size(std::size_t rows, std::size_t cols) -> bool {
    return rows == 0 || cols <= std::numeric_limits<std::size_t>::max() / rows;
}

}  // namespace

// --- construction -----------------------------------------------------------

auto ComplexMatrix::from_rows(std::vector<std::vector<Complex>> rows) -> Result<ComplexMatrix> {
    if (rows.empty()) {
        return make_error<ComplexMatrix>(MathError::domain_error);  // empty
    }
    const std::size_t nrows = rows.size();
    const std::size_t ncols = rows.front().size();
    if (ncols == 0) {
        return make_error<ComplexMatrix>(MathError::domain_error);  // rows with no columns
    }
    for (const auto& row : rows) {
        if (row.size() != ncols) {
            return make_error<ComplexMatrix>(MathError::domain_error);  // ragged
        }
    }
    std::vector<Complex> data;
    data.reserve(nrows * ncols);  // nrows*ncols already realised by the caller's rows
    for (const auto& row : rows) {
        for (const auto& e : row) {
            data.push_back(e);
        }
    }
    return ComplexMatrix{nrows, ncols, std::move(data)};
}

auto ComplexMatrix::identity(std::size_t n) -> ComplexMatrix {
    assert(fits_size(n, n) && "ComplexMatrix::identity dimension too large");
    std::vector<Complex> data(n * n);  // Complex{} default is 0 + 0i
    const Complex one = Complex::from_int(1);
    for (std::size_t i = 0; i < n; ++i) {
        data[i * n + i] = one;
    }
    return ComplexMatrix{n, n, std::move(data)};
}

auto ComplexMatrix::zero(std::size_t rows, std::size_t cols) -> ComplexMatrix {
    assert(fits_size(rows, cols) && "ComplexMatrix::zero dimension too large");
    return ComplexMatrix{rows, cols, std::vector<Complex>(rows * cols)};
}

// --- arithmetic -------------------------------------------------------------

auto ComplexMatrix::add(const ComplexMatrix& o) const -> Result<ComplexMatrix> {
    if (rows_ != o.rows_ || cols_ != o.cols_) {
        return make_error<ComplexMatrix>(MathError::domain_error);
    }
    std::vector<Complex> data(data_.size());
    return try_for_each(std::views::iota(0UZ, data_.size()), [&](std::size_t i) -> Result<void> {
        return data_[i].add(o.data_[i]).transform(assign_to(data[i]));
    }).and_then([&]() -> Result<ComplexMatrix> { return ComplexMatrix{rows_, cols_, std::move(data)}; });
}

auto ComplexMatrix::subtract(const ComplexMatrix& o) const -> Result<ComplexMatrix> {
    if (rows_ != o.rows_ || cols_ != o.cols_) {
        return make_error<ComplexMatrix>(MathError::domain_error);
    }
    std::vector<Complex> data(data_.size());
    return try_for_each(std::views::iota(0UZ, data_.size()), [&](std::size_t i) -> Result<void> {
        return data_[i].subtract(o.data_[i]).transform(assign_to(data[i]));
    }).and_then([&]() -> Result<ComplexMatrix> { return ComplexMatrix{rows_, cols_, std::move(data)}; });
}

auto ComplexMatrix::scale(const Complex& s) const -> Result<ComplexMatrix> {
    std::vector<Complex> data(data_.size());
    return try_for_each(std::views::iota(0UZ, data_.size()), [&](std::size_t i) -> Result<void> {
        return data_[i].multiply(s).transform(assign_to(data[i]));
    }).and_then([&]() -> Result<ComplexMatrix> { return ComplexMatrix{rows_, cols_, std::move(data)}; });
}

auto ComplexMatrix::multiply(const ComplexMatrix& o) const -> Result<ComplexMatrix> {
    if (cols_ != o.rows_) {
        return make_error<ComplexMatrix>(MathError::domain_error);
    }
    const std::size_t n = o.cols_;
    const std::size_t k = cols_;  // == o.rows_
    std::vector<Complex> data(rows_ * n);
    return try_for_each(std::views::iota(0UZ, rows_), [&](std::size_t i) -> Result<void> {
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) -> Result<void> {
            Complex acc;  // 0 + 0i
            return try_for_each(std::views::iota(0UZ, k), [&](std::size_t p) -> Result<void> {
                return data_[i * cols_ + p].multiply(o.data_[p * n + j]).and_then([&](const auto& term) { return acc.add(term); }).transform(assign_to(acc));
            }).transform([&] { data[i * n + j] = acc; });
        });
    }).and_then([&]() -> Result<ComplexMatrix> { return ComplexMatrix{rows_, n, std::move(data)}; });
}

// --- transposition / conjugation --------------------------------------------

auto ComplexMatrix::transpose() const -> Result<ComplexMatrix> {
    std::vector<Complex> data(data_.size());
    for (std::size_t i = 0; i < rows_; ++i) {
        for (std::size_t j = 0; j < cols_; ++j) {
            data[j * rows_ + i] = data_[i * cols_ + j];
        }
    }
    return ComplexMatrix{cols_, rows_, std::move(data)};
}

auto ComplexMatrix::conjugate() const -> Result<ComplexMatrix> {
    std::vector<Complex> data(data_.size());
    return try_for_each(std::views::iota(0UZ, data_.size()), [&](std::size_t i) -> Result<void> {
        return data_[i].conjugate().transform(assign_to(data[i]));
    }).and_then([&]() -> Result<ComplexMatrix> { return ComplexMatrix{rows_, cols_, std::move(data)}; });
}

auto ComplexMatrix::adjoint() const -> Result<ComplexMatrix> {
    // Aᴴ_(j,i) = conj(A_(i,j)): conjugate every entry while transposing its position.
    std::vector<Complex> data(data_.size());
    return try_for_each(std::views::iota(0UZ, rows_), [&](std::size_t i) -> Result<void> {
        return try_for_each(std::views::iota(0UZ, cols_), [&](std::size_t j) -> Result<void> {
            return data_[i * cols_ + j].conjugate().transform([&](const auto& c) { data[j * rows_ + i] = c; });
        });
    }).and_then([&]() -> Result<ComplexMatrix> { return ComplexMatrix{cols_, rows_, std::move(data)}; });
}

// --- structural predicates --------------------------------------------------

auto ComplexMatrix::is_hermitian() const -> Result<bool> {
    if (!is_square()) {
        return make_error<bool>(MathError::domain_error);
    }
    // square, so Aᴴ has this's shape
    return adjoint().and_then([&](const auto& adj) -> Result<bool> {
        return *this == adj;  // A == Aᴴ
    });
}

auto ComplexMatrix::is_skew_hermitian() const -> Result<bool> {
    if (!is_square()) {
        return make_error<bool>(MathError::domain_error);
    }
    return adjoint().and_then([&](const auto& adj) -> Result<bool> {
        // Aᴴ == −A. Form −A by scaling by (−1 + 0i), then compare.
        return scale(Complex::from_int(-1)).and_then([&](const auto& neg) -> Result<bool> { return adj == neg; });
    });
}

auto ComplexMatrix::is_unitary() const -> Result<bool> {
    if (!is_square()) {
        return make_error<bool>(MathError::domain_error);
    }
    return adjoint().and_then([&](const auto& adj) {
        // Aᴴ·A
        return adj.multiply(*this);
    }).and_then([&](const auto& prod) -> Result<bool> {
        return prod == identity(rows_);  // Aᴴ·A == I
    });
}

auto ComplexMatrix::is_normal() const -> Result<bool> {
    if (!is_square()) {
        return make_error<bool>(MathError::domain_error);
    }
    return adjoint().and_then([&](const auto& adj) -> Result<bool> {
        // A·Aᴴ
        return multiply(adj).and_then([&](const auto& aah) -> Result<bool> {
            // Aᴴ·A
            return adj.multiply(*this).and_then([&](const auto& aha) -> Result<bool> { return aah == aha; });
        });
    });
}

auto ComplexMatrix::to_string() const -> std::string {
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
