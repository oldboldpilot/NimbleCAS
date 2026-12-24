// The dense matrix of doubles or of complex doubles that the numerical modules share.
// @author Olumuyiwa Oluwasanmi
//
// Exact matrices are Matrix and BigMatrix. Decompositions and solvers are in nimblecas.dense_solvers (real),
// nimblecas.eigensolve (complex) and nimblecas.statbase.

export module nimblecas.dense_matrix;

import std;
import nimblecas.core;

namespace nimblecas {

constexpr auto finite_entry(double x) -> bool { return std::isfinite(x); }
constexpr auto finite_entry(std::complex<double> z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
constexpr auto conjugate_entry(double x) -> double { return x; }
constexpr auto conjugate_entry(std::complex<double> z) -> std::complex<double> { return std::conj(z); }

}  // namespace nimblecas

export namespace nimblecas {

template <class T>
concept MatrixEntry = std::same_as<T, double> || std::same_as<T, std::complex<double>>;

// The most entries of a matrix: 16 GB of doubles.
inline constexpr std::size_t kMaxMatrixEntries = std::size_t{1} << 31U;

// A dense matrix, row by row in one block. An index outside it is a defect of the caller, which the hardened
// library stops.
template <MatrixEntry T>
class RowMatrix {
public:
    constexpr RowMatrix() = default;
    // Zeros. More than kMaxMatrixEntries of them give the empty matrix, so a function that takes any size checks it.
    constexpr RowMatrix(std::size_t rows, std::size_t cols) {
        if (cols == 0 || rows <= kMaxMatrixEntries / cols) {
            rows_ = rows;
            cols_ = cols;
            entries_.resize(rows * cols);
        }
    }

    [[nodiscard]] static constexpr auto identity(std::size_t n) -> RowMatrix {
        RowMatrix out(n, n);
        for (std::size_t i = 0; i < out.rows(); ++i) {
            out.set(i, i, 1.0);
        }
        return out;
    }
    // domain_error for rows of unequal length or an entry that is not finite.
    [[nodiscard]] static constexpr auto from_rows(const std::vector<std::vector<T>>& rows) -> Result<RowMatrix> {
        RowMatrix out(rows.size(), rows.empty() ? 0 : rows.front().size());
        for (std::size_t i = 0; i < rows.size(); ++i) {
            if (rows[i].size() != out.cols_ || !std::ranges::all_of(rows[i], [](T x) { return finite_entry(x); })) {
                return make_error<RowMatrix>(MathError::domain_error);
            }
            std::ranges::copy(rows[i], out.row(i).begin());
        }
        return out;
    }

    [[nodiscard]] constexpr auto rows() const noexcept -> std::size_t { return rows_; }
    [[nodiscard]] constexpr auto cols() const noexcept -> std::size_t { return cols_; }
    [[nodiscard]] constexpr auto row(std::size_t i) -> std::span<T> { return std::span{entries_}.subspan(i * cols_, cols_); }
    [[nodiscard]] constexpr auto row(std::size_t i) const -> std::span<const T> { return std::span{entries_}.subspan(i * cols_, cols_); }
    [[nodiscard]] constexpr auto operator()(std::size_t i, std::size_t j) -> T& { return row(i)[j]; }
    [[nodiscard]] constexpr auto operator()(std::size_t i, std::size_t j) const -> T { return row(i)[j]; }
    [[nodiscard]] constexpr auto at(std::size_t i, std::size_t j) const -> T { return row(i)[j]; }
    constexpr auto set(std::size_t i, std::size_t j, T value) -> void { row(i)[j] = value; }
    [[nodiscard]] constexpr auto column(std::size_t j) const -> std::vector<T> {
        std::vector<T> out(rows_);
        for (std::size_t i = 0; i < rows_; ++i) {
            out[i] = at(i, j);
        }
        return out;
    }
    // All entries, row by row.
    [[nodiscard]] constexpr auto entries() const noexcept -> std::span<const T> { return entries_; }
    [[nodiscard]] constexpr auto finite() const -> bool {
        return std::ranges::all_of(entries_, [](T x) { return finite_entry(x); });
    }

    [[nodiscard]] constexpr auto transposed() const -> RowMatrix {
        RowMatrix out(cols_, rows_);
        for (std::size_t i = 0; i < rows_; ++i) {
            for (std::size_t j = 0; const T x : row(i)) {
                out.set(j++, i, x);
            }
        }
        return out;
    }
    // The conjugate transpose.
    [[nodiscard]] constexpr auto adjoint() const -> RowMatrix {
        RowMatrix out = transposed();
        std::ranges::transform(out.entries_, out.entries_.begin(), [](T x) { return conjugate_entry(x); });
        return out;
    }
    // The product; the empty matrix when the shapes do not fit. Its entries may overflow.
    [[nodiscard]] constexpr auto times(const RowMatrix& other) const -> RowMatrix {
        if (cols_ != other.rows_) {
            return {};
        }
        RowMatrix out(rows_, other.cols_);
        for (std::size_t i = 0; i < out.rows_; ++i) {
            const auto target = out.row(i);
            for (std::size_t k = 0; const T factor : row(i)) {
                for (auto&& [sum, x] : std::views::zip(target, other.row(k++))) {
                    sum += factor * x;
                }
            }
        }
        return out;
    }

    [[nodiscard]] constexpr auto operator==(const RowMatrix&) const -> bool = default;

private:
    std::size_t rows_{0};
    std::size_t cols_{0};
    std::vector<T> entries_;
};

using RealMatrix = RowMatrix<double>;
using DenseMatrix = RowMatrix<std::complex<double>>;

}  // namespace nimblecas
