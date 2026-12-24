// A QR factorization that follows changes of its matrix: rows and columns that come and go, and changes of rank 1.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.qr_updates;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;

export namespace nimblecas {

// a = Q R with at least as many rows as columns, Q with orthonormal columns and R upper triangular. A change costs
// O(rows columns) steps, a new factorization O(rows columns^2). By rotations, after Daniel, Gragg, Kaufman and Stewart
// (1976): backward stable, so that the error after k changes is about k times that of one factorization. A change that is
// refused leaves the factors as they were. domain_error for shapes and places that do not match and for numbers
// that are not finite, overflow when a factor does not fit a double.
class UpdatedQr {
public:
    // With the columns of a linearly independent, or dependent: then elements on the diagonal of R are 0 up to rounding.
    [[nodiscard]] static auto factorize(const RealMatrix& a) -> Result<UpdatedQr>;

    [[nodiscard]] auto rows() const -> std::size_t { return columns_.cols(); }
    [[nodiscard]] auto cols() const -> std::size_t { return columns_.rows(); }
    [[nodiscard]] auto q() const -> RealMatrix { return columns_.transposed(); }
    [[nodiscard]] auto r() const -> const RealMatrix& { return r_; }

    // Before the row or column `at`; at the end for the number of them.
    auto insert_row(std::size_t at, std::span<const double> values) -> Result<void>;
    auto insert_column(std::size_t at, std::span<const double> values) -> Result<void>;
    // domain_error when fewer rows than columns, or no column, would be left.
    auto remove_row(std::size_t at) -> Result<void>;
    auto remove_column(std::size_t at) -> Result<void>;
    // a + u v'
    auto add_product(std::span<const double> u, std::span<const double> v) -> Result<void>;

    // The least |a x - b|, or the solution for a square matrix. domain_error when a diagonal element of R is at most
    // max(rows, columns) times the machine epsilon times the largest one: then x is not determined.
    [[nodiscard]] auto solve(std::span<const double> b) const -> Result<std::vector<double>>;

private:
    UpdatedQr(RealMatrix columns, RealMatrix r) : columns_(std::move(columns)), r_(std::move(r)) {}
    [[nodiscard]] auto settle(RealMatrix columns, RealMatrix r) -> Result<void>;

    RealMatrix columns_;  // those of Q, as rows
    RealMatrix r_;
};

}  // namespace nimblecas
