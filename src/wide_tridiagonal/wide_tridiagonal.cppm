// Eigenvalues and eigenvectors of tridiagonal matrices in 512 bits, for the functions whose series have
// coefficients with a recurrence of three terms (DLMF 28 to 31). An eigenvector has a small relative error in
// every component, also in those far below the largest, because each is a product of ratios that a stable
// recurrence gives.
//
// domain_error for vectors of different or zero length, for an undefined number, and for an index that is not
// below the size. not_implemented when an eigenvalue cannot be separated from its neighbours in 512 bits, or a
// series needs more than kMostRows rows.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.wide_tridiagonal;

import std;
import nimblecas.core;
import nimblecas.widefloat;

export namespace nimblecas {

// Row i of the product with x is below_i x_(i-1) + diagonal_i x_i + above_i x_(i+1). The three vectors have the
// same length; the first of below and the last of above are not used.
template <class Number>
struct ThreeDiagonals {
    std::vector<Number> below;
    std::vector<Number> diagonal;
    std::vector<Number> above;
};
using WideTridiagonal = ThreeDiagonals<WideReal>;
using WideComplexTridiagonal = ThreeDiagonals<WideComplex>;

template <class Number>
struct TridiagonalEigenpair {
    Number value;
    std::vector<Number> vector;  // the largest component is 1, up to a factor near 1
};
using WideEigenpair = TridiagonalEigenpair<WideReal>;
using WideComplexEigenpair = TridiagonalEigenpair<WideComplex>;

// The number of eigenvalues below x. The products above_i below_(i+1) must not be negative (domain_error): such
// a matrix has only real eigenvalues.
[[nodiscard]] auto tridiagonal_count_below(const WideTridiagonal& t, const WideReal& x) -> Result<std::size_t>;
// The eigenvalue with the given index from below, counted from 0, of a matrix as for tridiagonal_count_below.
[[nodiscard]] auto tridiagonal_eigenpair(const WideTridiagonal& t, std::size_t index) -> Result<WideEigenpair>;
// The eigenvalue that Newton's iteration finds from an approximation; the products may have any sign.
[[nodiscard]] auto tridiagonal_refined(const WideTridiagonal& t, const WideReal& approximation) -> Result<WideEigenpair>;
[[nodiscard]] auto tridiagonal_refined(const WideComplexTridiagonal& t, const WideComplex& approximation) -> Result<WideComplexEigenpair>;

inline constexpr std::size_t kMostRows = 1024;

// The eigenpair of the infinite matrix whose first rows make(size) returns: the size is doubled from start until
// the last components are below 2^-420 of the largest.
template <class Make, class Find>
[[nodiscard]] auto tridiagonal_limit(Make make, Find find, std::size_t start) -> decltype(find(make(start))) {
    for (std::size_t size = std::max<std::size_t>(start, 8); size <= kMostRows; size *= 2) {
        auto pair = find(make(size));
        if (!pair) {
            return pair;
        }
        const auto tail = std::ranges::max(pair->vector | std::views::drop(size - 2) | std::views::transform([](const auto& v) { return v.exponent(); }));
        if (tail < -420) {
            return pair;
        }
    }
    return std::unexpected(MathError::not_implemented);
}

}  // namespace nimblecas
