// Orthogonal multiwavelets: several scaling functions at once, with matrices as filter coefficients.
// @author Olumuyiwa Oluwasanmi
//
// J. S. Geronimo, D. P. Hardin, P. R. Massopust: Fractal functions and wavelet expansions based on several scaling
// functions. Journal of Approximation Theory 78 (1994), 373-401.
// C. K. Chui, J. Lian: A study of orthonormal multi-wavelets. Applied Numerical Mathematics 20 (1996), 273-298.
// B. K. Alpert: A class of bases in L2 for the sparse representation of integral operators. SIAM Journal on
// Mathematical Analysis 24 (1993), 246-262.

export module nimblecas.multiwavelets;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;

export namespace nimblecas::multiwavelets {

// The vector of the r scaling functions satisfies phi(x) = sqrt(2) sum_k low[k] phi(2x - k), and that of the r wavelets
// psi(x) = sqrt(2) sum_k high[k] phi(2x - k), with r x r matrices. All integer translates are orthonormal.
struct MultiwaveletBank {
    std::size_t multiplicity{};  // r
    std::size_t moments{};       // p: the wavelets are orthogonal to all polynomials of degree < p
    std::vector<RealMatrix> low;
    std::vector<RealMatrix> high;
    // Samples at (i + 1/2) / r, i < r, to the coefficients of one translate and back: exact for the polynomials of
    // degree < min(p, r). Orthogonal only by accident.
    RealMatrix from_samples;
    RealMatrix to_samples;
    friend auto operator==(const MultiwaveletBank&, const MultiwaveletBank&) -> bool = default;
};

// The bank of given filters: equally many low and high matrices, 1 .. 64, of one size up to 32. domain_error when the
// translates are not orthonormal within 1e-9, when the constants are not reproduced, or when the samples of polynomials
// do not determine the coefficients. A detail of a power of x below 1e-9 of its terms counts as 0 for `moments`.
[[nodiscard]] auto multiwavelet_bank(const std::vector<RealMatrix>& low, const std::vector<RealMatrix>& high) -> Result<MultiwaveletBank>;

// Two continuous scaling functions with the supports [0, 1] and [0, 2], both symmetric; p = 2.
[[nodiscard]] auto geronimo_hardin_massopust() -> Result<MultiwaveletBank>;
// Two scaling functions with the support [0, 2], one symmetric and one antisymmetric; p = 2.
[[nodiscard]] auto chui_lian() -> Result<MultiwaveletBank>;
// Alpert: the Legendre polynomials of degree < r on [0, 1], normalized; p = r, 1 .. 20 (domain_error). The supports of
// the translates do not overlap, so a finite signal has no ends to care for. The wavelet k = 1 .. r is orthogonal to the
// polynomials of degree < r + k - 1, even or odd about 1/2 like r + k - 1, and its product with x^(r+k-1) is positive.
[[nodiscard]] auto legendre_multiwavelets(std::size_t order) -> Result<MultiwaveletBank>;

// Row n holds the r coefficients of the translate n, from the samples n r .. n r + r - 1. domain_error unless the number
// of samples is a positive multiple of r.
[[nodiscard]] auto multiwavelet_coefficients(std::span<const double> samples, const MultiwaveletBank& bank) -> Result<RealMatrix>;
[[nodiscard]] auto multiwavelet_samples(const RealMatrix& coefficients, const MultiwaveletBank& bank) -> Result<std::vector<double>>;

struct MultiPyramid {
    std::vector<RealMatrix> details;  // finest first; details[l] has n / 2^(l+1) rows of r coefficients
    RealMatrix approx;
    friend auto operator==(const MultiPyramid&, const MultiPyramid&) -> bool = default;
};
// Periodic in the rows, whose number is a positive multiple of 2^levels, levels 1 .. 32; otherwise domain_error. The
// transform is orthogonal.
[[nodiscard]] auto multiwavelet_decompose(const RealMatrix& coefficients, const MultiwaveletBank& bank, std::size_t levels) -> Result<MultiPyramid>;
[[nodiscard]] auto multiwavelet_reconstruct(const MultiPyramid& pyramid, const MultiwaveletBank& bank) -> Result<RealMatrix>;

}  // namespace nimblecas::multiwavelets
