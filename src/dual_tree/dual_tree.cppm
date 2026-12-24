// The dual-tree complex wavelet transform, with pairs of wavelet bases that are nearly Hilbert transforms of each other.
// @author Olumuyiwa Oluwasanmi
//
// N. Kingsbury: Complex wavelets for shift invariant analysis and filtering of signals. Applied and Computational
// Harmonic Analysis 10 (2001), 234-253.
// I. W. Selesnick: The design of approximate Hilbert transform pairs of wavelet bases. IEEE Transactions on Signal
// Processing 50 (2002), 1144-1152.

export module nimblecas.dual_tree;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;

export namespace nimblecas::dual_tree {

// Two orthonormal low-pass filters of 2(K + L) taps with the sum sqrt(2).
struct HilbertPair {
    std::vector<double> low_a;
    std::vector<double> low_b;
    friend auto operator==(const HilbertPair&, const HilbertPair&) -> bool = default;
};
// The pair of Selesnick with K = moments vanishing moments and the flatness L of the delay of half a sample between the
// filters, both 1 .. 12, otherwise domain_error. Of all filters with the same absolute frequency response these have
// their zeros within the unit circle. The taps are computed with 512 bits and rounded once.
[[nodiscard]] auto hilbert_pair(std::size_t moments, std::size_t flatness) -> Result<HilbertPair>;

// Tree a uses `first` on the first level and low_a on the others; tree b uses `first` one sample later, then low_b.
// The high-pass filters are high[i] = (-1)^i low[size - 1 - i].
struct DualTreeBank {
    std::vector<double> first;
    HilbertPair pair;
    friend auto operator==(const DualTreeBank&, const DualTreeBank&) -> bool = default;
};
// `first` is any orthonormal low-pass filter of at most 128 taps, such as analysis_lo of wavelets::daubechies.
// domain_error when the products of its even shifts differ from 0 or 1 by more than 1e-9.
[[nodiscard]] auto dual_tree_bank(std::span<const double> first, std::size_t moments, std::size_t flatness) -> Result<DualTreeBank>;

// --- One dimension ------------------------------------------------------------------------------

struct ComplexPyramid {
    std::vector<ComplexVector> details;  // finest first; details[l] has n / 2^(l+1) coefficients
    ComplexVector approx;
    friend auto operator==(const ComplexPyramid&, const ComplexPyramid&) -> bool = default;
};
// The signal is continued periodically, and its length is a positive multiple of 2^levels, levels 1 .. 32. Every
// coefficient is the sum of x times (psi_a + i psi_b) / sqrt(2), where the wavelets of the two trees are real. From the
// second level on psi_a + i psi_b has nearly no negative frequencies; on the first level a sixth of its energy is
// there. The sum of the squared absolute values of all coefficients is that of the signal.
[[nodiscard]] auto dual_tree_decompose(std::span<const double> x, const DualTreeBank& bank, std::size_t levels) -> Result<ComplexPyramid>;
// The signal whose coefficients are nearest to the given ones: the inverse, when they come from a signal.
[[nodiscard]] auto dual_tree_reconstruct(const ComplexPyramid& pyramid, const DualTreeBank& bank) -> Result<std::vector<double>>;

// --- Two dimensions -----------------------------------------------------------------------------

struct OrientedPyramid {
    // Finest first, six matrices for each level. 0, 1: low-pass along the columns and high-pass along the rows, structures
    // near the vertical; 2, 3: high-pass along the columns, near the horizontal; 4, 5: high-pass along both, diagonal.
    // The first of each two has frequencies of the same sign along rows and columns, the second of opposite signs.
    std::vector<std::vector<DenseMatrix>> details;
    std::vector<DenseMatrix> approx;  // two matrices, in the same order
    friend auto operator==(const OrientedPyramid&, const OrientedPyramid&) -> bool = default;
};
// Rows and columns as in one dimension; the energy is kept.
[[nodiscard]] auto dual_tree_decompose_2d(const RealMatrix& x, const DualTreeBank& bank, std::size_t levels) -> Result<OrientedPyramid>;
[[nodiscard]] auto dual_tree_reconstruct_2d(const OrientedPyramid& pyramid, const DualTreeBank& bank) -> Result<RealMatrix>;

}  // namespace nimblecas::dual_tree
