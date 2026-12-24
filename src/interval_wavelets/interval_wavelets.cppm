// Orthogonal wavelets on an interval: the edge filters of Cohen, Daubechies and Vial.
// @author Olumuyiwa Oluwasanmi
//
// A. Cohen, I. Daubechies, P. Vial: Wavelets on the interval and fast wavelet transforms. Applied and Computational
// Harmonic Analysis 1 (1993), 54-81.

export module nimblecas.interval_wavelets;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.wavelet_design;

export namespace nimblecas::interval_wavelets {

// The largest number of vanishing moments: 10, filters of 20 taps.
inline constexpr std::size_t kMaxMoments = 10;

// The filters at one end, for N vanishing moments. Coefficients are counted from that end inwards, so both ends look
// alike. Row k belongs to the edge function k, whose support is [0, N + k]; it has the entries 0 .. N + 2k.
struct EdgeFilters {
    RealMatrix low;           // N x (3N - 1): the edge scaling functions
    RealMatrix high;          // N x (3N - 1): the edge wavelets
    RealMatrix from_samples;  // N x N: the first N samples of a function to its edge coefficients
    RealMatrix to_samples;    // its inverse
    friend auto operator==(const EdgeFilters&, const EdgeFilters&) -> bool = default;
};
struct IntervalBank {
    std::size_t moments{};     // N
    std::vector<double> low;   // 2N taps; the interior coefficient k is the sum of low[i] x[2k - N + 1 + i]
    std::vector<double> high;  // high[i] = (-1)^i low[2N - 1 - i]
    EdgeFilters left;
    EdgeFilters right;
    friend auto operator==(const IntervalBank&, const IntervalBank&) -> bool = default;
};
// From an orthogonal low-pass filter of 2N taps, sum sqrt(2), whose wavelet has N vanishing moments: analysis_lo of
// wavelets::daubechies or wavelets::symlet. The taps may be rounded; they are first made exact to 440 bits, and all
// filters are computed with 512 bits and rounded once. domain_error for any other filter (a coiflet has fewer moments
// than half its length), not_implemented for N > kMaxMoments.
[[nodiscard]] auto interval_bank(std::span<const double> low_pass) -> Result<IntervalBank>;

// What the first and the last N numbers of a signal are. samples: values like the others; they are changed into edge
// coefficients first, so that a polynomial of degree < N has details 0 up to the ends, but the transform is no longer
// orthogonal. coefficients: the signal is taken as it is, and the transform is orthogonal.
enum class EndValues : std::uint8_t { samples, coefficients };

// The number of levels for a signal of n numbers: each halves an even length of at least 4N.
[[nodiscard]] auto interval_levels(std::size_t n, std::size_t moments) -> std::size_t;
// n numbers become n numbers: details[l] has n / 2^(l+1) entries, the first N from the left edge, the last N from the
// right one. domain_error unless 1 <= levels <= interval_levels(n, N).
[[nodiscard]] auto interval_decompose(std::span<const double> x, const IntervalBank& bank, std::size_t levels, EndValues ends)
    -> Result<wavelet_design::Pyramid>;
[[nodiscard]] auto interval_reconstruct(const wavelet_design::Pyramid& pyramid, const IntervalBank& bank, EndValues ends)
    -> Result<std::vector<double>>;

}  // namespace nimblecas::interval_wavelets
