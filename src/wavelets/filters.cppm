// The filters of orthogonal wavelets: Daubechies, symlets, coiflets, and checks of a filter.
// @author Olumuyiwa Oluwasanmi
//
// The coefficients are irrational; the tables hold them as doubles.

export module nimblecas.wavelets.filters;

import std;
import nimblecas.core;

export namespace nimblecas::wavelets {

// ---------------------------------------------------------------------------
// NUMERICAL orthogonal filter banks (Daubechies / Symlet / Coiflet).
// ---------------------------------------------------------------------------
// analysis_lo/analysis_hi are the decomposition filters; synthesis_lo/synthesis_hi
// are the reconstruction filters used by the transpose-convolution synthesis. For an
// ORTHOGONAL wavelet the synthesis filters equal the analysis filters (the synthesis
// is the adjoint of analysis). Coefficients are IRRATIONAL — this is numerical.
struct FilterBank {
    std::vector<double> analysis_lo;
    std::vector<double> analysis_hi;
    std::vector<double> synthesis_lo;
    std::vector<double> synthesis_hi;
};

enum class Family : std::uint8_t { daubechies, symlet, coiflet };

// Build an orthogonal filter bank from a low-pass analysis filter (analysis_lo).
[[nodiscard]] auto make_orthogonal(std::vector<double> lo) -> FilterBank;

[[nodiscard]] auto daubechies(int order) -> Result<FilterBank>;

[[nodiscard]] auto symlet(int order) -> Result<FilterBank>;

[[nodiscard]] auto coiflet(int order) -> Result<FilterBank>;

[[nodiscard]] auto orthogonal_filters(Family fam, int order) -> Result<FilterBank>;

// ---- sum-rule / orthogonality diagnostics (all NUMERICAL) ----

// Low-pass sum rule: Sum h_k should equal sqrt(2) for a normalised scaling filter.
[[nodiscard]] auto lowpass_sum(std::span<const double> h) -> double;

// Vanishing-moment test on the LOW-PASS filter as the task states it:
//   Sum_k (-1)^k k^m h_k == 0 for m = 0 .. p-1 (p vanishing moments).
[[nodiscard]] auto lowpass_alternating_moment(std::span<const double> h, int m) -> double;

// Equivalent high-pass moment: Sum_k k^m g_k, which vanishes for m = 0 .. p-1.
[[nodiscard]] auto highpass_moment(std::span<const double> g, int m) -> double;

// Double-shift autocorrelation of the low-pass minus the Kronecker delta:
//   ( Sum_k h_k h_{k+2m} ) - delta_{m,0}. Should be ~0 for an orthonormal filter.
[[nodiscard]] auto orthogonality_defect(std::span<const double> h, int m) -> double;

}  // namespace nimblecas::wavelets
