// NimbleCAS wavelet transforms across the modern family (ROADMAP §7 signal layer).
// @author Olumuyiwa Oluwasanmi
//
// Conforms to config/cpp_details.txt: C++23 modules, `import std`, trailing return
// types, no owning raw pointers, std::expected error handling (no exceptions),
// [[nodiscard]] throughout.
//
// ===========================================================================
// HONESTY BOUNDARY — read this before trusting a result.
// ===========================================================================
//   * ONLY the Haar transform (and its lifting realisation) is EXACT over the
//     rationals Q. It uses the UNNORMALISED Haar filters — the sum/difference
//     pair — so the 1/sqrt(2) orthonormal scaling is factored out and applied as
//     an integer (x2) rescale in the lifting. Reconstruction is EXACT: every
//     coefficient is a Rational and haar_idwt(haar_dwt(x)) == x bit-for-bit.
//   * EVERY OTHER family (Daubechies dbN, Symlets symN, Coiflets coifN,
//     biorthogonal bior/rbio) has IRRATIONAL filter coefficients. Those paths are
//     NUMERICAL (double). Perfect reconstruction holds to floating-point round-off,
//     NOT exactly. We do not — and must not — claim exactness for them.
//   * The continuous wavelets (Morlet, Ricker/Mexican-hat, Meyer, Shannon, complex
//     Gaussian) and the CWT are NUMERICAL (double / std::complex<double>).
//   * The biorthogonal transforms here are realised through their LIFTING
//     factorisation (the JPEG2000-style CDF 5/3 and CDF 9/7). Lifting is perfect-
//     reconstruction BY CONSTRUCTION (every predict/update step is exactly
//     invertible), so the round-trip is PR to round-off; for the 5/3 whose lifting
//     weights are dyadic (1/2, 1/4) the double round-trip is in fact bit-exact.
//     The tabulated bior filter PAIRS are exposed via biorthogonal_filters() for
//     inspection / sum-rule checks, but the transform is driven by the lifting.
//   * Directional multiscale systems — CURVELETS and SHEARLETS — need a 2D framing
//     (parabolic scaling, shear/rotation, wedge tiling of the frequency plane) that
//     is out of scope for this first module. They are HONEST not_implemented stubs;
//     they are NOT faked.
//
// Railway-oriented (Rule 32): every fallible entry point returns Result<T>. An
// odd-length signal where an even length is required -> domain_error; a mismatched
// approx/detail pairing -> domain_error; an unknown wavelet order -> not_implemented;
// a non-positive CWT scale -> domain_error.

export module nimblecas.wavelets;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.parallel;  // deterministic fork-join (order-preserving index map)

// ===========================================================================
// Internal (module-linkage) helpers — not exported.
// ===========================================================================

// ===========================================================================
// Public API.
// ===========================================================================
export namespace nimblecas::wavelets {

// ---------------------------------------------------------------------------
// HAAR — EXACT over the rationals Q (unnormalised sum/difference filters).
// ---------------------------------------------------------------------------
// Single decimated level: approx[i] = x[2i] + x[2i+1] (sum, the low band),
// detail[i] = x[2i] - x[2i+1] (difference, the high band). Keeping the 1/sqrt(2)
// factor out of the filters is exactly what makes the transform stay in Q.
struct HaarLevel {
    std::vector<Rational> approx;
    std::vector<Rational> detail;
};

[[nodiscard]] auto haar_dwt(std::span<const Rational> signal) -> Result<HaarLevel>;

// Exact inverse: x[2i] = (approx[i] + detail[i]) / 2, x[2i+1] = (approx[i] - detail[i]) / 2.
// The /2 is exact in Q, so haar_idwt(haar_dwt(x)) == x exactly.
[[nodiscard]] auto haar_idwt(std::span<const Rational> approx, std::span<const Rational> detail)
    -> Result<std::vector<Rational>>;

// Multi-level (Mallat pyramid): recursively transform the approximation band.
// details[0] is the finest (level-1) detail; approx is the final coarse band.
struct HaarDecomposition {
    std::vector<std::vector<Rational>> details;  // details[0] = finest ... last = coarsest
    std::vector<Rational> approx;                // final approximation band
};

[[nodiscard]] auto haar_dwt_multi(std::span<const Rational> signal, std::size_t levels)
    -> Result<HaarDecomposition>;

[[nodiscard]] auto haar_idwt_multi(const HaarDecomposition& decomp)
    -> Result<std::vector<Rational>>;

// ---------------------------------------------------------------------------
// HAAR via the LIFTING scheme (second generation) — EXACT over Q.
// ---------------------------------------------------------------------------
// Split / predict / update with a final integer rescale so the output is BIT-FOR-BIT
// identical to the sum/difference filter bank above:
//   split:   e = x[2i], o = x[2i+1]
//   predict: o <- o - e            (=> b - a)
//   update:  e <- e + o/2          (=> (a + b) / 2)
//   rescale: approx = 2 e = a + b,  detail = -o = a - b
// Every step is exactly invertible in Q, so this is perfect reconstruction and,
// by design, haar_lifting_forward == haar_dwt exactly.
[[nodiscard]] auto haar_lifting_forward(std::span<const Rational> signal) -> Result<HaarLevel>;

[[nodiscard]] auto haar_lifting_inverse(std::span<const Rational> approx,
                                        std::span<const Rational> detail)
    -> Result<std::vector<Rational>>;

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

// ---------------------------------------------------------------------------
// NUMERICAL decimated DWT / IDWT (periodic Mallat filter bank).
// ---------------------------------------------------------------------------
struct DwtLevel {
    std::vector<double> approx;
    std::vector<double> detail;
};

[[nodiscard]] auto dwt(std::span<const double> signal, const FilterBank& fb) -> Result<DwtLevel>;

[[nodiscard]] auto idwt(std::span<const double> approx, std::span<const double> detail_band,
                        const FilterBank& fb) -> Result<std::vector<double>>;

struct Decomposition {
    std::vector<std::vector<double>> details;  // finest .. coarsest
    std::vector<double> approx;
};

[[nodiscard]] auto dwt_multi(std::span<const double> signal, const FilterBank& fb,
                             std::size_t levels) -> Result<Decomposition>;

[[nodiscard]] auto idwt_multi(const Decomposition& decomp, const FilterBank& fb)
    -> Result<std::vector<double>>;

// ---------------------------------------------------------------------------
// STATIONARY / undecimated wavelet transform (SWT, a-trous) — NUMERICAL.
// ---------------------------------------------------------------------------
// No decimation: at level L the filters are dilated by inserting 2^(L-1)-1 zeros
// between taps (the "a trous" holes). Both output bands keep the FULL input length
// n — the defining length-invariance of the SWT.
struct SwtLevel {
    std::vector<double> approx;
    std::vector<double> detail;
};

[[nodiscard]] auto swt(std::span<const double> signal, const FilterBank& fb,
                       std::size_t level = 1) -> Result<SwtLevel>;

// ---------------------------------------------------------------------------
// WAVELET PACKET decomposition — NUMERICAL.
// ---------------------------------------------------------------------------
// Full binary tree: at each level BOTH the approximation and the detail band are
// split again. Returns the 2^level leaf subbands, left-to-right in natural order,
// each of length n / 2^level.
[[nodiscard]] auto wavelet_packet(std::span<const double> signal, const FilterBank& fb,
                                  std::size_t level) -> Result<std::vector<std::vector<double>>>;

// ---------------------------------------------------------------------------
// BIORTHOGONAL transforms via the LIFTING factorisation — NUMERICAL, PR by design.
// ---------------------------------------------------------------------------
// CDF 5/3 (bior2.2 / LeGall, the JPEG2000 reversible filter). Periodic lifting:
//   predict: d[i] = o[i] - (e[i] + e[i+1]) / 2
//   update:  s[i] = e[i] + (d[i-1] + d[i]) / 4
// Every step is exactly invertible; the weights are dyadic so the double round-trip
// is bit-exact. This is a genuine BIORTHOGONAL (not orthogonal) wavelet.
[[nodiscard]] auto cdf53_forward(std::span<const double> signal) -> Result<DwtLevel>;

[[nodiscard]] auto cdf53_inverse(std::span<const double> approx, std::span<const double> detail_band)
    -> Result<std::vector<double>>;

// Tabulated bior/rbio analysis+synthesis filter PAIRS for inspection (sum-rule /
// documentation). Currently the CDF 5/3 (bior2.2) pair; other orders are honestly
// reported as not_implemented rather than faked. Note these are provided as data;
// the working biorthogonal transform is cdf53_forward/inverse (the lifting).
[[nodiscard]] auto biorthogonal_filters(int recon_order, int decon_order) -> Result<FilterBank>;

// ---------------------------------------------------------------------------
// CONTINUOUS wavelets psi(t) — NUMERICAL — and the CWT.
// ---------------------------------------------------------------------------

// Complex Morlet: psi(t) = pi^{-1/4} (e^{i w0 t} - e^{-w0^2/2}) e^{-t^2/2}. The
// second term enforces the (near-)zero-mean admissibility condition.
[[nodiscard]] auto morlet(double t, double omega0 = 5.0) -> std::complex<double>;

// Real Morlet: the real part of the complex Morlet.
[[nodiscard]] auto morlet_real(double t, double omega0 = 5.0) -> double;

// Ricker / Mexican-hat (the negative second derivative of a Gaussian):
//   psi(t) = 2/(sqrt(3 sigma) pi^{1/4}) (1 - (t/sigma)^2) e^{-t^2/(2 sigma^2)}.
[[nodiscard]] auto ricker(double t, double sigma = 1.0) -> double;

// Shannon (sinc / band-pass) wavelet: psi(t) = (sin(2 pi t) - sin(pi t)) / (pi t),
// with the removable singularity psi(0) = 1.
[[nodiscard]] auto shannon(double t) -> double;

// Meyer frequency-domain magnitude window |hat_psi(w)| (the nu-smoothed band on
// [2pi/3, 8pi/3]); the e^{iw/2} phase is dropped. Exposed for spectral inspection.
[[nodiscard]] auto meyer_hat(double omega) -> double;

// Meyer wavelet psi(t), obtained by a bounded numerical quadrature of the inverse
// Fourier transform of the (band-limited, real-valued after phase folding) window:
//   psi(t) = (1/pi) integral_0^{8pi/3} M(w) cos(w (t + 1/2)) dw.
// NUMERICAL: the value is a quadrature approximation, not a closed form.
[[nodiscard]] auto meyer(double t) -> double;

// First-order complex Gaussian wavelet cgau1: the (normalised) first derivative of
// the modulated Gaussian g(t) = e^{-t^2} e^{-i t}, i.e. (-i - 2t) e^{-t^2} e^{-i t}.
[[nodiscard]] auto complex_gaussian(double t) -> std::complex<double>;

// Continuous wavelet transform over a scale grid:
//   W(a, b) = (1/sqrt(a)) Sum_t x[t] conj(psi((t - b)/a))
// evaluated at integer translations b = 0 .. n-1. Row i corresponds to scales[i];
// each row has n columns. NUMERICAL. A non-positive scale -> domain_error.
[[nodiscard]] auto cwt(std::span<const double> signal, std::span<const double> scales,
                       const std::function<std::complex<double>(double)>& psi)
    -> Result<std::vector<std::vector<std::complex<double>>>>;

[[nodiscard]] auto curvelet_transform_2d(std::span<const double> data,
                                         std::size_t rows,
                                         std::size_t cols)
    -> Result<std::vector<std::vector<double>>>;

[[nodiscard]] auto shearlet_transform_2d(std::span<const double> data,
                                         std::size_t rows,
                                         std::size_t cols)
    -> Result<std::vector<std::vector<double>>>;

// ===========================================================================
// PARALLEL acceleration — deterministic, order-preserving (reuses nimblecas.parallel).
// ===========================================================================
// These are ADDITIVE wrappers around the existing serial routines. Each independent
// unit of work — one signal in a batch, or one scale row of a CWT — is transformed by
// the SAME serial function, and the outputs are reassembled STRICTLY IN INPUT ORDER by
// parallel::transform_index (an order-preserving map: out[i] = fn(i)).
//
// DETERMINISM (why this is identical to serial regardless of thread count):
//   * transform_index writes each result into its OWN disjoint slot i and gathers them
//     back in ascending index order, so the returned sequence never depends on which
//     thread finished first or on how the work was chunked (the grain).
//   * The units are mutually INDEPENDENT — batch signals share nothing, CWT scale rows
//     share nothing — and every unit is computed by the unmodified serial routine, so
//     each out[i] is byte-for-byte what the serial call on input[i] produces.
//
// HONESTY BOUNDARY (unchanged from the top of this file):
//   * The Haar batch calls haar_dwt / haar_dwt_multi and therefore stays EXACT over Q.
//   * The db/sym/coif batch (dwt / dwt_multi) and the CWT are NUMERICAL (double /
//     std::complex<double>). The parallel form performs the SAME arithmetic in the SAME
//     order within each unit and units never interact, so it is bit-identical to the
//     serial numerical result. The parallelism buys WALL-CLOCK time only — never a
//     different (or "more accurate") number.
//
// PRECONDITION (CWT): psi must be safe to invoke concurrently for distinct arguments
// (stateless / pure, like the module's own morlet/ricker/... primitives). The batch
// entry points only read their const inputs, so they carry no extra precondition.
//
// Per-unit work here is COARSE (a whole DWT, or a whole O(n^2) convolution row), so the
// grain defaults to 1: every unit becomes an independent task and the backend
// auto-chunks. The grain affects scheduling ONLY, never the result.
inline constexpr std::size_t default_batch_grain = 1;

// ---- Haar batch (EXACT over Q) -------------------------------------------------------
// Single-level Haar DWT of many signals, in parallel, results in input order.
[[nodiscard]] auto parallel_dwt_batch(std::span<const std::vector<Rational>> signals,
                                      std::size_t grain = default_batch_grain)
    -> std::vector<Result<HaarLevel>>;

// Multi-level (Mallat) Haar decomposition of many signals, in parallel, in input order.
[[nodiscard]] auto parallel_dwt_multi_batch(std::span<const std::vector<Rational>> signals,
                                            std::size_t levels,
                                            std::size_t grain = default_batch_grain)
    -> std::vector<Result<HaarDecomposition>>;

// ---- Numerical db/sym/coif batch (NUMERICAL, bit-identical to serial) ----------------
// Single-level periodic DWT of many signals under one filter bank, in parallel, in order.
[[nodiscard]] auto parallel_dwt_batch(std::span<const std::vector<double>> signals,
                                      const FilterBank& fb,
                                      std::size_t grain = default_batch_grain)
    -> std::vector<Result<DwtLevel>>;

// Multi-level periodic decomposition of many signals, in parallel, in input order.
[[nodiscard]] auto parallel_dwt_multi_batch(std::span<const std::vector<double>> signals,
                                            const FilterBank& fb, std::size_t levels,
                                            std::size_t grain = default_batch_grain)
    -> std::vector<Result<Decomposition>>;

// ---- Parallel CWT (NUMERICAL, bit-identical to serial cwt) ---------------------------
// Each scale row is an independent convolution
//   W(a, b) = (1/sqrt(a)) Sum_t x[t] conj(psi((t - b)/a)),  b = 0 .. n-1,
// so the rows are computed in parallel and reassembled in scale order. The result is
// element-for-element identical to serial cwt. A non-positive scale yields a per-row
// domain_error which is surfaced as the overall error at the FIRST offending scale
// (index order), exactly matching serial cwt's per-scale guard.
[[nodiscard]] auto parallel_cwt(std::span<const double> signal, std::span<const double> scales,
                                const std::function<std::complex<double>(double)>& psi,
                                std::size_t grain = default_batch_grain)
    -> Result<std::vector<std::vector<std::complex<double>>>>;

// ---------------------------------------------------------------------------
// MULTIDIMENSIONAL SEPARABLE DWT / IDWT (2D Exact Haar over Q, 2D & N-D Numerical)
// ---------------------------------------------------------------------------

struct HaarLevel2D {
    std::vector<Rational> ll;
    std::vector<Rational> lh;
    std::vector<Rational> hl;
    std::vector<Rational> hh;
    std::size_t rows{0};  // subband rows == orig_rows / 2
    std::size_t cols{0};  // subband cols == orig_cols / 2
};

[[nodiscard]] auto haar_dwt_2d(std::span<const Rational> data,
                               std::size_t rows,
                               std::size_t cols) -> Result<HaarLevel2D>;

[[nodiscard]] auto haar_idwt_2d(const HaarLevel2D& level) -> Result<std::vector<Rational>>;

struct WaveletLevel2D {
    std::vector<double> ll;
    std::vector<double> lh;
    std::vector<double> hl;
    std::vector<double> hh;
    std::size_t rows{0};
    std::size_t cols{0};
};

[[nodiscard]] auto dwt_2d(std::span<const double> data,
                          std::size_t rows,
                          std::size_t cols,
                          const FilterBank& fb) -> Result<WaveletLevel2D>;

[[nodiscard]] auto idwt_2d(const WaveletLevel2D& level, const FilterBank& fb)
    -> Result<std::vector<double>>;

struct NdWaveletTensor {
    std::vector<double> data;
    std::vector<std::size_t> shape;
};

[[nodiscard]] auto dwt_nd(std::span<const double> data,
                          std::span<const std::size_t> shape,
                          const FilterBank& fb) -> Result<NdWaveletTensor>;

[[nodiscard]] auto idwt_nd(const NdWaveletTensor& tensor, const FilterBank& fb)
    -> Result<std::vector<double>>;
}  // namespace nimblecas::wavelets
