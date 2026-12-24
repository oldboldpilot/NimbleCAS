// NimbleCAS digital filters: windows, IIR and FIR design, forms, responses and filtering.
// @author Olumuyiwa Oluwasanmi
//
// Frequencies of digital filters are fractions of the Nyquist frequency, in (0, 1), as in
// scipy.signal. Coefficients of a digital transfer function are in powers of z^-1.

export module nimblecas.filters;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;

export namespace nimblecas::filters {

// Every function refuses empty, NaN or infinite input with domain_error, a result outside the
// range of double with overflow, and a size beyond its stated limit with not_implemented.

// --- Forms -------------------------------------------------------------------

// gain prod (z - zeros) / prod (z - poles). Complex roots come with their conjugates.
struct Zpk {
    std::vector<std::complex<double>> zeros;
    std::vector<std::complex<double>> poles;
    double gain{1.0};
};
// (b0 + b1 z^-1 + b2 z^-2) / (1 + a1 z^-1 + a2 z^-2). A filter is the product of its sections.
struct Section {
    double b0{1.0};
    double b1{};
    double b2{};
    double a1{};
    double a2{};
    friend auto operator==(const Section&, const Section&) -> bool = default;
};
struct TransferFunction {
    std::vector<double> b;
    std::vector<double> a;
};
// x' = A x + B u, y = C x + D u, one input and one output. A is a list of rows.
struct StateSpace {
    std::vector<std::vector<double>> a;
    std::vector<double> b;
    std::vector<double> c;
    double d{};
};

// --- Windows -----------------------------------------------------------------
// Symmetric windows of n points (scipy.signal.windows with sym=True), n in [1, 2^20].
// One point is {1}.

[[nodiscard]] auto hann_window(std::size_t n) -> Result<std::vector<double>>;
[[nodiscard]] auto hamming_window(std::size_t n) -> Result<std::vector<double>>;
[[nodiscard]] auto blackman_window(std::size_t n) -> Result<std::vector<double>>;
[[nodiscard]] auto blackman_harris_window(std::size_t n) -> Result<std::vector<double>>;
[[nodiscard]] auto nuttall_window(std::size_t n) -> Result<std::vector<double>>;
[[nodiscard]] auto flat_top_window(std::size_t n) -> Result<std::vector<double>>;
// I0(beta sqrt(1 - r^2)) / I0(beta); beta in [0, 700].
[[nodiscard]] auto kaiser_window(std::size_t n, double beta) -> Result<std::vector<double>>;
// Cosine tapers over a fraction alpha in [0, 1] of the window.
[[nodiscard]] auto tukey_window(std::size_t n, double alpha) -> Result<std::vector<double>>;
[[nodiscard]] auto gaussian_window(std::size_t n, double deviation) -> Result<std::vector<double>>;
// Dolph-Chebyshev: side lobes at -attenuation dB, attenuation in [0, 300]. n <= 2^16.
[[nodiscard]] auto chebyshev_window(std::size_t n, double attenuation_db)
    -> Result<std::vector<double>>;

struct Tapers {
    std::vector<std::vector<double>> tapers;  // unit energy, most concentrated first
    std::vector<double> concentrations;       // fraction of the energy inside [-W, W]
};
// Discrete prolate spheroidal sequences of half bandwidth W = half_bandwidth / n cycles per
// sample, 0 < half_bandwidth < n/2, count in [1, n], n in [2, 4096]. Even-numbered tapers sum
// to a positive number; odd ones start positive (scipy.signal.windows.dpss).
[[nodiscard]] auto dpss_windows(std::size_t n, double half_bandwidth, std::size_t count)
    -> Result<Tapers>;

// --- IIR design --------------------------------------------------------------

enum class Family : std::uint8_t { butterworth, chebyshev1, chebyshev2, elliptic, bessel };
enum class Band : std::uint8_t { lowpass, highpass, bandpass, bandstop };

struct IirSpec {
    Family family{Family::butterworth};
    Band band{Band::lowpass};
    std::size_t order{2};            // of the analog prototype, 1 .. 64 (Bessel 40)
    double low{0.5};                 // cutoff, or lower edge of a band
    double high{};                   // upper edge; bandpass and bandstop only
    double passband_ripple_db{1.0};  // chebyshev1 and elliptic
    double stopband_db{40.0};        // chebyshev2 and elliptic
};

// The lowpass prototype with edge 1 rad/s. Butterworth and Bessel are -3 dB there, chebyshev1
// and elliptic are at the passband ripple, chebyshev2 at the stopband attenuation. The DC gain
// is 1, or 10^(-ripple/20) for even-order chebyshev1 and elliptic. Ripple and attenuation are above 0 and at most 300 dB, the
// ripple below the attenuation; domain_error otherwise, and for an elliptic filter whose ratio
// sqrt((10^(ripple/10) - 1) / (10^(attenuation/10) - 1)) is not above 1e-150.
[[nodiscard]] auto analog_prototype(Family family, std::size_t order, double passband_ripple_db,
                                    double stopband_db) -> Result<Zpk>;
// Analog frequency transformations of a lowpass with edge 1.
[[nodiscard]] auto to_lowpass(const Zpk& prototype, double frequency) -> Result<Zpk>;
[[nodiscard]] auto to_highpass(const Zpk& prototype, double frequency) -> Result<Zpk>;
[[nodiscard]] auto to_bandpass(const Zpk& prototype, double centre, double bandwidth) -> Result<Zpk>;
[[nodiscard]] auto to_bandstop(const Zpk& prototype, double centre, double bandwidth) -> Result<Zpk>;
// The bilinear map s = 2 rate (z - 1) / (z + 1).
[[nodiscard]] auto bilinear_transform(const Zpk& analog, double rate) -> Result<Zpk>;
// h[n] = period h_a(n period). Needs more poles than zeros and distinct poles.
[[nodiscard]] auto impulse_invariance(const TransferFunction& analog, double period)
    -> Result<TransferFunction>;
// A digital filter: prototype, pre-warped band transformation, bilinear map. domain_error for a
// cutoff outside (0, 1); inexact when a pole cannot be told from the unit circle.
[[nodiscard]] auto design_iir(const IirSpec& spec) -> Result<Zpk>;

struct OrderEstimate {
    std::size_t order{};
    double low{};  // the edges to give design_iir
    double high{};
};
// The order (at most 64, else not_implemented) meeting at most passband_db of loss up to the
// passband edges and at least stopband_db from the stopband edges. The high edges are used by
// bandpass and bandstop only. Bessel filters have no such estimate (not_implemented). For
// bandstop the order is sufficient but need not be the smallest.
[[nodiscard]] auto iir_order(Family family, Band band, double pass_low, double pass_high,
                             double stop_low, double stop_high, double passband_db,
                             double stopband_db) -> Result<OrderEstimate>;
// Second-order notch and peak at `frequency` with the given quality factor (scipy iirnotch and
// iirpeak).
[[nodiscard]] auto notch_filter(double frequency, double quality) -> Result<Section>;
[[nodiscard]] auto peak_filter(double frequency, double quality) -> Result<Section>;

// --- Conversions -------------------------------------------------------------

// Coefficients of the expanded products. inexact when the expanded form no longer reproduces
// the response to 1e-6: use sections for high orders. At most 64 roots.
[[nodiscard]] auto zpk_to_transfer(const Zpk& f) -> Result<TransferFunction>;
// Roots from the companion matrix; not_converged when they do not reproduce the coefficients.
[[nodiscard]] auto transfer_to_zpk(const TransferFunction& f) -> Result<Zpk>;
// Poles paired with the nearest zeros, the sharpest pair last. Needs no more zeros than poles.
// At most 256 poles. The coefficients are doubles: with a pole at the distance d from z = 1 the response near
// that point keeps about 1e-16 / d^2 of relative accuracy.
[[nodiscard]] auto zpk_to_sections(const Zpk& f) -> Result<std::vector<Section>>;
[[nodiscard]] auto sections_to_zpk(std::span<const Section> sections) -> Result<Zpk>;
// The controllable canonical form; a[0] != 0.
[[nodiscard]] auto transfer_to_state_space(const TransferFunction& f) -> Result<StateSpace>;
// From the characteristic polynomials of A and A - B C. At most 32 states; inexact when the
// result no longer reproduces the response.
[[nodiscard]] auto state_space_to_transfer(const StateSpace& s) -> Result<TransferFunction>;

// --- Responses and stability -------------------------------------------------

// H(exp(i w)) for w in radians per sample. undefined_value at a pole.
[[nodiscard]] auto sections_response(std::span<const Section> sections, std::span<const double> omega)
    -> Result<std::vector<std::complex<double>>>;
[[nodiscard]] auto zpk_response(const Zpk& f, std::span<const double> omega)
    -> Result<std::vector<std::complex<double>>>;
[[nodiscard]] auto transfer_response(const TransferFunction& f, std::span<const double> omega)
    -> Result<std::vector<std::complex<double>>>;
[[nodiscard]] auto state_space_response(const StateSpace& s, std::span<const double> omega)
    -> Result<std::vector<std::complex<double>>>;
// Group delay in samples. undefined_value where a section has a zero or pole on the circle.
[[nodiscard]] auto group_delay(std::span<const Section> sections, std::span<const double> omega)
    -> Result<std::vector<double>>;
[[nodiscard]] auto impulse_response(std::span<const Section> sections, std::size_t count)
    -> Result<std::vector<double>>;

// Whether every root of a0 z^n + .. + an lies strictly inside the unit circle, by Jury's
// recursion in exact arithmetic on the given doubles, so there is no doubtful case. a0 != 0,
// n <= 32.
[[nodiscard]] auto jury_stable(std::span<const double> denominator) -> Result<bool>;
[[nodiscard]] auto jury_stable_exact(std::span<const Rational> denominator) -> Result<bool>;
[[nodiscard]] auto sections_stable(std::span<const Section> sections) -> Result<bool>;
// Zeros outside the unit circle reflected inside, the magnitude response unchanged.
[[nodiscard]] auto minimum_phase(const Zpk& f) -> Result<Zpk>;

// --- Lattice -----------------------------------------------------------------

// The reflection coefficients of a0 + a1 z^-1 + ..; undefined_value when one of them is +-1
// and the recursion stops.
[[nodiscard]] auto reflection_coefficients(std::span<const double> polynomial)
    -> Result<std::vector<double>>;
// The monic polynomial with these reflection coefficients. At most 256.
[[nodiscard]] auto from_reflection_coefficients(std::span<const double> k)
    -> Result<std::vector<double>>;
// The FIR lattice A(z) and the all-pole lattice 1 / A(z), from a state of rest.
[[nodiscard]] auto lattice_fir(std::span<const double> k, std::span<const double> x)
    -> Result<std::vector<double>>;
[[nodiscard]] auto lattice_all_pole(std::span<const double> k, std::span<const double> x)
    -> Result<std::vector<double>>;

// --- Filtering ---------------------------------------------------------------

struct Filtered {
    std::vector<double> output;
    std::vector<std::array<double, 2>> state;  // one per section, direct form II transposed
};
// An empty state means at rest; otherwise one pair per section. Passing the returned state to
// the next call continues the signal.
[[nodiscard]] auto filter_sections(std::span<const Section> sections, std::span<const double> x,
                                   std::span<const std::array<double, 2>> state) -> Result<Filtered>;
// The state after a long run of ones (scipy sosfilt_zi). undefined_value with a pole at z = 1.
[[nodiscard]] auto steady_state(std::span<const Section> sections)
    -> Result<std::vector<std::array<double, 2>>>;
// Forward and backward with odd extension at both ends (scipy sosfiltfilt): zero phase, the
// magnitude squared. x must be longer than the extension, 3 (2 sections + 1 - m) samples, m the smaller of the
// numbers of sections with b2 = 0 and with a2 = 0.
[[nodiscard]] auto filter_forward_backward(std::span<const Section> sections,
                                           std::span<const double> x) -> Result<std::vector<double>>;
// y[n] = (sum b[k] x[n-k] - sum_{k>0} a[k] y[n-k]) / a[0], from rest.
[[nodiscard]] auto filter_transfer(const TransferFunction& f, std::span<const double> x)
    -> Result<std::vector<double>>;

// --- FIR design --------------------------------------------------------------

// The window method (scipy firwin): the ideal filter with these cutoffs, times `window`, whose
// length is the number of taps, scaled to gain 1 in the first passband. pass_zero says whether
// DC is passed. An even number of taps cannot pass Nyquist (domain_error).
[[nodiscard]] auto fir_from_window(std::span<const double> window, std::span<const double> cutoffs,
                                   bool pass_zero) -> Result<std::vector<double>>;
// Frequency sampling (scipy firwin2 with a Hamming window): frequencies from 0 to 1, not
// decreasing, and the gains there. An even number of taps needs gain 0 at 1.
[[nodiscard]] auto fir_frequency_sampling(std::size_t taps, std::span<const double> frequencies,
                                          std::span<const double> gains)
    -> Result<std::vector<double>>;
// Linear phase, odd number of taps (at most 513): minimizes the integral of
// weight (A - desired)^2 over the bands (scipy firls). `edges` are pairs, `desired` gives the
// value at each edge, `weights` one per band. not_converged when the system is singular.
[[nodiscard]] auto fir_least_squares(std::size_t taps, std::span<const double> edges,
                                     std::span<const double> desired, std::span<const double> weights)
    -> Result<std::vector<double>>;

struct MinimaxFir {
    std::vector<double> taps;
    std::vector<double> extrema;  // frequencies where the weighted error alternates
    double max_error{};           // largest weighted error on the bands
    // The error alternates in sign at the extrema with at least this size, so by de la Vallee
    // Poussin's theorem no filter of this length has a smaller maximum: max_error is within a
    // factor max_error / lower_bound of the optimum.
    double lower_bound{};
};
// Parks and McClellan: linear phase, symmetric taps (2 .. 257), a constant `desired` and
// `weights` per band. An even number of taps cannot have a band reaching 1 with a non-zero
// value. not_converged unless max_error <= 1.01 lower_bound, checked on the returned taps.
[[nodiscard]] auto fir_minimax(std::size_t taps, std::span<const double> edges,
                               std::span<const double> desired, std::span<const double> weights)
    -> Result<MinimaxFir>;

// --- Smoothing ---------------------------------------------------------------

// The weights giving the derivative'th derivative, at the centre, of the least-squares
// polynomial of degree `degree` < window, window odd and <= 1001, for unit sample spacing,
// applied as a convolution (scipy savgol_coeffs).
[[nodiscard]] auto savitzky_golay_coefficients(std::size_t window, std::size_t degree,
                                               std::size_t derivative) -> Result<std::vector<double>>;
// scipy savgol_filter with mode "interp": the ends come from the polynomial fitted to the first
// and last window. x must be at least as long as the window.
[[nodiscard]] auto savitzky_golay(std::span<const double> x, std::size_t window, std::size_t degree,
                                  std::size_t derivative) -> Result<std::vector<double>>;

// --- Multirate ---------------------------------------------------------------

// Insert up-1 zeros, filter with h, keep every down'th sample, in polyphase form
// (scipy upfirdn). At most 2^24 output samples.
[[nodiscard]] auto upsample_filter_downsample(std::span<const double> h, std::span<const double> x,
                                              std::size_t up, std::size_t down)
    -> Result<std::vector<double>>;
// taps[i], i = phase mod count, for phase 0 .. count-1.
[[nodiscard]] auto polyphase_components(std::span<const double> taps, std::size_t count)
    -> Result<std::vector<std::vector<double>>>;
// Rational rate change up/down with a Kaiser (beta 5) lowpass and no delay (scipy
// resample_poly); ceil(n up / down) samples. up and down at most 4096.
[[nodiscard]] auto resample(std::span<const double> x, std::size_t up, std::size_t down)
    -> Result<std::vector<double>>;
// Every q'th sample after a zero-phase Hamming lowpass of 20 q + 1 taps.
[[nodiscard]] auto decimate(std::span<const double> x, std::size_t q) -> Result<std::vector<double>>;
// resample(x, factor, 1).
[[nodiscard]] auto interpolate(std::span<const double> x, std::size_t factor)
    -> Result<std::vector<double>>;

// --- Two-channel filter banks ------------------------------------------------

struct FilterBank {
    std::vector<double> analysis_low;
    std::vector<double> analysis_high;
    std::vector<double> synthesis_low;
    std::vector<double> synthesis_high;
};
struct BankCheck {
    std::size_t delay{};       // samples
    double gain{};             // of the delayed copy of the input
    double distortion{};       // largest other coefficient of (H0 G0 + H1 G1) / 2
    double alias{};            // largest coefficient of (H0(-z) G0 + H1(-z) G1) / 2
};
// The bank synthesis_low = reversed h0, analysis_high = (-1)^n synthesis_low,
// synthesis_high = -(-1)^n h0. It reconstructs when h0 is orthogonal to its even shifts.
[[nodiscard]] auto orthogonal_bank(std::span<const double> h0) -> Result<FilterBank>;
[[nodiscard]] auto check_bank(const FilterBank& bank) -> Result<BankCheck>;
struct Subbands {
    std::vector<double> low;
    std::vector<double> high;
};
// Filtering over the whole support of the signal, then every second sample, for every length.
[[nodiscard]] auto bank_analysis(const FilterBank& bank, std::span<const double> x)
    -> Result<Subbands>;
// `length` samples of the reconstruction with the bank's delay and gain removed. inexact when
// check_bank shows that the bank does not reconstruct (relative error above 1e-9).
[[nodiscard]] auto bank_synthesis(const FilterBank& bank, const Subbands& bands, std::size_t length)
    -> Result<std::vector<double>>;

}  // namespace nimblecas::filters
