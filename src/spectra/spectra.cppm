// NimbleCAS spectral estimation and time-frequency analysis (numerical).
// @author Olumuyiwa Oluwasanmi

export module nimblecas.spectra;

import std;
import nimblecas.core;

export namespace nimblecas::spectra {

// Frequencies are in the units of the sampling rate `rate`; a sample spacing is 1 / rate. Every
// function refuses empty, NaN or infinite input with domain_error, a result outside the range of
// double with overflow, and more than 2^20 samples with not_implemented.

struct Spectrum {
    std::vector<double> frequencies;
    std::vector<double> power;
};

// --- Non-parametric estimates ------------------------------------------------
// One-sided power spectral densities at k rate / n, k = 0 .. n/2, without detrending: the sum of
// power times the bin width is the window-weighted mean square (scipy.signal with
// detrend=False, scaling="density").

[[nodiscard]] auto periodogram(std::span<const double> x, std::span<const double> window,
                               double rate) -> Result<Spectrum>;
// The average of the periodograms of segments of window.size() samples overlapping by `overlap`.
[[nodiscard]] auto welch(std::span<const double> x, std::span<const double> window,
                         std::size_t overlap, double rate) -> Result<Spectrum>;
// welch with a rectangular window and no overlap.
[[nodiscard]] auto bartlett(std::span<const double> x, std::size_t segment, double rate)
    -> Result<Spectrum>;

struct Multitaper {
    Spectrum spectrum;
    std::vector<double> degrees_of_freedom;  // per frequency
};
// Thomson's estimate with `tapers` prolate sequences of half bandwidth `half_bandwidth` bins and
// his adaptive weights. 2 <= n <= 4096.
[[nodiscard]] auto multitaper(std::span<const double> x, double half_bandwidth, std::size_t tapers,
                              double rate) -> Result<Multitaper>;
// The Lomb-Scargle periodogram of samples at arbitrary times, at angular frequencies > 0
// (scipy.signal.lombscargle, unnormalized; the mean is not removed). At most 2^24 products.
[[nodiscard]] auto lomb_scargle(std::span<const double> times, std::span<const double> values,
                                std::span<const double> angular_frequencies)
    -> Result<std::vector<double>>;

struct CrossSpectrum {
    std::vector<double> frequencies;
    std::vector<std::complex<double>> power;
};
// Welch's average of conj(X) Y (scipy.signal.csd with detrend=False).
[[nodiscard]] auto cross_spectrum(std::span<const double> x, std::span<const double> y,
                                  std::span<const double> window, std::size_t overlap, double rate)
    -> Result<CrossSpectrum>;
// |Sxy|^2 / (Sxx Syy) in [0, 1]; needs at least two segments. A bin where a signal has no power
// is undefined_value.
[[nodiscard]] auto coherence(std::span<const double> x, std::span<const double> y,
                             std::span<const double> window, std::size_t overlap, double rate)
    -> Result<Spectrum>;

// --- Autoregressive models ----------------------------------------------------

// sum_{n} x[n] x[n+k] / N for k = 0 .. lags (the biased estimate).
[[nodiscard]] auto autocorrelation(std::span<const double> x, std::size_t lags)
    -> Result<std::vector<double>>;

struct ArModel {
    std::vector<double> coefficients;  // 1, a1 .. ap: x[n] + a1 x[n-1] + .. = e[n]
    double variance{};                 // of e
    std::vector<double> reflection;    // empty for the covariance methods
};
// The Toeplitz system of the autocorrelation r[0 .. order]. domain_error when r is not a
// positive definite sequence. order <= 512. The recursion is levinson_durbin of nimblecas.timeseries, whose
// coefficients have the other sign.
[[nodiscard]] auto levinson_durbin(std::span<const double> r) -> Result<ArModel>;
// levinson_durbin of the biased autocorrelation: the autocorrelation method of linear
// prediction. The model is stable.
[[nodiscard]] auto yule_walker(std::span<const double> x, std::size_t order) -> Result<ArModel>;
// Burg's method: stable, and better on short records.
[[nodiscard]] auto burg(std::span<const double> x, std::size_t order) -> Result<ArModel>;
// Least squares on the forward prediction errors, order <= 64. May be unstable.
// Also not_implemented when order > 64 or x has more than 2^16 samples; the same for
// modified_covariance.
[[nodiscard]] auto covariance_method(std::span<const double> x, std::size_t order) -> Result<ArModel>;
// Least squares on forward and backward errors together.
[[nodiscard]] auto modified_covariance(std::span<const double> x, std::size_t order)
    -> Result<ArModel>;
// One-sided density 2 variance / (rate |A|^2), not doubled at 0 and rate / 2.
[[nodiscard]] auto ar_spectrum(const ArModel& model, std::span<const double> frequencies,
                               double rate) -> Result<std::vector<double>>;

// --- Subspace methods ----------------------------------------------------------
// For `sinusoids` real sinusoids in noise, from the forward-backward covariance matrix of size
// `order`: 2 sinusoids < order <= 64 and x longer than order. not_converged when the signal
// subspace does not stand out. not_implemented for order > 64 or more than 2^16 samples, which
// the subspace methods (music, root_music, esprit) share.

// 1 / |projection of the steering vector on the noise subspace|^2; a pseudospectrum, not a power.
[[nodiscard]] auto music(std::span<const double> x, std::size_t order, std::size_t sinusoids,
                         std::span<const double> frequencies, double rate)
    -> Result<std::vector<double>>;
// The frequencies from the roots of the noise polynomial, ascending.
[[nodiscard]] auto root_music(std::span<const double> x, std::size_t order, std::size_t sinusoids,
                              double rate) -> Result<std::vector<double>>;
// The frequencies from the rotational invariance of the signal subspace, ascending.
[[nodiscard]] auto esprit(std::span<const double> x, std::size_t order, std::size_t sinusoids,
                          double rate) -> Result<std::vector<double>>;
// Capon's minimum variance estimate order / (rate a^H R^-1 a); R must be positive definite.
// Also not_implemented for order > 64 or more than 2^16 samples.
[[nodiscard]] auto capon(std::span<const double> x, std::size_t order,
                         std::span<const double> frequencies, double rate)
    -> Result<std::vector<double>>;

// --- Short-time Fourier transform ------------------------------------------------

struct Stft {
    // frames[m][k] = sum_n x[n + m hop - (L - 1)] window[n] exp(-2 pi i nk / L), k = 0 .. L/2,
    // with x taken as zero outside, L the window length.
    std::vector<std::vector<std::complex<double>>> frames;
    std::size_t window_length{};
    std::size_t hop{};
    std::size_t signal_length{};
};
[[nodiscard]] auto stft(std::span<const double> x, std::span<const double> window, std::size_t hop)
    -> Result<Stft>;
// The weighted overlap-add inverse: exact whenever sum_m window^2 (n - m hop) is nowhere zero,
// otherwise undefined_value. Also the least-squares inverse of a modified transform.
[[nodiscard]] auto inverse_stft(const Stft& transform, std::span<const double> window)
    -> Result<std::vector<double>>;

struct OverlapSum {
    double mean{};       // of sum_m window(n - m hop)
    double deviation{};  // its largest distance from the mean; 0 is the constant overlap-add law
    double smallest_square_sum{};  // of sum_m window^2: inversion needs it above 0
};
[[nodiscard]] auto overlap_add_sums(std::span<const double> window, std::size_t hop)
    -> Result<OverlapSum>;

// --- Time-frequency distributions ------------------------------------------------
// Rows are times, column k is the frequency k rate / (2 n). n <= 2048.

// The Wigner-Ville distribution of the analytic signal z:
// W[t][k] = sum_tau z[t+tau] conj z[t-tau] exp(-2 pi i tau k / n). The sum over k of W[t] is
// n |z[t]|^2.
[[nodiscard]] auto wigner_ville(std::span<const double> x)
    -> Result<std::vector<std::vector<double>>>;
// The same smoothed by a lag window and a time window, both of odd length and centred.
[[nodiscard]] auto smoothed_wigner_ville(std::span<const double> x,
                                         std::span<const double> time_window,
                                         std::span<const double> lag_window)
    -> Result<std::vector<std::vector<double>>>;

struct Reassigned {
    std::vector<double> times;        // in samples
    std::vector<double> frequencies;  // cycles per sample
    std::vector<double> power;
};
// The reassigned spectrogram (Auger and Flandrin) with a Gaussian window of `length` samples
// (odd) and the given standard deviation, one point per bin and frame whose power is above
// `floor` times the largest.
[[nodiscard]] auto reassigned_spectrogram(std::span<const double> x, std::size_t length,
                                          double deviation, std::size_t hop, double floor)
    -> Result<Reassigned>;

// --- Cepstrum and mel ---------------------------------------------------------

// The inverse dft of log |X|, same length. A zero of the spectrum is undefined_value.
[[nodiscard]] auto real_cepstrum(std::span<const double> x) -> Result<std::vector<double>>;
struct Cepstrum {
    std::vector<double> values;
    std::int64_t delay{};  // samples of linear phase removed before the logarithm
};
// The inverse dft of log X with the phase unwrapped. not_converged when the phase turns too
// fast to be unwrapped from these samples; negate the signal if its mean is negative
// (domain_error).
[[nodiscard]] auto complex_cepstrum(std::span<const double> x) -> Result<Cepstrum>;
[[nodiscard]] auto inverse_complex_cepstrum(const Cepstrum& c) -> Result<std::vector<double>>;

// mel = 2595 log10(1 + f / 700), and its inverse.
[[nodiscard]] auto hertz_to_mel(double hertz) -> Result<double>;
[[nodiscard]] auto mel_to_hertz(double mel) -> Result<double>;
// Triangles of peak 1 with centres equally spaced in mel from `low` to `high`, over the bins
// k rate / length, k = 0 .. length/2.
[[nodiscard]] auto mel_filterbank(std::size_t filters, std::size_t length, double rate, double low,
                                  double high) -> Result<std::vector<std::vector<double>>>;
// The type-II cosine transform (unnormalized) of the log mel energies of one frame: its power
// spectrum |X_k|^2 through the filterbank from 0 to rate / 2.
[[nodiscard]] auto mel_cepstrum(std::span<const double> frame, std::size_t filters,
                                std::size_t coefficients, double rate)
    -> Result<std::vector<double>>;

// --- Line spectral frequencies ------------------------------------------------

// The angles in (0, pi), ascending, of the roots of A(z) +- z^-(p+1) A(1/z). A must be monic
// (a0 = 1 after scaling) and minimum phase (domain_error). p <= 64.
[[nodiscard]] auto line_spectral_frequencies(std::span<const double> a)
    -> Result<std::vector<double>>;
[[nodiscard]] auto from_line_spectral_frequencies(std::span<const double> omega)
    -> Result<std::vector<double>>;

}  // namespace nimblecas::spectra
