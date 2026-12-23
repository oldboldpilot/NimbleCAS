// NimbleCAS adaptive filtering, detection and modulation (numerical).
// @author Olumuyiwa Oluwasanmi

export module nimblecas.adaptive;

import std;
import nimblecas.core;
import nimblecas.kalman;

export namespace nimblecas::adaptive {

// Every function refuses empty, NaN or infinite input and parameters outside their range with
// domain_error, a result outside the range of double with overflow, and sizes beyond the stated
// limits with not_implemented. Signals hold at most 2^20 samples.

// --- Adaptive filters ----------------------------------------------------------
// The regressor at time n is u = (x[n], x[n-1], .., x[n-taps+1]) with zeros before the start.
// output[n] = w^T u and error[n] = d[n] - output[n], both before w is updated with sample n.
// x and d have the same length; 1 <= taps <= 1024 (256 for rls) and samples * taps <= 2^26.
// A filter that diverges ends in overflow.

struct Adaptation {
    std::vector<double> output;
    std::vector<double> error;
    std::vector<double> weights;  // after the last sample
};

// w += step e u, step > 0.
[[nodiscard]] auto lms(std::span<const double> x, std::span<const double> d, std::size_t taps,
                       double step) -> Result<Adaptation>;
// w += step e u / (regularization + u^T u), 0 < step < 2, regularization > 0.
[[nodiscard]] auto nlms(std::span<const double> x, std::span<const double> d, std::size_t taps,
                        double step, double regularization) -> Result<Adaptation>;
// Affine projection over the last `order` regressors (1 .. 32), as columns of U:
// w += step U (U^T U + regularization I)^-1 (d - U^T w). Order 1 is nlms.
[[nodiscard]] auto affine_projection(std::span<const double> x, std::span<const double> d,
                                     std::size_t taps, std::size_t order, double step,
                                     double regularization) -> Result<Adaptation>;
// Exponentially weighted recursive least squares in the inverse square-root (QR) form, so that
// the inverse correlation matrix stays positive definite. 0 < forgetting <= 1, delta > 0. The
// weights after n samples minimize sum forgetting^(n-1-i) e_i^2 + forgetting^n delta |w|^2.
[[nodiscard]] auto rls(std::span<const double> x, std::span<const double> d, std::size_t taps,
                       double forgetting, double delta) -> Result<Adaptation>;

// --- Wiener ------------------------------------------------------------------------

// The FIR Wiener filter from the biased correlation estimates of the two records. taps <= 512.
// not_converged when the autocorrelation matrix of x is numerically singular.
[[nodiscard]] auto wiener_fir(std::span<const double> x, std::span<const double> d,
                              std::size_t taps) -> Result<std::vector<double>>;
// S / (S + N) per frequency for non-negative power spectra; 0 where both vanish.
[[nodiscard]] auto wiener_gain(std::span<const double> signal_power,
                               std::span<const double> noise_power) -> Result<std::vector<double>>;

// --- Kalman smoother -----------------------------------------------------------------

// Rauch-Tung-Striebel smoothing of the linear model of nimblecas.kalman: `initial` is the state
// before the first measurement, and every measurement follows one prediction. The covariances
// are in the Joseph form. At most 2^16 measurements and state dimension 16.
[[nodiscard]] auto kalman_smoother(const kalman::KalmanState& initial,
                                   const std::vector<std::vector<double>>& measurements,
                                   std::span<const double> f, std::span<const double> h,
                                   std::span<const double> q, std::span<const double> r)
    -> Result<std::vector<kalman::KalmanState>>;

// --- Detection ---------------------------------------------------------------------

// y[n] = sum_k template[k] x[n - m + 1 + k], n = 0 .. size(x) + m - 2: a copy of the template
// starting at sample s peaks at n = s + m - 1. This is correlation of nimblecas.transforms.
[[nodiscard]] auto matched_filter(std::span<const double> x, std::span<const double> pattern)
    -> Result<std::vector<double>>;

struct Detector {
    double threshold{};
    double detection_probability{};
};
// Known signal of the given energy in white Gaussian noise of deviation sigma: compare
// sum x[n] s[n] with the threshold. 0 < false_alarm < 1.
[[nodiscard]] auto neyman_pearson(double false_alarm, double signal_energy, double sigma)
    -> Result<Detector>;
// Energy detector for a white Gaussian signal of power snr sigma^2: compare
// sum x[n]^2 / sigma^2 with the threshold (chi-square with `samples` degrees of freedom).
// samples <= 2^16, false_alarm in [1e-300, 1).
[[nodiscard]] auto energy_detector(double false_alarm, std::size_t samples, double snr)
    -> Result<Detector>;

// --- Analog modulation ------------------------------------------------------------
// Carrier frequencies and deviations in cycles per sample.

// (1 + depth m[n]) cos(2 pi carrier n). |depth m| <= 1.
[[nodiscard]] auto am_modulate(std::span<const double> message, double carrier, double depth)
    -> Result<std::vector<double>>;
// From the envelope of the analytic signal: exact when message and carrier are periodic in the
// record and the message band lies below the carrier, approximate near the ends otherwise.
[[nodiscard]] auto am_demodulate(std::span<const double> signal, double depth)
    -> Result<std::vector<double>>;
// Complex baseband exp(i phi), phi[n] = 2 pi deviation sum_{k <= n} m[k]. |deviation m| < 1/2.
[[nodiscard]] auto fm_modulate(std::span<const double> message, double deviation)
    -> Result<std::vector<std::complex<double>>>;
[[nodiscard]] auto fm_demodulate(std::span<const std::complex<double>> signal, double deviation)
    -> Result<std::vector<double>>;
// Complex baseband exp(i index m[n]). |index m| < pi.
[[nodiscard]] auto pm_modulate(std::span<const double> message, double index)
    -> Result<std::vector<std::complex<double>>>;
[[nodiscard]] auto pm_demodulate(std::span<const std::complex<double>> signal, double index)
    -> Result<std::vector<double>>;

// --- Digital modulation -------------------------------------------------------------

// ask: bipolar M-ary amplitude levels on the real axis, M = 2^k <= 256; psk: M = 2^k <= 64;
// qam: square, M = 4, 16, 64, 256, 1024. Gray labelled, average symbol energy 1.
enum class Scheme : std::uint8_t { ask, psk, qam };

// Point i carries the bits of i, most significant first.
[[nodiscard]] auto constellation(Scheme scheme, std::size_t m)
    -> Result<std::vector<std::complex<double>>>;
// Bits are 0 or 1; their number is a multiple of log2 M.
[[nodiscard]] auto modulate(std::span<const std::uint8_t> bits, Scheme scheme, std::size_t m)
    -> Result<std::vector<std::complex<double>>>;
// The bits of the nearest point.
[[nodiscard]] auto demodulate(std::span<const std::complex<double>> symbols, Scheme scheme,
                              std::size_t m) -> Result<std::vector<std::uint8_t>>;
// The exact bit error rate of this labelling in additive white Gaussian noise with coherent
// nearest-point decisions, at Eb/N0 in decibels, -30 .. 40.
[[nodiscard]] auto bit_error_rate(Scheme scheme, std::size_t m, double ebn0_db) -> Result<double>;

// Each block of `carriers` symbols becomes its unitary inverse dft preceded by a cyclic prefix.
// prefix <= carriers <= 4096; the symbol count is a multiple of carriers.
[[nodiscard]] auto ofdm_modulate(std::span<const std::complex<double>> symbols,
                                 std::size_t carriers, std::size_t prefix)
    -> Result<std::vector<std::complex<double>>>;
// Drops each prefix, transforms back and divides by the channel response. `channel` is the
// impulse response, at most prefix + 1 taps; a carrier it nulls is undefined_value.
[[nodiscard]] auto ofdm_demodulate(std::span<const std::complex<double>> signal,
                                   std::size_t carriers, std::size_t prefix,
                                   std::span<const std::complex<double>> channel)
    -> Result<std::vector<std::complex<double>>>;

}  // namespace nimblecas::adaptive
