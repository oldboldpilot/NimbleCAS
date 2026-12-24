// NimbleCAS DSP Primitives: Windowed FIR, Bilinear Butterworth/Chebyshev-I IIR,
// Biquad Filtering, and Frequency Response.
// @author Olumuyiwa Oluwasanmi
//
// HONESTY: All filter design and filtering operations here are NUMERICAL (double
// precision). Invalid filter orders, out-of-range normalised frequencies (not in
// (0, 1)), non-positive ripple, or empty/non-finite inputs return
// MathError::domain_error on Result<T>.

export module nimblecas.dsp;

import std;
import nimblecas.core;

export namespace nimblecas::dsp {

enum class WindowType : std::uint8_t {
    rectangular,
    hann,
    hamming,
    blackman,
};

struct BiquadSection {
    double b0{1.0};
    double b1{0.0};
    double b2{0.0};
    double a1{0.0};
    double a2{0.0};
};

// Every function refuses NaN and infinite inputs (domain_error), reports a result that leaves
// the range of a double as overflow, and answers not_implemented beyond 2^22 taps or window
// points, order 1000, or 2^30 multiply-adds in a filter or response.
[[nodiscard]] auto fir_window(std::size_t length, WindowType type)
    -> Result<std::vector<double>>;

// Normalised cutoff frequencies are in (0, 1), where 1.0 corresponds to Nyquist.
[[nodiscard]] auto fir_lowpass(std::size_t num_taps, double cutoff_norm,
                               WindowType window = WindowType::hamming)
    -> Result<std::vector<double>>;

[[nodiscard]] auto fir_highpass(std::size_t num_taps, double cutoff_norm,
                                WindowType window = WindowType::hamming)
    -> Result<std::vector<double>>;

[[nodiscard]] auto fir_bandpass(std::size_t num_taps, double low_norm, double high_norm,
                                WindowType window = WindowType::hamming)
    -> Result<std::vector<double>>;

// Bilinear-transformed IIR lowpass cascades (second-order sections, Direct Form II).
// domain_error also when the cutoff or ripple is so extreme that a section has no gain left in
// double precision.
[[nodiscard]] auto butterworth_lowpass(std::size_t order, double cutoff_norm)
    -> Result<std::vector<BiquadSection>>;

[[nodiscard]] auto chebyshev1_lowpass(std::size_t order, double ripple_db, double cutoff_norm)
    -> Result<std::vector<BiquadSection>>;

[[nodiscard]] auto fir_filter(std::span<const double> taps, std::span<const double> x)
    -> Result<std::vector<double>>;

[[nodiscard]] auto biquad_filter(std::span<const BiquadSection> sos, std::span<const double> x)
    -> Result<std::vector<double>>;

// Frequency response H(e^{j*omega}) evaluated at angular frequencies omega in [0, pi].
[[nodiscard]] auto freqz(std::span<const double> b, std::span<const double> a,
                         std::span<const double> omegas)
    -> Result<std::vector<std::complex<double>>>;

[[nodiscard]] auto freqz_sos(std::span<const BiquadSection> sos,
                             std::span<const double> omegas)
    -> Result<std::vector<std::complex<double>>>;

}  // namespace nimblecas::dsp
