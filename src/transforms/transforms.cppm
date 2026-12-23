// NimbleCAS discrete transforms, convolution and correlation (numerical).
// @author Olumuyiwa Oluwasanmi

export module nimblecas.transforms;

import std;
import nimblecas.core;

export namespace nimblecas::transforms {

// Every function refuses NaN and infinite input with domain_error, a length above 2^24 with
// not_implemented, and a result that left the range of double with overflow. An empty input is
// domain_error unless the comment says otherwise. Errors are of order eps log(n) times the sum
// of the input magnitudes: small values next to large ones have no relative accuracy.

// --- Fourier -----------------------------------------------------------------

// X_k = sum_j x_j exp(-2 pi i jk / n). Not normalized. Mixed radix for the prime factors up to
// 31 and Bluestein (nimblecas.fft) for a larger one, so every length is O(n log n).
[[nodiscard]] auto dft(std::span<const std::complex<double>> x)
    -> Result<std::vector<std::complex<double>>>;
// x_j = (1/n) sum_k X_k exp(+2 pi i jk / n).
[[nodiscard]] auto inverse_dft(std::span<const std::complex<double>> spectrum)
    -> Result<std::vector<std::complex<double>>>;
// The dft along every axis of a row-major array. The product of the extents must be x.size().
[[nodiscard]] auto dft_nd(std::span<const std::complex<double>> x, std::span<const std::size_t> shape)
    -> Result<std::vector<std::complex<double>>>;
// Divided by x.size().
[[nodiscard]] auto inverse_dft_nd(std::span<const std::complex<double>> spectrum,
                                  std::span<const std::size_t> shape)
    -> Result<std::vector<std::complex<double>>>;
// Bins 0 .. n/2 of the dft of a real sequence. Not normalized.
[[nodiscard]] auto real_dft(std::span<const double> x) -> Result<std::vector<std::complex<double>>>;
// The real sequence of length n with these n/2 + 1 bins, divided by n. domain_error when the
// count is wrong or bin 0 (or bin n/2 for even n) has an imaginary part above 1e-9 of the sum
// of the magnitudes: no real sequence has such a spectrum.
[[nodiscard]] auto inverse_real_dft(std::span<const std::complex<double>> half, std::size_t n)
    -> Result<std::vector<double>>;

// --- Cosine, sine and Hartley ------------------------------------------------

enum class TrigType : std::uint8_t { one, two, three, four };

// scipy.fft's unnormalized ("backward") definitions, n = x.size():
//   I    y_k = x_0 + (-1)^k x_{n-1} + 2 sum_{j=1}^{n-2} x_j cos(pi jk / (n-1)),   n >= 2
//   II   y_k = 2 sum x_j cos(pi k (2j+1) / 2n)
//   III  y_k = x_0 + 2 sum_{j>=1} x_j cos(pi j (2k+1) / 2n)
//   IV   y_k = 2 sum x_j cos(pi (2k+1)(2j+1) / 4n)
[[nodiscard]] auto dct(std::span<const double> x, TrigType type) -> Result<std::vector<double>>;
// The inverse of dct of the same type.
[[nodiscard]] auto inverse_dct(std::span<const double> y, TrigType type)
    -> Result<std::vector<double>>;
//   I    y_k = 2 sum x_j sin(pi (j+1)(k+1) / (n+1))
//   II   y_k = 2 sum x_j sin(pi (k+1)(2j+1) / 2n)
//   III  y_k = (-1)^k x_{n-1} + 2 sum_{j<n-1} x_j sin(pi (2k+1)(j+1) / 2n)
//   IV   y_k = 2 sum x_j sin(pi (2k+1)(2j+1) / 4n)
[[nodiscard]] auto dst(std::span<const double> x, TrigType type) -> Result<std::vector<double>>;
[[nodiscard]] auto inverse_dst(std::span<const double> y, TrigType type)
    -> Result<std::vector<double>>;
// H_k = sum x_j (cos + sin)(2 pi jk / n). Not normalized; it is its own inverse up to 1/n.
[[nodiscard]] auto hartley(std::span<const double> x) -> Result<std::vector<double>>;

// --- Single frequencies and arcs ---------------------------------------------

// X_k = sum_j x_j a^{-j} w^{jk}, k = 0 .. m-1 (scipy.signal.czt). With |w| = |a| = 1 it runs
// through an FFT; off the unit circle it is the direct sum, limited to n m <= 2^24
// (not_implemented beyond), with absolute error eps sum_j |x_j a^{-j} w^{jk}|.
[[nodiscard]] auto chirp_z(std::span<const std::complex<double>> x, std::size_t m,
                           std::complex<double> w, std::complex<double> a)
    -> Result<std::vector<std::complex<double>>>;
// sum_j x_j exp(-2 pi i f j) for one frequency f in cycles per sample, by the Goertzel
// recurrence in Reinsch's form, which stays accurate near f = 0 and f = 1/2.
[[nodiscard]] auto goertzel(std::span<const double> x, double frequency)
    -> Result<std::complex<double>>;
// frames[t][k] = sum_{j<window} x_{t+j} exp(-2 pi i jk / window) for every full window, by the
// recurrence, restarted every `window` frames to bound the drift. At most 2^24 values.
[[nodiscard]] auto sliding_dft(std::span<const double> x, std::size_t window)
    -> Result<std::vector<std::vector<std::complex<double>>>>;

// --- Analytic signal ---------------------------------------------------------

// x + i H(x), with the negative frequencies of x removed (scipy.signal.hilbert).
[[nodiscard]] auto analytic_signal(std::span<const double> x)
    -> Result<std::vector<std::complex<double>>>;
// The imaginary part of analytic_signal: the circular Hilbert transform.
[[nodiscard]] auto hilbert_transform(std::span<const double> x) -> Result<std::vector<double>>;

// --- Exact transforms --------------------------------------------------------

// X_k = sum_j x_j g^{jk} mod p, g a root of unity of order n. Exact. p must be a prime below
// 2^32, n a power of two dividing p - 1, every x_j < p; otherwise domain_error. The root is the
// first h^{(p-1)/n} of order n for h = 2, 3, ...
[[nodiscard]] auto ntt(std::span<const std::uint64_t> x, std::uint64_t p)
    -> Result<std::vector<std::uint64_t>>;
// The inverse of ntt, including the factor 1/n mod p.
[[nodiscard]] auto inverse_ntt(std::span<const std::uint64_t> spectrum, std::uint64_t p)
    -> Result<std::vector<std::uint64_t>>;
// The linear convolution of two integer sequences, exact, by three NTT primes and the Chinese
// remainder theorem. overflow when an entry does not fit int64, or when
// min(len) max|a| max|b| reaches 2^84, beyond which the three primes do not determine it.
// not_implemented beyond 2^24 output terms.
[[nodiscard]] auto exact_convolution(std::span<const std::int64_t> a, std::span<const std::int64_t> b)
    -> Result<std::vector<std::int64_t>>;

// --- Walsh-Hadamard ----------------------------------------------------------

// Natural (Sylvester) order, not normalized; the length must be a power of two.
[[nodiscard]] auto walsh_hadamard(std::span<const double> x) -> Result<std::vector<double>>;
// Divided by n.
[[nodiscard]] auto inverse_walsh_hadamard(std::span<const double> y) -> Result<std::vector<double>>;

// --- Fractional Fourier ------------------------------------------------------

// The discrete fractional Fourier transform of order a of Candan, Kutay and Ozaktas: unitary,
// additive in a, a = 1 the dft divided by sqrt(n), indices circular about 0. It is built from
// eigenvectors of the matrix commuting with the dft; each is checked against its eigenvalue
// (-i)^k, and not_implemented is returned if one fails or if n > 256. O(n^3).
[[nodiscard]] auto fractional_fourier(std::span<const std::complex<double>> x, double order)
    -> Result<std::vector<std::complex<double>>>;

// --- Non-uniform Fourier -----------------------------------------------------

struct NonUniformResult {
    std::vector<std::complex<double>> values;
    // Bound on the absolute error of every value: the truncation term is proved (Taylor's
    // theorem about the nearest point of a grid twice oversampled), the rounding term estimated.
    double error_bound{};
};
// Type 1: F_m = sum_j strengths_j exp(-i m points_j) for m = -floor(modes/2) .. in order,
// `modes` of them. |points_j| <= 4 pi (domain_error beyond); modes in [1, 2^20].
[[nodiscard]] auto nufft_type1(std::span<const double> points,
                               std::span<const std::complex<double>> strengths, std::size_t modes)
    -> Result<NonUniformResult>;
// Type 2: f_j = sum_m coefficients_m exp(+i m points_j), m numbered as above.
[[nodiscard]] auto nufft_type2(std::span<const std::complex<double>> coefficients,
                               std::span<const double> points) -> Result<NonUniformResult>;

// --- Convolution and correlation ---------------------------------------------

// Linear convolution is nimblecas::convolve in nimblecas.fft. None of these is normalized.
// c_k = sum_j a_j b_{(k-j) mod n}; equal lengths.
[[nodiscard]] auto circular_convolution(std::span<const double> a, std::span<const double> b)
    -> Result<std::vector<double>>;
// c_k = sum_j a_{(j+k) mod n} b_j; equal lengths.
[[nodiscard]] auto circular_correlation(std::span<const double> a, std::span<const double> b)
    -> Result<std::vector<double>>;
// c_i = sum_j a_{j+l} b_j with lag l = i - (b.size() - 1) (scipy.signal.correlate, mode full).
[[nodiscard]] auto correlation(std::span<const double> a, std::span<const double> b)
    -> Result<std::vector<double>>;
// The linear convolution of x and h, processing x in blocks of `block` samples.
[[nodiscard]] auto overlap_add(std::span<const double> x, std::span<const double> h,
                               std::size_t block) -> Result<std::vector<double>>;

}  // namespace nimblecas::transforms
