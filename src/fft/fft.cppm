// NimbleCAS fast Fourier transform: the O(n log n) numeric DFT (§7.3).
// @author Olumuyiwa Oluwasanmi
//
// Conforms to config/cpp_details.txt: C++23 modules, `import std`, trailing return
// types, no owning raw pointers, std::expected railway error handling (no exceptions),
// [[nodiscard]] on every observer.
//
// ===========================================================================
//  SCOPE — this is the NUMERIC transform companion to the exact `spectral`
//  tooling.
// ===========================================================================
//  This module is deliberately NUMERICAL. The discrete Fourier transform of a
//  real / complex sample vector is a sum of products with the twiddle factors
//  exp(-2*pi*i*k*j/n) — TRANSCENDENTAL complex roots of unity. They are not
//  rational, so unlike `nimblecas.spectral` (which is exact over Q for the
//  Legendre / Chebyshev-T POLYNOMIAL transforms) NOTHING here is exact: every
//  value carries floating-point rounding.
//
//  What this module adds over `spectral`: `spectral` already contains a naive,
//  compact O(n^2) DFT used internally by its Fourier-spectral derivatives, and
//  it says so honestly ("a fast O(N log N) FFT would compute the same result
//  asymptotically faster — we implement the honest O(N^2) form for clarity").
//  THIS module is that fast O(n log n) form, exposed as a first-class numeric
//  transform over std::complex<double>.
//
// ===========================================================================
//  HONESTY BOUNDARY (documented and true).
// ===========================================================================
//  NUMERICAL (double precision, complex roots of unity). The error in the 2-norm is a few
//  units in the last place of the norm of the spectrum, for a length of 10^6 too; a value
//  far below the norm has no relative accuracy. We NEVER return a wrong value silently.
//
//  ALGORITHMS (the only fast Fourier transform on the CPU; nimblecas.transforms and others call it):
//    * Power-of-two lengths      -> iterative radix-2 Cooley-Tukey, with a table of roots of
//                                   unity in which each entry is formed on its own.
//    * Odd prime factors to 31   -> mixed radix: one stage for each such factor.
//    * What is left of a length  -> Bluestein's chirp-z algorithm, which turns the transform
//                                   into a convolution evaluated by padded radix-2
//                                   transforms. So `fft` / `ifft` accept ANY length.
//    * ifft                      -> conj . fft . conj, normalised by 1/n.
//    * convolve                  -> LINEAR convolution of two real sequences via
//                                   zero-padding to a power of two >= la+lb-1,
//                                   pointwise multiply in the frequency domain,
//                                   inverse transform, then truncate to la+lb-1.

export module nimblecas.fft;

import std;
import nimblecas.core;

export namespace nimblecas {

// All four refuse a NaN or infinite sample (domain_error) and report a result that leaves the
// range of a double as overflow.

// Forward discrete Fourier transform, X_k = sum_{j=0}^{n-1} x_j exp(-2*pi*i*k*j/n).
// Radix 2, mixed radix for the odd prime factors up to 31, and Bluestein's algorithm for a larger
// one, so every length takes O(n log n). Empty input yields an empty vector. NUMERICAL (double).
// Fails with MathError::overflow when the padded length does not fit std::size_t either.
[[nodiscard]] auto fft(std::span<const std::complex<double>> x)
    -> Result<std::vector<std::complex<double>>>;

// Inverse discrete Fourier transform, x_j = (1/n) sum_{k=0}^{n-1} X_k exp(+2*pi*i*k*j/n),
// implemented as conj . fft . conj divided by n. Empty input yields an empty vector. NUMERICAL (double). Same overflow guard.
[[nodiscard]] auto ifft(std::span<const std::complex<double>> spectrum)
    -> Result<std::vector<std::complex<double>>>;

// Real-input convenience: embeds the real samples as complex numbers (zero imaginary
// part) and forwards to fft. Any length. Empty input yields an empty vector. NUMERICAL.
[[nodiscard]] auto fft_real(std::span<const double> x)
    -> Result<std::vector<std::complex<double>>>;

// LINEAR convolution of two real sequences via FFT: (a * b)_k = sum_j a_j b_{k-j}, a
// vector of length la + lb - 1. Internally zero-pads both inputs to the next power of two
// >= la + lb - 1 (so the cyclic FFT convolution equals the linear one after truncation),
// multiplies in the frequency domain, inverts, and takes the real part. If either input
// is empty the result is empty. NUMERICAL (double), with an error of a few units in the last place of
// |a| |b|. When one of them has at most 32 entries the sums are formed directly: exact for integers whose
// sums stay below 2^53.
[[nodiscard]] auto convolve(std::span<const double> a, std::span<const double> b)
    -> Result<std::vector<double>>;

}  // namespace nimblecas
