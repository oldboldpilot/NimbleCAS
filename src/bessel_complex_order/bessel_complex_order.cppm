// Bessel functions of complex order and argument, the spherical function i_n^(2) and Kelvin's functions
// of order nu (DLMF 10).
// @author Olumuyiwa Oluwasanmi
//
// The values come from the power series and from Tricomi's U in 512-bit arithmetic with error bounds
// (nimblecas.hypergeometric_functions), so a returned value has a relative error of a few units of 2^-53 in
// the modulus. Each function is the principal branch, cut along (-inf, 0] with the values from above. For
// real orders nimblecas.special has faster ones in double precision.
//
// domain_error: an argument that is not finite, or the singularity at 0. overflow: the modulus is above the
// range of double; below it the value is 0. not_implemented: too few certain bits, for orders or arguments
// beyond some hundreds.

export module nimblecas.bessel_complex_order;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

export namespace nimblecas {

[[nodiscard]] auto bessel_j_of_order(std::complex<double> nu, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto bessel_y_of_order(std::complex<double> nu, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto bessel_i_of_order(std::complex<double> nu, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto bessel_k_of_order(std::complex<double> nu, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto hankel_1_of_order(std::complex<double> nu, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto hankel_2_of_order(std::complex<double> nu, std::complex<double> z) -> Result<std::complex<double>>;

// i_n^(2)(z) = sqrt(pi / (2z)) I_(-n-1/2)(z) (10.47.8), single-valued with a pole at 0. domain_error for n < 0,
// not_implemented for n above 100 000.
[[nodiscard]] auto spherical_bessel_i2(std::int64_t n, std::complex<double> z) -> Result<std::complex<double>>;

// ber_nu x + i bei_nu x = J_nu(x exp(3 pi i / 4)) and ker_nu x + i kei_nu x = exp(-nu pi i / 2) K_nu(x exp(pi i / 4))
// (10.61.1, 10.61.2), for real nu and x >= 0. The relative error is that of each function by itself.
[[nodiscard]] auto kelvin_ber_of_order(double nu, double x) -> Result<double>;
[[nodiscard]] auto kelvin_bei_of_order(double nu, double x) -> Result<double>;
[[nodiscard]] auto kelvin_ker_of_order(double nu, double x) -> Result<double>;
[[nodiscard]] auto kelvin_kei_of_order(double nu, double x) -> Result<double>;

// --- With their errors, for other modules ----------------------------------------

[[nodiscard]] auto ball_bessel_j(const WideComplex& nu, const WideComplex& z) -> WideBall;
[[nodiscard]] auto ball_bessel_y(const WideComplex& nu, const WideComplex& z) -> WideBall;
[[nodiscard]] auto ball_bessel_i(const WideComplex& nu, const WideComplex& z) -> WideBall;
[[nodiscard]] auto ball_bessel_k(const WideComplex& nu, const WideComplex& z) -> WideBall;
[[nodiscard]] auto ball_hankel_1(const WideComplex& nu, const WideComplex& z) -> WideBall;
[[nodiscard]] auto ball_hankel_2(const WideComplex& nu, const WideComplex& z) -> WideBall;

}  // namespace nimblecas
