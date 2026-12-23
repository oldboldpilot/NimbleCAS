// The functions of Struve K and M, of Lommel s and S, and the associated Anger-Weber function A (DLMF 11),
// with complex orders and a complex argument.
// @author Olumuyiwa Oluwasanmi
//
// The values come from power series and asymptotic series in 512-bit arithmetic with error bounds
// (nimblecas.hypergeometric_functions), so a returned value has a relative error of a few units of 2^-53 in
// the modulus. Each function is the principal branch, cut along (-inf, 0] with the values from above.
//
// domain_error: an argument that is not finite, or a pole, as at z = 0 where a function is infinite.
// overflow: the modulus is above the range of double; below it the value is 0. not_implemented: too few certain
// bits, for orders or arguments beyond some hundreds, and for S near the imaginary axis with 50 < |z| < 80 when
// mu + nu or mu - nu is -1, -3, ..

export module nimblecas.struve_lommel;

import std;
import nimblecas.core;

export namespace nimblecas {

// K_nu(z) = H_nu(z) - Y_nu(z) and M_nu(z) = L_nu(z) - I_nu(z) (11.2.5, 11.2.6).
[[nodiscard]] auto struve_k(std::complex<double> nu, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto struve_m(std::complex<double> nu, std::complex<double> z) -> Result<std::complex<double>>;

// s_(mu, nu)(z), the series 11.9.3; poles where mu + nu or mu - nu is -1, -3, ..
[[nodiscard]] auto lommel_s(std::complex<double> mu, std::complex<double> nu, std::complex<double> z) -> Result<std::complex<double>>;
// S_(mu, nu)(z) (11.9.5), entire in mu and nu.
[[nodiscard]] auto lommel_second(std::complex<double> mu, std::complex<double> nu, std::complex<double> z) -> Result<std::complex<double>>;

// A_nu(z) = (1 / pi) int_0^inf exp(-nu t - z sinh t) dt (11.10.4), continued to the cut plane.
[[nodiscard]] auto anger_weber_a(std::complex<double> nu, std::complex<double> z) -> Result<std::complex<double>>;

}  // namespace nimblecas
