// Integrals related to the error function (DLMF 7): the repeated integrals of erfc, the Fresnel integral
// F and its auxiliary functions, the integral of Goodwin and Staton, and the functions of Voigt.
// @author Olumuyiwa Oluwasanmi
//
// All are formed from Kummer's M and Tricomi's U in 512-bit arithmetic with error bounds
// (nimblecas.hypergeometric_functions), so a returned value has a relative error of a few units of 2^-53,
// in the modulus where it is complex.
//
// domain_error: an argument that is not finite, or one outside the domain. overflow: the modulus is above
// the range of double; below it the value is 0. not_implemented: too few certain bits, for large arguments.

export module nimblecas.error_integrals;

import std;
import nimblecas.core;

export namespace nimblecas {

// i^n erfc(z) = int_z^inf i^(n-1) erfc(t) dt, from i^(-1) erfc(z) = 2 exp(-z^2) / sqrt(pi) and i^0 erfc = erfc
// (7.18.1, 7.18.2). domain_error for n < -1.
[[nodiscard]] auto repeated_erfc(std::int64_t n, std::complex<double> z) -> Result<std::complex<double>>;
// F(z) = int_z^inf exp(pi i t^2 / 2) dt (7.2.6), entire.
[[nodiscard]] auto fresnel_f(std::complex<double> z) -> Result<std::complex<double>>;
// f(z) and g(z) of 7.2.10 and 7.2.11: the amplitudes in C = 1/2 + f sin(pi z^2/2) - g cos(pi z^2/2) and
// S = 1/2 - f cos(pi z^2/2) - g sin(pi z^2/2); entire.
[[nodiscard]] auto fresnel_auxiliary_f(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto fresnel_auxiliary_g(std::complex<double> z) -> Result<std::complex<double>>;
// G(z) = int_0^inf exp(-t^2) / (t + z) dt (7.2.12), continued to the plane cut along (-inf, 0], with the values
// from above there. domain_error at 0.
[[nodiscard]] auto goodwin_staton(std::complex<double> z) -> Result<std::complex<double>>;
// U(x, t) = (4 pi t)^(-1/2) int exp(-(x-y)^2 / (4t)) / (1 + y^2) dy, and V with y / (1 + y^2) (7.19.1, 7.19.2);
// for t = 0 the limits 1 / (1 + x^2) and x / (1 + x^2). domain_error for t < 0.
[[nodiscard]] auto voigt_u(double x, double t) -> Result<double>;
[[nodiscard]] auto voigt_v(double x, double t) -> Result<double>;

}  // namespace nimblecas
