// The incomplete gamma and beta functions, the generalized exponential integral and the generalized sine
// and cosine integrals (DLMF 6 and 8), with complex parameters and a complex argument.
// @author Olumuyiwa Oluwasanmi
//
// All are formed from Olver's M and F and from Tricomi's U in 512-bit arithmetic with error bounds
// (nimblecas.hypergeometric_functions), so a returned value has a relative error of a few units of 2^-53 in
// the modulus. Powers and logarithms are principal, and a cut (-inf, 0] has the values from above.
//
// domain_error: an argument that is not finite, or a pole. overflow: the modulus is above the range of
// double; below it the value is 0. not_implemented: too few certain bits, for large parameters or arguments.

export module nimblecas.incomplete_gamma;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

export namespace nimblecas {

// gamma(a, z) = int_0^z t^(a-1) e^-t dt (8.2.1), continued; poles at a = 0, -1, ..
[[nodiscard]] auto lower_incomplete_gamma(std::complex<double> a, std::complex<double> z) -> Result<std::complex<double>>;
// Gamma(a, z) = int_z^inf t^(a-1) e^-t dt (8.2.2). At z = 0 it is Gamma(a) for Re a > 0.
[[nodiscard]] auto upper_incomplete_gamma(std::complex<double> a, std::complex<double> z) -> Result<std::complex<double>>;
// gamma*(a, z) = z^-a gamma(a, z) / Gamma(a) (8.2.6), entire in both.
[[nodiscard]] auto incomplete_gamma_star(std::complex<double> a, std::complex<double> z) -> Result<std::complex<double>>;
// B_x(a, b) = int_0^x t^(a-1) (1-t)^(b-1) dt (8.17.1), continued; poles at a = 0, -1, .. For x in (1, inf)
// the values from below that cut.
[[nodiscard]] auto incomplete_beta(std::complex<double> a, std::complex<double> b, std::complex<double> x) -> Result<std::complex<double>>;
// E_p(z) = z^(p-1) Gamma(1 - p, z) (8.19.1). At z = 0 it is 1 / (p - 1) for Re p > 1.
[[nodiscard]] auto generalized_exponential_integral(std::complex<double> p, std::complex<double> z) -> Result<std::complex<double>>;

// Si(a, z) = int_0^z t^(a-1) sin t dt and Ci(a, z) = int_0^z t^(a-1) cos t dt (8.21.4, 8.21.5), continued in
// a; poles at a = -1, -3, .. and at a = 0, -2, ..
[[nodiscard]] auto generalized_sine_integral(std::complex<double> a, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto generalized_cosine_integral(std::complex<double> a, std::complex<double> z) -> Result<std::complex<double>>;
// si(a, z) and ci(a, z), the same integrals from z to infinity (8.21.6, 8.21.7), entire in a.
[[nodiscard]] auto sine_integral_tail(std::complex<double> a, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto cosine_integral_tail(std::complex<double> a, std::complex<double> z) -> Result<std::complex<double>>;

// Ein(z) = int_0^z (1 - e^-t) / t dt (6.2.3) and Cin(z) = int_0^z (1 - cos t) / t dt (6.2.12), entire.
[[nodiscard]] auto entire_exponential_integral(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto entire_cosine_integral(std::complex<double> z) -> Result<std::complex<double>>;
// si(z) = Si(z) - pi/2 (6.2.10), entire.
[[nodiscard]] auto shifted_sine_integral(std::complex<double> z) -> Result<std::complex<double>>;
// f(z) = int_0^inf sin t / (t + z) dt and g(z) = int_0^inf cos t / (t + z) dt (6.2.17, 6.2.18 and 6.7.13),
// the auxiliary functions of the sine and cosine integrals. domain_error at 0.
[[nodiscard]] auto sine_integral_f(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto sine_integral_g(std::complex<double> z) -> Result<std::complex<double>>;

// Gamma(a, z) with its error, for other modules.
[[nodiscard]] auto ball_upper_gamma(const WideComplex& a, const WideComplex& z) -> WideBall;

}  // namespace nimblecas
