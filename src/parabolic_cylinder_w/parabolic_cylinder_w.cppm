// The real parabolic cylinder functions W(a, x) and U-bar(a, x) of DLMF 12.14 and 12.2(vi).
// @author Olumuyiwa Oluwasanmi
//
// The values come from Kummer's functions in 512-bit arithmetic with error bounds
// (nimblecas.hypergeometric_functions), so a returned value has a relative error of a few units of 2^-53, near
// the zeros too.
//
// domain_error: an argument that is not finite, or a pole. overflow: the modulus is above the range of
// double; below it the value is 0. not_implemented: too few certain bits, for large arguments: where W is
// recessive the certain bits end at about sqrt(a) x = 170.

export module nimblecas.parabolic_cylinder_w;

import std;
import nimblecas.core;

export namespace nimblecas {

// The solution W(a, x) of w'' + (x^2/4 - a) w = 0 with W(a, 0) = 2^(-3/4) |Gamma(1/4 + ia/2) / Gamma(3/4 + ia/2)|^(1/2)
// and W'(a, 0) = -2^(-1/4) |Gamma(3/4 + ia/2) / Gamma(1/4 + ia/2)|^(1/2), and its derivative in x.
[[nodiscard]] auto parabolic_cylinder_w(double a, double x) -> Result<double>;
[[nodiscard]] auto parabolic_cylinder_w_prime(double a, double x) -> Result<double>;
// Gamma(1/2 - a) V(a, x) (12.2.21); poles at a = 1/2, 3/2, ..
[[nodiscard]] auto parabolic_cylinder_u_bar(double a, double x) -> Result<double>;

}  // namespace nimblecas
