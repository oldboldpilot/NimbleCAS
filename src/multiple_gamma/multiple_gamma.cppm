// NimbleCAS: the Barnes G function and its relatives: log G and G, the hyperfactorial K, the double sine, the Barnes double zeta, and the
// constant of Glaisher and Kinkelin.
// @author Olumuyiwa Oluwasanmi
//
// G(z+1) = Gamma(z) G(z), G(1) = 1, so G(n) = 0! 1! .. (n-2)! for whole n. The values are in double precision, with complex argument where it
// says so (DLMF 5.17; Whittaker and Watson, A Course of Modern Analysis, 12.3). An argument that is not finite is domain_error, a pole is
// domain_error, and a modulus out of the range of double is overflow.

export module nimblecas.multiple_gamma;

import std;
import nimblecas.core;

export namespace nimblecas {

// log G(z), the branch that is continuous off the cut (-inf, 0] of log Gamma; at the non-positive integers, where G has zeros, domain_error.
[[nodiscard]] auto log_barnes_g(std::complex<double> z) -> Result<std::complex<double>>;
// G(z) itself; overflow when it leaves the range of double.
[[nodiscard]] auto barnes_g(std::complex<double> z) -> Result<std::complex<double>>;
// The hyperfactorial K(z) = Gamma(z)^(z-1) / G(z): K(n) = 1^1 2^2 .. (n-1)^(n-1). Its logarithm and the value.
[[nodiscard]] auto log_hyperfactorial(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto hyperfactorial(std::complex<double> z) -> Result<std::complex<double>>;

// The double sine with the periods 1 and 1, S_2(z) = (2 pi)^(z-1) G(2 - z) / G(z): S_2(z) S_2(2 - z) = 1, S_2(z + 1) = 2 sin(pi z) S_2(z), and
// S_2(1) = 1. domain_error at the integers, where it has a zero or a pole.
[[nodiscard]] auto double_sine(std::complex<double> z) -> Result<std::complex<double>>;
// The multiple sine of order r: r = 1 is 2 sin(pi z), r = 2 is the double sine. not_implemented for r = 0 or r >= 3.
[[nodiscard]] auto multiple_sine(std::int64_t r, std::complex<double> z) -> Result<std::complex<double>>;

// The Barnes double zeta zeta_2(s, w | a, b) = sum over whole m, n >= 0 of (w + a m + b n)^(-s), for real s > 2 and w, a, b > 0. domain_error
// otherwise; the sum over m of b^(-s) zeta(s, (w + a m) / b), by Euler and Maclaurin.
[[nodiscard]] auto barnes_zeta(double s, double w, double a = 1.0, double b = 1.0) -> Result<double>;

// The constant A of Glaisher and Kinkelin, 1.2824271291..., with log A = 1/12 - zeta'(-1): the limit of n^(-n^2/2 - n/2 - 1/12) e^(n^2/4)
// times 1^1 2^2 .. n^n. To about 1e-13.
[[nodiscard]] auto glaisher_kinkelin() -> double;

}  // namespace nimblecas
