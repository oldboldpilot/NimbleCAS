// Coulomb functions (DLMF 33): H_l^+ and H_l^- of the repulsive and attractive case, and the functions f, h, s
// and c of 33.14, which are analytic at the threshold energy. coulomb_wave of nimblecas.special gives F, G and
// their derivatives.
//
// Accuracy: within 4 units of the last place of the modulus of the result, near the zeros too; not_implemented
// where 512 bits do not reach, which happens for f, h, s, c when sqrt(8 |r|) + |r| sqrt|epsilon| exceeds about
// 150, and for H when |eta| or rho exceed some hundreds.
//
// Errors: domain_error for an argument that is not finite, l < 0, rho <= 0 or r = 0 where the function is
// singular; not_implemented for l > 1000; overflow above the range of double.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.coulomb_functions;

import std;
import nimblecas.core;

export namespace nimblecas {

// H_l^+(eta, rho) = G_l + i F_l and H_l^- = G_l - i F_l (33.2.7, 33.2.11), rho > 0.
[[nodiscard]] auto coulomb_h_plus(int ell, double eta, double rho) -> Result<std::complex<double>>;
[[nodiscard]] auto coulomb_h_minus(int ell, double eta, double rho) -> Result<std::complex<double>>;

// The solutions of w'' + (epsilon + 2/r - l(l+1)/r^2) w = 0 for real r: f of 33.14.4, entire in epsilon and r,
// and h of 33.14.7 for r != 0, at epsilon = 0 by its limit 33.20.
[[nodiscard]] auto coulomb_f(double epsilon, int ell, double r) -> Result<double>;
[[nodiscard]] auto coulomb_h(double epsilon, int ell, double r) -> Result<double>;
// s = (B/2)^(1/2) f and c = (2B)^(-1/2) h (33.14.9). domain_error where B(epsilon, l) < 0, which makes them
// imaginary, and for c also where B = 0: epsilon = -1/k^2 with k = 1, .., l.
[[nodiscard]] auto coulomb_s(double epsilon, int ell, double r) -> Result<double>;
[[nodiscard]] auto coulomb_c(double epsilon, int ell, double r) -> Result<double>;

// F_l, G_l and H_l^+- for complex l, eta and rho (33.13): F by 33.2.4 with C_l(eta) of 33.13.1, H by 33.2.7 with the principal
// Whittaker function, and G = (H^+ + H^-) / 2. sigma_l is half of the difference of the continuous logarithms of
// Gamma(l + 1 +- i eta). F has its cut at rho < 0, H^+ at rho = -i t and H^- at rho = i t for t > 0; for Re rho > 0
// H^+- = G +- i F. domain_error where l + 1 +- i eta is 0, -1, .. and at rho = 0 for G and H; not_implemented for |l| or
// |eta| above 1000 and |rho| above 1e5.
[[nodiscard]] auto complex_coulomb_f(std::complex<double> ell, std::complex<double> eta, std::complex<double> rho) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_coulomb_g(std::complex<double> ell, std::complex<double> eta, std::complex<double> rho) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_coulomb_h_plus(std::complex<double> ell, std::complex<double> eta, std::complex<double> rho) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_coulomb_h_minus(std::complex<double> ell, std::complex<double> eta, std::complex<double> rho) -> Result<std::complex<double>>;

}  // namespace nimblecas
