// The Ferrers functions P and Q and the associated Legendre functions P, Q and bold Q of general degree
// and order (DLMF 14.3), with the conical functions (14.20).
// @author Olumuyiwa Oluwasanmi
//
// The values come from Olver's hypergeometric function in 512-bit arithmetic with error bounds
// (nimblecas.hypergeometric_functions), so a returned value has a relative error of a few units of 2^-53 in
// the modulus. The Ferrers functions have the phase of DLMF, so for integers P_l^m has the factor (-1)^m that
// assoc_legendre_p of nimblecas.special leaves out.
//
// domain_error: an argument that is not finite or outside the domain, or a pole. overflow: the modulus is above the
// range of double; below it the value is 0. not_implemented: too few certain bits, for degrees or orders
// beyond some hundreds.

export module nimblecas.legendre_general;

import std;
import nimblecas.core;

export namespace nimblecas {

// The Ferrers functions of the first and second kind for -1 < x < 1; Q has poles where nu + mu = -1, -2, ..
[[nodiscard]] auto ferrers_p(std::complex<double> nu, std::complex<double> mu, double x) -> Result<std::complex<double>>;
[[nodiscard]] auto ferrers_q(std::complex<double> nu, std::complex<double> mu, double x) -> Result<std::complex<double>>;

// P_nu^mu(z), Olver's function Q_nu^mu(z) exp(-mu pi i) / Gamma(nu + mu + 1), entire in nu and mu, and Q_nu^mu(z)
// itself with poles where nu + mu = -1, -2, .. (14.3.6, 14.3.7, 14.3.10): the principal branches in the plane
// cut along (-inf, 1]. domain_error on the cut.
[[nodiscard]] auto legendre_p_general(std::complex<double> nu, std::complex<double> mu, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto legendre_q_olver(std::complex<double> nu, std::complex<double> mu, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto legendre_q_general(std::complex<double> nu, std::complex<double> mu, std::complex<double> z) -> Result<std::complex<double>>;

// The conical (Mehler) functions of real mu and tau. P_(-1/2 + i tau)^(-mu)(x) for x > -1: Ferrers' function for
// x < 1, 14.3.6 for x > 1 and the limit at 1, which is infinite for mu < 0 other than -1, -2, .. The hat Q of
// 14.20.2 is for -1 < x < 1.
[[nodiscard]] auto conical_p(double mu, double tau, double x) -> Result<double>;
[[nodiscard]] auto conical_q(double mu, double tau, double x) -> Result<double>;

}  // namespace nimblecas
