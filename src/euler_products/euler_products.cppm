// NimbleCAS: Euler products over the primes, summed quickly through values of the Riemann zeta and the Dirichlet beta functions: the
// prime zeta function and the classical constants of Mertens, the twin primes, Artin and Landau and Ramanujan.
// @author Olumuyiwa Oluwasanmi
//
// A sum over the primes converges slowly; writing it through the prime zeta function P(s) = sum over primes of p^(-s), and P(s) through
// zeta by P(s) = sum over k >= 1 of mu(k)/k log zeta(ks) (the inversion of Moebius), lets a product be found to about 1e-13 from a few
// values of zeta. In double precision (Finch, Mathematical Constants; Wrench 1961; the OEIS entries of the constants). s that is not finite,
// or not above 1, is domain_error.

export module nimblecas.euler_products;

import std;
import nimblecas.core;

export namespace nimblecas {

// P(s) = sum over primes of p^(-s), for real s > 1. domain_error otherwise; for s near 1 the value grows and the error with it.
[[nodiscard]] auto prime_zeta(double s) -> Result<double>;
// The same, but with the sign of the character mod 4: sum over odd primes of chi(p) p^(-s), chi(p) = +1 for p = 1 mod 4 and -1 for p = 3 mod 4. The
// Euler product of the beta function of Dirichlet.
[[nodiscard]] auto prime_zeta_mod4(double s) -> Result<double>;
// sum over the primes p = 3 mod 4 of p^(-s); and p = 1 mod 4.
[[nodiscard]] auto prime_zeta_residue(double s, int residue) -> Result<double>;  // residue 1 or 3; else domain_error

// The constant of Mertens (Kronecker), gamma + sum over primes of (log(1 - 1/p) + 1/p) = 0.2614972128...
[[nodiscard]] auto mertens_constant() -> double;
// The constant of the twin primes, the product over primes p >= 3 of (1 - 1/(p-1)^2) = 0.6601618158...
[[nodiscard]] auto twin_prime_constant() -> double;
// Artin's constant, the product over all primes of (1 - 1/(p(p-1))) = 0.3739558136..., the density of primes with a given primitive root.
[[nodiscard]] auto artin_constant() -> double;
// The constant of Landau and Ramanujan, (1/sqrt 2) times the product over primes p = 3 mod 4 of (1 - p^(-2))^(-1/2) = 0.7642236535...: the
// density of the sums of two squares.
[[nodiscard]] auto landau_ramanujan_constant() -> double;

}  // namespace nimblecas
