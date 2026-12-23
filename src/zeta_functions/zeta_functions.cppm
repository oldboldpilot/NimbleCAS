// The Hurwitz zeta function and its relatives for complex arguments (DLMF 25.11 to 25.15): zeta(s, a), the
// polylogarithm of complex order, Lerch's transcendent, the periodic zeta function, and Dirichlet's L(s, chi). nimblecas.special has the
// real functions, zeta(s) for complex s and the polylogarithm of integer order.
//
// Accuracy: within 4 units of the last place of the modulus of the result, near the zeros too; where the
// function is 0 at an integer s <= 0 the result is exactly 0. not_implemented for |s| > 1000, and where 512 bits do not reach: for zeta(s, a) from
// Re s near -75 down.
//
// Errors: domain_error for an argument that is not finite and at the poles; overflow above the range of double.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.zeta_functions;

import std;
import nimblecas.core;
import nimblecas.diophantine;

export namespace nimblecas {

// zeta(s, a), the continuation in s of the sum of (n + a)^(-s) with principal powers (25.11.1). domain_error at
// s = 1 and at a = 0, -1, ..; not_implemented for Re a < -1000 and |Im a| > 1000.
[[nodiscard]] auto complex_hurwitz_zeta(std::complex<double> s, std::complex<double> a) -> Result<std::complex<double>>;

// Li_s(z), the principal branch with the cut [1, inf), where the value is the limit from below as in
// nimblecas.special (25.12.10 to 25.12.13). domain_error at z = 1 for Re s <= 1. For |z| > 1
// not_implemented from about Re s = 45 on when s is not a whole number, and from about 150 on when it is.
[[nodiscard]] auto polylog_of_order(std::complex<double> s, std::complex<double> z) -> Result<std::complex<double>>;
// Lerch's Phi(z, s, a) = sum of z^n (a + n)^(-s) (25.14.1) and its continuation in z with the cut [1, inf), where the value
// is the limit from below. domain_error at a = 0, -1, .. and at z = 1 for Re s <= 1; not_implemented for |s| > 200,
// |Im a| > 1000 and Re a < 2 |Im a| - 3000, and where 512 bits do not reach.
[[nodiscard]] auto complex_lerch_phi(std::complex<double> z, std::complex<double> s, std::complex<double> a) -> Result<std::complex<double>>;
// F(x, s) = Li_s(e^(2 pi i x)) for real x (25.13.1). domain_error for an integer x and Re s <= 1.
[[nodiscard]] auto periodic_zeta(double x, std::complex<double> s) -> Result<std::complex<double>>;

// L(s, chi) (25.15.1) for a character of any modulus, primitive or not. domain_error at s = 1 for a principal
// character and for values that are not those of a character; not_implemented when the modulus times |s| + 60 is above 40000.
[[nodiscard]] auto dirichlet_l(std::complex<double> s, const diophantine::DirichletCharacter& chi) -> Result<std::complex<double>>;

}  // namespace nimblecas
