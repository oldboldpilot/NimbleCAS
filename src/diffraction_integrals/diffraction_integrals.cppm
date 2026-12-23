// Integrals with coalescing saddles (DLMF 36): the canonical integrals Psi_K of the cuspoid catastrophes, with the
// functions of Airy, Pearcey and the swallowtail for K = 1, 2, 3, and those of the elliptic and the hyperbolic
// umbilic catastrophe, for real variables.
//
// Accuracy: within 4 units of the last place of the modulus of the result, near the zeros too, by the series in
// all variables, which converge everywhere. not_implemented where 512 bits do not reach: the terms grow as
// exp(c |x_m|^((K+2)/(K+2-m))). With one variable that is not 0 the refusals begin at |x| near 50 for K = 1, at
// |x_2| near 33 for K = 2, at |x_3| near 17 for K = 3, and for the umbilics at |z| near 11 and |x| near 70. With several
// large variables they begin earlier.
//
// Errors: domain_error for an argument that is not finite and for a scale k <= 0; not_implemented for K > 16. K = 0 is allowed.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.diffraction_integrals;

import std;
import nimblecas.core;

export namespace nimblecas {

// Psi_K(x) = int_-inf^inf exp(i (t^(K+2) + x_K t^K + .. + x_1 t)) dt (36.2.4), where K is the size of x.
[[nodiscard]] auto cuspoid_integral(std::span<const double> x) -> Result<std::complex<double>>;
// Psi_K(x; k) = sqrt(k) int exp(i k Phi_K(t; x)) dt (36.2.10).
[[nodiscard]] auto cuspoid_integral(std::span<const double> x, double k) -> Result<std::complex<double>>;
// P(x, y) = Psi_2(y, x) = int exp(i (t^4 + x t^2 + y t)) dt (36.2.14).
[[nodiscard]] auto pearcey_integral(double x, double y) -> Result<std::complex<double>>;

enum class Umbilic { elliptic, hyperbolic };
// Psi^(E) and Psi^(H) (36.2.5): the double integral of exp(i Phi) with
// Phi^(E) = s^3 - 3 s t^2 + z (s^2 + t^2) + y t + x s and Phi^(H) = s^3 + t^3 + z s t + y t + x s.
[[nodiscard]] auto umbilic_integral(Umbilic kind, double x, double y, double z) -> Result<std::complex<double>>;
// k int int exp(i k Phi) ds dt (36.2.11).
[[nodiscard]] auto umbilic_integral(Umbilic kind, double x, double y, double z, double k) -> Result<std::complex<double>>;

}  // namespace nimblecas
