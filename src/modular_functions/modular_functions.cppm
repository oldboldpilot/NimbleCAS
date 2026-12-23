// The modular functions of DLMF 23.15: the elliptic modular function lambda, Klein's complete
// invariant J and Dedekind's eta function.
// @author Olumuyiwa Oluwasanmi
//
// tau lies in the upper half plane. The relative error of the modulus is a few units of 2^-53, near
// the zeros of J and near the real axis too, for tau as given.
//
// domain_error: tau is not finite or Im tau <= 0. overflow: the modulus is above the range of double;
// below it the value is 0. not_implemented: |tau| above 1e15 or Im tau below 1e-15.

export module nimblecas.modular_functions;

import std;
import nimblecas.core;

export namespace nimblecas {

// lambda = theta_2^4 / theta_3^4, which is the parameter m = k^2 with tau = i K' / K.
[[nodiscard]] auto modular_lambda(std::complex<double> tau) -> Result<std::complex<double>>;
// J = g2^3 / (g2^3 - 27 g3^2): J(i) = 1, and 1728 J is the j-invariant.
[[nodiscard]] auto klein_invariant(std::complex<double> tau) -> Result<std::complex<double>>;
// eta = exp(i pi tau / 12) times the product of 1 - exp(2 i pi n tau) over n >= 1.
[[nodiscard]] auto dedekind_eta(std::complex<double> tau) -> Result<std::complex<double>>;

}  // namespace nimblecas
