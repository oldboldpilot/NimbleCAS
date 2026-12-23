// The functions of Scorer, Gi and Hi, and their derivatives for a complex argument (DLMF 9.12).
// @author Olumuyiwa Oluwasanmi
//
// Gi'' - z Gi = -1/pi and Hi'' - z Hi = 1/pi, with Gi + Hi = Bi. All are entire. The values come from the power
// series and the asymptotic series in 512-bit arithmetic with error bounds (nimblecas.hypergeometric_functions),
// so a returned value has a relative error of a few units of 2^-53 in the modulus.
//
// domain_error: an argument that is not finite. overflow: the modulus is above the range of double; below it
// the value is 0. not_implemented: too few certain bits, for very large arguments near the zeros.

export module nimblecas.scorer;

import std;
import nimblecas.core;

export namespace nimblecas {

[[nodiscard]] auto scorer_gi(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto scorer_gi_prime(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto scorer_hi(std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto scorer_hi_prime(std::complex<double> z) -> Result<std::complex<double>>;

}  // namespace nimblecas
