// Theta functions of several variables (DLMF chapter 21).
// @author Olumuyiwa Oluwasanmi
//
//     theta[alpha, beta](z | Omega) = sum over n in Z^g of
//         exp(2 pi i ((n + alpha) . Omega . (n + alpha) / 2 + (n + alpha) . (z + beta))),
// for a symmetric Omega of g rows whose imaginary part is positive definite. Every lattice point in the
// ellipsoid that matters is added with 512 bits, so the relative error of the modulus is a few units of
// 2^-53, near the zeros too. A sum below 2^-380 of its largest term is reported as 0: that happens where
// the terms cancel in pairs.
//
// domain_error: sizes that do not agree, g = 0, a value that is not finite, an Omega that is not
// symmetric, or an imaginary part that is not positive definite. overflow: the modulus is above the
// range of double. not_implemented: g above 6, an entry above 1e12, or an ellipsoid with more than
// 200000 points, which is what an imaginary part near singular gives, and g = 5 or 6 in most cases.

export module nimblecas.riemann_theta;

import std;
import nimblecas.core;

export namespace nimblecas {

struct ThetaCharacteristic {
    std::vector<double> alpha;
    std::vector<double> beta;
};

// omega by rows, g^2 entries; z has g.
[[nodiscard]] auto riemann_theta(std::span<const std::complex<double>> z, std::span<const std::complex<double>> omega)
    -> Result<std::complex<double>>;
[[nodiscard]] auto riemann_theta(std::span<const std::complex<double>> z, std::span<const std::complex<double>> omega,
                                 const ThetaCharacteristic& characteristic) -> Result<std::complex<double>>;
// exp(-pi Im z . (Im Omega)^-1 . Im z) theta(z | Omega), which is bounded in z (21.2.2).
[[nodiscard]] auto scaled_riemann_theta(std::span<const std::complex<double>> z, std::span<const std::complex<double>> omega)
    -> Result<std::complex<double>>;

}  // namespace nimblecas
