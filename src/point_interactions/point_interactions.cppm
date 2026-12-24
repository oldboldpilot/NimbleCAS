// NimbleCAS Green functions, transition matrices and bound states of delta potentials.
// @author Olumuyiwa Oluwasanmi
//
// Units with hbar = 1, H = -Delta / (2 m) + centers, and (E - H) G = delta as in nimblecas.particle_kernels: outgoing (retarded) for real E > 0. On the line a
// center is strength delta(x - a). In two and three dimensions such a product has no meaning, and a center is given by its scattering length a instead: near it
// psi is a multiple of log(r / a), or of 1 / r - 1 / a. The formula of Krein is exact: G = G0 + sum G0(x, a_i) T_ij G0(a_j, y).
//
// The arithmetic has 512 bits, so nearly equal centers and energies near 0 or near a level cost no digits.
// Sources: Albeverio, Gesztesy, Hoegh-Krohn and Holden, Solvable Models in Quantum Mechanics (2nd ed.), chapters I.1, I.3, I.5, II.1, II.2; for the
// kernel of time Gaveau and Schulman, J. Phys. A 19 (1986) 1833.
//
// Errors: domain_error for arguments outside the stated range or not finite, at a level, where the kernel is infinite, and for E = 0 in one and two
// dimensions, where G0 has no limit; overflow for a value beyond double.

export module nimblecas.point_interactions;

import std;
import nimblecas.core;

export namespace nimblecas::green {

inline constexpr std::size_t kMostCenters = 64;

struct PointInteractions {
    double mass = 1.0;                         // > 0
    std::vector<std::vector<double>> centers;  // 1 to kMostCenters different points of the same dimension 1, 2 or 3
    // One for each center. On the line the strength, attractive below 0. In space the scattering length, of any sign, with a bound state 1 / (2 m a^2) below 0 for
    // a > 0. In the plane it is > 0, and there is always a bound state. A center with the strength 0, or the length 0 in space, does nothing.
    std::vector<double> strengths;
};

[[nodiscard]] auto point_green(const PointInteractions& p, std::complex<double> energy, std::span<const double> x, std::span<const double> y) -> Result<std::complex<double>>;
// T_ij, in the order of the centers; symmetric, not Hermitian.
[[nodiscard]] auto point_t_matrix(const PointInteractions& p, std::complex<double> energy) -> Result<std::vector<std::vector<std::complex<double>>>>;
// The levels below 0 in increasing order, with their multiplicity: by the number of negative eigenvalues of T^-1, so that none is missed whose decay length is
// below about 1e60 times that of the strongest center.
[[nodiscard]] auto point_levels(const PointInteractions& p) -> Result<std::vector<double>>;
// <out| T |in> = the sum of exp(-i out a_i) T_ij exp(i in a_j) for two wave vectors of the same length k > 0, E = k^2 / (2 m). On the line the transmitted
// amplitude is 1 - i m / k <in| T |in>, the reflected one -i m / k <-in| T |in>. In space the scattering amplitude is -m / (2 pi) <out| T |in>.
// domain_error when the lengths differ by more than 1e-12 of them.
[[nodiscard]] auto point_transition(const PointInteractions& p, std::span<const double> out, std::span<const double> in) -> Result<std::complex<double>>;

// <x| exp(-tau H) |y> on the line for one center strength delta(x), for Re tau >= 0 and tau != 0; tau = i t is the propagator.
[[nodiscard]] auto delta_kernel(double mass, double strength, std::complex<double> tau, double x, double y) -> Result<std::complex<double>>;

}  // namespace nimblecas::green
