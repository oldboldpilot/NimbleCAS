// NimbleCAS Green functions of one quantum particle in the potential of an oscillator and of Coulomb.
// @author Olumuyiwa Oluwasanmi
//
// Units with hbar = 1, H = -Delta / (2 m) + V. Kernels of time are <x| exp(-tau H) |y> for Re tau >= 0: tau = i t is the propagator for the time
// t of either sign, tau = beta the density matrix, not normalized. Green functions of energy are those of the physicists, (E - H) G = delta, so
// -1 times what nimblecas.free_green calls the kernel of -Delta + sigma, times 2 m. For real E > 0 they are outgoing, the limit E + i 0 (retarded);
// the advanced one is the conjugate.
//
// Sources: Mehler (1866) in the form of Feynman and Hibbs, Quantum Mechanics and Path Integrals, problem 3-8, with the phase of Maslov;
// Hostler, J. Math. Phys. 5 (1964) 591; DLMF 13.14 for the functions of Whittaker.
//
// Errors: domain_error for arguments outside the stated range or not finite, where the kernel is infinite, and at an eigenvalue; overflow for a value
// beyond double; not_implemented where the functions of Whittaker lose their digits in 512 bits, for |charge m / sqrt(2 m E)| beyond some hundreds.

export module nimblecas.particle_kernels;

import std;
import nimblecas.core;

export namespace nimblecas::green {

// V = m frequency^2 x^2 / 2 in x.size() dimensions, 1 to 100, for frequency >= 0; 0 is the free particle. In real time the phase falls by pi / 2 for
// each dimension with every half period; there, and for tau = 0, the kernel is a delta function: domain_error.
[[nodiscard]] auto mehler_kernel(double mass, double frequency, std::complex<double> tau, std::span<const double> x, std::span<const double> y) -> Result<std::complex<double>>;

// V = -charge / r in three dimensions, attractive for charge > 0, for all complex E: with E = 0 too, which is no eigenvalue. domain_error for x = y and
// at the levels E = -m charge^2 / (2 n^2).
[[nodiscard]] auto coulomb_green(double charge, double mass, std::complex<double> energy, const std::array<double, 3>& x, const std::array<double, 3>& y) -> Result<std::complex<double>>;
// Its part with the angular number l, 0 to 1000, for the functions r psi: (E + (d^2/dr^2 - l (l + 1) / r^2) / (2 m) + charge / r) g = delta(r - s) for r, s > 0.
// G is the sum over l of (2 l + 1) / (4 pi r s) g_l(r, s) P_l(cos angle).
[[nodiscard]] auto coulomb_radial_green(double charge, double mass, int l, std::complex<double> energy, double r, double s) -> Result<std::complex<double>>;

}  // namespace nimblecas::green
