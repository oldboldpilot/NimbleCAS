// NimbleCAS scattering of one particle by the equation of Lippmann and Schwinger: partial waves for local and nonlocal potentials, the series of Born, the line.
// @author Olumuyiwa Oluwasanmi
//
// Units with hbar = 1, H = p^2 / (2 m) + V, E = k^2 / (2 m) + i 0. For the angular number l and the elements
//   V_l(p, q) = the integral of r^2 j_l(p r) V(r) j_l(q r) dr
// with the spherical functions of Bessel, T = V + V G0 T is
//   T_l(p, q; E) = V_l(p, q) + (2 / pi) times the integral of u^2 V_l(p, u) T_l(u, q; E) / (E + i 0 - u^2 / (2 m)) du.
// The amplitude is f = the sum of (2 l + 1) f_l P_l(cos theta) with f_l = -2 m T_l(k, k) = exp(i d_l) sin(d_l) / k, and the cross section |f|^2. Books with the factor 2 / pi
// in V_l, or with another norm of plane waves, have another T; f and the phase shifts d_l are the same. nimblecas.wave_mechanics has phase shifts of local
// potentials and the amplitudes on the line by the equation in space, and nimblecas.point_interactions centers of range zero.
//
// Sources: Taylor, Scattering Theory, chapters 8 to 11; Haftel and Tabakin, Nucl. Phys. A 158 (1970) 1, for the method; Newton, Scattering Theory of Waves and Particles,
// chapter 17, for the line.
//
// Errors: domain_error for arguments outside the stated range or not finite, a potential that is not finite, and at a level; not_converged where an integral does not
// reach its accuracy; overflow for a value beyond double.

export module nimblecas.lippmann_schwinger;

import std;
import nimblecas.core;

export namespace nimblecas::green {

// ---- Partial waves -----------------------------------------------------------------------------------------------------------------------------

using MomentumPotential = std::function<double(double p, double q)>;  // V_l, symmetric, for p, q >= 0

// The integral over momenta has `points` points u = scale (1 + x) / (1 - x), x those of Gauss and Legendre. scale: about 1 / the range of the potential. 8 to 256 even points.
struct MomentumMesh {
    int points = 48;
    double scale = 1.0;
};

// V_l of a local potential that is 0 beyond `reach`, by quadrature. `breakpoints`: where it jumps or has a kink.
[[nodiscard]] auto central_element(const std::function<double(double)>& v, int l, double p, double q, double reach, const std::vector<double>& breakpoints = {}) -> Result<double>;

// T_l(p, q; E) for any complex E, outgoing for real E > 0. `error` is the difference from the result with half as many points more.
struct MomentumValue {
    std::complex<double> value;
    double error = 0.0;
};
[[nodiscard]] auto partial_wave_t(const MomentumPotential& v, double mass, std::complex<double> energy, double p, double q, const MomentumMesh& mesh = {}) -> Result<MomentumValue>;
// The phase shift in (-pi / 2, pi / 2] for the wave number k > 0, with the error in the same sense.
struct PhaseShift {
    double value = 0.0;
    double error = 0.0;
};
[[nodiscard]] auto partial_wave_phase(const MomentumPotential& v, double mass, double k, const MomentumMesh& mesh = {}) -> Result<PhaseShift>;
// The terms of T_l(k, k) of the orders 1 to `order` in V, 1 to 100, not summed; the first is V_l(k, k). Not for strong potentials: the sum need not converge.
[[nodiscard]] auto partial_wave_born(const MomentumPotential& v, double mass, double k, int order, const MomentumMesh& mesh = {}) -> Result<std::vector<std::complex<double>>>;

// ---- Amplitudes ------------------------------------------------------------------------------------------------------------------------------------

// The first approximation of Born, -2 m times the integral of r^2 V(r) sin(q r) / (q r) dr, for the momentum transfer q = 2 k sin(theta / 2) >= 0.
[[nodiscard]] auto born_amplitude(const std::function<double(double)>& v, double mass, double q, double reach, const std::vector<double>& breakpoints = {}) -> Result<double>;
// f from the phase shifts for l = 0, 1, .. at the angle with this cosine. Im f(1) = k / (4 pi) times the total cross section.
[[nodiscard]] auto wave_amplitude(std::span<const double> phase_shifts, double k, double cosine) -> Result<std::complex<double>>;

// ---- The line ------------------------------------------------------------------------------------------------------------------------------------------

// V on [from, to] and 0 outside, k > 0: exp(i k x) from the left becomes transmitted exp(i k x) on the right and reflected_left exp(-i k x) more on the left; reflected_right is that of
// exp(-i k x) from the right, which is transmitted alike. nimblecas.wave_mechanics.scatter_amplitudes has their sums.
struct LineWaves {
    std::complex<double> transmitted;
    std::complex<double> reflected_left;
    std::complex<double> reflected_right;
};
// The terms of the orders 0 to `order` <= 100 in V: psi = exp(i k x) + G0 V psi iterated in space. not_converged for k (to - from) above 1e5.
[[nodiscard]] auto line_born_terms(const std::function<double(double)>& v, double from, double to, double mass, double k, int order, const std::vector<double>& breakpoints = {}) -> Result<std::vector<LineWaves>>;

}  // namespace nimblecas::green
