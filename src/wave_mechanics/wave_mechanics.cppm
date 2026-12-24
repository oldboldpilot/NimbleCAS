// The Schroedinger equation for one particle: bound states, scattering, bands, semiclassics, time.
// @author Olumuyiwa Oluwasanmi
//
// Units with hbar = 1: H = -1/(2 mass) d^2/dx^2 + V. The numerical results come with an estimate of
// their error, from extrapolation in the step. domain_error: an argument that is not finite or
// outside the range that is stated, or a potential that is not finite inside the interval.
// not_converged: the requested accuracy is not reached with 2^18 steps.

export module nimblecas.wave_mechanics;

import std;
import nimblecas.core;

export namespace nimblecas {

using Potential = std::function<double(double)>;

struct WaveOptions {
    double mass = 1.0;
    double accuracy = 1e-9;  // of an energy, absolute or relative to |energy|, whichever is larger
    // Points inside the interval where V jumps or has a kink. One that is not listed only slows the
    // convergence down, and is seen in the error.
    std::vector<double> breakpoints = {};
};

struct BoundState {
    double energy = 0.0;
    double error = 0.0;  // estimated
};

// --- Bound states ------------------------------------------------------------

// The lowest `count` levels in [a, b] with walls at both ends, in order. Level n is identified by its n
// nodes, so none is missed. For a particle on the whole line the walls have to be far enough out that
// the wave function has decayed: that error is the caller's, and is not in `error`.
[[nodiscard]] auto bound_states(const Potential& v, double a, double b, std::int64_t count, const WaveOptions& options = {})
    -> Result<std::vector<BoundState>>;

// The same for the radial equation with angular momentum l >= 0 in three dimensions, in a sphere of
// `radius`. V may be singular at 0, less than r^-2 (Coulomb, Yukawa).
[[nodiscard]] auto radial_bound_states(const Potential& v, std::int64_t l, double radius, std::int64_t count,
                                       const WaveOptions& options = {}) -> Result<std::vector<BoundState>>;

// The normalized real wave function for an energy from bound_states, on a uniform grid with
// `intervals` >= 2 intervals, positive next to a. Accurate to the second order in the grid.
struct WaveFunction {
    std::vector<double> x;
    std::vector<double> psi;
};
[[nodiscard]] auto wave_function(const Potential& v, double a, double b, double energy, std::int64_t intervals,
                                 const WaveOptions& options = {}) -> Result<WaveFunction>;
// The integral of f |psi|^2 by the trapezoidal rule.
[[nodiscard]] auto expectation_value(const WaveFunction& wave, const std::function<double(double)>& f) -> Result<double>;

// Known spectra.
// Levels of -depth on a width, 0 outside: all of them.
[[nodiscard]] auto finite_well_levels(double depth, double width, double mass = 1.0) -> Result<std::vector<double>>;
// Levels of D (1 - exp(-a x))^2 below D: all of them.
[[nodiscard]] auto morse_levels(double depth, double a, double mass = 1.0) -> Result<std::vector<double>>;
// Levels of -lambda (lambda + 1) / (2 mass) sech^2 x, lambda > 0: all below 0.
[[nodiscard]] auto poschl_teller_levels(double lambda, double mass = 1.0) -> Result<std::vector<double>>;
// -mass Z^2 / (2 n^2), and the normalized radial function R_nl(r) for mass 1.
[[nodiscard]] auto hydrogen_level(double z, std::int64_t n, double mass = 1.0) -> Result<double>;
[[nodiscard]] auto hydrogen_radial(double z, std::int64_t n, std::int64_t l, double r) -> Result<double>;
// The normalized n-th state of V = x^2 / 2 for mass 1, n <= 100000.
[[nodiscard]] auto oscillator_function(std::int64_t n, double x) -> Result<double>;

// --- Scattering --------------------------------------------------------------

// A particle that comes from the left with energy E above V(a) and V(b); V is constant outside [a, b].
struct Scattering {
    double transmission = 0.0;
    double reflection = 0.0;
    double error = 0.0;  // of the reflection, and relative of the transmission
};
[[nodiscard]] auto scatter(const Potential& v, double a, double b, double energy, const WaveOptions& options = {})
    -> Result<Scattering>;

// The amplitudes for the same potentials, with the wave numbers k at the left and k' at the right end and x from 0: exp(i k x) from the left becomes transmitted exp(i k' x), and
// reflected_left exp(-i k x) comes back; exp(-i k' x) from the right becomes reflected_right exp(i k' x), and k' / k transmitted exp(-i k x).
struct ScatteringAmplitudes {
    std::complex<double> transmitted;
    std::complex<double> reflected_left;
    std::complex<double> reflected_right;
    double error = 0.0;  // estimated, absolute
};
[[nodiscard]] auto scatter_amplitudes(const Potential& v, double a, double b, double energy, const WaveOptions& options = {}) -> Result<ScatteringAmplitudes>;

// The phase shift, in (-pi/2, pi/2], of a potential that is 0 beyond `radius`, for the wave number
// k > 0. Inside `core` >= 0 the potential is infinite.
[[nodiscard]] auto phase_shift(const Potential& v, std::int64_t l, double k, double radius, double core = 0.0,
                               const WaveOptions& options = {}) -> Result<double>;
// From the phase shifts for l = 0, 1, ..: the total cross section, and |f(theta)|^2.
[[nodiscard]] auto total_cross_section(std::span<const double> phase_shifts, double k) -> Result<double>;
[[nodiscard]] auto differential_cross_section(std::span<const double> phase_shifts, double k, double theta) -> Result<double>;

// A periodic potential with the period [a, b]: cos(q (b - a)) for the quasi-momentum q. The energy is in
// a band where this is in [-1, 1], and in a gap elsewhere.
[[nodiscard]] auto bloch_cosine(const Potential& v, double a, double b, double energy, const WaveOptions& options = {})
    -> Result<double>;

// --- Approximations ----------------------------------------------------------

// The integral of sqrt(2 mass |E - V|) over the part of [a, b] where E > V (`allowed`) or E < V.
[[nodiscard]] auto wkb_action(const Potential& v, double a, double b, double energy, bool allowed, const WaveOptions& options = {})
    -> Result<double>;
// The energy with the action (n + 1/2) pi in [a, b]: for a potential with one well and two turning points.
[[nodiscard]] auto wkb_level(const Potential& v, double a, double b, std::int64_t n, const WaveOptions& options = {})
    -> Result<double>;

// The corrections of order 1 .. order to level n of H0 + g W, H0 diagonal, W real symmetric.
// domain_error where level n is degenerate, or W is not symmetric or not of the right size.
[[nodiscard]] auto perturbation_series(std::span<const double> levels, const std::vector<std::vector<double>>& w, std::int64_t n,
                                       std::int64_t order) -> Result<std::vector<double>>;

// --- Time --------------------------------------------------------------------

// The state after `steps` time steps by Crank and Nicolson, on the inner points of a uniform grid of
// [a, b] with walls: psi has one value for each. The norm is conserved; the error is of the second
// order in the time step and the grid.
[[nodiscard]] auto evolve_wave(const Potential& v, double a, double b, std::vector<std::complex<double>> psi, double time_step,
                               std::int64_t steps, double mass = 1.0) -> Result<std::vector<std::complex<double>>>;

}  // namespace nimblecas
