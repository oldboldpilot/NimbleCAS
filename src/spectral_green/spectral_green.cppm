// NimbleCAS Green functions of many particles in equilibrium: spectral functions, densities of states, sums over the frequencies of Matsubara, components of Keldysh.
// @author Olumuyiwa Oluwasanmi
//
// Units with hbar = k_B = 1, energies from the chemical potential. For operators c with [c, c^dagger] = 1 (bose) or {c, c^dagger} = 1 (fermi):
//   retarded(t) = -i theta(t) <[c(t), c^dagger]>, which is the integral of A(e) / (w + i 0 - e) de, with A = -Im retarded / pi and the integral 1;
//   greater(t) = -i <c(t) c^dagger>, lesser(t) = -i <c^dagger c(t)> for bosons and +i <c^dagger c(t)> for fermions;
//   in imaginary time G(tau) = -<T c(tau) c^dagger> = T sum exp(-i w_n tau) G(i w_n), w_n = (2 n + 1) pi T for fermions and 2 n pi T for bosons.
// Transforms in time are integrals of exp(i w t) G(t) dt. Books with A = -2 Im retarded have 2 pi times this A. The fields of nimblecas.field_propagators have
// another convention, that of the operator d^2/dt^2 + E^2.
//
// Sources: Mahan, Many-Particle Physics (3rd ed.), chapter 3; Fetter and Walecka, Quantum Theory of Many-Particle Systems, sections 25 and 31; Kamenev, Field Theory of
// Non-Equilibrium Systems, chapters 2 and 9.
//
// Errors: domain_error for arguments outside the stated range or not finite, and where the value is infinite; overflow for a value beyond double; not_converged where an
// integral does not reach its accuracy.

export module nimblecas.spectral_green;

import std;
import nimblecas.core;

export namespace nimblecas::green {

enum class Statistics : std::uint8_t { fermi, bose };

// 1 / (exp(energy / temperature) + 1), or with -1; for temperature = 0 the limit. domain_error for bosons at the energy 0.
[[nodiscard]] auto occupation(Statistics kind, double energy, double temperature) -> Result<double>;
[[nodiscard]] auto matsubara_frequency(Statistics kind, std::int64_t n, double temperature) -> Result<double>;

// ---- Functions with poles ------------------------------------------------------------------------------------------------------------------

// weight / (z - energy)^order, 1 <= order <= 20.
struct GreenPole {
    std::complex<double> energy;
    std::complex<double> weight = 1.0;
    int order = 1;
};
[[nodiscard]] auto pole_green(std::span<const GreenPole> poles, std::complex<double> z) -> Result<std::complex<double>>;
// T times the sum over all n of exp(i w_n 0+) R(i w_n), where R is the sum of the poles. The factor matters only when R falls like 1 / z: it gives G(tau = -0), which is the
// occupation for fermions and -1 times it for bosons. temperature > 0; domain_error for a pole at one of the frequencies.
[[nodiscard]] auto matsubara_sum(std::span<const GreenPole> poles, Statistics kind, double temperature) -> Result<std::complex<double>>;
// T times the sum of exp(-i w_n tau) R(i w_n) for 0 < tau < 1 / T.
[[nodiscard]] auto matsubara_time(std::span<const GreenPole> poles, Statistics kind, double temperature, double tau) -> Result<std::complex<double>>;

// ---- Spectral functions ----------------------------------------------------------------------------------------------------------------------

// A density on [from, to], which may be infinite. List in `breakpoints` the points inside where it is not smooth; singularities that can be integrated are allowed there and
// at the ends. For an infinite range a breakpoint at each peak is needed.
struct Spectrum {
    std::function<double(double)> density;
    double from = -1.0;
    double to = 1.0;
    std::vector<double> breakpoints = {};
};
// The integral of A(e) / (z - e) with a relative error of about 1e-9, for any distance of z from the axis, but 1e-7 when the density is
// infinite at an end or a breakpoint other than 0. For real z the retarded function: the principal value (the relation of
// Kramers and Kronig) and -i pi A(z). domain_error for real z at an end or a breakpoint.
[[nodiscard]] auto green_of_spectrum(const Spectrum& a, std::complex<double> z) -> Result<std::complex<double>>;
// G(tau) = - the integral of A(e) exp(-e tau) / (1 +- exp(-e / T)) for 0 < tau < 1 / T. For bosons A has to vanish at e = 0.
[[nodiscard]] auto time_of_spectrum(const Spectrum& a, Statistics kind, double temperature, double tau) -> Result<double>;

// A free particle with E = k^2 / (2 m): states for each unit of energy and of volume in 1 to 100 dimensions, without spin; 0 below E = 0. domain_error at E = 0 in one and two
// dimensions.
[[nodiscard]] auto free_density_of_states(int dimension, double mass, double energy) -> Result<double>;

// ---- Components in equilibrium -------------------------------------------------------------------------------------------------------------------

// By the theorem of fluctuation and dissipation, greater / lesser = -+exp(w / T) for fermions and bosons. keldysh = greater + lesser, feynman = retarded + lesser is
// ordered in time and dyson = lesser - advanced in the opposite order.
struct EquilibriumComponents {
    std::complex<double> retarded;
    std::complex<double> advanced;
    std::complex<double> greater;
    std::complex<double> lesser;
    std::complex<double> keldysh;
    std::complex<double> feynman;
    std::complex<double> dyson;
};
// From the retarded function at the real frequency w. temperature >= 0; domain_error for bosons at w = 0.
[[nodiscard]] auto equilibrium_components(Statistics kind, std::complex<double> retarded, double w, double temperature) -> Result<EquilibriumComponents>;

}  // namespace nimblecas::green
