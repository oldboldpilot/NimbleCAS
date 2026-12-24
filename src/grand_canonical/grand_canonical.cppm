// The grand canonical ensemble: systems that exchange energy and particles with a reservoir, independent identical
// particles in given levels, and the same particles at a fixed number.
// @author Olumuyiwa Oluwasanmi
//
// Temperatures are energies (k_B = 1), as in nimblecas.statistical_mechanics. domain_error: a temperature that is not
// positive and finite, a chemical potential that is not finite, an empty list of levels, or a level that is not finite or
// whose degeneracy is not positive. overflow: a result beyond the range of double.

export module nimblecas.grand_canonical;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.statistical_mechanics;

export namespace nimblecas {

// With Xi the sum of degeneracy exp((mu N - E) / T) over all states. The variances and the covariance are those of the
// numbers in one system, and T d<N>/dmu is the variance of N.
struct GrandThermodynamics {
    double log_partition = 0.0;    // ln Xi
    double grand_potential = 0.0;  // -T ln Xi, which is -P V for a large system
    double particles = 0.0;
    double energy = 0.0;
    double entropy = 0.0;
    double particle_variance = 0.0;
    double energy_variance = 0.0;
    double covariance = 0.0;     // of the energy and the number
    double heat_capacity = 0.0;  // T dS/dT at a fixed mean number; at a fixed mu if the number does not vary
    double open_heat_capacity = 0.0;  // T dS/dT at a fixed chemical potential
};

// A state of the whole system with its number of particles, which may be any finite number (a charge, for example).
struct ParticleState {
    double energy = 0.0;
    double particles = 0.0;
    double degeneracy = 1.0;  // > 0
};
// The ensemble of a finite list of states. Nothing overflows on the way for any temperature.
[[nodiscard]] auto grand_canonical_ensemble(std::span<const ParticleState> states, double temperature, double chemical_potential)
    -> Result<GrandThermodynamics>;

// From ln Xi as an expression in beta = 1/T and mu: the means, the variance of the number, the entropy and the grand
// potential, exactly. The energy is mu N - d lnXi/d beta.
struct SymbolicGrandThermodynamics {
    Expr particles;
    Expr energy;
    Expr entropy;
    Expr particle_variance;
    Expr grand_potential;
};
[[nodiscard]] auto symbolic_grand_thermodynamics(const Expr& log_partition, std::string_view beta = "beta", std::string_view mu = "mu")
    -> Result<SymbolicGrandThermodynamics>;

// --- Independent particles ---------------------------------------------------

// Boltzmann's particles are distinct, and their states are divided by N!.
enum class ParticleStatistics : std::uint8_t { boltzmann, fermion, boson };

// Particles without forces between them in one-particle levels, open to a reservoir.
struct IndependentParticles {
    double chemical_potential = 0.0;
    GrandThermodynamics mean;
    std::vector<double> occupations;  // the mean number in one state of each level, without the degeneracy
};
// domain_error also for bosons with a chemical potential that is not below every level.
[[nodiscard]] auto independent_particles(std::span<const EnergyLevel> levels, ParticleStatistics statistics, double temperature,
                                         double chemical_potential) -> Result<IndependentParticles>;

// The same with the chemical potential for which the mean number is `particles` > 0; for fermions it is below the number of states. For
// bosons all results keep their digits even where the chemical potential is so near the lowest level that both round to one double.
[[nodiscard]] auto independent_particles_of_number(std::span<const EnergyLevel> levels, ParticleStatistics statistics, double temperature,
                                                   double particles) -> Result<IndependentParticles>;

// Exactly `particles` >= 0 of them, without a reservoir: the canonical ensemble. For fermions and bosons the degeneracies are
// whole numbers, and there are at least as many states as fermions. All terms of the recursion are positive, so nothing
// cancels. not_implemented when the number of states times that of the particles is above 2^26 (fermions and bosons).
[[nodiscard]] auto fixed_number_ensemble(std::span<const EnergyLevel> levels, ParticleStatistics statistics, double temperature,
                                         std::int64_t particles) -> Result<Thermodynamics>;

}  // namespace nimblecas
