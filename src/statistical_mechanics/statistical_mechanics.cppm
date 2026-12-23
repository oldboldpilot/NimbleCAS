// Statistical mechanics in equilibrium: ensembles, quantum gases, solids, spin models, real gases.
// @author Olumuyiwa Oluwasanmi
//
// Temperatures are energies (k_B = 1), and entropies and heat capacities are pure numbers, unless a
// function states units. domain_error: a temperature that is not positive and finite, or an argument
// outside the range that is stated.

export module nimblecas.statistical_mechanics;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// --- Ensembles ---------------------------------------------------------------

struct Thermodynamics {
    double log_partition = 0.0;
    double energy = 0.0;
    double free_energy = 0.0;    // -T ln Z
    double entropy = 0.0;
    double heat_capacity = 0.0;  // the variance of the energy over T^2
};

struct EnergyLevel {
    double energy = 0.0;
    double degeneracy = 1.0;  // > 0
};
// The canonical ensemble of a finite list of levels. Nothing overflows for any temperature.
// domain_error for an empty list.
[[nodiscard]] auto canonical_ensemble(std::span<const EnergyLevel> levels, double temperature) -> Result<Thermodynamics>;

// The oscillator with the levels (n + 1/2) quantum, quantum > 0.
[[nodiscard]] auto oscillator_ensemble(double quantum, double temperature) -> Result<Thermodynamics>;

// The linear rotor with the levels B l (l + 1) of degeneracy 2l + 1, B > 0. not_implemented for
// temperature / B above 1e8, where the sum has too many terms.
[[nodiscard]] auto rotor_ensemble(double rotational_constant, double temperature) -> Result<Thermodynamics>;

// From ln Z as an expression in beta = 1/T: the energy -d lnZ/d beta, its variance, the heat capacity
// and the entropy, exactly.
struct SymbolicThermodynamics {
    Expr energy;
    Expr variance;
    Expr heat_capacity;
    Expr entropy;
};
[[nodiscard]] auto symbolic_thermodynamics(const Expr& log_partition, std::string_view beta = "beta")
    -> Result<SymbolicThermodynamics>;

// --- Gases -------------------------------------------------------------------

// h / sqrt(2 pi m k T) in metres, for a mass in kg and a temperature in K.
[[nodiscard]] auto thermal_wavelength(double mass, double kelvin) -> Result<double>;

// Sackur and Tetrode: the entropy per particle for the volume per particle in cubed thermal
// wavelengths. It is negative, and the formula wrong, where that is below exp(-5/2).
[[nodiscard]] auto sackur_tetrode(double reduced_volume) -> Result<double>;

// The free gas in 3 dimensions, not relativistic. Fermions: energies in units of the Fermi energy and
// t = T / T_F in [1e-3, 1e6]. Bosons: in units of the temperature of condensation, t = T / T_c in
// [1e-6, 1e6]; the condensed part is 1 - t^(3/2) for t < 1, where the chemical potential is 0.
struct QuantumGas {
    double chemical_potential = 0.0;
    double energy = 0.0;  // per particle
    double condensate = 0.0;
};
[[nodiscard]] auto fermi_gas(double t) -> Result<QuantumGas>;
[[nodiscard]] auto bose_gas(double t) -> Result<QuantumGas>;

// The heat capacity of a solid divided by 3N, for x = characteristic temperature / T >= 0.
[[nodiscard]] auto einstein_heat_capacity(double x) -> Result<double>;
[[nodiscard]] auto debye_heat_capacity(double x) -> Result<double>;

// The second virial coefficient -2 pi integral (exp(-U(r)/T) - 1) r^2 dr over r > 0. U may be +infinity
// near 0. `scale` > 0 is a length on which U varies: U must have decayed as r^-4 or faster beyond some
// tens of it. `jumps` are the distances > 0 where U is not continuous: one that is not listed can be
// missed, and the result is then wrong without a sign of it. not_converged when the integral does not reach the relative accuracy 1e-8.
using PairPotential = std::function<double(double)>;
[[nodiscard]] auto second_virial(const PairPotential& potential, double temperature, double scale,
                                 std::span<const double> jumps = {}) -> Result<double>;

// The same for 4 (r^-12 - r^-6), by its series, for T in [0.1, 1e6], with a relative error below 1e-10
// except next to the zero at T = 3.4179.
[[nodiscard]] auto lennard_jones_virial(double temperature) -> Result<double>;

// --- Spins -------------------------------------------------------------------

// The Ising model H = -J sum s s' - h sum s. J may be negative (antiferromagnet).

// The infinite chain, per site.
struct IsingChain {
    double free_energy = 0.0;
    double energy = 0.0;
    double magnetization = 0.0;
    double correlation_length = 0.0;  // in sites; 0 for J = 0
};
[[nodiscard]] auto ising_chain(double coupling, double field, double temperature) -> Result<IsingChain>;

// ln Z of a ring of n >= 1 spins, exactly the trace of the n-th power of the transfer matrix.
// overflow where an odd ring with J < 0 is so cold that its Boltzmann factors leave the range of double.
[[nodiscard]] auto ising_ring_log_partition(double coupling, double field, double temperature, std::int64_t n)
    -> Result<double>;

// The infinite square lattice without a field, by Onsager, per site. The heat capacity is infinite at
// the critical temperature, and `overflow` is returned within 1e-12 of it.
struct IsingSquare {
    double free_energy = 0.0;
    double energy = 0.0;
    double entropy = 0.0;
    double heat_capacity = 0.0;
    double magnetization = 0.0;  // spontaneous (staggered for J < 0)
};
[[nodiscard]] auto ising_square(double coupling, double temperature) -> Result<IsingSquare>;

// 2 |J| / ln(1 + sqrt 2).
[[nodiscard]] auto ising_critical_temperature(double coupling) -> Result<double>;

// The number of states of a finite lattice with k unsatisfied bonds, for k = 0, 1, .. : exact. Open or
// periodic boundaries in both directions. domain_error for a size below 1, or below 3 when periodic;
// overflow for more than 6 columns or 60 sites.
[[nodiscard]] auto ising_state_counts(std::int64_t rows, std::int64_t columns, bool periodic)
    -> Result<std::vector<std::int64_t>>;

// The magnetization m >= 0 (for h >= 0; of the sign of h otherwise) with m = tanh((z J m + h) / T): the
// stable solution of mean field theory for z neighbours. J >= 0, z >= 0.
[[nodiscard]] auto mean_field_magnetization(double coupling, double neighbours, double field, double temperature)
    -> Result<double>;

}  // namespace nimblecas
