// Virial coefficients beyond the second: from cluster integrals, of ideal quantum gases, of hard spheres, and of any central pair
// potential up to the fourth.
// @author Olumuyiwa Oluwasanmi
//
// P / (n T) = 1 + B_2 n + B_3 n^2 + .. for the number density n. The second coefficient of a potential is second_virial of
// nimblecas.statistical_mechanics, and nimblecas.thermodynamics takes coefficients to pressures.

export module nimblecas.virial;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.statistical_mechanics;
import nimblecas.grand_canonical;

export namespace nimblecas {

// The largest number of coefficients in one call.
inline constexpr std::size_t kMaxVirials = 60;

// --- Mayer's relations -------------------------------------------------------

// P / T = z + b_2 z^2 + b_3 z^3 + .. for the activity z, and n = z + 2 b_2 z^2 + 3 b_3 z^3 + ..; from b_2, b_3, .. follow B_2, B_3, ..,
// as many as are given: B_n = 1/n times the coefficient of z^(n-1) in (1 + 2 b_2 z + 3 b_3 z^2 + ..)^(1-n).
// not_implemented for more than kMaxVirials. The version with double loses digits where B_n is small against the terms of its sum.
[[nodiscard]] auto virials_from_clusters(std::span<const BigRational> clusters) -> Result<std::vector<BigRational>>;
[[nodiscard]] auto virials_from_clusters(std::span<const double> clusters) -> Result<std::vector<double>>;
// The inverse.
[[nodiscard]] auto clusters_from_virials(std::span<const BigRational> virials) -> Result<std::vector<BigRational>>;
[[nodiscard]] auto clusters_from_virials(std::span<const double> virials) -> Result<std::vector<double>>;

// --- Known coefficients ------------------------------------------------------

// B_2 .. B_(count+1) of particles without forces but with quantum statistics, B_n in units of the thermal wavelength to the power
// dimension (n - 1), for `spin_states` states of spin. All digits are right: the sums are taken with 380 bits or more. Boltzmann's particles
// have 0. domain_error for a dimension outside 1 .. 100 or spin_states < 1; not_implemented for count > kMaxVirials.
[[nodiscard]] auto ideal_quantum_virials(ParticleStatistics statistics, std::int64_t dimension, std::int64_t spin_states, std::size_t count)
    -> Result<std::vector<double>>;

// B_n / B_2^(n-1) of hard spheres of diameter 1 in 1 (all n), 2 or 3 dimensions (n = 2, 3, 4), from closed forms; B_2 is half the volume of
// the ball of radius 1. not_implemented for a greater n in 2 or 3 dimensions, where no closed form is known.
[[nodiscard]] auto hard_sphere_virial(std::int64_t dimension, std::int64_t n) -> Result<double>;

// --- Any central potential in 3 dimensions -----------------------------------

// The third coefficient for forces between pairs, with the arguments of second_virial: U may be +infinity near 0, falls off as r^-4 or
// faster beyond some tens of `scale`, and `jumps` are the distances where it is not continuous. The relative error is below 1e-8, except near
// a zero of B_3, where it is that part of the sum of the absolute terms. not_converged where that is not reached.
[[nodiscard]] auto third_virial(const PairPotential& potential, double temperature, double scale, std::span<const double> jumps = {})
    -> Result<double>;

// The fourth coefficient, from its three cluster integrals. The one in which all four particles are bound to each other is a sum over Legendre
// polynomials; what is left out of it is estimated.
struct VirialEstimate {
    double value = 0.0;
    double error = 0.0;  // an estimate, not a bound
};
[[nodiscard]] auto fourth_virial(const PairPotential& potential, double temperature, double scale, std::span<const double> jumps = {})
    -> Result<VirialEstimate>;

}  // namespace nimblecas
