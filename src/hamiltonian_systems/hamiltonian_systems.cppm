// Symplectic integration of Hamiltonian systems and Melnikov's function of a homoclinic orbit.
// @author Olumuyiwa Oluwasanmi
//
// Errors:
//   domain_error     bad input
//   undefined_value  the field or the state stopped being finite
//   not_converged    the implicit stages, or the integral, did not settle
//   not_implemented  a size beyond the stated limits

export module nimblecas.hamiltonian_systems;

import std;
import nimblecas.core;
import nimblecas.odesolve;

export namespace nimblecas {

inline constexpr std::size_t max_symplectic_steps = 1'000'000;

// f = -grad V for H = |p|^2 / 2 + V(q).
using ForceField = std::function<Result<void>(std::span<const double>, std::span<double>)>;

struct PhaseState {
    std::vector<double> q;
    std::vector<double> p;
};

enum class SymplecticMethod : std::uint8_t {
    stormer_verlet,  // order 2
    yoshida4         // order 4, three Verlet steps (Yoshida 1990)
};

// The states at 0, h, 2 h, ..., count h; h may be negative. At most 64 degrees of freedom.
[[nodiscard]] auto symplectic_integrate(const ForceField& force, const PhaseState& start, double h,
                                        std::size_t count,
                                        SymplecticMethod method = SymplecticMethod::stormer_verlet)
    -> Result<std::vector<PhaseState>>;

// The two stage Gauss method of order 4 for y' = f(t, y), symplectic for every Hamiltonian
// system. The stages are solved by fixed point iteration, which needs h times the Lipschitz
// constant of f below about 1. At most 128 states.
[[nodiscard]] auto gauss_legendre_integrate(const OdeRhs& f, std::span<const double> y0, double h,
                                            std::size_t count)
    -> Result<std::vector<std::vector<double>>>;

using PlanarField = std::function<std::array<double, 2>(double x, double y)>;
using PlanarForcing = std::function<std::array<double, 2>(double x, double y, double t)>;
using PlanarOrbit = std::function<std::array<double, 2>(double t)>;

struct MelnikovValue {
    double value;
    double error_estimate;  // the change at the last halving of the step, plus the end terms
};

// M(t0) = integral of f(q(t)) ^ g(q(t), t + t0) dt over (-half_width, half_width) for the system
// x' = f(x) + eps g(x, t) and its homoclinic orbit q. For a Hamiltonian f, a simple zero of M means
// that the stable and unstable manifolds cross for small eps > 0; this is a numerical value, so no
// verdict is returned. The orbit is taken as given. not_converged if the integrand has not died
// away at the ends.
[[nodiscard]] auto melnikov_function(const PlanarOrbit& orbit, const PlanarField& field,
                                     const PlanarForcing& forcing, double t0, double half_width = 40.0)
    -> Result<MelnikovValue>;

}  // namespace nimblecas
