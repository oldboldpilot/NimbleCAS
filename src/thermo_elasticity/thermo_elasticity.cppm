// Linear thermo-elasticity in two and three dimensions, coupled both ways: heat strains the body, and strain heats it.
// @author Olumuyiwa Oluwasanmi
//
// For the displacement u and the change of temperature w from a uniform reference T0, with the strain e = (grad u + grad u^T) / 2:
//   density u_tt = div s + force,          s = 2 mu e + lambda tr(e) 1 - beta w 1,   beta = (3 lambda + 2 mu) expansion
//   capacity w_t = div(conductivity grad w) + heat - T0 beta div u_t
// The strain and |w| / T0 are taken as small. In the plane the strain is plane. Finite elements of the space given for all fields,
// double precision; what is returned solves the discrete equations.
//
// Errors:
//   domain_error      a malformed space, a constant out of range, data that are not finite, or too few nodes held to
//                     determine the displacement
//   division_by_zero  a singular discrete system
//   not_implemented   more than 60,000 unknowns, since the matrix is factorized

export module nimblecas.thermo_elasticity;

import std;
import nimblecas.core;
import nimblecas.finite_elements;

export namespace nimblecas {

struct ThermoElasticMaterial {
    double lame_lambda = 1.0;
    double lame_mu = 1.0;       // positive, and dimension lambda + 2 mu > 0
    double expansion = 0.0;     // linear, per degree
    double conductivity = 1.0;  // positive or 0
    double capacity = 1.0;      // per volume, at constant strain; positive
    double reference = 1.0;     // the absolute temperature T0, positive
    double density = 0.0;       // 0: without inertia, always in equilibrium
};

using TimedScalar = std::function<double(const FePoint& x, double t)>;
using TimedVector = std::function<FePoint(const FePoint& x, double t)>;

// Empty functions are 0. The displacement is held where `displacement` has a value at the start, and there at all times;
// elsewhere the boundary carries the traction s n. Likewise `change` and the heat flux into the body.
struct ThermoElasticProblem {
    ThermoElasticMaterial material;
    TimedVector force;
    TimedScalar heat;
    std::function<std::optional<FePoint>(const FePoint& x, double t)> displacement;
    TimedVector traction;
    std::function<std::optional<double>(const FePoint& x, double t)> change;
    TimedScalar flux;
    // At the start. Without a density the displacement follows from the change, and these two are not used.
    FeVector first_displacement;
    FeVector first_velocity;
    FeScalar first_change;
};

struct ThermoElasticState {
    std::vector<FePoint> displacement;  // at the nodes
    std::vector<FePoint> velocity;      // empty without a density
    std::vector<double> change;
    // e:s_e / 2 + density |u_t|^2 / 2 + capacity w^2 / (2 T0), with the stress s_e without the thermal part. It changes by the work of the
    // forces and of what holds the body, and by the heat times w / T0, and falls by conductivity |grad w|^2 / T0.
    double energy = 0.0;
    double supplied = 0.0;    // from the start: work and heat w / T0, also through the nodes that are held
    double dissipated = 0.0;  // from the start
};
// From time.start to time.end: the start, then the state after each step. theta = 1/2 is of second order in the step, and then
// energy = first energy + supplied - dissipated up to rounding; a larger theta damps what the steps do not follow.
[[nodiscard]] auto solve_thermo_elasticity(const FeSpace& space, const ThermoElasticProblem& problem, const TimeStepping& time)
    -> Result<std::vector<ThermoElasticState>>;

// The stress s in a cell, at its centroid, by rows.
[[nodiscard]] auto thermo_elastic_stress(const FeSpace& space, const ThermoElasticMaterial& material, const ThermoElasticState& state, std::size_t cell)
    -> Result<std::array<std::array<double, 3>, 3>>;

}  // namespace nimblecas
