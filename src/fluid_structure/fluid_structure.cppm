// A viscous fluid and an elastic body that touch, solved as one: each carries the other along.
// @author Olumuyiwa Oluwasanmi
//
// In the fluid:  density v_t = div(2 viscosity e(v)) - grad p + force,  div v = 0
// in the body:   density u_tt = div(2 mu e(u) + lambda div(u) 1) + force,  v = u_t
// with e(v) = (grad v + grad v^T) / 2, and where they touch one velocity and opposite tractions. The flow is slow, without the term
// v . grad v, and the displacements are small: the mesh stays where it is. In the plane the strain is plane.
// Finite elements of degree 2 for one velocity of both and of degree 1 for the pressure, double precision; what is returned solves
// the discrete equations.
//
// Errors:
//   domain_error      a malformed mesh, a constant out of range, data that are not finite, or a fluid without a body whose velocity
//                     is held all round, which leaves a constant in the pressure
//   division_by_zero  a singular discrete system, as for a mesh that does not determine the pressure
//   not_implemented   more than 60,000 unknowns, since the matrix is factorized

export module nimblecas.fluid_structure;

import std;
import nimblecas.core;
import nimblecas.finite_elements;

export namespace nimblecas {

// Empty functions are 0. A cell belongs to the body when `body` holds at its centroid. The velocity is held where `velocity` has a
// value at the start, and there at all times; elsewhere the boundary carries the traction.
struct FluidStructureProblem {
    double fluid_density = 1.0;  // positive
    double viscosity = 1.0;      // positive
    double body_density = 1.0;   // positive
    double lame_lambda = 1.0;
    double lame_mu = 1.0;        // positive, and dimension lambda + 2 mu > 0
    std::function<bool(const FePoint& centroid)> body;
    std::function<FePoint(const FePoint& x, double t)> force;  // per area or volume
    std::function<std::optional<FePoint>(const FePoint& x, double t)> velocity;
    std::function<FePoint(const FePoint& x, double t)> traction;
    FeVector first_velocity;  // free of divergence in the fluid
    FeVector first_displacement;
};

struct FluidStructureState {
    double time = 0.0;
    std::vector<FePoint> velocity;      // at the nodes of the space of degree 2
    std::vector<FePoint> displacement;  // there too, and 0 at nodes of the fluid alone
    std::vector<double> pressure;       // at the vertices, 0 at those of the body alone; of the step that ends here, so empty at the start
    double energy = 0.0;      // density |v|^2 / 2 and the elastic energy
    double supplied = 0.0;    // from the start: the work of forces, tractions and of what holds the velocity
    double dissipated = 0.0;  // from the start, by the viscosity
};
struct FluidStructureFlow {
    FeSpace space;  // of the velocity
    std::vector<FluidStructureState> states;  // the start, then after each step
};
// theta = 1/2 is of second order in the step, and then energy = first energy + supplied - dissipated up to rounding; a larger theta damps
// what the steps do not follow.
[[nodiscard]] auto solve_fluid_structure(const SimplexMesh& mesh, const FluidStructureProblem& problem, const TimeStepping& time)
    -> Result<FluidStructureFlow>;

}  // namespace nimblecas
