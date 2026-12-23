// The restricted three-body problem, periodic orbits and their manifolds, N bodies, Hill's problem.
// @author Olumuyiwa Oluwasanmi
//
// Restricted problem: rotating frame and normalized units (distance of the primaries 1, their mean
// motion 1, total mass 1). The primaries are at (-mu, 0, 0) and (1 - mu, 0, 0), 0 < mu <= 1/2.
// Everything is double precision; integration is dop853 with relative tolerance 1e-13.
//
// Errors:
//   domain_error     bad input, a point on a primary, or an orbit without the property asked for
//   not_converged    a correction or an integration did not finish
//   inexact          a propagation that passed so close to a primary that the Jacobi constant was lost
//   overflow         a result is not finite

export module nimblecas.three_body;

import std;
import nimblecas.core;
export import nimblecas.astrodynamics;
import nimblecas.odesolve;

export namespace nimblecas::astro {

// --- The restricted problem ----------------------------------------------------------------------

// L1 (between the primaries), L2 (beyond the smaller), L3 (beyond the larger), L4 (y > 0), L5.
[[nodiscard]] auto libration_points(double mu) -> Result<std::array<Vec3, 5>>;
// 2 Omega = x^2 + y^2 + 2 (1 - mu) / r1 + 2 mu / r2 + mu (1 - mu)
[[nodiscard]] auto jacobi_constant(const State& state, double mu) -> Result<double>;
// not_converged after max_steps steps: a motion that grazes a primary takes very many.
[[nodiscard]] auto cr3bp_propagate(const State& state, double t, double mu, std::size_t max_steps = 20'000) -> Result<State>;
[[nodiscard]] auto cr3bp_transition(const State& state, double t, double mu, std::size_t max_steps = 20'000)
    -> Result<Propagation>;

struct Segment {
    std::array<double, 2> from{};
    std::array<double, 2> to{};
};
// The curve 2 Omega = jacobi in the plane z = 0 over [-extent, extent]^2, by marching squares on
// a grid of `cells` (2..2000) squares a side. Features smaller than a cell can be missed.
[[nodiscard]] auto zero_velocity_curve(double mu, double jacobi, double extent, int cells)
    -> Result<std::vector<Segment>>;

// --- Periodic orbits -----------------------------------------------------------------------------

struct PeriodicOrbit {
    State state;  // on the x-z plane, moving across it at right angles
    double period = 0.0;
    double jacobi = 0.0;
    Matrix6 monodromy{};
    // (lambda + 1/lambda) / 2 for the two pairs of multipliers other than the pair at 1, the larger
    // in magnitude first. When the two are complex conjugates, their real part twice and
    // stability_imaginary their common imaginary part.
    std::array<double, 2> stability{};
    double stability_imaginary = 0.0;
};

// d/dt of position and velocity in the restricted problem. domain_error on a primary.
[[nodiscard]] auto cr3bp_rate(const State& state, double mu) -> Result<std::array<double, 6>>;

// The orbit through `state` with the given period: Jacobi constant, monodromy matrix and stability
// indices. domain_error unless the state returns to itself within 1e-7 times the largest of 1 and
// the stability indices.
[[nodiscard]] auto periodic_orbit(const State& state, double period, double mu) -> Result<PeriodicOrbit>;

// Which of x0 and z0 the correction holds fixed.
enum class Held : std::uint8_t { x, z };
// Differential correction of (x0, 0, z0, 0, vy0, 0) to an orbit symmetric about the x-z plane,
// closing at its first return to the plane. A planar guess (z = 0) stays planar (Held::x only).
[[nodiscard]] auto correct_periodic_orbit(const State& guess, double mu, Held held)
    -> Result<PeriodicOrbit>;

// The planar Lyapunov orbit about L1, L2 or L3 (point 1, 2, 3) that starts `amplitude` towards
// negative x from the point, by continuation from the linear motion. not_implemented beyond half
// the distance from the point to the nearer primary.
[[nodiscard]] auto lyapunov_orbit(double mu, int point, double amplitude) -> Result<PeriodicOrbit>;
// The halo orbit about L1 or L2 with z0 = `height` (negative: southern), continued from where the
// family branches off the Lyapunov orbits. Refused when the family turns before reaching it.
[[nodiscard]] auto halo_orbit(double mu, int point, double height) -> Result<PeriodicOrbit>;
// Natural continuation: count further members, the held coordinate advanced by `step` each.
[[nodiscard]] auto continue_family(const PeriodicOrbit& orbit, double mu, Held held, double step,
                                   int count) -> Result<std::vector<PeriodicOrbit>>;

// The linear motion about a collinear point: in-plane amplitude ax (along x), out-of-plane az,
// with phases. A Lissajous path when the two frequencies differ; it is the linearisation only and
// is not corrected.
[[nodiscard]] auto linear_libration_state(double mu, int point, double ax, double az, double phase_xy,
                                          double phase_z) -> Result<State>;

enum class Manifold : std::uint8_t { stable, unstable };
// `count` states displaced by `offset` (in position, either sign) from the orbit along the
// eigenvector of the largest real multiplier, equally spaced in time. Propagate them forwards for
// the unstable manifold and backwards for the stable one. domain_error when no multiplier exceeds
// 1.001 in magnitude.
[[nodiscard]] auto manifold_states(const PeriodicOrbit& orbit, double mu, Manifold which, double offset,
                                   int count) -> Result<std::vector<State>>;

// --- N bodies ------------------------------------------------------------------------------------

struct Body {
    double mass = 0.0;
    State state;
};
// Yoshida's sixth-order symplectic method with `steps` equal steps to time t. At least 2 bodies, at
// most 64. There is no regularisation: a close approach needs more steps and a collision fails.
[[nodiscard]] auto nbody_integrate(std::span<const Body> bodies, double gravitation, double t,
                                   std::size_t steps) -> Result<std::vector<Body>>;

struct Invariants {
    double energy = 0.0;
    Vec3 momentum{};
    Vec3 angular_momentum{};
    Vec3 centre_of_mass{};
};
[[nodiscard]] auto nbody_invariants(std::span<const Body> bodies, double gravitation)
    -> Result<Invariants>;

// The figure-eight choreography of three equal masses (G = m = 1) and its period.
struct Choreography {
    std::array<Body, 3> bodies{};
    double period = 0.0;
};
[[nodiscard]] auto figure_eight() -> Choreography;

// --- Hill's problem ------------------------------------------------------------------------------
//
// x'' - 2y' = 3x - x/r^3, y'' + 2x' = -y/r^3, z'' = -z - z/r^3; equilibria at x = +-3^(-1/3).

[[nodiscard]] auto hill_jacobi_constant(const State& state) -> Result<double>;
[[nodiscard]] auto hill_propagate(const State& state, double t) -> Result<State>;

// --- Low thrust ----------------------------------------------------------------------------------

// Edelbaum's velocity change between circular orbits of speeds v0 and v1 with an inclination change
// (radians, at most 2) by continuous low thrust.
[[nodiscard]] auto edelbaum_delta_v(double v0, double v1, double inclination_change) -> Result<double>;

}  // namespace nimblecas::astro
