// Stochastic differential equations on manifolds: Stratonovich equations that stay on a level set, Brownian motion on
// spheres and on matrix groups, and integrators whose steps stay on the manifold.
// @author Olumuyiwa Oluwasanmi
//
// An equation is an Sde of nimblecas.stochastic_calculus; with alpha = 1/2 its integrals are those of Stratonovich, for
// which the ordinary chain rule holds, so that a path stays on a manifold when all its vector fields are tangent.

export module nimblecas.manifold_sde;

import std;
import nimblecas.core;
import nimblecas.rng;
import nimblecas.linear_systems;
import nimblecas.stochastic_calculus;
import nimblecas.symbolic;

export namespace nimblecas {

// --- Level sets --------------------------------------------------------------------------------

// The derivatives of g along the drift and along each noise field, for the equation in the form of Stratonovich. They are
// 0 where the fields are tangent to the level sets of g. domain_error for an equation with jumps or correlated noise.
[[nodiscard]] auto level_rates(const Sde& sde, const Expr& g) -> Result<ExprRow>;
// Whether each of them is a multiple of g, so that the set g = 0 is never left. For polynomials in the variables. When it
// is false, the set may still be invariant if g has a repeated factor or fewer real zeros than complex ones.
// domain_error for another g or rate, or a constant g; not_implemented for a division of more than 10000 steps.
[[nodiscard]] auto stays_on_level_set(const Sde& sde, const Expr& g) -> Result<bool>;

// --- Spheres -----------------------------------------------------------------------------------

// Brownian motion on the sphere of radius 1 in the space of the n variables: dX = (1 - X X') o dW, in the form of
// Stratonovich. Its generator is half the operator of Laplace and Beltrami; in the form of Ito the drift is
// - (n - 1) X / 2. domain_error for fewer than 2 variables, or names that repeat.
[[nodiscard]] auto sphere_brownian_motion(const std::vector<std::string>& variables) -> Result<Sde>;
// A harmonic polynomial of degree l is an eigenfunction: its mean at time t is exp(- rate t) times its value at the start,
// with rate = l (l + n - 2) / 2 in the space of dimension n; domain_error for n < 2.
[[nodiscard]] auto sphere_decay_rate(std::size_t dimension, std::size_t degree) -> Result<double>;
// One step of the geodesic walk: along the great circle in the direction of a normal vector of the tangent space with
// variance `step`. The point stays on the sphere to rounding, for any step; the law is that of Brownian motion up to an
// error of order step^2 in one step, and so of order `step` at a given time.
// domain_error unless x has at least 2 entries and the length 1 to 1e-9, and the step is positive and finite.
[[nodiscard]] auto draw_sphere_step(std::span<const double> x, double step, Rng& rng) -> Result<std::vector<double>>;

// --- Matrix groups -----------------------------------------------------------------------------

// dY = Y (drift dt + sum of B_i o dW_i) with constant square matrices. When they lie in the algebra of a group, Y stays in
// the group. For a basis of so(n) that is orthonormal it is Brownian motion on the rotations.
struct GroupEquation {
    lti::RealMatrix drift;
    std::vector<lti::RealMatrix> noise;
};
// The matrices E_ij - E_ji for i < j. n = 1 .. 64.
[[nodiscard]] auto rotation_generators(std::size_t n) -> Result<std::vector<lti::RealMatrix>>;
// E Y_t for Y_0 = 1: exp(t (drift + sum of B_i^2 / 2)). domain_error for matrices of different sizes or t < 0.
[[nodiscard]] auto group_mean(const GroupEquation& equation, double t) -> Result<lti::RealMatrix>;
// The step Y -> Y exp(drift dt + sum of B_i dW_i), which stays in the group to rounding. It is exact when the matrices
// commute; otherwise its error at a given time is of order sqrt(dt) for a path and dt for the law.
[[nodiscard]] auto group_step(const GroupEquation& equation, const lti::RealMatrix& y, double dt, std::span<const double> dw) -> Result<lti::RealMatrix>;
// Y at the time `horizon` after the given number of such steps with independent increments. steps = 1 .. 10^6.
[[nodiscard]] auto draw_group_end(const GroupEquation& equation, const lti::RealMatrix& start, double horizon, std::size_t steps, Rng& rng)
    -> Result<lti::RealMatrix>;

}  // namespace nimblecas
