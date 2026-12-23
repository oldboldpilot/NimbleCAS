// Finite differences: exact stencils of any order, exact analysis of one-step schemes (von Neumann stability,
// modified equation, order), and solvers on rectangles for Poisson's equation, heat, waves and reaction-diffusion.
// @author Olumuyiwa Oluwasanmi
//
// Stencils and the analysis are exact over the rationals: a scheme called stable has been proved so. The solvers
// are in double precision; their errors are those of the theory, which the tests observe, and none is returned.
// Exact solutions of the discrete equations in one dimension are in nimblecas.pdenum, whose schemes are fixed.
//
// Errors:
//   domain_error     an argument outside the range that is stated, or data that are not finite at a node
//   not_converged    a linear system whose residual stays large

export module nimblecas.finite_differences;

import std;
import nimblecas.core;
import nimblecas.bigrational;

export namespace nimblecas {

// --- Stencils ----------------------------------------------------------------------------

// The weights w with sum w_i u(x + offset_i h) = h^order u^(order)(x) + O(h^n) for n offsets: distinct, at most 30, and
// more than `order`. The formula is exact for all polynomials of degree below n.
[[nodiscard]] auto stencil_weights(std::span<const BigRational> offsets, std::size_t order) -> Result<std::vector<BigRational>>;
// The derivative of values at equal distances h > 0, at every node, from the `order` + `accuracy` nearest nodes, or one more
// where that number is even. The error is O(h^accuracy). order <= 4, 1 <= accuracy <= 8.
[[nodiscard]] auto differentiate_samples(std::span<const double> values, double h, std::size_t order = 1, std::size_t accuracy = 4) -> Result<std::vector<double>>;

// --- One-step schemes with constant coefficients ---------------------------------------------

struct SchemeTerm {
    std::int64_t offset = 0;  // in nodes, from -20 to 20
    BigRational weight;
};
// sum next.weight u^(n+1)(j + offset) = sum known.weight u^n(j + offset). Each list has 1 to 41 terms with distinct offsets.
struct OneStepScheme {
    std::vector<SchemeTerm> next;
    std::vector<SchemeTerm> known;
};
enum class AdvectionScheme : std::uint8_t { central, upwind, lax_friedrichs, lax_wendroff, beam_warming, fromm, backward_euler, crank_nicolson };
// u_t + c u_x = 0 with ratio = c dt / h.
[[nodiscard]] auto advection_scheme(AdvectionScheme kind, const BigRational& ratio) -> Result<OneStepScheme>;
enum class DiffusionScheme : std::uint8_t {
    forward_euler,
    backward_euler,
    crank_nicolson,
    crandall,  // of order 4 in h: theta = 1/2 - 1/(12 ratio)
};
// u_t = D u_xx with ratio = D dt / h^2 > 0.
[[nodiscard]] auto diffusion_scheme(DiffusionScheme kind, const BigRational& ratio) -> Result<OneStepScheme>;

// The factor g(theta) by which one step multiplies exp(i j theta).
[[nodiscard]] auto amplification_factor(const OneStepScheme& scheme, double theta) -> Result<std::complex<double>>;
struct VonNeumann {
    bool stable = false;                     // |g| <= 1 for all theta, which is equivalent to a stable l2 norm
    std::optional<BigRational> cos_theta;  // when unstable: a wave that grows
};
// Exact, by the signs of a polynomial in cos(theta) between its roots. domain_error when the left side
// annihilates a wave, so that the scheme does not determine the next step.
[[nodiscard]] auto von_neumann(const OneStepScheme& scheme) -> Result<VonNeumann>;
// c_0, .., c_count with log g = sum c_m (i theta)^m: the scheme solves dt u_t = sum c_m h^m d^m u / dx^m, to all orders.
// count <= 20. domain_error when constants do not stay constant.
[[nodiscard]] auto modified_equation(const OneStepScheme& scheme, std::size_t count) -> Result<std::vector<BigRational>>;
// The p with an error O(h^p) for dt u_t = coefficient h^derivative d^derivative u at a fixed ratio. Orders above
// 20 - derivative are not told apart from that number. domain_error when the scheme is not consistent with the equation. 1 <= derivative <= 4.
[[nodiscard]] auto scheme_order(const OneStepScheme& scheme, std::size_t derivative, const BigRational& coefficient) -> Result<std::size_t>;
// `steps` steps on periodic values, or with the first and last value fixed, which needs offsets of -1, 0 and 1 only.
// At least as many values as the scheme is wide, and at most 1 000 000.
[[nodiscard]] auto march_scheme(const OneStepScheme& scheme, std::vector<double> u, std::size_t steps, bool periodic) -> Result<std::vector<double>>;

// --- Rectangles --------------------------------------------------------------------------------

// Node (i, j) is entry i + j (intervals[0] + 1) of a list.
struct PlaneGrid {
    std::array<std::size_t, 2> intervals{32, 32};  // each at least 2, at most 1 000 000 nodes together
    std::array<double, 2> lower{0.0, 0.0};
    std::array<double, 2> upper{1.0, 1.0};
};
using PlaneFunction = std::function<double(double x, double y)>;
using PlaneEvolution = std::function<double(double x, double y, double t)>;
// The functions below that go on in time return the values at `end`.

// The values of f at the nodes.
[[nodiscard]] auto sample_plane(const PlaneGrid& grid, const PlaneFunction& f) -> Result<std::vector<double>>;
// -Laplacian(u) = f with u = boundary at the border. order 2: five points; order 4: nine points with a corrected f, which
// is evaluated at the border too. By conjugate gradients with algebraic multigrid.
[[nodiscard]] auto solve_poisson_grid(const PlaneGrid& grid, const PlaneFunction& f, const PlaneFunction& boundary, std::size_t order = 4) -> Result<std::vector<double>>;

struct PlaneProblem {
    double coefficient = 1.0;  // D > 0 for heat; the speed c > 0 for waves
    PlaneEvolution source;     // empty: 0
    PlaneEvolution boundary;   // the values at the border; empty: 0
};
// u_t = D Laplacian(u) + source from time 0 to end > 0, by the alternating directions of Peaceman and Rachford: stable
// for every step, of order 2 in the step and the widths.
[[nodiscard]] auto solve_heat_grid(const PlaneGrid& grid, const PlaneProblem& problem, const PlaneFunction& initial, double end, std::size_t steps) -> Result<std::vector<double>>;
// u_tt = c^2 Laplacian(u) + source by central differences, of order 2. domain_error when the step breaks the condition
// c dt sqrt(1/hx^2 + 1/hy^2) <= 1.
[[nodiscard]] auto solve_wave_grid(const PlaneGrid& grid, const PlaneProblem& problem, const PlaneFunction& displacement, const PlaneFunction& velocity, double end,
                                   std::size_t steps) -> Result<std::vector<double>>;
// u_t = D_k Laplacian(u_k) + R_k(u), k = 1 .. at most 20, without flux through the border, from values at the nodes. Strang
// splitting of order 2: Crank-Nicolson steps along each axis around a Heun step of the reaction. D_k >= 0.
[[nodiscard]] auto solve_reaction_diffusion(const PlaneGrid& grid, std::span<const double> diffusivities,
                                            const std::function<std::vector<double>(std::span<const double> u)>& reaction, std::vector<std::vector<double>> initial, double end,
                                            std::size_t steps) -> Result<std::vector<std::vector<double>>>;

}  // namespace nimblecas
