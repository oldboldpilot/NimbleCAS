// Finite volumes for hyperbolic systems q_t + f(q)_x + g(q)_y = s on uniform grids in one and two dimensions:
// exact solutions of Riemann problems, approximate Riemann solvers, limited and WENO reconstructions, and
// strong-stability-preserving Runge-Kutta steps.
// @author Olumuyiwa Oluwasanmi
//
// References: Toro, Riemann Solvers and Numerical Methods for Fluid Dynamics (3rd edition); LeVeque, Finite
// Volume Methods for Hyperbolic Problems; Jiang and Shu, J. Comput. Phys. 126 (1996) 202.
//
// Everything is in double precision. The schemes conserve the integral of q up to rounding and the flux through
// the boundary. Their errors are those of the theory, which the tests observe; no error bound is returned.
//
// Errors:
//   domain_error     an argument outside the range that is stated, or a state that is not admissible
//   not_implemented  a Riemann solver that the system does not have
//   not_converged    the solution left the admissible states, or max_steps were not enough

export module nimblecas.finite_volumes;

import std;
import nimblecas.core;

export namespace nimblecas {

// --- Exact Riemann problems -------------------------------------------------------------

// The state of an ideal gas on one side of a jump: density, velocity and pressure, all finite, density and pressure > 0.
struct GasState {
    double density = 1.0;
    double velocity = 0.0;
    double pressure = 1.0;
};
// The states between the two outer waves; the density jumps at the contact, which moves with `velocity`.
struct GasRiemann {
    double pressure = 0.0;
    double velocity = 0.0;
    double density_left = 0.0;
    double density_right = 0.0;
    bool left_shock = false;  // otherwise a rarefaction
    bool right_shock = false;
};
// gamma > 1. domain_error also when a vacuum opens between the waves.
[[nodiscard]] auto gas_riemann(const GasState& left, const GasState& right, double gamma) -> Result<GasRiemann>;
// The solution on the ray x / t = speed.
[[nodiscard]] auto sample_gas_riemann(const GasState& left, const GasState& right, double gamma, double speed) -> Result<GasState>;

// Shallow water over a flat bottom: depth > 0.
struct WaterState {
    double depth = 1.0;
    double velocity = 0.0;
};
// The state between the waves. gravity > 0. domain_error also when the bed falls dry between them.
[[nodiscard]] auto water_riemann(const WaterState& left, const WaterState& right, double gravity) -> Result<WaterState>;
// The solution on the ray x / t = speed.
[[nodiscard]] auto sample_water_riemann(const WaterState& left, const WaterState& right, double gravity, double speed) -> Result<WaterState>;

// --- Systems ------------------------------------------------------------------------------

// Up to four conserved quantities; those that a system does not use are zero.
using FvState = std::array<double, 4>;
using FvFlux = std::function<FvState(const FvState& left, const FvState& right, std::size_t axis)>;

struct FluxSystem {
    std::size_t size = 1;
    std::function<FvState(const FvState& q, std::size_t axis)> flux;
    // Bounds of the speeds of the waves between the two states, the least first. Those of water and gas are
    // Einfeldt's estimate, exact for one shock but no strict bound for two.
    std::function<std::array<double, 2>(const FvState& left, const FvState& right, std::size_t axis)> bounds;
    // Empty: every finite state is admissible. The functions of a system are called with admissible states only.
    std::function<bool(const FvState& q)> admissible;
    // Fluxes at x / t = 0 of the Riemann problem; empty when the system has none.
    FvFlux hllc;
    FvFlux roe;
    FvFlux godunov;
    // The index of the momentum along x; the next is that along y. A reflecting wall changes the sign of one of them.
    std::optional<std::size_t> momentum;
};
// q_t + v . grad q = 0.
[[nodiscard]] auto advection_system(std::array<double, 2> velocity) -> Result<FluxSystem>;
// q_t + f(q)_x + f(q)_y = 0 for a convex f with derivative df, which vanishes at `sonic` if anywhere. Convexity
// is taken on trust. Burgers' equation: q^2 / 2, q, 0.
[[nodiscard]] auto convex_system(std::function<double(double)> f, std::function<double(double)> df, std::optional<double> sonic) -> Result<FluxSystem>;
// (h, h u, h v) with the pressure g h^2 / 2.
[[nodiscard]] auto shallow_water_system(double gravity) -> Result<FluxSystem>;
// (rho, rho u, rho v, E) with E = p / (gamma - 1) + rho (u^2 + v^2) / 2.
[[nodiscard]] auto euler_system(double gamma) -> Result<FluxSystem>;

enum class RiemannFlux : std::uint8_t {
    rusanov,  // central, with the greatest speed as viscosity
    hll,      // two waves
    hllc,     // and the contact between them: Euler and shallow water
    roe,      // linearized, with Harten's entropy fix: scalar laws, Euler and shallow water
    godunov,  // the exact solution: scalar laws, Euler and shallow water
};
// The flux through a face between two states, axis 0 or 1. Consistent: F(q, q) = f(q).
[[nodiscard]] auto riemann_flux(const FluxSystem& system, RiemannFlux kind, const FvState& left, const FvState& right, std::size_t axis = 0) -> Result<FvState>;

// --- Reconstruction --------------------------------------------------------------------------------

enum class CellReconstruction : std::uint8_t {
    constant,     // first order
    central,      // the mean slope without a limiter: second order, oscillates at jumps
    minmod,       // limited slopes, second order where the solution is smooth and monotone
    superbee,
    van_leer,
    monotonized,  // van Leer's MC
    van_albada,
    weno5,        // Jiang and Shu: fifth order in one dimension
};
// The slope, as a difference across the cell, from the differences to the two neighbours. domain_error for weno5.
[[nodiscard]] auto limited_slope(CellReconstruction kind, double backward, double forward) -> Result<double>;
// The value at the right end of the middle one of five cells, from their averages.
[[nodiscard]] auto weno5_edge(const std::array<double, 5>& averages) -> Result<double>;

// --- Solution ---------------------------------------------------------------------------------

// Cell (i, j) is entry i + j * cells[0] of a list. cells[1] = 1 is one-dimensional: nothing depends on y.
struct FvGrid {
    std::array<std::size_t, 2> cells{100, 1};  // at most 4 000 000 together
    std::array<double, 2> lower{0.0, 0.0};
    std::array<double, 2> upper{1.0, 1.0};
};
enum class FvBoundary : std::uint8_t {
    periodic,    // at both ends of an axis or at none
    outflow,     // the last state is continued
    reflecting,  // a wall; for systems with a momentum
};
struct FvOptions {
    RiemannFlux flux = RiemannFlux::hll;
    CellReconstruction reconstruction = CellReconstruction::van_leer;
    std::array<std::array<FvBoundary, 2>, 2> boundary{{{FvBoundary::outflow, FvBoundary::outflow}, {FvBoundary::outflow, FvBoundary::outflow}}};
    double cfl = 0.4;                     // dt times the sum over the axes of speed / width, in (0, 1]. Up to 1/2 the
                                          // total variation of a scalar in one dimension does not grow with limited slopes
    double max_step = std::numeric_limits<double>::infinity();  // > 0
    std::size_t order = 3;                // of the Runge-Kutta method: 1, 2 or 3
    std::size_t max_steps = 1'000'000;
    std::function<FvState(const FvState& q, const std::array<double, 2>& x, double t)> source;
};
struct FvSolution {
    std::vector<FvState> averages;
    double time = 0.0;
    std::size_t steps = 0;
};
// domain_error for a cell that is not there.
[[nodiscard]] auto cell_center(const FvGrid& grid, std::size_t i, std::size_t j = 0) -> Result<std::array<double, 2>>;
// The averages of a function over the cells by Gauss's rule with three points for each axis.
[[nodiscard]] auto cell_averages(const FvGrid& grid, const std::function<FvState(const std::array<double, 2>& x)>& q) -> Result<std::vector<FvState>>;
// The integral of q over the grid.
[[nodiscard]] auto total_content(const FvGrid& grid, std::span<const FvState> averages) -> Result<FvState>;
// The averages at `end` >= 0 from those at time 0. An edge value that is not admissible is replaced by the average of its cell.
[[nodiscard]] auto solve_finite_volumes(const FluxSystem& system, const FvGrid& grid, std::vector<FvState> initial, double end, const FvOptions& options = {})
    -> Result<FvSolution>;

}  // namespace nimblecas
