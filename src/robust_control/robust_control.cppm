// H2 and H-infinity synthesis for any direct terms in continuous and discrete time, and the structured
// singular value for real, repeated and full blocks, at one matrix and over a range of frequencies.
// @author Olumuyiwa Oluwasanmi
//
// Double precision. A controller is returned only after its closed loop is formed again and found
// stable, with the norm that is stated. nimblecas.control_design has the same synthesis for plants
// without direct terms from w to z and from u to y.
//
// Errors:
//   domain_error     bad shapes or values, or no controller of the kind asked for
//   not_converged    an iteration did not converge, or its result failed the check
//   not_implemented  a case outside what is computed, stated at the function

export module nimblecas.robust_control;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.linear_systems;

export namespace nimblecas::design {

// --- Synthesis ------------------------------------------------------------------------------

// A system with the inputs w, then u, and the outputs z, then y: the last `controls` inputs are u and
// the last `measurements` outputs are y. No delays (domain_error; see lti::absorb_delays).
struct ControlledPlant {
    lti::StateSpace system;
    std::size_t controls = 1;
    std::size_t measurements = 1;
};
// The system from w to z with u = K y. domain_error when the loop has no solution, that is when
// 1 - D22 Dk is singular.
[[nodiscard]] auto close_loop(const ControlledPlant& plant, const lti::StateSpace& controller)
    -> Result<lti::StateSpace>;

struct ControllerDesign {
    lti::StateSpace controller;   // u = K y
    lti::StateSpace closed_loop;  // from w to z
    double norm = 0.0;            // of the closed loop: H2 or H-infinity
    double level = 0.0;           // the level the controller was designed for (H-infinity)
};
// The controller for the least H2 norm. (A, B2) stabilizable, (C2, A) detectable, D12 of full column and
// D21 of full row rank, no zeros of the two transfer functions on the boundary of stability. In continuous
// time the norm is finite only when some constant feedback removes the direct term from w to z
// (domain_error otherwise); in discrete time every direct term is allowed.
[[nodiscard]] auto h2_controller(const ControlledPlant& plant) -> Result<ControllerDesign>;
// The central controller for an H-infinity norm below `level`; domain_error when there is none. The
// assumptions are those of h2_controller, in discrete time for the values of the two transfer functions at
// z = -1 instead of D12 and D21, and no pole at z = -1: the design is made on the continuous system of
// Tustin's map, which keeps the norm.
[[nodiscard]] auto hinf_controller_at(const ControlledPlant& plant, double level) -> Result<ControllerDesign>;
// The smallest level, by bisection to the relative tolerance (1e-10 to 1), and its central controller.
[[nodiscard]] auto hinf_controller(const ControlledPlant& plant, double tolerance = 1e-4) -> Result<ControllerDesign>;

// --- Structured singular value -----------------------------------------------------------------

// mu is 1 over the size of the smallest perturbation with det(1 - m delta) = 0, and 0 when there is none.
// delta has the given blocks on its diagonal; its size is the largest singular value.
enum class Uncertainty : std::uint8_t {
    real_repeated,     // a real number times the unit matrix
    complex_repeated,  // a complex number times the unit matrix
    full,              // any complex matrix
};
struct UncertaintyBlock {
    Uncertainty kind = Uncertainty::full;
    std::size_t size = 1;
};
struct MuResult {
    double lower = 0.0;  // 1 / |perturbation|; 0 when none was found
    double upper = 0.0;  // proven by scalings (D and G of Fan, Tits and Doyle), up to rounding
    DenseMatrix perturbation;  // makes 1 - m delta singular; empty when none was found
};
// Bounds on mu of a square m of at most 20 rows (not_implemented beyond). The upper bound is the best that
// scalings give, to about 1e-6. The lower one comes from a search: with real blocks it can be far too small,
// and mu itself can jump there.
[[nodiscard]] auto mu(const DenseMatrix& m, std::span<const UncertaintyBlock> blocks) -> Result<MuResult>;

struct MuPeak {
    double lower = 0.0;      // attained at `frequency`
    double upper = 0.0;      // for every frequency of the range
    double frequency = 0.0;
    DenseMatrix perturbation;  // at that frequency
    std::size_t intervals = 0;  // into which the range was divided for the upper bound
};
// The largest mu of the frequency response over low <= omega <= high, in radians per unit of time; high may
// be infinity, or up to pi / dt in discrete time. The upper bound holds between the frequencies too: the
// frequency itself is a real repeated block, of the size of the state, on each interval. States without a part in the response
// are left out first (lti::minimal_realization). The system stable
// (domain_error), states and blocks together at most 20 (not_implemented). The range is divided until the
// bound is within `tolerance` (1e-6 to 1) of the largest upper bound at a single frequency, or is
// `tolerance` times the largest singular value where that is more. After 200 divisions the bound is raised instead, by
// steps of a tenth, until it holds: with real blocks no smaller one may be there to be found.
[[nodiscard]] auto mu_over_range(const lti::StateSpace& system, std::span<const UncertaintyBlock> blocks, double low,
                                 double high, double tolerance = 0.01) -> Result<MuPeak>;

}  // namespace nimblecas::design
