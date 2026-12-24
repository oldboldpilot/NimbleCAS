// Linear time-invariant systems: models, conversions, analysis, responses, norms, discretization
// and model reduction.
// @author Olumuyiwa Oluwasanmi
//
// Two substrates. The Exact types hold rationals of arbitrary size: their algebra, ranks and root
// counts are exact. Everything else is double precision and approximate.
//
// Polynomials are coefficient lists in ascending powers: {2, 3, 1} is 2 + 3 s + s^2. A time step
// `dt` of 0 means continuous time. Delays are in units of time, also in discrete time.
//
// Errors:
//   domain_error     bad shapes or values, mixed time steps, a singular or unstable case in which
//                    the quantity does not exist
//   undefined_value  a result that is not finite (a pole at the point asked for)
//   not_converged    an iteration did not converge
//   not_implemented  a case outside what is computed, stated at the function

export module nimblecas.linear_systems;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.symbolic;

export namespace nimblecas::lti {

using Complex = std::complex<double>;
using Poly = std::vector<double>;

// A dense matrix, row by row. values.size() == rows * cols.
struct RealMatrix {
    std::size_t rows = 0;
    std::size_t cols = 0;
    std::vector<double> values;

    [[nodiscard]] auto at(std::size_t i, std::size_t j) const -> double {
        return values.at(i * cols + j);
    }
    [[nodiscard]] auto ref(std::size_t i, std::size_t j) -> double& {
        return values.at(i * cols + j);
    }
    auto operator==(const RealMatrix&) const -> bool = default;
};

// --- Linear algebra ----------------------------------------------------------

[[nodiscard]] auto zeros(std::size_t rows, std::size_t cols) -> RealMatrix;
// As RowMatrix::identity of nimblecas.dense_matrix.
[[nodiscard]] auto identity(std::size_t n) -> RealMatrix;
// As RowMatrix::from_rows of nimblecas.dense_matrix: domain_error for rows of different lengths.
[[nodiscard]] auto from_rows(const std::vector<std::vector<double>>& rows) -> Result<RealMatrix>;
[[nodiscard]] auto multiply(const RealMatrix& a, const RealMatrix& b) -> Result<RealMatrix>;
// a + factor * b.
[[nodiscard]] auto add(const RealMatrix& a, const RealMatrix& b, double factor = 1.0)
    -> Result<RealMatrix>;
// As RowMatrix::transposed of nimblecas.dense_matrix. domain_error unless values.size() == rows * cols.
[[nodiscard]] auto transpose(const RealMatrix& a) -> Result<RealMatrix>;
// x with a x = b, by LU with partial pivoting; domain_error if a is singular to working precision.
[[nodiscard]] auto solve(const RealMatrix& a, const RealMatrix& b) -> Result<RealMatrix>;
// exp(a), by the Pade approximant of degree 13 with scaling and squaring.
[[nodiscard]] auto expm(const RealMatrix& a) -> Result<RealMatrix>;
[[nodiscard]] auto eigenvalues(const RealMatrix& a) -> Result<std::vector<Complex>>;

// a = u diag(s) v' with k = min(rows, cols) singular values, decreasing. Columns of u (of v when a
// has fewer rows than columns) that belong to a value of exactly 0 are zero, where nimblecas::svd
// completes them to a basis. By one-sided Jacobi.
struct SingularValues {
    RealMatrix u, v;
    std::vector<double> s;
};
[[nodiscard]] auto thin_svd(const RealMatrix& a) -> Result<SingularValues>;

// How a rank was decided: a direction counts if its pivot exceeds `threshold`.
struct RankDecision {
    std::size_t rank = 0;
    double threshold = 0.0;
    double smallest_kept = 0.0;  // 0 if nothing was kept
    double largest_dropped = 0.0;
};
// Rank by Householder QR with column pivoting; a pivot counts if above tolerance * max(1, |a|_F).
[[nodiscard]] auto rank_of(const RealMatrix& a, double tolerance = 1e-10) -> Result<RankDecision>;

// --- Models ------------------------------------------------------------------

struct StateSpace {
    RealMatrix a, b, c, d;
    double dt = 0.0;
    std::vector<double> input_delay = {};   // empty, or one per input
    std::vector<double> output_delay = {};  // empty, or one per output
};
struct TransferFunction {
    Poly num, den;
    double dt = 0.0;
    double delay = 0.0;
};
struct ZeroPoleGain {
    std::vector<Complex> zeros, poles;  // closed under conjugation
    double gain = 1.0;
    double dt = 0.0;
    double delay = 0.0;
};
struct TransferMatrix {
    std::size_t outputs = 0;
    std::size_t inputs = 0;
    std::vector<TransferFunction> entries;  // row by row: output i from input j
};

// Checked constructors. Trailing zero coefficients are dropped; den must not be zero.
[[nodiscard]] auto make_state_space(RealMatrix a, RealMatrix b, RealMatrix c, RealMatrix d,
                                    double dt = 0.0) -> Result<StateSpace>;
[[nodiscard]] auto make_transfer(Poly num, Poly den, double dt = 0.0, double delay = 0.0)
    -> Result<TransferFunction>;
[[nodiscard]] auto validate(const StateSpace& system) -> Result<void>;

// --- Conversions -------------------------------------------------------------

// Controllable canonical form. domain_error for an improper function.
[[nodiscard]] auto to_state_space(const TransferFunction& g) -> Result<StateSpace>;
// One block of states per input, over the product of that column's denominators, then reduced to a
// minimal realization. Delays must agree by rows plus columns: else not_implemented.
[[nodiscard]] auto to_state_space(const TransferMatrix& g) -> Result<StateSpace>;
// From det(sI - A + b c) - det(sI - A). Accuracy is that of the eigenvalues: it degrades for large
// or defective A.
[[nodiscard]] auto to_transfer(const StateSpace& system) -> Result<TransferMatrix>;
[[nodiscard]] auto to_transfer(const ZeroPoleGain& g) -> Result<TransferFunction>;
[[nodiscard]] auto to_zpk(const TransferFunction& g) -> Result<ZeroPoleGain>;

// --- Interconnections ----------------------------------------------------------

// u -> first -> second -> y. A delay between the two is not_implemented for state space.
[[nodiscard]] auto series(const StateSpace& first, const StateSpace& second) -> Result<StateSpace>;
[[nodiscard]] auto series(const TransferFunction& first, const TransferFunction& second)
    -> Result<TransferFunction>;
// Sum of the outputs. The delays must be equal (not_implemented).
[[nodiscard]] auto parallel(const StateSpace& left, const StateSpace& right) -> Result<StateSpace>;
[[nodiscard]] auto parallel(const TransferFunction& left, const TransferFunction& right)
    -> Result<TransferFunction>;
// u = r + sign * back(y), y = forward(u). sign is -1 or +1. A delay in the loop is
// not_implemented (use pade or absorb_delays); an algebraic loop without solution is domain_error.
[[nodiscard]] auto feedback(const StateSpace& forward, const StateSpace& back, int sign = -1)
    -> Result<StateSpace>;
[[nodiscard]] auto feedback(const TransferFunction& forward, const TransferFunction& back,
                            int sign = -1) -> Result<TransferFunction>;

// The (order, order) Pade approximant of exp(-s delay), order 1 to 10.
[[nodiscard]] auto pade(double delay, std::size_t order) -> Result<TransferFunction>;
// A system without delays. Continuous: Pade of the given order. Discrete: added states, exact;
// each delay must be a whole number of steps (domain_error).
[[nodiscard]] auto absorb_delays(const StateSpace& system, std::size_t pade_order = 5)
    -> Result<StateSpace>;

// --- Structure -----------------------------------------------------------------

// [B, AB, ..., A^(n-1) B] and [C; CA; ...]. For display and small systems: ranks should be taken
// with controllability(), which does not form these powers.
[[nodiscard]] auto controllability_matrix(const StateSpace& system) -> Result<RealMatrix>;
[[nodiscard]] auto observability_matrix(const StateSpace& system) -> Result<RealMatrix>;
// Dimension of the controllable (observable) subspace by the orthogonal staircase.
[[nodiscard]] auto controllability(const StateSpace& system, double tolerance = 1e-9)
    -> Result<RankDecision>;
[[nodiscard]] auto observability(const StateSpace& system, double tolerance = 1e-9)
    -> Result<RankDecision>;

// x = t z with z ordered: controllable and observable, controllable only, observable only,
// neither. `system` is the model in z.
struct KalmanDecomposition {
    StateSpace system;
    RealMatrix t;
    std::size_t controllable_observable = 0;
    std::size_t controllable_unobservable = 0;
    std::size_t uncontrollable_observable = 0;
    std::size_t uncontrollable_unobservable = 0;
    double threshold = 0.0;
};
[[nodiscard]] auto kalman_decomposition(const StateSpace& system, double tolerance = 1e-9)
    -> Result<KalmanDecomposition>;

struct MinimalRealization {
    StateSpace system;
    std::size_t removed = 0;
    double threshold = 0.0;
};
[[nodiscard]] auto minimal_realization(const StateSpace& system, double tolerance = 1e-9)
    -> Result<MinimalRealization>;

// Diagonal scaling x = diag(scaling) z, by powers of 2 (exact), that evens the norms of rows and
// columns.
struct Balanced {
    StateSpace system;
    std::vector<double> scaling;
};
[[nodiscard]] auto balance(const StateSpace& system) -> Result<Balanced>;

[[nodiscard]] auto poles(const StateSpace& system) -> Result<std::vector<Complex>>;
[[nodiscard]] auto poles(const TransferFunction& g) -> Result<std::vector<Complex>>;
[[nodiscard]] auto zeros(const TransferFunction& g) -> Result<std::vector<Complex>>;
// Invariant zeros, by the reduction of Emami-Naeini and Van Dooren after balancing the states.
// An entry below `tolerance` times the size of the matrix it came from counts as zero, block by
// block. The eigenvalues that end the reduction are refined by Newton's method on the pencil; a
// multiple zero keeps fewer digits.
[[nodiscard]] auto zeros(const StateSpace& system, double tolerance = 1e-12)
    -> Result<std::vector<Complex>>;

// --- Frequency domain ----------------------------------------------------------

// g at the point s (z in discrete time), delay included.
[[nodiscard]] auto evaluate(const TransferFunction& g, Complex s) -> Result<Complex>;
// C (sI - A)^-1 B + D with s = i omega, or z = exp(i omega dt), delays included.
[[nodiscard]] auto frequency_response(const StateSpace& system, double omega)
    -> Result<std::vector<Complex>>;  // row by row, outputs by inputs

struct BodePoint {
    double omega = 0.0;
    double magnitude = 0.0;
    double magnitude_db = 0.0;
    double phase_deg = 0.0;  // continuous in omega, principal at the first one
};
// Frequencies increasing. The branch of the phase comes from the poles and zeros, so it does not
// depend on how far apart the frequencies are; a pole or zero on the path makes it jump by 180.
[[nodiscard]] auto bode(const TransferFunction& g, std::span<const double> omegas)
    -> Result<std::vector<BodePoint>>;
struct NicholsPoint {
    double omega = 0.0;
    double phase_deg = 0.0;
    double magnitude_db = 0.0;
};
[[nodiscard]] auto nichols(const TransferFunction& g, std::span<const double> omegas)
    -> Result<std::vector<NicholsPoint>>;

// The image of the Nyquist contour under the open loop g, and the count for negative unit
// feedback: closed_loop_unstable = encirclements (clockwise, about -1) + open_loop_unstable.
// The contour passes to the right of poles on the imaginary axis (outside the unit circle in
// discrete time). g must be proper; a curve through -1 is domain_error. Continuous time, or
// discrete without delay.
struct NyquistData {
    std::vector<Complex> contour;  // s or z
    std::vector<Complex> values;   // g there
    int encirclements = 0;
    int open_loop_unstable = 0;
    int closed_loop_unstable = 0;
};
[[nodiscard]] auto nyquist(const TransferFunction& g) -> Result<NyquistData>;

struct PhaseCrossover {
    double omega = 0.0;
    double gain_factor = 0.0;  // the loop gain multiplier that puts a closed-loop pole at i omega
};
struct GainCrossover {
    double omega = 0.0;
    double phase_margin_deg = 0.0;  // in (-180, 180]
};
// For negative unit feedback around g. Crossovers are found by sampling and bisection between
// 1e-6 and 1e6 rad per unit time, around the poles and zeros (up to pi / dt in discrete time): a
// pair closer than the sampling, or a tangency, is not seen. A direct term that can put a pole on
// the boundary appears as a phase crossover at infinite frequency.
struct Margins {
    bool closed_loop_stable = false;
    std::vector<PhaseCrossover> phase_crossovers;
    std::vector<GainCrossover> gain_crossovers;
    std::optional<double> gain_margin;        // smallest factor above 1
    std::optional<double> lower_gain_margin;  // largest factor below 1
    std::optional<double> phase_margin_deg;   // of smallest size
    std::optional<double> delay_margin;       // added delay that makes the loop marginal
};
[[nodiscard]] auto margins(const TransferFunction& g) -> Result<Margins>;

// --- Root locus ------------------------------------------------------------------

struct BreakawayPoint {
    Complex point;
    double gain = 0.0;
};
struct RootLocus {
    std::vector<double> gains;  // the given ones and those inserted to follow the branches
    std::vector<std::vector<Complex>> branches;  // branches[k][i] is branch k at gains[i]
    std::vector<BreakawayPoint> breakaway;       // real points with a positive gain
    std::vector<double> asymptote_angles_deg;
    std::optional<double> asymptote_centroid;  // empty without asymptotes
};
// Roots of den + k num for the gains k >= 0, increasing. g without delay, proper. Branches are
// matched to the nearest; where two branches meet, which leaves which way is a convention.
[[nodiscard]] auto root_locus(const TransferFunction& g, std::span<const double> gains)
    -> Result<RootLocus>;

// --- Time responses -----------------------------------------------------------

// Continuous time: times increasing from 0 or later. Discrete time: times must be multiples of dt.
struct Response {
    std::vector<double> times;
    RealMatrix outputs;  // one row for each time
};
// Column i * inputs + j: output i for a unit step, impulse or ramp at input j. Exact to rounding
// through the matrix exponential. impulse_response of a system with D != 0 is domain_error.
[[nodiscard]] auto step_response(const StateSpace& system, std::span<const double> times)
    -> Result<Response>;
[[nodiscard]] auto impulse_response(const StateSpace& system, std::span<const double> times)
    -> Result<Response>;
[[nodiscard]] auto ramp_response(const StateSpace& system, std::span<const double> times)
    -> Result<Response>;

enum class Hold : std::uint8_t { zero_order, first_order };
// Response to samples u (one row for each time, a column for each input) spaced `step` apart, from
// the state x0 (empty: zero). Exact for the held or linearly interpolated input. Delays must be
// whole numbers of steps (not_implemented).
[[nodiscard]] auto simulate(const StateSpace& system, const RealMatrix& u, double step,
                            std::span<const double> x0 = {}, Hold hold = Hold::zero_order)
    -> Result<Response>;

struct StepInfo {
    std::optional<double> rise_time;  // from 10% to 90% of the final value
    std::optional<double> settling_time;  // after which it stays within 2%
    double overshoot_percent = 0.0;
    double peak = 0.0;  // largest magnitude
    double peak_time = 0.0;
};
// Measures of the samples, linearly interpolated, against a nonzero final value.
[[nodiscard]] auto step_info(std::span<const double> times, std::span<const double> values,
                             double final_value) -> Result<StepInfo>;
[[nodiscard]] auto dc_gain(const StateSpace& system) -> Result<RealMatrix>;

// --- Matrix equations, gramians and norms ---------------------------------------

// By the Kronecker product, for at most 1600 unknowns (not_implemented beyond). domain_error when
// there is no unique solution.
// a x + x b = c
[[nodiscard]] auto sylvester(const RealMatrix& a, const RealMatrix& b, const RealMatrix& c)
    -> Result<RealMatrix>;
// a x + x a' + q = 0
[[nodiscard]] auto lyapunov(const RealMatrix& a, const RealMatrix& q) -> Result<RealMatrix>;
// a x a' - x + q = 0
[[nodiscard]] auto discrete_lyapunov(const RealMatrix& a, const RealMatrix& q)
    -> Result<RealMatrix>;

struct Gramians {
    RealMatrix controllability, observability;
};
// domain_error unless asymptotically stable.
[[nodiscard]] auto gramians(const StateSpace& system) -> Result<Gramians>;
[[nodiscard]] auto hankel_singular_values(const StateSpace& system) -> Result<std::vector<double>>;
// domain_error if unstable, or continuous with D != 0 (the norm is infinite).
[[nodiscard]] auto h2_norm(const StateSpace& system) -> Result<double>;

struct HinfNorm {
    double norm = 0.0;            // a gain attained at peak_frequency
    double peak_frequency = 0.0;  // infinity if the peak is the direct term
};
// The two-level method of Bruinsma and Steinbuch: the norm is within a factor 1 + tolerance of the
// value returned, as far as the eigenvalues of the Hamiltonian resolve. domain_error if unstable.
[[nodiscard]] auto hinf_norm(const StateSpace& system, double tolerance = 1e-8)
    -> Result<HinfNorm>;

// --- Discretization -----------------------------------------------------------

enum class Discretization : std::uint8_t {
    zero_order_hold,
    first_order_hold,  // the interpolating (non-causal) hold
    tustin,
    matched,  // transfer functions only
};
// `prewarp` is the frequency that Tustin maps exactly, or 0. Delays are kept as they are.
[[nodiscard]] auto c2d(const StateSpace& system, double dt, Discretization method,
                       double prewarp = 0.0) -> Result<StateSpace>;
// Matched: poles and finite zeros by exp(s dt), all but one of the zeros at infinity to z = -1,
// the gain matched at frequency 0.
[[nodiscard]] auto c2d(const TransferFunction& g, double dt, Discretization method,
                       double prewarp = 0.0) -> Result<TransferFunction>;
// Inverse Tustin. domain_error for a pole at z = -1.
[[nodiscard]] auto d2c(const StateSpace& system, double prewarp = 0.0) -> Result<StateSpace>;

// --- Model reduction ------------------------------------------------------------

struct Reduction {
    StateSpace system;
    std::vector<double> hankel;  // Hankel singular values of the original, decreasing
    double error_bound = 0.0;    // on the H-infinity norm of the difference
};
// Stable systems. Hankel singular values below 1e-7 of the largest cannot be told from zero and
// their states are dropped; `order` is at most the number of the others, and between different
// ones (domain_error). The bound is twice the sum of the removed values.
[[nodiscard]] auto balanced_truncation(const StateSpace& system, std::size_t order)
    -> Result<Reduction>;
// The same, holding the removed states at their steady state: exact gain at frequency 0.
[[nodiscard]] auto singular_perturbation(const StateSpace& system, std::size_t order)
    -> Result<Reduction>;
// Optimal Hankel norm approximation (Glover) of a continuous single-input single-output system:
// the Hankel norm of the difference is hankel[order], and the H-infinity bound, with the constant
// term chosen here, is 2 (hankel[order] + ...). The next singular value must be simple.
[[nodiscard]] auto hankel_reduction(const StateSpace& system, std::size_t order)
    -> Result<Reduction>;
// C A^-(k+1) B for k below count, single input and output: the moments at frequency 0.
[[nodiscard]] auto moments(const StateSpace& system, std::size_t count)
    -> Result<std::vector<double>>;
// Projection on the Krylov space of A^-1 B: matches D and the first `order` moments. The result
// need not be stable. Single input and output, continuous.
[[nodiscard]] auto moment_matching(const StateSpace& system, std::size_t order)
    -> Result<StateSpace>;

// --- Exact models -----------------------------------------------------------------

struct ExactStateSpace {
    BigMatrix a, b, c, d;
    BigRational dt = {};
};
struct ExactTransfer {
    BigRationalPoly num, den;
    BigRational dt = {};
};

[[nodiscard]] auto to_double(const ExactStateSpace& system) -> Result<StateSpace>;
[[nodiscard]] auto to_double(const ExactTransfer& g) -> Result<TransferFunction>;
// Cancels the common factor and makes den monic.
[[nodiscard]] auto reduce(const ExactTransfer& g) -> Result<ExactTransfer>;
[[nodiscard]] auto series(const ExactTransfer& first, const ExactTransfer& second)
    -> Result<ExactTransfer>;
[[nodiscard]] auto parallel(const ExactTransfer& left, const ExactTransfer& right)
    -> Result<ExactTransfer>;
[[nodiscard]] auto feedback(const ExactTransfer& forward, const ExactTransfer& back, int sign = -1)
    -> Result<ExactTransfer>;
[[nodiscard]] auto to_state_space(const ExactTransfer& g) -> Result<ExactStateSpace>;
// Output `output` from input `input`, not reduced: den is det(sI - A).
[[nodiscard]] auto to_transfer(const ExactStateSpace& system, std::size_t output = 0,
                               std::size_t input = 0) -> Result<ExactTransfer>;
[[nodiscard]] auto controllability_rank(const ExactStateSpace& system) -> Result<std::size_t>;
[[nodiscard]] auto observability_rank(const ExactStateSpace& system) -> Result<std::size_t>;
[[nodiscard]] auto minimal_realization(const ExactStateSpace& system) -> Result<ExactStateSpace>;

// Roots counted with multiplicity on each side. Exact: a Sturm sequence, so no special cases.
struct RootDistribution {
    std::size_t stable = 0;  // open left half-plane, or open unit disc
    std::size_t marginal = 0;
    std::size_t unstable = 0;
};
// The Routh-Hurwitz question. domain_error for the zero polynomial.
[[nodiscard]] auto root_distribution(const BigRationalPoly& p) -> Result<RootDistribution>;
// The Schur-Cohn-Jury question, through z = (1 + w) / (1 - w).
[[nodiscard]] auto unit_circle_distribution(const BigRationalPoly& p) -> Result<RootDistribution>;

// --- Symbolic stability tables ------------------------------------------------------

struct RouthTable {
    std::vector<std::vector<Expr>> rows;
    std::vector<Expr> first_column;  // all of one sign exactly when the polynomial is stable
};
// Coefficients in ascending powers; they may contain parameters. A pivot that simplifies to zero
// is undefined_value: use root_distribution for numbers. A pivot that is zero but does not
// simplify to it gives a table that cannot be evaluated there.
[[nodiscard]] auto routh_table(std::span<const Expr> coefficients) -> Result<RouthTable>;
// The table of (1 - w)^n p((1 + w) / (1 - w)): stable in the unit disc.
[[nodiscard]] auto jury_table(std::span<const Expr> coefficients) -> Result<RouthTable>;

}  // namespace nimblecas::lti

// Shared by the implementation units of this module.
namespace nimblecas::lti::detail {

using ComplexRows = std::vector<std::vector<Complex>>;

// x with a x = b; nothing if a is singular to working precision.
[[nodiscard]] auto solve_complex(ComplexRows a, ComplexRows b) -> std::optional<ComplexRows>;
[[nodiscard]] auto frobenius(const RealMatrix& a) -> double;
// a b and a + f b without checks, for shapes known to agree. An overflow shows as a non-finite
// entry, which the check on the result finds.
[[nodiscard]] auto mul(const RealMatrix& a, const RealMatrix& b) -> RealMatrix;
[[nodiscard]] auto sum(const RealMatrix& a, const RealMatrix& b, double f = 1.0) -> RealMatrix;
[[nodiscard]] auto flipped(const RealMatrix& a) -> RealMatrix;  // the transpose
[[nodiscard]] auto block(const RealMatrix& a, std::size_t row, std::size_t col, std::size_t rows,
                         std::size_t cols) -> RealMatrix;
auto put(RealMatrix& into, std::size_t row, std::size_t col, const RealMatrix& a) -> void;
// Orthogonal q whose first `rank` columns span the columns of a.
struct RangeBasis {
    RealMatrix q;
    RankDecision decision;
};
[[nodiscard]] auto range_basis(const RealMatrix& a, double threshold) -> RangeBasis;
// Ascending coefficients of the monic polynomial with these roots; nothing unless they are closed
// under conjugation.
[[nodiscard]] auto from_roots(std::span<const Complex> roots) -> std::optional<Poly>;
[[nodiscard]] auto roots(Poly p) -> Result<std::vector<Complex>>;
[[nodiscard]] auto largest_singular_value(const ComplexRows& m) -> double;


}  // namespace nimblecas::lti::detail
