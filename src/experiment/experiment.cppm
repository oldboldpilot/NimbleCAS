// NimbleCAS experimental design: factorials, Latin squares, incomplete blocks, response
// surface designs, D-optimal exchange, power and sample size.
// @author Olumuyiwa Oluwasanmi
//
// A function returns a result or a MathError:
//   domain_error      a bad size, parameter or generator
//   undefined_value   no such design among the candidates, or a target that cannot be reached
//   not_implemented   a size for which no construction is provided
//   not_converged     a search or series ran out

export module nimblecas.experiment;

import std;
import nimblecas.core;
import nimblecas.statbase;

export namespace nimblecas {

// --- Factorial designs ---------------------------------------------------------------

// Every combination of level indices, one row per run, the first factor changing fastest.
[[nodiscard]] auto full_factorial(std::span<const std::size_t> levels) -> Result<RealMatrix>;

// A word is a set of factors as bits: factor i is bit i.
struct DesignWord {
    std::uint32_t factors{};
    int sign{1};
};
struct FractionalFactorial {
    RealMatrix design;  // entries -1 and 1; base factors first, then one per generator
    std::vector<DesignWord> defining_relation;  // all 2^p - 1 words equal to the identity
    std::size_t resolution{};                   // shortest word; 0 for a full factorial
};
// A 2^(k-p) design from k - p base factors; generators[j] is the set of base factors (at least
// two, or one to repeat a column) whose product, times its sign, sets added factor k - p + j.
[[nodiscard]] auto fractional_factorial(std::size_t base_factors,
                                        std::span<const DesignWord> generators)
    -> Result<FractionalFactorial>;
// The effects confounded with `effect`, the effect itself left out.
[[nodiscard]] auto effect_aliases(const FractionalFactorial& design, std::uint32_t effect)
    -> Result<std::vector<DesignWord>>;

// --- Blocks --------------------------------------------------------------------------

using SquareDesign = std::vector<std::vector<std::size_t>>;
// A cyclic square with rows, columns and symbols permuted by the seed; not uniform over all
// Latin squares.
[[nodiscard]] auto latin_square(std::size_t order, std::uint64_t seed) -> Result<SquareDesign>;

struct BlockDesign {
    std::vector<std::vector<std::size_t>> blocks;
    std::size_t replications{};  // r
    std::size_t lambda{};        // blocks holding any given pair
};
// A balanced incomplete block design of v treatments in blocks of k (2 <= k < v <= 16). The
// small values of lambda are searched in turn, over rotationally symmetric designs and then
// exhaustively within a budget; failing those, all k-subsets. lambda need not be minimal.
[[nodiscard]] auto balanced_incomplete_blocks(std::size_t v, std::size_t k)
    -> Result<BlockDesign>;

// --- Response surfaces -----------------------------------------------------------------

// Factorial corners, 2k axial points at distance alpha (default: rotatable, 2^(k/4)), then
// center points.
[[nodiscard]] auto central_composite(std::size_t factors, std::size_t center_points,
                                     std::optional<double> alpha = std::nullopt)
    -> Result<RealMatrix>;
// Box-Behnken for 3, 4 or 5 factors (all pairs); other counts are not_implemented.
[[nodiscard]] auto box_behnken(std::size_t factors, std::size_t center_points)
    -> Result<RealMatrix>;

// --- Optimal designs ---------------------------------------------------------------------

struct OptimalDesign {
    std::vector<std::size_t> runs;  // rows of the candidate matrix, repeats allowed
    double log_determinant{};       // of X'X
};
// Fedorov exchange over the rows of a model matrix, from several random starts. A local
// maximum of det X'X. undefined_value when the best found is numerically singular (condition
// number of the column-scaled X'X above 1e9).
[[nodiscard]] auto d_optimal(const RealMatrix& candidates, std::size_t runs, std::uint64_t seed,
                             std::size_t restarts = 10) -> Result<OptimalDesign>;

// --- Power -----------------------------------------------------------------------------

// not_implemented when the integration would need 2e6 steps or more; the value is not returned
// approximately.
[[nodiscard]] auto noncentral_t_cdf(double t, double df, double noncentrality) -> Result<double>;
[[nodiscard]] auto noncentral_f_cdf(double f, double df1, double df2, double noncentrality)
    -> Result<double>;

enum class TDesign { one_sample, two_sample };
// effect is (mean difference) / standard deviation; n is per group. One-sided tests reject in
// the direction of positive effects.
[[nodiscard]] auto power_t_test(double effect, std::size_t n, double alpha, TDesign design,
                                bool two_sided = true) -> Result<double>;
// Balanced one-way ANOVA; effect is Cohen's f (sd of group means / within sd).
[[nodiscard]] auto power_anova(double effect, std::size_t groups, std::size_t n, double alpha)
    -> Result<double>;
// Two-sided normal approximation for two independent proportions, n per group.
[[nodiscard]] auto power_two_proportions(double p1, double p2, std::size_t n, double alpha)
    -> Result<double>;

// The smallest n per group reaching `power`.
[[nodiscard]] auto sample_size_t_test(double effect, double alpha, double power, TDesign design,
                                      bool two_sided = true) -> Result<std::size_t>;
[[nodiscard]] auto sample_size_anova(double effect, std::size_t groups, double alpha,
                                     double power) -> Result<std::size_t>;
[[nodiscard]] auto sample_size_two_proportions(double p1, double p2, double alpha, double power)
    -> Result<std::size_t>;

}  // namespace nimblecas
