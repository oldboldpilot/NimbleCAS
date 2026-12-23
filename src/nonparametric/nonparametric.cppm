// NimbleCAS nonparametric statistics: rank tests, goodness of fit, rank correlation, exact tests
// for tables, resampling, kernel density estimates and the empirical distribution.
// @author Olumuyiwa Oluwasanmi
//
// IEEE double arithmetic. "Exact" means that a p-value is the finite sum over the null
// distribution, evaluated in double, not a limiting approximation. A function returns a finite
// result or a MathError:
//   domain_error     a sample that is empty or too small, non-finite data, a bad option
//   undefined_value  a statistic that is 0/0 (no variation in the data)
//   not_implemented  an exact p-value was asked for beyond the size this module computes it
//   overflow         a finite input without a finite result
//
// Random methods take an explicit seed and draw from nimblecas.rng: the same result everywhere.

export module nimblecas.nonparametric;

import std;
import nimblecas.core;
import nimblecas.statbase;

export namespace nimblecas {

// `greater` means the first sample (or the association) tends to be larger.
enum class Alternative { two_sided, less, greater };
// automatic: exact where this module can compute it at moderate cost, else asymptotic.
enum class PValueMethod { automatic, exact, asymptotic };

struct RankTest {
    double statistic{};
    double p_value{};
    bool exact{};
};

// --- Location -------------------------------------------------------------------

// Mann-Whitney U of the first sample (the number of pairs with x > y, ties counting half).
// Exact: the permutation distribution of the midranks, so ties are allowed; needs
// |x| |y| <= 2500 and |x| + |y| <= 600. Asymptotic: normal with tie and continuity corrections. A two-sided p is
// twice the smaller tail, at most 1.
[[nodiscard]] auto mann_whitney(std::span<const double> x, std::span<const double> y,
                                Alternative alternative = Alternative::two_sided,
                                PValueMethod method = PValueMethod::automatic)
    -> Result<RankTest>;
// Wilcoxon signed rank test of the differences x (paired differences, or observations minus the
// hypothesized median). Zero differences are dropped. The statistic is W+, the rank sum of the
// positive ones. Exact up to 500 non-zero differences.
[[nodiscard]] auto wilcoxon_signed_rank(std::span<const double> x,
                                        Alternative alternative = Alternative::two_sided,
                                        PValueMethod method = PValueMethod::automatic)
    -> Result<RankTest>;
// Exact binomial sign test of the median of x being zero; the statistic is the number of
// positive values; zeros are dropped.
[[nodiscard]] auto sign_test(std::span<const double> x,
                             Alternative alternative = Alternative::two_sided)
    -> Result<RankTest>;
// H with the tie correction. Exact (all assignments of the ranks to groups, at most 2e6 of
// them) or chi-square with k - 1 degrees of freedom. Always one-sided: large H.
[[nodiscard]] auto kruskal_wallis(const std::vector<std::vector<double>>& groups,
                                  PValueMethod method = PValueMethod::automatic)
    -> Result<RankTest>;
// Friedman's test; `blocks` has one row per block and one column per treatment. Exact when
// (treatments!)^blocks is at most 2e6, else chi-square.
[[nodiscard]] auto friedman(const RealMatrix& blocks, PValueMethod method = PValueMethod::automatic)
    -> Result<RankTest>;
// Wald-Wolfowitz runs test on the signs of x - threshold (values equal to it are dropped). The
// statistic is the number of runs; `less` means fewer runs (clustering). Needs both signs.
[[nodiscard]] auto runs_test(std::span<const double> x, double threshold,
                             Alternative alternative = Alternative::two_sided,
                             PValueMethod method = PValueMethod::automatic) -> Result<RankTest>;

// --- Goodness of fit --------------------------------------------------------------

using Cdf = std::function<double(double)>;

// Two-sided Kolmogorov-Smirnov D against a fully specified continuous distribution. Exact for
// n <= 10000 (Marsaglia-Tsang-Wang; Birnbaum-Tingey in the tail). `cdf` must return values in
// [0, 1].
[[nodiscard]] auto ks_one_sample(std::span<const double> x, const Cdf& cdf,
                                 PValueMethod method = PValueMethod::automatic)
    -> Result<RankTest>;
// Two-sample D. Exact (lattice paths, continuous data assumed; conservative with ties) when
// |x| |y| <= 4e6.
[[nodiscard]] auto ks_two_sample(std::span<const double> x, std::span<const double> y,
                                 PValueMethod method = PValueMethod::automatic)
    -> Result<RankTest>;
// Anderson-Darling A^2 against a fully specified distribution. The p-value is Marsaglia and
// Marsaglia's approximation (2004): absolute accuracy about 2e-6 for n >= 8, about 1e-4 below.
// Data on the boundary of the support give an infinite statistic: domain_error.
[[nodiscard]] auto anderson_darling(std::span<const double> x, const Cdf& cdf) -> Result<RankTest>;
// Normality with estimated mean and variance: A^2 adjusted by 1 + 0.75/n + 2.25/n^2, with
// D'Agostino and Stephens' p-value approximation (two or three digits). n >= 8.
[[nodiscard]] auto anderson_darling_normal(std::span<const double> x) -> Result<RankTest>;
// Shapiro-Wilk W by Royston's algorithm (AS R94), 3 <= n <= 5000. The p-value is Royston's
// approximation (exact at n = 3).
[[nodiscard]] auto shapiro_wilk(std::span<const double> x) -> Result<RankTest>;

// --- Rank correlation -------------------------------------------------------------

// Spearman's rho (Pearson correlation of midranks). Exact: all pairings, n <= 10. Asymptotic:
// Student t with n - 2 degrees of freedom (n >= 3).
[[nodiscard]] auto spearman(std::span<const double> x, std::span<const double> y,
                            Alternative alternative = Alternative::two_sided,
                            PValueMethod method = PValueMethod::automatic) -> Result<RankTest>;
// Kendall's tau-b. Exact: without ties n <= 500, with ties all pairings, n <= 10. Asymptotic:
// normal with the tie-corrected variance.
[[nodiscard]] auto kendall(std::span<const double> x, std::span<const double> y,
                           Alternative alternative = Alternative::two_sided,
                           PValueMethod method = PValueMethod::automatic) -> Result<RankTest>;

// --- Tables -----------------------------------------------------------------------

using CountTable = std::vector<std::vector<std::int64_t>>;

// Fisher's exact test for {{a, b}, {c, d}}; the statistic is the sample odds ratio a d / (b c),
// or the largest double when b c = 0 and a d > 0. Two-sided p sums the tables no more probable
// than the observed one; `greater` means an odds ratio above 1. Total at most 1e7.
[[nodiscard]] auto fisher_exact(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t d,
                                Alternative alternative = Alternative::two_sided)
    -> Result<RankTest>;
// Freeman-Halton extension to r x c by enumeration of the tables with the same margins. The
// statistic is the probability of the observed table. not_implemented past 5e6 steps.
[[nodiscard]] auto fisher_exact_table(const CountTable& table) -> Result<RankTest>;
// McNemar's test from the two discordant counts. Exact: binomial (statistic min(b, c)).
// Asymptotic: (|b - c| - correction)^2 / (b + c). automatic: exact when b + c <= 1000.
[[nodiscard]] auto mcnemar(std::int64_t b, std::int64_t c,
                           PValueMethod method = PValueMethod::automatic,
                           bool continuity_correction = false) -> Result<RankTest>;
// Cochran's Q for a subjects x treatments table of 0 and 1; chi-square p.
[[nodiscard]] auto cochran_q(const std::vector<std::vector<int>>& outcomes) -> Result<RankTest>;

// --- Resampling -------------------------------------------------------------------

using Statistic = std::function<double(std::span<const double>)>;
using TwoSampleStatistic =
    std::function<double(std::span<const double>, std::span<const double>)>;

[[nodiscard]] auto mean_difference(std::span<const double> x, std::span<const double> y) -> double;

struct PermutationResult {
    double statistic{};
    double p_value{};
    bool exact{};  // every relabelling was visited
    std::size_t permutations{};
};
// Two-sample permutation test. All C(n, |x|) relabellings if there are at most `resamples`,
// else `resamples` random ones with p = (1 + count) / (1 + resamples). Two-sided counts
// |statistic| >= |observed|, so the statistic should be centred on zero. Values within 1e-12 of the
// largest statistic count as equal.
[[nodiscard]] auto permutation_test(std::span<const double> x, std::span<const double> y,
                                    const TwoSampleStatistic& statistic,
                                    Alternative alternative = Alternative::two_sided,
                                    std::size_t resamples = 9999, std::uint64_t seed = 0)
    -> Result<PermutationResult>;

enum class BootstrapMethod { percentile, basic, bca };
struct BootstrapInterval {
    double estimate{};
    double lower{};
    double upper{};
    double standard_error{};  // standard deviation of the resampled statistics
    double bias_correction{};  // z0 (bca only)
    double acceleration{};     // (bca only)
};
// Quantiles of the resampled statistics interpolate linearly (Hyndman-Fan type 7). At least 2
// observations and 100 resamples, at most 1e6. bca is undefined_value when every resample falls
// on one side of the estimate.
[[nodiscard]] auto bootstrap_interval(std::span<const double> x, const Statistic& statistic,
                                      std::uint64_t seed, double confidence = 0.95,
                                      BootstrapMethod method = BootstrapMethod::bca,
                                      std::size_t resamples = 9999) -> Result<BootstrapInterval>;

// --- Density and distribution -------------------------------------------------------

// silverman: 0.9 min(s, IQR / 1.34) n^-1/5; scott: s n^-1/5; cross_validation: minimizes the
// least-squares cross-validation score of the Gaussian kernel over h in [0.05, 3] times the
// Silverman width (at most 5000 points; unreliable for heavily tied data).
enum class BandwidthRule { silverman, scott, cross_validation };
[[nodiscard]] auto kernel_bandwidth(std::span<const double> x, BandwidthRule rule)
    -> Result<double>;
// Gaussian kernel density of the sample, evaluated at `at`.
[[nodiscard]] auto kernel_density(std::span<const double> x, std::span<const double> at,
                                  double bandwidth) -> Result<std::vector<double>>;

struct EmpiricalDistribution {
    std::vector<double> points;  // the distinct values, increasing
    std::vector<double> cdf;     // P(X <= point)
    // Dvoretzky-Kiefer-Wolfowitz band, valid simultaneously for all x.
    std::vector<double> lower;
    std::vector<double> upper;
    double half_width{};  // sqrt(log(2 / (1 - confidence)) / 2n)
};
[[nodiscard]] auto empirical_distribution(std::span<const double> x, double confidence = 0.95)
    -> Result<EmpiricalDistribution>;

}  // namespace nimblecas
