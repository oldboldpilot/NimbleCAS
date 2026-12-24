// NimbleCAS regression and linear models: generalized linear models, analysis of variance,
// linear contrasts and multiple comparisons, robust, quantile and penalized regression.
// @author Olumuyiwa Oluwasanmi
//
// IEEE double arithmetic. Exact rational least squares is in nimblecas.statinfer; this module
// covers what has no exact answer. A function returns a finite result or a MathError:
//   domain_error     arguments outside the domain: shapes that do not match, non-finite input,
//                    a rank-deficient design, a response outside the family's support
//   undefined_value  the estimate does not exist (separation in a binomial or count model), or
//                    a statistic is 0/0 (no variation at all)
//   not_converged    an iteration ran out, or its result failed its own optimality check
//   overflow         a finite input without a finite result
//
// A design matrix is used as given: include a column of ones (with_intercept) for an intercept.

export module nimblecas.regression;

import std;
import nimblecas.core;
import nimblecas.statbase;

export namespace nimblecas {

// --- Generalized linear models ----------------------------------------------

enum class GlmFamily { gaussian, binomial, poisson, gamma, negative_binomial };
enum class GlmLink { identity, log, logit, probit, cloglog, inverse };

struct GlmSpec {
    GlmFamily family{GlmFamily::gaussian};
    // Allowed: gaussian identity/log/inverse; binomial logit/probit/cloglog; poisson and
    // negative_binomial log/identity; gamma inverse/log/identity.
    GlmLink link{GlmLink::identity};
    // negative_binomial only: the known shape k, with variance mu + mu^2 / k.
    double shape{1.0};
    // Prior weights, one per observation, or empty for ones. For binomial the response is a
    // proportion and the weight is the number of trials.
    std::vector<double> weights{};
    // Added to the linear predictor, or empty.
    std::vector<double> offset{};
    int max_iterations{200};  // 1 to 100000
};

struct GlmFit {
    std::vector<double> coefficients;
    std::vector<double> standard_errors;  // square roots of the diagonal of `covariance`
    RealMatrix covariance;                // dispersion * (X'WX)^-1
    std::vector<double> linear_predictor;
    std::vector<double> fitted;  // means
    std::vector<double> response_residuals;  // y - mu
    std::vector<double> pearson_residuals;   // sqrt(w) (y - mu) / sqrt(V(mu))
    std::vector<double> deviance_residuals;  // sign(y - mu) sqrt(unit deviance)
    std::vector<double> leverage;            // diagonal of the weighted hat matrix
    double deviance{};
    // Deviance of the model with an intercept only and the same offset.
    double null_deviance{};
    double pearson_chi_square{};
    // 1 for binomial, poisson and negative_binomial; otherwise pearson_chi_square / df_residual.
    double dispersion{};
    // gaussian uses the maximum likelihood variance deviance / n; gamma uses `dispersion`.
    double log_likelihood{};
    // -2 log_likelihood + 2 p, and + p log n, with p the number of coefficients (a dispersion
    // parameter is not counted) and n the number of observations with positive weight.
    double aic{};
    double bic{};
    std::size_t df_residual{};
    int iterations{};
};

// Maximum likelihood by iteratively reweighted least squares with step halving.
// gaussian and gamma need more observations with positive weight than coefficients, and a
// positive deviance (a perfect fit is undefined_value).
[[nodiscard]] auto fit_glm(const RealMatrix& x, std::span<const double> y, const GlmSpec& spec)
    -> Result<GlmFit>;
// Whether the binomial, poisson or negative_binomial likelihood of this response has no maximum
// because a direction of the coefficient space separates the zeros (and ones) of the response
// (Albert and Anderson 1984). `x` must have full column rank. For binomial `y` is in [0, 1].
[[nodiscard]] auto glm_separated(const RealMatrix& x, std::span<const double> y, GlmFamily family)
    -> Result<bool>;
// Predicted means for new rows (offset zero).
[[nodiscard]] auto glm_predict(const RealMatrix& x, std::span<const double> coefficients,
                               GlmLink link) -> Result<std::vector<double>>;

// --- Analysis of variance -----------------------------------------------------

struct AnovaRow {
    std::string source;
    double sum_squares{};
    double df{};
    double mean_square{};
    // For an effect; zero on the residual row, which is last.
    double f{};
    double p_value{};
};
struct AnovaTable {
    std::vector<AnovaRow> rows;
};

using SampleGroups = std::vector<std::vector<double>>;

// One-way layout: at least two non-empty groups and more observations than groups. The residual
// sum of squares must be positive.
[[nodiscard]] auto anova_one_way(const SampleGroups& groups) -> Result<AnovaTable>;

struct TwoWayObservation {
    std::size_t a{};  // level of the first factor, from 0
    std::size_t b{};  // level of the second
    double y{};
};
// Sums of squares for unbalanced data. sequential (type I): A, then B given A, then A:B.
// hierarchical (type II): A given B, B given A, A:B given both.
enum class SumsOfSquares { sequential, hierarchical };
// Two factors with interaction. Every cell must be observed and one of them more than once.
// At least 2 levels of each factor, at most 500 cells, and more observations than cells.
// Rows: "A", "B", "A:B", "residual".
[[nodiscard]] auto anova_two_way(std::span<const TwoWayObservation> data, SumsOfSquares type)
    -> Result<AnovaTable>;

struct RepeatedMeasuresAnova {
    AnovaTable table;  // "condition", "subject" (no test), "residual"
    // Sphericity corrections: multiply both degrees of freedom by epsilon.
    double epsilon_greenhouse_geisser{};
    double epsilon_huynh_feldt{};  // capped at 1
    double p_greenhouse_geisser{};
    double p_huynh_feldt{};
};
// `data` has one row per subject and one column per condition; at least 2 of each.
[[nodiscard]] auto anova_repeated_measures(const RealMatrix& data)
    -> Result<RepeatedMeasuresAnova>;

struct ContrastResult {
    double estimate{};
    double standard_error{};
    double t{};
    double df{};
    double p_value{};          // two-sided, unadjusted
    double p_value_scheffe{};  // allows for every contrast of the groups
};
// sum c_i mean_i = 0 in a one-way layout with pooled variance. The c_i must sum to zero and not
// all be zero.
[[nodiscard]] auto linear_contrast(const SampleGroups& groups, std::span<const double> c)
    -> Result<ContrastResult>;

// --- Multiple comparisons -----------------------------------------------------

enum class PAdjust { bonferroni, holm, hochberg, benjamini_hochberg, benjamini_yekutieli };
// Adjusted p-values in the order of the input, each in [0, 1].
[[nodiscard]] auto adjust_p_values(std::span<const double> p, PAdjust method)
    -> Result<std::vector<double>>;

// The distribution of the range of k standard normals divided by an independent
// sqrt(chi^2_df / df). df may be infinity. 2 <= k <= 200, df >= 1. Computed by quadrature,
// with about 1e-10 relative accuracy in the upper tail.
[[nodiscard]] auto studentized_range_cdf(double q, std::size_t k, double df) -> Result<double>;
[[nodiscard]] auto studentized_range_sf(double q, std::size_t k, double df) -> Result<double>;
// p in [1e-8, 1 - 1e-8].
[[nodiscard]] auto studentized_range_quantile(double p, std::size_t k, double df)
    -> Result<double>;

struct PairComparison {
    std::size_t first{};
    std::size_t second{};
    double difference{};  // mean(first) - mean(second)
    double standard_error{};
    double p_value{};
    double lower{};  // simultaneous confidence interval
    double upper{};
};
// Tukey's honestly significant differences for all pairs i < j (Tukey-Kramer when the group
// sizes differ, where it is conservative).
[[nodiscard]] auto tukey_hsd(const SampleGroups& groups, double confidence = 0.95)
    -> Result<std::vector<PairComparison>>;
// Dunnett's two-sided comparisons of every other group with groups[control]; `second` is the
// control. At most 50 groups.
[[nodiscard]] auto dunnett(const SampleGroups& groups, std::size_t control = 0,
                           double confidence = 0.95) -> Result<std::vector<PairComparison>>;

// --- Robust regression ----------------------------------------------------------

enum class RobustLoss { huber, bisquare };
struct RobustFit {
    std::vector<double> coefficients;
    std::vector<double> standard_errors;  // asymptotic, Huber (1981) 7.6
    std::vector<double> weights;          // psi(u) / u of the scaled residuals
    double scale{};                       // median |residual| / 0.6745
    int iterations{};
};
// M-estimate by reweighted least squares, the scale re-estimated each step. tuning <= 0 means the
// usual 95 % efficiency constant: 1.345 (huber) or 4.685 (bisquare). The bisquare objective is
// not convex: the result is the local solution reached from the Huber fit. A scale of zero (half
// of the points or more exactly on a fit) is undefined_value.
[[nodiscard]] auto robust_regression(const RealMatrix& x, std::span<const double> y,
                                     RobustLoss loss, double tuning = 0.0) -> Result<RobustFit>;

struct QuantileFit {
    std::vector<double> coefficients;
    double objective{};  // sum of rho_tau(residual)
    // objective minus the value of a feasible dual point: a certificate that no coefficients do
    // better by more than this.
    double duality_gap{};
    int iterations{};
};
// Linear quantile regression, 0 < tau < 1, solved by exchange between vertices.
[[nodiscard]] auto quantile_regression(const RealMatrix& x, std::span<const double> y, double tau)
    -> Result<QuantileFit>;
// Least absolute deviations: quantile_regression at tau = 1/2; `objective` is then half the sum
// of the absolute residuals.
[[nodiscard]] auto least_absolute_deviations(const RealMatrix& x, std::span<const double> y)
    -> Result<QuantileFit>;

struct TheilSenFit {
    double slope{};      // median of the slopes of all pairs with different x
    double intercept{};  // median of y - slope x
};
// At most 5000 points (all pairs are formed).
[[nodiscard]] auto theil_sen(std::span<const double> x, std::span<const double> y)
    -> Result<TheilSenFit>;

// --- Lasso and elastic net ------------------------------------------------------

struct ElasticNetFit {
    double intercept{};
    std::vector<double> coefficients;
    double objective{};
    // objective minus the value of a feasible dual point: it bounds the distance from the
    // optimal objective.
    double duality_gap{};
    int sweeps{};
};
// Minimizes (1 / 2n) ||y - b0 - X b||^2 + lambda (alpha ||b||_1 + (1 - alpha) / 2 ||b||^2) by
// coordinate descent, until duality_gap <= tolerance * ||y - mean(y)||^2 / 2n. lambda > 0,
// 0 < alpha <= 1 (alpha = 1 is the lasso). `x` must not contain the intercept column: with
// fit_intercept the intercept is not penalized. Columns are not standardized.
[[nodiscard]] auto elastic_net(const RealMatrix& x, std::span<const double> y, double lambda,
                               double alpha = 1.0, bool fit_intercept = true,
                               double tolerance = 1e-10) -> Result<ElasticNetFit>;
// The smallest lambda at which every coefficient of the elastic net is zero.
[[nodiscard]] auto elastic_net_lambda_max(const RealMatrix& x, std::span<const double> y,
                                          double alpha = 1.0, bool fit_intercept = true)
    -> Result<double>;

}  // namespace nimblecas
