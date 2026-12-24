// NimbleCAS exact hypothesis-test statistics & maximum-likelihood estimation
// (ROADMAP §7.7.7). @author Olumuyiwa Oluwasanmi
//
// Two exact deliverables, both over the rationals and the symbolic engine:
//
//  (1) TEST STATISTICS.  A test statistic formed from rational data by the four
//      arithmetic operations is itself an exact Rational, and this module returns
//      it as the fraction it mathematically IS — never a double. The catalog
//      covers the one-/two-sample and paired t families, the one-sample z, the
//      chi-squared goodness-of-fit and contingency-table (independence) statistics,
//      the variance-ratio F, and the one-way ANOVA F, each with its exact rational
//      value and integer degrees of freedom.
//
//  (2) MAXIMUM-LIKELIHOOD ESTIMATION.  For the standard one-parameter families
//      (Bernoulli, Poisson, Exponential, Normal mean with known variance, Geometric)
//      this module builds the log-likelihood ell(theta) as an `Expr` in the
//      sufficient-statistic symbols, differentiates it with `nimblecas.diff` to get
//      the score U(theta) = d ell / d theta, records the closed-form MLE theta-hat,
//      and the per-observation Fisher information I(theta) as a closed-form `Expr`.
//      The point estimate from actual rational data (p-hat = xbar, lambda-hat = 1/xbar,
//      ...) is returned as an exact Rational via `nimblecas.stats`.
//
// Honesty boundary (Rule 32; the convention shared with nimblecas.stats /
// statinfer / probdist). Everything that is rational is returned exactly; nothing
// that would require an irrational or a transcendental is faked.
//
//  * A t-statistic and a z-statistic carry a 1/sqrt(var) factor, so t and z are in
//    general IRRATIONAL. Following the stats.cppm "*_squared" convention, this
//    module returns the exact rational SQUARE t^2 / z^2 (which is what is compared
//    against a chi-squared / F critical value anyway, since t^2 ~ F(1, df) and
//    z^2 ~ chi^2(1)). The sign of t is recoverable exactly as sign(xbar - mu0).
//  * The chi-squared (goodness-of-fit and independence), variance-ratio F, and
//    ANOVA F statistics are RATIONAL as computed and are returned directly.
//  * A p-VALUE is the tail integral of a t / chi^2 / F / normal density — a
//    transcendental number NOT representable over Q. This module therefore returns
//    NO p-values. Instead it returns the exact statistic and its degrees of freedom,
//    and offers `exceeds(statistic, critical)`, an exact rational comparison against
//    a caller-supplied (rational) critical value — the honest decision rule when the
//    critical value is known. For a t^2 / z^2 statistic the caller supplies the
//    SQUARE of the critical value.
//  * The likelihood-ratio statistic G^2 = 2( ell(theta-hat) - ell(theta0) ) is a
//    difference of logarithms and is transcendental in general; `log_likelihood_ratio`
//    therefore returns it as an exact SYMBOLIC `Expr` (it may contain `ln`), not a
//    fabricated rational. The Wald and score statistics, whose closed forms ARE
//    rational for the Bernoulli and Poisson families, are returned as exact Rationals.
//
// Arithmetic is exact and overflow-checked throughout: an int64 numerator/denominator
// that would overflow surfaces as MathError::overflow rather than wrapping. Empty
// data, mismatched lengths, a degenerate (zero-variance / zero-count) configuration,
// and a too-small sample surface as MathError::domain_error.

export module nimblecas.hyptest;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.symbolic;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Test statistics.
// ---------------------------------------------------------------------------

// An exact test statistic with its integer degrees of freedom. `value` is the
// exact rational statistic (the SQUARE t^2 / z^2 for the t / z families — see the
// module honesty boundary — and the statistic itself for chi^2 / F / ANOVA).
// `df1` is the (numerator) degrees of freedom; `df2` is the denominator degrees of
// freedom for the F family and is std::nullopt for the single-df statistics.
struct TestStatistic {
    Rational value;
    std::int64_t df1;
    std::optional<std::int64_t> df2;
};

// One-sample t^2 = n (xbar - mu0)^2 / s^2, with s^2 the sample variance and
// df1 = n - 1. Returns the exact rational SQUARE of the t-statistic (t itself carries
// a 1/sqrt(s^2/n) factor and is generally irrational); recover sign(t) = sign(xbar - mu0).
// Needs n >= 2 and a non-zero sample variance; otherwise domain_error.
[[nodiscard]] auto one_sample_t_squared(std::span<const Rational> data, const Rational& mu0)
    -> Result<TestStatistic>;

// Two-sample pooled t^2 = (xbar - ybar)^2 / ( s_p^2 (1/n1 + 1/n2) ), with the pooled
// variance s_p^2 = ((n1-1)s1^2 + (n2-1)s2^2)/(n1+n2-2) and df1 = n1 + n2 - 2. Exact
// rational square of the pooled two-sample t. Needs n1, n2 >= 2 and a non-zero pooled
// variance; otherwise domain_error.
[[nodiscard]] auto two_sample_t_squared(std::span<const Rational> x, std::span<const Rational> y)
    -> Result<TestStatistic>;

// Paired t^2: the one-sample t^2 of the differences d_i = x_i - y_i against mu0 = 0,
// df1 = n - 1. x and y must have the same length n >= 2 and the differences must have
// a non-zero sample variance; otherwise domain_error.
[[nodiscard]] auto paired_t_squared(std::span<const Rational> x, std::span<const Rational> y)
    -> Result<TestStatistic>;

// One-sample z^2 = n (xbar - mu0)^2 / sigma2 for a KNOWN population variance sigma2 > 0.
// Exact rational square of the z-statistic (z^2 ~ chi^2 with 1 degree of freedom, so
// df1 = 1). Needs n >= 1 and sigma2 > 0; otherwise domain_error.
[[nodiscard]] auto z_squared(std::span<const Rational> data, const Rational& mu0,
                             const Rational& pop_variance) -> Result<TestStatistic>;

// Chi-squared goodness-of-fit statistic sum_i (O_i - E_i)^2 / E_i, EXACT rational,
// df1 = k - 1 (k = number of categories). observed and expected must have equal length
// k >= 2 and every expected count E_i must be strictly positive; otherwise domain_error.
[[nodiscard]] auto chi_squared_goodness_of_fit(std::span<const Rational> observed,
                                               std::span<const Rational> expected)
    -> Result<TestStatistic>;

// Chi-squared test of independence on an r x c contingency table of observed counts:
// with row totals R_i, column totals C_j and grand total N, expected E_ij = R_i C_j / N
// and the statistic is sum_{ij} (O_ij - E_ij)^2 / E_ij, EXACT rational, with
// df1 = (r - 1)(c - 1). Needs r, c >= 2, a positive grand total, and every row/column
// total strictly positive (so every E_ij > 0); otherwise domain_error.
[[nodiscard]] auto chi_squared_independence(const Matrix& table) -> Result<TestStatistic>;

// Variance-ratio F = s_x^2 / s_y^2 (sample variances), EXACT rational, with
// df1 = n_x - 1 (numerator) and df2 = n_y - 1 (denominator). Needs n_x, n_y >= 2 and a
// non-zero denominator variance s_y^2; otherwise domain_error.
[[nodiscard]] auto variance_ratio_f(std::span<const Rational> x, std::span<const Rational> y)
    -> Result<TestStatistic>;

// One-way ANOVA F = (SS_between / (k-1)) / (SS_within / (N-k)), EXACT rational, where
// SS_between = sum_g n_g (xbar_g - xbar)^2 and SS_within = sum_g sum_i (x_gi - xbar_g)^2,
// N = sum_g n_g. df1 = k - 1 (numerator), df2 = N - k (denominator). Needs k >= 2 groups,
// every group non-empty, N > k, and a non-zero SS_within; otherwise domain_error.
[[nodiscard]] auto one_way_anova_f(const std::vector<std::span<const Rational>>& groups)
    -> Result<TestStatistic>;

// Exact decision rule: true iff `statistic` > `critical`, by exact rational (cross-
// multiplied, overflow-checked) comparison. This is the honest replacement for a
// p-value when a rational critical value is known; for a t^2 / z^2 statistic pass the
// SQUARE of the critical value. Overflow in the comparison surfaces as overflow.
[[nodiscard]] auto exceeds(const Rational& statistic, const Rational& critical) -> Result<bool>;

// ---------------------------------------------------------------------------
// Maximum-likelihood estimation.
// ---------------------------------------------------------------------------

// The exact symbolic MLE data of a one-parameter family. Symbols used: `parameter`
// (the family parameter theta), "n" (sample size), "m" (the sample mean xbar), and for
// the Normal "v" (the mean of squares, (1/n) sum x_i^2) and "sigma2" (the known
// variance). Every field is exact:
//   * log_likelihood — ell(theta), the sample log-likelihood as an `Expr` in the
//     sufficient-statistic symbols (additive constants independent of theta are dropped,
//     as they do not affect the score or the MLE).
//   * score          — U(theta) = d ell / d theta, computed by `differentiate`; hence
//     substituting theta = mle and simplifying yields 0 (the defining property).
//   * mle            — theta-hat, the closed-form estimator as an `Expr` in the summary
//     symbols (e.g. Bernoulli p-hat = m, Exponential lambda-hat = m^(-1)).
//   * fisher_information — the PER-OBSERVATION Fisher information i(theta) as a closed-
//     form `Expr`; the total sample information is n * i(theta).
struct MleModel {
    std::string parameter;
    Expr log_likelihood;
    Expr score;
    Expr mle;
    Expr fisher_information;
};

// Bernoulli(p): ell = n*m*ln(p) + n*(1-m)*ln(1-p); U = n*m/p - n*(1-m)/(1-p);
// p-hat = m; i(p) = 1/(p(1-p)). Fails only if differentiation overflows.
[[nodiscard]] auto bernoulli_mle_model() -> Result<MleModel>;

// Poisson(lambda): ell = n*m*ln(lambda) - n*lambda; U = n*m/lambda - n;
// lambda-hat = m; i(lambda) = 1/lambda.
[[nodiscard]] auto poisson_mle_model() -> Result<MleModel>;

// Exponential(lambda): ell = n*ln(lambda) - n*m*lambda; U = n/lambda - n*m;
// lambda-hat = m^(-1); i(lambda) = 1/lambda^2.
[[nodiscard]] auto exponential_mle_model() -> Result<MleModel>;

// Normal(mu, sigma2) with KNOWN variance sigma2, estimating mu:
// ell = -(1/(2*sigma2)) * ( n*v - 2*n*m*mu + n*mu^2 ); U = (n*m - n*mu)/sigma2;
// mu-hat = m; i(mu) = 1/sigma2.
[[nodiscard]] auto normal_mean_mle_model() -> Result<MleModel>;

// Geometric(p), support k = 1, 2, ... (trials to first success):
// ell = n*ln(p) + n*(m-1)*ln(1-p); U = n/p - n*(m-1)/(1-p); p-hat = m^(-1);
// i(p) = 1/(p^2 (1-p)).
[[nodiscard]] auto geometric_mle_model() -> Result<MleModel>;

// --- exact rational point estimates from data (consume nimblecas.stats) ---

// Bernoulli / Poisson / Normal-mean MLE = the sample mean xbar, exact rational.
// Empty data fails domain_error.
[[nodiscard]] auto bernoulli_mle(std::span<const Rational> data) -> Result<Rational>;
[[nodiscard]] auto poisson_mle(std::span<const Rational> data) -> Result<Rational>;
[[nodiscard]] auto normal_mean_mle(std::span<const Rational> data) -> Result<Rational>;

// Exponential / Geometric MLE = 1/xbar, exact rational. Empty data or a zero sample
// mean (reciprocal undefined) fails domain_error.
[[nodiscard]] auto exponential_mle(std::span<const Rational> data) -> Result<Rational>;
[[nodiscard]] auto geometric_mle(std::span<const Rational> data) -> Result<Rational>;

// Normal variance MLE = the POPULATION variance (1/n) sum (x_i - xbar)^2, exact
// rational (the biased / divide-by-n form that maximises the likelihood). Empty data
// fails domain_error.
[[nodiscard]] auto normal_variance_mle(std::span<const Rational> data) -> Result<Rational>;

// --- exact rational Wald / score statistics (closed forms rational) ---

// Bernoulli Wald statistic W = n (p-hat - p0)^2 / (p-hat (1 - p-hat)) with p-hat = xbar.
// Exact rational. Empty data, or an estimate p-hat in {0, 1} (zero observed Fisher
// information), fails domain_error.
[[nodiscard]] auto bernoulli_wald_statistic(std::span<const Rational> data, const Rational& p0)
    -> Result<Rational>;

// Bernoulli score (Rao) statistic S = n (xbar - p0)^2 / (p0 (1 - p0)). Exact rational.
// Empty data, or a null p0 in {0, 1}, fails domain_error.
[[nodiscard]] auto bernoulli_score_statistic(std::span<const Rational> data, const Rational& p0)
    -> Result<Rational>;

// Poisson Wald statistic W = n (lambda-hat - lambda0)^2 / lambda-hat with lambda-hat = xbar.
// Exact rational. Empty data or a zero estimate fails domain_error.
[[nodiscard]] auto poisson_wald_statistic(std::span<const Rational> data, const Rational& lambda0)
    -> Result<Rational>;

// Poisson score (Rao) statistic S = n (xbar - lambda0)^2 / lambda0. Exact rational.
// Empty data or a zero null lambda0 fails domain_error.
[[nodiscard]] auto poisson_score_statistic(std::span<const Rational> data, const Rational& lambda0)
    -> Result<Rational>;

// The likelihood-ratio statistic G^2 = 2( ell(theta-hat) - ell(theta0) ), as an EXACT
// SYMBOLIC `Expr` obtained by substituting the two supplied parameter values into the
// model's log-likelihood and simplifying. It is transcendental in general (a difference
// of logarithms) and is therefore NOT returned as a rational; the caller evaluates it
// numerically at whatever precision is wanted. Propagates any simplify overflow.
[[nodiscard]] auto log_likelihood_ratio(const MleModel& model, const Expr& theta_hat,
                                        const Expr& theta0) -> Result<Expr>;

}  // namespace nimblecas
