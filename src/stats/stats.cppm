// NimbleCAS exact descriptive statistics over the rationals (ROADMAP 7.7).
// @author Olumuyiwa Oluwasanmi
//
// Descriptive statistics done *exactly*. Every datum is a Rational (a reduced int64
// fraction), so a mean, variance, or covariance is the fraction it mathematically is,
// never a double that happens to be close. The headline deliverable is the covariance
// matrix Sigma: for d variables measured over a common sample of length n, Sigma_{jk}
// is the covariance of variables j and k, a symmetric d x d matrix whose diagonal holds
// each variable's variance. It is returned as a nimblecas.matrix Matrix so it composes
// directly with the exact linear algebra (determinant, inverse, rank).
//
// Following the rest of the engine, arithmetic is exact and overflow-checked (Rule 32):
// every step flows through Rational's checked add/subtract/multiply/divide, so an int64
// numerator or denominator that would overflow surfaces as MathError::overflow rather
// than silently wrapping. Empty data, mismatched lengths, and too-few-points-for-a-
// sample-statistic surface as MathError::domain_error.
//
// Computation is a stable two-pass scheme: the mean(s) are formed first, then the
// (co)moment sum of exact deviations from those means. No floating point is ever used,
// so there is no catastrophic cancellation to guard against — the naive two-pass sum is
// already exact.

export module nimblecas.stats;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;

export namespace nimblecas {

// The arithmetic mean (1/n) * sum_i data_i. Empty data has no mean and fails with
// domain_error.
[[nodiscard]] auto mean(std::span<const Rational> data) -> Result<Rational>;

// The variance: (1/(n-1)) * sum_i (data_i - mean)^2 for the sample variance, or
// (1/n) * sum_i (data_i - mean)^2 for the population variance. The sample variance
// needs at least two points (n >= 2) since it divides by n - 1; the population
// variance needs at least one (n >= 1). A shortfall fails with domain_error.
[[nodiscard]] auto variance(std::span<const Rational> data, bool sample) -> Result<Rational>;

// The covariance (1/(n-1)) * sum_i (x_i - xbar)(y_i - ybar) for the sample covariance,
// or (1/n) * sum_i ... for the population covariance. x and y must have equal length,
// with the same n >= 2 (sample) / n >= 1 (population) constraint as variance; a length
// mismatch or a shortfall fails with domain_error.
[[nodiscard]] auto covariance(std::span<const Rational> x, std::span<const Rational> y,
                              bool sample) -> Result<Rational>;

// The symmetric d x d covariance matrix Sigma with Sigma_{jk} = covariance(variables[j],
// variables[k], sample). variables[j] is the sample vector of the j-th variable; every
// variable must share the common sample length n. An empty variable list, ragged
// variables (unequal lengths), or a sample length below the (co)variance constraint fails
// with domain_error. The diagonal Sigma_{jj} is the variance of variable j.
[[nodiscard]] auto covariance_matrix(const std::vector<std::span<const Rational>>& variables,
                                     bool sample) -> Result<Matrix>;

// The weighted mean (sum_i w_i x_i) / (sum_i w_i), exact. data and weights must share the
// same non-empty length; a length mismatch, empty input, or a zero total weight (sum_i w_i
// == 0, which would leave the mean undefined) fails with domain_error. Weights may be any
// rationals, including negatives, provided their total is non-zero.
[[nodiscard]] auto weighted_mean(std::span<const Rational> data,
                                 std::span<const Rational> weights) -> Result<Rational>;

// The k-th raw (about-zero) moment (1/n) * sum_i data_i^k, exact. k == 0 yields 1 (the
// count-normalised sum of ones). Empty data has no moment and fails with domain_error.
[[nodiscard]] auto raw_moment(std::span<const Rational> data, unsigned k) -> Result<Rational>;

// The k-th central moment (1/n) * sum_i (data_i - mean)^k, exact (population form, divisor
// n). m_0 == 1, m_1 == 0, and m_2 is the population variance. Empty data fails with
// domain_error.
[[nodiscard]] auto central_moment(std::span<const Rational> data, unsigned k)
    -> Result<Rational>;

// The exact squared skewness m_3^2 / m_2^3 (population moments), a RATIONAL. The textbook
// skewness m_3 / m_2^(3/2) is generally irrational (an odd root), so it is not returned;
// this exact square is, and the sign is recoverable exactly as sign(skewness) ==
// sign(central_moment(data, 3)). Requires m_2 != 0 (non-constant data); zero variance or
// empty data fails with domain_error.
[[nodiscard]] auto skewness_squared(std::span<const Rational> data) -> Result<Rational>;

// The exact excess kurtosis m_4 / m_2^2 - 3 (population moments), a RATIONAL (no root is
// involved, so unlike skewness this is returned directly). Requires m_2 != 0; zero
// variance or empty data fails with domain_error.
[[nodiscard]] auto excess_kurtosis(std::span<const Rational> data) -> Result<Rational>;

// The exact median: for odd n the middle order statistic, for even n the exact rational
// average of the two middle order statistics. Computed by sorting a copy of the data with
// an exact cross-multiplied rational comparison. Empty data fails with domain_error.
[[nodiscard]] auto median(std::span<const Rational> data) -> Result<Rational>;

// The exact type-7 (linear-interpolation) quantile at probability p in [0, 1]. With the
// data sorted ascending as x_0 <= ... <= x_{n-1}, let h = (n - 1) * p, lo = floor(h): the
// quantile is x_lo + (h - lo) * (x_{lo+1} - x_lo), exact over the rationals. p outside
// [0, 1], or empty data, fails with domain_error.
[[nodiscard]] auto quantile(std::span<const Rational> data, const Rational& p)
    -> Result<Rational>;

// The exact range max - min. Empty data fails with domain_error.
[[nodiscard]] auto range(std::span<const Rational> data) -> Result<Rational>;

// The exact interquartile range Q3 - Q1 == quantile(data, 3/4) - quantile(data, 1/4),
// using the type-7 quantile above. Empty data fails with domain_error.
[[nodiscard]] auto iqr(std::span<const Rational> data) -> Result<Rational>;

// The mode: the most frequently occurring value. Ties are broken toward the smallest
// value (documented, deterministic). Empty data fails with domain_error. See modes() for
// the full tied set.
[[nodiscard]] auto mode(std::span<const Rational> data) -> Result<Rational>;

// Every value attaining the maximum frequency, returned in ascending order (a single-
// element vector when the mode is unique). Empty data fails with domain_error.
[[nodiscard]] auto modes(std::span<const Rational> data) -> Result<std::vector<Rational>>;

// The exact squared Pearson correlation r^2 = cov(x, y)^2 / (var(x) * var(y)), a RATIONAL
// (the divisor n or n-1 cancels, so the flag is immaterial and none is taken). The
// correlation r itself is the square root of this and is generally irrational, so it is
// omitted; r^2 in [0, 1] is exact, equal to 1 for perfectly (anti-)correlated data. x and
// y must share a non-empty length; a mismatch, empty input, or a zero variance (r
// undefined) fails with domain_error.
[[nodiscard]] auto pearson_correlation_squared(std::span<const Rational> x,
                                               std::span<const Rational> y) -> Result<Rational>;

// The symmetric d x d matrix R^2 with R^2_{jk} = pearson_correlation_squared(variables[j],
// variables[k]); the diagonal is exactly 1. Same rational-square honesty as the scalar
// form (the signed r is omitted). An empty variable list, ragged variables, a sample
// length below the variance constraint, or any zero-variance variable fails with
// domain_error.
[[nodiscard]] auto correlation_squared_matrix(
    const std::vector<std::span<const Rational>>& variables) -> Result<Matrix>;

// The exact squared coefficient of variation var(data, sample) / mean(data)^2, a RATIONAL.
// The coefficient of variation itself (std / mean) is its square root and generally
// irrational, so it is omitted. Requires a non-zero mean; a zero mean (cv undefined) or a
// data set too small for the chosen variance fails with domain_error.
[[nodiscard]] auto coefficient_of_variation_squared(std::span<const Rational> data, bool sample)
    -> Result<Rational>;

}  // namespace nimblecas
