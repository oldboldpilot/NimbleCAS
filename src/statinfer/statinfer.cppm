// NimbleCAS exact inferential statistics & regression over the rationals (ROADMAP 7.7.5).
// @author Olumuyiwa Oluwasanmi
//
// Linear regression done *exactly*. Given a design matrix X (m observations x n features,
// the intercept being a leading column of ones) and a response y of length m, the
// ordinary-least-squares coefficient vector beta is the solution of the normal equations
//
//     (X^T X) beta = X^T y.
//
// Every entry of X and y is a Rational (a reduced int64 fraction), and the normal system
// is solved over the field Q by exact Gauss-Jordan elimination (nimblecas.matrix), so
// beta is the fraction it mathematically *is* — never a double that happens to be close.
// Ridge regression adds a rational penalty ((X^T X + lambda I) beta = X^T y), weighted
// least squares a diagonal weight matrix ((X^T W X) beta = X^T W y). The coefficient of
// determination R^2 = 1 - SS_res / SS_tot is likewise an exact rational.
//
// Honesty boundary (Rule 32; the convention shared with nimblecas.stats). Everything that
// is rational is returned exactly; nothing that would require an irrational is faked.
// A coefficient standard error is sqrt(diag(Cov(beta))), and a square root of a rational
// is in general irrational — so no standard errors, t-statistics, or p-values are offered.
// Instead coefficient_covariance returns the *exact rational* covariance matrix of beta,
// sigma^2 (X^T X)^{-1}, from which a caller may take square roots at whatever precision it
// chooses. A singular X^T X (rank-deficient design) surfaces as MathError::domain_error —
// an honest failure, never a bogus beta.
//
// Following the rest of the engine, arithmetic is exact and overflow-checked: any int64
// numerator or denominator that would overflow surfaces as MathError::overflow rather than
// silently wrapping. Dimension mismatches, a negative ridge penalty or weight, and a
// degenerate goodness-of-fit (constant response, SS_tot = 0) surface as domain_error.

export module nimblecas.statinfer;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;

export namespace nimblecas {

// Ordinary least squares. X is m x n (m observations in rows, n features in columns; the
// intercept, if wanted, is a leading all-ones column supplied by the caller). y is the
// length-m response. Returns the length-n coefficient vector beta solving the normal
// equations (X^T X) beta = X^T y exactly over Q. A response whose length does not match
// X.rows(), or a rank-deficient design (singular X^T X, which includes every m < n case),
// fails with domain_error.
[[nodiscard]] auto ols(const Matrix& X, std::span<const Rational> y)
    -> Result<std::vector<Rational>>;

// Ridge (Tikhonov) regression: solve (X^T X + lambda I) beta = X^T y for a rational
// penalty lambda >= 0. lambda = 0 reduces to ols. A negative lambda, or a length
// mismatch, fails with domain_error; the penalised system is singular only in degenerate
// cases (e.g. lambda = 0 with a rank-deficient X), which also surface as domain_error.
[[nodiscard]] auto ridge(const Matrix& X, std::span<const Rational> y, const Rational& lambda)
    -> Result<std::vector<Rational>>;

// Weighted least squares: solve (X^T W X) beta = X^T W y for the diagonal weight matrix
// W = diag(weights). weights has length m and every weight must be >= 0 (a zero weight
// drops that observation). A length mismatch, a negative weight, or a singular X^T W X
// fails with domain_error.
[[nodiscard]] auto weighted_ols(const Matrix& X, std::span<const Rational> y,
                                std::span<const Rational> weights)
    -> Result<std::vector<Rational>>;

// Fitted values yhat = X beta (length m). beta must have length X.cols(), else
// domain_error.
[[nodiscard]] auto predict(const Matrix& X, std::span<const Rational> beta)
    -> Result<std::vector<Rational>>;

// Coefficient of determination R^2 = 1 - SS_res / SS_tot, both exact rationals, where
// SS_res = sum_i (y_i - yhat_i)^2 with yhat = X beta, and SS_tot = sum_i (y_i - ybar)^2.
// A perfect fit gives R^2 = 1; a mean-only model gives R^2 = 0. A constant response
// (SS_tot = 0) leaves R^2 undefined and fails with domain_error, as does a length
// mismatch (y vs X.rows(), or beta vs X.cols()).
[[nodiscard]] auto r_squared(const Matrix& X, std::span<const Rational> y,
                             std::span<const Rational> beta) -> Result<Rational>;

// The exact rational covariance matrix of the OLS estimator, Cov(beta) = sigma^2 (X^T X)^{-1},
// with sigma^2 = SS_res / (m - n) the unbiased residual variance (n = X.cols()). This is
// the honest rational deliverable in place of standard errors: the standard error of beta_j
// is sqrt(Cov(beta)_{jj}), whose square root is omitted because it is in general irrational
// (see the module honesty boundary). Requires m > n (a positive residual degrees of freedom)
// and a nonsingular X^T X; otherwise domain_error. A length mismatch also fails domain_error.
[[nodiscard]] auto coefficient_covariance(const Matrix& X, std::span<const Rational> y)
    -> Result<Matrix>;

// Method of moments for a one-parameter family whose population mean is a linear-fractional
// (Mobius) function of the parameter theta:
//
//     E[X](theta) = (a*theta + b) / (c*theta + d).
//
// Given the sample mean mbar, this sets mbar = E[X](theta) and solves the resulting linear
// equation exactly: theta = (b - mbar*d) / (mbar*c - a). This modest supported form covers
// the common exact cases — Bernoulli/Poisson (a=1,b=0,c=0,d=1 => theta = mbar), Binomial(N,p)
// with known N (a=N,b=0,c=0,d=1 => p = mbar/N), Uniform(0,theta) (a=1/2,b=0,c=0,d=1 =>
// theta = 2*mbar), Exponential rate (a=0,b=1,c=1,d=0 => theta = 1/mbar). A general method-of-
// moments engine is out of scope. Fails with domain_error when mbar*c - a = 0 (no unique
// theta) or when the recovered theta makes the denominator c*theta + d vanish (E[X]
// undefined there).
[[nodiscard]] auto method_of_moments(const Rational& sample_mean, const Rational& a,
                                     const Rational& b, const Rational& c, const Rational& d)
    -> Result<Rational>;

}  // namespace nimblecas
