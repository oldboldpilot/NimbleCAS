// NimbleCAS Sequential Monte Carlo / stochastic-process simulation (ROADMAP 7.8).
// @author Olumuyiwa Oluwasanmi
//
// Deep stochastic-process simulation built on the parallelisable, counter-based RNG
// substrate (nimblecas.rng), extending the sampling/MCMC primitives with particle
// filtering (Sequential Importance Resampling) and variance-reduced Monte Carlo
// integration.
//
// NUMERICAL / STATISTICAL NATURE — READ FIRST. Unlike the exact-over-Q engines in this
// repo, everything here operates on IEEE-754 `double` and every public result is a
// STATISTICAL ESTIMATE carrying Monte Carlo variance. These are NOT exact values: an
// estimate is a random quantity whose realised number depends on the seed, and its
// std_error field quantifies the sampling noise around the true integral / filtered mean.
// The honesty contract is therefore two-fold:
//   (a) DETERMINISM & REPRODUCIBILITY. Given a seed, the returned numbers are fixed and
//       bit-reproducible. Every random draw is a pure function of (seed, step, particle)
//       obtained from the STATELESS counter core counter_u64/Rng::split — there is no
//       shared mutable RNG state across particles, so the results are independent of the
//       thread count or how any parallel executor partitions the particle set. A parallel
//       run reproduces the serial numbers exactly.
//   (b) DOCUMENTED STATISTICAL PROPERTIES, NOT EXACTNESS. Each estimator's bias and
//       consistency are stated plainly below. The plain/antithetic/stratified integral
//       estimators are unbiased; the control-variate and particle-filter estimators are
//       consistent (asymptotically unbiased) but carry an O(1/N) finite-sample bias from
//       estimating the control coefficient / from resampling. We never claim an exact
//       result.
//
// All failure travels the railway (Result<T> / MathError), never an exception:
//   * domain_error  — structural misuse: empty inputs, zero particle/sample counts,
//                     non-normalizable (all-zero or negative) weight vectors, b < a.
//   * undefined_value — a non-finite number entered the computation: NaN/Inf weights or
//                     NaN/+Inf log-weights that cannot be normalised on the railway.
// (MathError has no dedicated `numeric_error`; non-finite numeric failure maps to
// undefined_value, structural failure to domain_error.)

export module nimblecas.smc;

import std;
import nimblecas.core;
import nimblecas.rng;

// A NESTED namespace deliberately isolates the generic names used here (resample,
// Particle-style weight vectors, Estimate) from the flat nimblecas:: surface.
export namespace nimblecas::smc {

// ---------------------------------------------------------------------------
// Resampling schemes.
//
// Each takes a NORMALIZED weight vector (non-negative, summing to ~1; the routines
// re-normalise internally for robustness) and a seed, and returns exactly N parent
// indices in [0, N) — the particle count is preserved. All draws come from the
// counter-based RNG, so the returned index vector is deterministic given the seed and is
// independent of any partitioning of the work.
//
// Guards (all schemes): empty weights => domain_error; any weight NaN/Inf =>
// undefined_value; any weight < 0 or total <= 0 (non-normalizable) => domain_error.
// ---------------------------------------------------------------------------

// Multinomial: N independent inverse-CDF draws u_i = uniform_unit(counter_u64(key, i)).
// Unbiased (E[#copies of i] = N w_i) but highest variance of the four schemes.
[[nodiscard]] auto multinomial_resample(std::span<const double> weights, std::uint64_t seed)
    -> Result<std::vector<std::size_t>>;

// Systematic (low-variance): a SINGLE uniform u0 in [0, 1/N) placed at u0 + k/N for
// k in [0, N). Deterministic given that one uniform; minimal Monte Carlo variance but the
// draws are correlated. Unbiased in expectation.
[[nodiscard]] auto systematic_resample(std::span<const double> weights, std::uint64_t seed)
    -> Result<std::vector<std::size_t>>;

// Stratified (low-variance): one uniform per stratum, position (k + U_k)/N with
// U_k = uniform_unit(counter_u64(key, k)). Unbiased; variance between multinomial and
// systematic, but each stratum is sampled exactly once so no region is starved.
[[nodiscard]] auto stratified_resample(std::span<const double> weights, std::uint64_t seed)
    -> Result<std::vector<std::size_t>>;

// Residual: deterministically copy floor(N w_i) times, then fill the R remaining slots by
// multinomial resampling on the normalised fractional residuals. Lowers variance versus
// pure multinomial by removing the integer part of the allocation from the random draw.
[[nodiscard]] auto residual_resample(std::span<const double> weights, std::uint64_t seed)
    -> Result<std::vector<std::size_t>>;

// Kish effective sample size: (sum w)^2 / sum w^2. For a normalized weight vector this is
// 1 / sum w_i^2 and lies in [1, N] — N for uniform weights (no degeneracy), 1 for a
// one-hot vector (total collapse). A diagnostic of weight degeneracy, not an exact count.
// Empty => domain_error; NaN/Inf or negative weight => undefined_value/domain_error;
// sum of squares 0 (all-zero) => domain_error.
[[nodiscard]] auto effective_sample_size(std::span<const double> weights) -> Result<double>;

// ---------------------------------------------------------------------------
// Bootstrap particle filter (Sequential Importance Resampling).
// ---------------------------------------------------------------------------

// Which resampling scheme the filter uses when it decides to resample.
enum class ResampleScheme : std::uint8_t { multinomial, systematic, stratified, residual };

// General model callbacks. State and observation are scalar `double` (the filter tracks a
// 1-D marginal so that "filtered mean" is well defined); the DYNAMICS are fully general
// through these callbacks, each fed its own independent, deterministically-derived Rng.
using StateSampler     = std::function<double(Rng&)>;          // draw x_0
using TransitionSampler = std::function<double(double, Rng&)>; // propagate(x_{t-1}, rng)->x_t
using LogWeight        = std::function<double(double, double)>; // log-likelihood(x_t, y_t)

// Output of a filter run. filtered_means[t] estimates E[x_t | y_{1:t}], one per
// observation; effective_sample_sizes[t] is the post-weighting ESS diagnostic;
// log_marginal_likelihood is the running estimate of log p(y_{1:T}).
struct BootstrapFilterResult {
    std::vector<double> filtered_means;
    std::vector<double> effective_sample_sizes;
    double log_marginal_likelihood;
};

// Run a bootstrap particle filter over `observations` with `particles` particles.
//
// At each step the particles are propagated through `propagate`, weighted by
// exp(log_weight(x, y)) (carrying the previous normalized weights so ADAPTIVE resampling
// is exact), the filtered mean and ESS are recorded, the log-marginal increment
// log sum_j W_j^prev exp(loglik_j) is accumulated, and the particles are resampled with
// `scheme` ONLY when ESS < ess_threshold * particles (adaptive resampling; pass a
// threshold >= 1 to resample every step, <= 0 to never resample). Weights are reset to
// uniform after a resample.
//
// STATISTICAL PROPERTY: the estimator of the marginal likelihood is unbiased and the
// filtered means are consistent (converge to the true posterior means as particles->inf);
// for finite N they carry Monte Carlo variance and a small resampling bias — NOT exact.
//
// DETERMINISM: particle j at step t draws from Rng streams derived purely from
// (seed, t, j) via Rng::split, so the whole run is reproducible and thread-count/partition
// independent.
//
// Guards: particles == 0 or observations empty => domain_error; a NaN/+Inf log-weight, or
// a step where every weight underflows to zero (non-normalizable) => undefined_value /
// domain_error; a resample failure is propagated.
[[nodiscard]] auto bootstrap_particle_filter(
    const StateSampler& initial_sampler, const TransitionSampler& propagate,
    const LogWeight& log_weight, std::span<const double> observations,
    std::uint64_t particles, std::uint64_t seed, double ess_threshold = 0.5,
    ResampleScheme scheme = ResampleScheme::systematic) -> Result<BootstrapFilterResult>;

// ---------------------------------------------------------------------------
// Variance-reduced Monte Carlo integration of a scalar f over [a, b].
//
// Each estimator returns the point estimate of ∫_a^b f(x) dx AND an empirical standard
// error (the estimated standard deviation of that point estimate). The std_error is the
// honest advertisement of remaining Monte Carlo noise: it is NOT a claim of exactness.
// ---------------------------------------------------------------------------

// An integral estimate together with its empirical standard error.
struct Estimate {
    double value;      // point estimate of ∫_a^b f
    double std_error;  // estimated standard deviation of `value` (>= 0; may be 0/NaN if
                       // fewer than 2 independent replicates are available)
};

// Plain Monte Carlo: (b - a) * mean f(U_i), U_i ~ Uniform[a, b]. Unbiased. Provided as the
// baseline against which the variance-reduced estimators below are compared at equal
// sample count. Guards: b < a or samples == 0 => domain_error.
[[nodiscard]] auto plain_estimate(const std::function<double(double)>& f, double a, double b,
                                  std::uint64_t samples, std::uint64_t seed) -> Result<Estimate>;

// Antithetic variates: for each of `pairs` draws U, average f at U and at its reflection
// 1 - U. Uses 2 * pairs function evaluations. Unbiased; for a MONOTONE integrand the pair
// is negatively correlated, so the variance (and std_error) is strictly below plain Monte
// Carlo at the same 2*pairs sample count. Guards: b < a or pairs == 0 => domain_error.
[[nodiscard]] auto antithetic_estimate(const std::function<double(double)>& f, double a, double b,
                                       std::uint64_t pairs, std::uint64_t seed)
    -> Result<Estimate>;

// Control variates: reduce variance using a `control` whose mean over Uniform[a, b] is the
// KNOWN value `control_mean` (i.e. (1/(b-a)) ∫_a^b control). The optimal coefficient
// c* = Cov(f, control)/Var(control) is ESTIMATED from the same samples, which introduces
// an O(1/samples) finite-sample bias — the estimator is CONSISTENT (asymptotically
// unbiased), not exact. When f and control are correlated the std_error falls below plain
// Monte Carlo. Guards: b < a or samples == 0 => domain_error (samples < 2 yields a valid
// value but a NaN std_error, since variance needs >= 2 points).
[[nodiscard]] auto control_variate_estimate(const std::function<double(double)>& f,
                                            const std::function<double(double)>& control,
                                            double control_mean, double a, double b,
                                            std::uint64_t samples, std::uint64_t seed)
    -> Result<Estimate>;

// Stratified sampling: partition [a, b] into `strata` equal strata and draw `per_stratum`
// uniforms within each. Unbiased; the std_error is built from the WITHIN-stratum variances
// only, so it is <= plain Monte Carlo at the same strata*per_stratum sample count (the
// between-stratum variance is removed by construction). Guards: b < a, strata == 0, or
// per_stratum == 0 => domain_error.
[[nodiscard]] auto stratified_estimate(const std::function<double(double)>& f, double a, double b,
                                       std::uint64_t strata, std::uint64_t per_stratum,
                                       std::uint64_t seed) -> Result<Estimate>;

}  // namespace nimblecas::smc
