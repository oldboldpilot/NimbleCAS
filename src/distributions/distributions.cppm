// Probability distributions as values: densities, tails, quantiles, moments, variates and fits.
// @author Olumuyiwa Oluwasanmi
//
// nimblecas.probdist has the same families with symbolic parameters. Here the parameters are numbers,
// and the point is accuracy: both tails are computed on their own, never as 1 minus the other, and
// their logarithms stay right where the probabilities themselves underflow.

export module nimblecas.distributions;

import std;
import nimblecas.core;
import nimblecas.rng;

namespace nimblecas {
class Law;  // one family; defined in the partition :law
struct DistributionAccess;
}  // namespace nimblecas

export namespace nimblecas {

using RealFunction = std::function<double(double)>;

// The smallest closed interval that has probability 1. An empty end is unbounded.
struct DistributionSupport {
    std::optional<double> lower;
    std::optional<double> upper;
};

// Highest order of a moment that the functions below compute.
constexpr std::size_t kMaxMomentOrder = 60;

// A distribution of one real variable. Values are cheap to copy and immutable.
//
// Errors common to the members: domain_error for a NaN argument; overflow for a result beyond the
// range of double; not_converged when a series or a quadrature did not reach its accuracy.
class Distribution {
public:
    // The family with its parameters in the order of the factory, for example gamma(2, 0.5).
    [[nodiscard]] auto to_string() const -> std::string;
    // The parameters in the same order; empty for truncated, mixture, affine, order statistic,
    // empirical and finite distributions.
    [[nodiscard]] auto parameters() const -> std::vector<double>;
    [[nodiscard]] auto is_discrete() const -> bool;
    [[nodiscard]] auto support() const -> DistributionSupport;

    // The density, or the probability of the point x for a discrete distribution. 0 outside the
    // support; undefined_value where the density is infinite.
    [[nodiscard]] auto density(double x) const -> Result<double>;
    // Its natural logarithm; domain_error where the density is 0.
    [[nodiscard]] auto log_density(double x) const -> Result<double>;

    // P(X <= x) and P(X > x). x may be infinite.
    [[nodiscard]] auto cdf(double x) const -> Result<double>;
    [[nodiscard]] auto survival(double x) const -> Result<double>;
    // Their logarithms; domain_error where the probability is 0.
    [[nodiscard]] auto log_cdf(double x) const -> Result<double>;
    [[nodiscard]] auto log_survival(double x) const -> Result<double>;

    // The least x with P(X <= x) >= p. At p = 0 and p = 1 it is the end of the support, or
    // domain_error if that end is unbounded. For a discrete distribution a p that is within a
    // relative 1e-13 of a step of the CDF counts as that step, because the CDF is rounded too.
    [[nodiscard]] auto quantile(double p) const -> Result<double>;
    // The least x with P(X > x) <= q, accurate for tiny q, with the same conventions.
    [[nodiscard]] auto survival_quantile(double q) const -> Result<double>;
    [[nodiscard]] auto median() const -> Result<double>;

    // density / P(X > x) for a continuous distribution, P(X = x) / P(X >= x) for a discrete one.
    // domain_error where the denominator is 0.
    [[nodiscard]] auto hazard(double x) const -> Result<double>;

    // Moments. One that is infinite or does not exist is undefined_value. The error is relative to
    // the absolute moment E|X|^n, or E|X - mean|^n, so a moment that cancels to nearly 0 has few
    // correct digits. An order above kMaxMomentOrder is not_implemented.
    [[nodiscard]] auto mean() const -> Result<double>;
    [[nodiscard]] auto variance() const -> Result<double>;
    [[nodiscard]] auto standard_deviation() const -> Result<double>;
    [[nodiscard]] auto skewness() const -> Result<double>;         // undefined_value if the variance is 0
    [[nodiscard]] auto excess_kurtosis() const -> Result<double>;  // 0 for the normal distribution
    [[nodiscard]] auto kurtosis() const -> Result<double>;         // 3 for the normal distribution
    [[nodiscard]] auto raw_moment(std::size_t n) const -> Result<double>;
    [[nodiscard]] auto central_moment(std::size_t n) const -> Result<double>;

    // E[g(X)] by the double exponential rule in the two halves of the probability scale, or by
    // summation. Each half must converge, so E[X] of a Cauchy variable is refused. g should be smooth.
    // A g value that is not finite is domain_error.
    [[nodiscard]] auto expectation(const RealFunction& g) const -> Result<double>;

    // Where the density is largest, or infinite; the least such point of a discrete distribution
    // with two neighbouring ones. undefined_value if there is no single such point otherwise, and
    // not_implemented for mixtures, most order statistics and the noncentral t distribution, and for some
    // truncated distributions that do not contain the mode of the original.
    [[nodiscard]] auto mode() const -> Result<double>;
    // In nats: differential entropy, or Shannon entropy for a discrete distribution.
    [[nodiscard]] auto entropy() const -> Result<double>;

    // One variate, which advances the generator; and `count` of them from a seed. The same seed
    // gives the same variates.
    [[nodiscard]] auto sample(Rng& rng) const -> Result<double>;
    [[nodiscard]] auto samples(std::size_t count, std::uint64_t seed) const -> Result<std::vector<double>>;

    // The sum of log_density over the data; domain_error if a point has density 0 or there is none.
    [[nodiscard]] auto log_likelihood(std::span<const double> data) const -> Result<double>;

private:
    friend struct DistributionAccess;
    explicit Distribution(std::shared_ptr<const Law> law) : law_(std::move(law)) {}
    std::shared_ptr<const Law> law_;  // never empty
};

// --- Families ---------------------------------------------------------------------------------
//
// domain_error: a parameter that is not finite or is outside the stated range. Locations are any
// finite number, scales and rates are positive. not_implemented: a shape parameter outside
// [1e-3, 1e9], which is the range that was verified, or a narrower range given with the function.

[[nodiscard]] auto normal_distribution(double mean, double standard_deviation) -> Result<Distribution>;
// exp of a normal variable with this mean and standard deviation.
[[nodiscard]] auto lognormal_distribution(double log_mean, double log_deviation) -> Result<Distribution>;
[[nodiscard]] auto uniform_distribution(double lower, double upper) -> Result<Distribution>;  // lower < upper
[[nodiscard]] auto exponential_distribution(double rate) -> Result<Distribution>;
[[nodiscard]] auto gamma_distribution(double shape, double scale) -> Result<Distribution>;
// 1 / X for X gamma with this shape and scale 1 / `scale`.
[[nodiscard]] auto inverse_gamma_distribution(double shape, double scale) -> Result<Distribution>;
[[nodiscard]] auto beta_distribution(double a, double b) -> Result<Distribution>;
[[nodiscard]] auto chi_squared_distribution(double degrees) -> Result<Distribution>;
// Noncentrality in [0, 1e4]. A survival probability below exp(-4e8) is 0, also for its logarithm.
[[nodiscard]] auto noncentral_chi_squared_distribution(double degrees, double noncentrality) -> Result<Distribution>;
[[nodiscard]] auto chi_distribution(double degrees) -> Result<Distribution>;
[[nodiscard]] auto student_t_distribution(double degrees) -> Result<Distribution>;
// (Z + noncentrality) / sqrt(V / degrees). Degrees in [0.5, 1e6], |noncentrality| <= 100.
[[nodiscard]] auto noncentral_t_distribution(double degrees, double noncentrality) -> Result<Distribution>;
[[nodiscard]] auto f_distribution(double degrees1, double degrees2) -> Result<Distribution>;
[[nodiscard]] auto weibull_distribution(double shape, double scale) -> Result<Distribution>;
[[nodiscard]] auto gumbel_distribution(double location, double scale) -> Result<Distribution>;  // of maxima
[[nodiscard]] auto frechet_distribution(double shape, double scale, double location = 0.0) -> Result<Distribution>;
// CDF exp(-(1 + shape z)^(-1/shape)); the shape is any number in [-100, 100], and 0 is Gumbel. This
// is the sign of Coles; SciPy's shape is the negative.
[[nodiscard]] auto generalized_extreme_value_distribution(double location, double scale, double shape)
    -> Result<Distribution>;
// Survival (1 + shape z)^(-1/shape) for z >= 0; the shape is in [-100, 100], and 0 is exponential.
[[nodiscard]] auto generalized_pareto_distribution(double location, double scale, double shape)
    -> Result<Distribution>;
[[nodiscard]] auto pareto_distribution(double minimum, double shape) -> Result<Distribution>;  // minimum > 0
[[nodiscard]] auto cauchy_distribution(double location, double scale) -> Result<Distribution>;
[[nodiscard]] auto laplace_distribution(double location, double scale) -> Result<Distribution>;
[[nodiscard]] auto logistic_distribution(double location, double scale) -> Result<Distribution>;
[[nodiscard]] auto rayleigh_distribution(double scale) -> Result<Distribution>;
[[nodiscard]] auto maxwell_distribution(double scale) -> Result<Distribution>;
// The length of a plane normal vector whose mean has length `distance`, with deviation `scale` in
// each coordinate. distance / scale is at most 100.
[[nodiscard]] auto rice_distribution(double distance, double scale) -> Result<Distribution>;
[[nodiscard]] auto triangular_distribution(double lower, double peak, double upper)
    -> Result<Distribution>;  // lower <= peak <= upper, lower < upper
[[nodiscard]] auto arcsine_distribution(double lower, double upper) -> Result<Distribution>;  // lower < upper
// On [mean - pi, mean + pi]. Concentration in [0, 1e6]. Moments are those of the angle as a number.
[[nodiscard]] auto von_mises_distribution(double mean, double concentration) -> Result<Distribution>;
[[nodiscard]] auto kumaraswamy_distribution(double a, double b) -> Result<Distribution>;  // CDF 1 - (1 - x^a)^b
// shape / mean in [1e-3, 1e6].
[[nodiscard]] auto inverse_gaussian_distribution(double mean, double shape) -> Result<Distribution>;
[[nodiscard]] auto levy_distribution(double location, double scale) -> Result<Distribution>;

// Discrete families. Probabilities are in [0, 1] unless stated. Counts are at most 1e9.
[[nodiscard]] auto bernoulli_distribution(double p) -> Result<Distribution>;
[[nodiscard]] auto binomial_distribution(std::int64_t trials, double p) -> Result<Distribution>;  // trials >= 0
[[nodiscard]] auto poisson_distribution(double mean) -> Result<Distribution>;                     // mean in (0, 1e9]
// The number of trials up to the first success: 1, 2, ... p in (0, 1]; not_implemented below 1e-9.
[[nodiscard]] auto geometric_distribution(double p) -> Result<Distribution>;
// The number of failures before success number `successes`, which may be fractional. p in (0, 1);
// not_implemented below 1e-9.
[[nodiscard]] auto negative_binomial_distribution(double successes, double p) -> Result<Distribution>;
// The number of marked items among `draws` drawn without replacement. At most 1e6 items.
[[nodiscard]] auto hypergeometric_distribution(std::int64_t items, std::int64_t marked, std::int64_t draws)
    -> Result<Distribution>;
[[nodiscard]] auto discrete_uniform_distribution(std::int64_t lower, std::int64_t upper)
    -> Result<Distribution>;  // lower <= upper, both at most 1e9 in magnitude
// P(k) = -p^k / (k log(1 - p)), k = 1, 2, ... p in (0, 1); not_implemented for p outside [1e-9, 1 - 1e-9].
[[nodiscard]] auto logarithmic_distribution(double p) -> Result<Distribution>;
// P(k) = k^-s / zeta(s), k = 1, 2, ... s > 1; not_implemented for s outside [1.001, 1000].
[[nodiscard]] auto zeta_distribution(double s) -> Result<Distribution>;
// Binomial with a beta(a, b) success probability. At most 1e5 trials.
[[nodiscard]] auto beta_binomial_distribution(std::int64_t trials, double a, double b) -> Result<Distribution>;
// The difference of two independent Poisson variables with these means, each in (0, 5000].
[[nodiscard]] auto skellam_distribution(double mean1, double mean2) -> Result<Distribution>;

// --- Derived distributions --------------------------------------------------------------------

// X given lower <= X <= upper; the limits may be infinite. domain_error if lower > upper, or if the
// interval has no probability that a double can hold the logarithm of.
[[nodiscard]] auto truncated_distribution(const Distribution& x, double lower, double upper) -> Result<Distribution>;
// Component i with probability weights[i] / sum. domain_error for no components, sizes that differ,
// a weight that is negative or not finite, weights that are all 0, or both continuous and discrete parts.
[[nodiscard]] auto mixture_distribution(std::span<const double> weights, std::span<const Distribution> components)
    -> Result<Distribution>;
// a X + b. domain_error for a = 0. An order statistic of a mixture of discrete distributions that are
// not on the integers is not_implemented.
[[nodiscard]] auto affine_distribution(const Distribution& x, double a, double b) -> Result<Distribution>;
// The k-th smallest of n independent copies, 1 <= k <= n <= 1e9.
[[nodiscard]] auto order_statistic_distribution(const Distribution& x, std::int64_t k, std::int64_t n)
    -> Result<Distribution>;
// Each observation with probability 1 / n. domain_error for no data or a value that is not finite.
[[nodiscard]] auto empirical_distribution(std::span<const double> data) -> Result<Distribution>;
// values[i] with probability weights[i] / sum; repeated values are added up.
[[nodiscard]] auto finite_distribution(std::span<const double> values, std::span<const double> weights)
    -> Result<Distribution>;

// --- Maximum likelihood -----------------------------------------------------------------------

enum class FitFamily {
    normal, lognormal, uniform, exponential, laplace, gamma, beta, weibull, pareto, rayleigh,
    inverse_gaussian, gumbel, bernoulli, poisson, geometric
};
// The member of the family with the greatest likelihood for independent data. domain_error for no
// data, a value outside the support of every member, or data for which the likelihood has no maximum
// (all values equal, for a family with a scale and a shape or location). For laplace the location is the lower median.
[[nodiscard]] auto fit_distribution(FitFamily family, std::span<const double> data) -> Result<Distribution>;

// --- Several variables ------------------------------------------------------------------------

class MultivariateNormal {
public:
    // domain_error unless the covariance is square of the size of the mean, symmetric and
    // numerically positive definite, and everything is finite.
    [[nodiscard]] static auto make(std::vector<double> mean, std::vector<std::vector<double>> covariance)
        -> Result<MultivariateNormal>;
    [[nodiscard]] auto mean() const -> std::vector<double>;
    [[nodiscard]] auto covariance() const -> std::vector<std::vector<double>>;
    // domain_error for a point of another dimension or that is not finite.
    [[nodiscard]] auto density(std::span<const double> x) const -> Result<double>;
    [[nodiscard]] auto log_density(std::span<const double> x) const -> Result<double>;
    // (x - mean)' covariance^-1 (x - mean).
    [[nodiscard]] auto mahalanobis_squared(std::span<const double> x) const -> Result<double>;
    [[nodiscard]] auto entropy() const -> double;
    // The distribution of coordinate i; domain_error if there is none.
    [[nodiscard]] auto marginal(std::size_t i) const -> Result<Distribution>;
    // P(lower <= X <= upper) in 1 or 2 dimensions, with relative accuracy also far from the mean.
    // Limits may be infinite. not_implemented for a higher dimension.
    [[nodiscard]] auto box_probability(std::span<const double> lower, std::span<const double> upper) const
        -> Result<double>;
    [[nodiscard]] auto sample(Rng& rng) const -> std::vector<double>;

private:
    MultivariateNormal() = default;
    std::vector<double> mean_;
    std::vector<std::vector<double>> covariance_;
    std::vector<std::vector<double>> root_;  // lower triangle of the Cholesky factor, row by row
    double log_determinant_{};
};

class DirichletDistribution {
public:
    // At least 2 concentrations, each in the range of a shape parameter above.
    [[nodiscard]] static auto make(std::vector<double> concentration) -> Result<DirichletDistribution>;
    [[nodiscard]] auto concentration() const -> std::vector<double>;
    // The density with respect to the first n - 1 coordinates. x must have n coordinates that add to
    // 1 within 1e-12 (domain_error otherwise). 0 for a negative coordinate or on a face where it
    // vanishes; undefined_value where it is infinite. log_density is domain_error where it is 0.
    [[nodiscard]] auto density(std::span<const double> x) const -> Result<double>;
    [[nodiscard]] auto log_density(std::span<const double> x) const -> Result<double>;
    [[nodiscard]] auto mean() const -> std::vector<double>;
    [[nodiscard]] auto covariance() const -> std::vector<std::vector<double>>;
    [[nodiscard]] auto entropy() const -> Result<double>;
    [[nodiscard]] auto marginal(std::size_t i) const -> Result<Distribution>;
    [[nodiscard]] auto sample(Rng& rng) const -> std::vector<double>;

private:
    DirichletDistribution() = default;
    std::vector<double> concentration_;
    double total_{};
    double log_constant_{};
};

class MultinomialDistribution {
public:
    // trials in [0, 1e9]; at least one probability, each in [0, 1], with a sum of 1 within 1e-12.
    [[nodiscard]] static auto make(std::int64_t trials, std::vector<double> probabilities)
        -> Result<MultinomialDistribution>;
    [[nodiscard]] auto trials() const -> std::int64_t;
    [[nodiscard]] auto probabilities() const -> std::vector<double>;
    // P(counts); 0 unless they are not negative and add to the trials. domain_error for another size.
    [[nodiscard]] auto mass(std::span<const std::int64_t> counts) const -> Result<double>;
    [[nodiscard]] auto log_mass(std::span<const std::int64_t> counts) const -> Result<double>;
    [[nodiscard]] auto mean() const -> std::vector<double>;
    [[nodiscard]] auto covariance() const -> std::vector<std::vector<double>>;
    [[nodiscard]] auto marginal(std::size_t i) const -> Result<Distribution>;
    [[nodiscard]] auto sample(Rng& rng) const -> Result<std::vector<std::int64_t>>;

private:
    MultinomialDistribution() = default;
    std::int64_t trials_{};
    std::vector<double> probabilities_;
};

}  // namespace nimblecas

namespace nimblecas {
// How the implementation units reach the law of a distribution.
struct DistributionAccess {
    [[nodiscard]] static auto make(std::shared_ptr<const Law> law) -> Distribution;
    [[nodiscard]] static auto law(const Distribution& d) -> std::shared_ptr<const Law>;
};
}  // namespace nimblecas
