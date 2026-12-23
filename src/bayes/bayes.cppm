// NimbleCAS conjugate Bayesian analysis: posteriors, predictive distributions, marginal
// likelihoods and credible intervals.
// @author Olumuyiwa Oluwasanmi
//
// IEEE double arithmetic. A function returns a finite result or a MathError:
//   domain_error     a parameter that is not positive, bad counts or data
//   undefined_value  a moment or density that does not exist for these parameters
//   overflow         a finite input without a finite result
//
// Gamma distributions are parameterized by shape and rate.

export module nimblecas.bayes;

import std;
import nimblecas.core;

export namespace nimblecas {

struct CredibleInterval {
    double lower{};
    double upper{};
};

// --- Distributions of the parameters ------------------------------------------------

struct BetaDistribution {
    double a{1.0};
    double b{1.0};
};
struct GammaDistribution {
    double shape{1.0};
    double rate{1.0};
};
struct NormalDistribution {
    double mean{};
    double variance{1.0};
};
// sigma^2 ~ inverse gamma(shape, scale), mu | sigma^2 ~ N(mean, sigma^2 / kappa).
struct NormalInverseGamma {
    double mean{};
    double kappa{1.0};
    double shape{1.0};
    double scale{1.0};
};
struct StudentDistribution {
    double df{1.0};
    double location{};
    double scale{1.0};
};

// --- Posteriors -------------------------------------------------------------------

[[nodiscard]] auto beta_binomial_posterior(const BetaDistribution& prior, std::int64_t successes,
                                           std::int64_t trials) -> Result<BetaDistribution>;
[[nodiscard]] auto gamma_poisson_posterior(const GammaDistribution& prior,
                                           std::span<const std::int64_t> counts)
    -> Result<GammaDistribution>;
// Exponential observations with an unknown rate.
[[nodiscard]] auto gamma_exponential_posterior(const GammaDistribution& prior,
                                               std::span<const double> data)
    -> Result<GammaDistribution>;
// The mean of normal observations with known variance.
[[nodiscard]] auto normal_mean_posterior(const NormalDistribution& prior, double variance,
                                         std::span<const double> data)
    -> Result<NormalDistribution>;
[[nodiscard]] auto normal_inverse_gamma_posterior(const NormalInverseGamma& prior,
                                                  std::span<const double> data)
    -> Result<NormalInverseGamma>;
[[nodiscard]] auto dirichlet_multinomial_posterior(std::span<const double> prior,
                                                   std::span<const std::int64_t> counts)
    -> Result<std::vector<double>>;

// --- Marginal likelihoods (natural log) -------------------------------------------

// Of the number of successes, binomial coefficient included.
[[nodiscard]] auto beta_binomial_log_marginal(const BetaDistribution& prior,
                                              std::int64_t successes, std::int64_t trials)
    -> Result<double>;
[[nodiscard]] auto gamma_poisson_log_marginal(const GammaDistribution& prior,
                                              std::span<const std::int64_t> counts)
    -> Result<double>;
[[nodiscard]] auto gamma_exponential_log_marginal(const GammaDistribution& prior,
                                                  std::span<const double> data)
    -> Result<double>;
[[nodiscard]] auto normal_mean_log_marginal(const NormalDistribution& prior, double variance,
                                            std::span<const double> data) -> Result<double>;
[[nodiscard]] auto normal_inverse_gamma_log_marginal(const NormalInverseGamma& prior,
                                                     std::span<const double> data)
    -> Result<double>;
// Of the counts, multinomial coefficient included.
[[nodiscard]] auto dirichlet_multinomial_log_marginal(std::span<const double> prior,
                                                      std::span<const std::int64_t> counts)
    -> Result<double>;

// --- Predictive distributions -----------------------------------------------------

// Probabilities of 0..trials successes in `trials` further trials.
[[nodiscard]] auto beta_binomial_predictive(const BetaDistribution& posterior,
                                            std::int64_t trials) -> Result<std::vector<double>>;
// Negative binomial probability of the next count.
[[nodiscard]] auto gamma_poisson_predictive(const GammaDistribution& posterior,
                                            std::int64_t count) -> Result<double>;
// Lomax density of the next observation at x >= 0.
[[nodiscard]] auto gamma_exponential_predictive(const GammaDistribution& posterior, double x)
    -> Result<double>;
[[nodiscard]] auto normal_mean_predictive(const NormalDistribution& posterior, double variance)
    -> Result<NormalDistribution>;
[[nodiscard]] auto normal_inverse_gamma_predictive(const NormalInverseGamma& posterior)
    -> Result<StudentDistribution>;
// The marginal posterior of the mean.
[[nodiscard]] auto normal_inverse_gamma_mean(const NormalInverseGamma& posterior)
    -> Result<StudentDistribution>;

// --- Equal tailed credible intervals ------------------------------------------------

[[nodiscard]] auto beta_credible_interval(const BetaDistribution& d, double level)
    -> Result<CredibleInterval>;
[[nodiscard]] auto gamma_credible_interval(const GammaDistribution& d, double level)
    -> Result<CredibleInterval>;
[[nodiscard]] auto normal_credible_interval(const NormalDistribution& d, double level)
    -> Result<CredibleInterval>;
[[nodiscard]] auto student_credible_interval(const StudentDistribution& d, double level)
    -> Result<CredibleInterval>;

}  // namespace nimblecas
