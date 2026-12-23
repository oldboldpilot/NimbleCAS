// NimbleCAS survival analysis: product-limit estimators, the log-rank test, Cox proportional
// hazards and parametric fits for right censored data.
// @author Olumuyiwa Oluwasanmi
//
// IEEE double arithmetic. times are finite and not negative (positive for parametric fits);
// events[i] is 1 for an observed event and 0 for right censoring at times[i]. A function
// returns a finite result or a MathError:
//   domain_error     lengths that differ, bad times or indicators, a bad option
//   undefined_value  no events, or an estimate that does not exist (a monotone likelihood,
//                    collinear covariates)
//   not_converged    an iteration ran out
//   overflow         a finite input without a finite result

export module nimblecas.survival;

import std;
import nimblecas.core;
import nimblecas.statbase;

export namespace nimblecas {

struct SurvivalStep {
    double time{};  // a distinct event time
    std::size_t at_risk{};
    std::size_t events{};
    double estimate{};  // S(t) or H(t) from this time on
    double variance{};  // Greenwood's, or sum d/n^2
    double lower{};     // pointwise interval: log-log for S, log for H
    double upper{};
};
struct SurvivalCurve {
    std::vector<SurvivalStep> steps;
    std::optional<double> median;  // first time with S <= 1/2
};
[[nodiscard]] auto kaplan_meier(std::span<const double> times, std::span<const int> events,
                                double confidence = 0.95) -> Result<SurvivalCurve>;
// The cumulative hazard; median is left empty.
[[nodiscard]] auto nelson_aalen(std::span<const double> times, std::span<const int> events,
                                double confidence = 0.95) -> Result<SurvivalCurve>;

struct LogRankResult {
    double chi_square{};
    double df{};
    double p_value{};
    std::vector<double> observed;  // events per group
    std::vector<double> expected;
};
// groups[i] in 0..k-1, every group present, k >= 2.
[[nodiscard]] auto log_rank(std::span<const double> times, std::span<const int> events,
                            std::span<const std::size_t> groups) -> Result<LogRankResult>;

enum class CoxTies { breslow, efron };
struct CoxFit {
    std::vector<double> coefficients;
    std::vector<double> standard_errors;
    std::vector<double> p_values;  // Wald
    double log_likelihood{};
    double null_log_likelihood{};
    double likelihood_ratio{};  // chi square with one degree per covariate
    int iterations{};
    std::vector<double> event_times;
    std::vector<double> baseline_hazard;  // cumulative, at covariates zero
};
// Partial likelihood by Newton-Raphson. covariates has one row per subject.
[[nodiscard]] auto fit_cox(std::span<const double> times, std::span<const int> events,
                           const RealMatrix& covariates, CoxTies ties = CoxTies::efron)
    -> Result<CoxFit>;
[[nodiscard]] auto cox_log_likelihood(std::span<const double> times, std::span<const int> events,
                                      const RealMatrix& covariates,
                                      std::span<const double> coefficients,
                                      CoxTies ties = CoxTies::efron) -> Result<double>;

struct ExponentialSurvivalFit {
    double rate{};
    double standard_error{};
    double log_likelihood{};
};
[[nodiscard]] auto fit_exponential_survival(std::span<const double> times,
                                            std::span<const int> events)
    -> Result<ExponentialSurvivalFit>;

// S(t) = exp(-(t / scale)^shape).
struct WeibullFit {
    double shape{};
    double scale{};
    double shape_error{};
    double scale_error{};
    double log_likelihood{};
};
[[nodiscard]] auto fit_weibull(std::span<const double> times, std::span<const int> events)
    -> Result<WeibullFit>;

}  // namespace nimblecas
