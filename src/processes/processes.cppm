// Stochastic processes: their exact laws, the quantities derived from them, and simulated paths.
// @author Olumuyiwa Oluwasanmi
//
// nimblecas.stochastic has exact rational Markov chains and nimblecas.sde has schemes for general
// stochastic differential equations. Here are the processes whose laws are known in closed form or
// by a convergent series, in double precision. A path is drawn from the exact law at the requested
// times, so it has no discretisation error.
//
// Errors common to all: domain_error for a NaN or infinite argument, a negative time or a parameter
// outside its stated range; overflow for a result beyond the range of double; undefined_value for a
// mean that is infinite; not_converged when a series or a quadrature did not reach its accuracy;
// not_implemented where the stated limits of a method are exceeded.

export module nimblecas.processes;

import std;
export import nimblecas.distributions;
export import nimblecas.rng;
import nimblecas.core;

export namespace nimblecas {

// --- Counting processes ----------------------------------------------------------------------

// Events at a constant rate > 0.
class PoissonProcess {
public:
    [[nodiscard]] static auto make(double rate) -> Result<PoissonProcess>;
    [[nodiscard]] auto rate() const -> double { return rate_; }
    // The number of events up to time t > 0, and the time of event number n >= 1.
    [[nodiscard]] auto count(double t) const -> Result<Distribution>;
    [[nodiscard]] auto arrival(std::int64_t n) const -> Result<Distribution>;
    // The number of events up to s, given n events up to t; 0 < s < t.
    [[nodiscard]] auto count_given(double s, double t, std::int64_t n) const -> Result<Distribution>;
    // Every event kept with probability p in (0, 1], and the union with an independent process.
    [[nodiscard]] auto thinned(double p) const -> Result<PoissonProcess>;
    [[nodiscard]] auto merged(const PoissonProcess& other) const -> Result<PoissonProcess>;
    // The event times up to the horizon. not_implemented if more than 1e8 are expected.
    [[nodiscard]] auto arrivals(double horizon, Rng& rng) const -> Result<std::vector<double>>;

private:
    explicit PoissonProcess(double rate) : rate_(rate) {}
    double rate_;
};

// Events at a rate that depends on time and is at least 0. A rate that is negative or not finite
// where it is needed is domain_error.
class InhomogeneousPoisson {
public:
    // `breakpoints` are the times at which the rate is not smooth.
    [[nodiscard]] static auto make(RealFunction rate, std::vector<double> breakpoints = {}) -> Result<InhomogeneousPoisson>;
    // The expected number of events in [from, to], and its distribution (domain_error if it is 0).
    [[nodiscard]] auto mean_count(double from, double to) const -> Result<double>;
    [[nodiscard]] auto count(double from, double to) const -> Result<Distribution>;
    // P(event number n >= 1 comes by time t).
    [[nodiscard]] auto arrival_cdf(std::int64_t n, double t) const -> Result<double>;
    // Event times up to the horizon, by thinning a process of rate `bound`. domain_error if the rate
    // is found above the bound.
    [[nodiscard]] auto arrivals(double horizon, double bound, Rng& rng) const -> Result<std::vector<double>>;

private:
    InhomogeneousPoisson(RealFunction rate, std::vector<double> breakpoints)
        : rate_(std::move(rate)), breakpoints_(std::move(breakpoints)) {}
    RealFunction rate_;
    std::vector<double> breakpoints_;
};

// The sum of independent jumps, one for each event of a Poisson process.
class CompoundPoisson {
public:
    [[nodiscard]] static auto make(double rate, Distribution jump) -> Result<CompoundPoisson>;
    [[nodiscard]] auto mean(double t) const -> Result<double>;
    [[nodiscard]] auto variance(double t) const -> Result<double>;
    // P(S_t <= x). not_implemented unless sums of jumps stay in a family (see closed_combination of
    // nimblecas.random_variables), or for more than 1e4 expected jumps.
    [[nodiscard]] auto cdf(double t, double x) const -> Result<double>;
    // P(S_t = k) for k = 0 .. count - 1 by Panjer's recursion, for jumps on the integers >= 0
    // (domain_error otherwise). not_implemented for more than 700 expected jumps or count > 20000.
    [[nodiscard]] auto masses(double t, std::size_t count) const -> Result<std::vector<double>>;
    // The values at increasing times, starting from 0 at time 0.
    [[nodiscard]] auto path(std::span<const double> times, Rng& rng) const -> Result<std::vector<double>>;

private:
    CompoundPoisson(double rate, Distribution jump) : rate_(rate), jump_(std::move(jump)) {}
    double rate_;
    Distribution jump_;
};

// The expected number of renewals in (0, t], without one at time 0, for independent positive waiting
// times. Exact up to rounding for exponential, gamma and chi-squared waits and for waits on the
// positive integers. Other continuous waits solve the renewal equation with extrapolation, to a
// relative accuracy of about 1e-6 or not_converged. domain_error for a wait that can be negative or 0.
[[nodiscard]] auto renewal_function(const Distribution& wait, double t) -> Result<double>;
// t / m + (s^2 / m^2 - 1) / 2, to which it tends for a continuous wait of mean m and deviation s.
[[nodiscard]] auto renewal_asymptote(const Distribution& wait, double t) -> Result<double>;

// A birth-death chain in continuous time on 0 .. n. State i moves up at rate births[i] and state
// i + 1 moves down at rate deaths[i]. Rates are positive.
class BirthDeathChain {
public:
    // At most 10000 states.
    [[nodiscard]] static auto make(std::vector<double> births, std::vector<double> deaths) -> Result<BirthDeathChain>;
    [[nodiscard]] auto size() const -> std::size_t { return births_.size() + 1; }
    // The probabilities of all the states at time t from `start`, by uniformization: a sum of positive
    // terms. not_implemented if (states) (greatest rate) t is above 1e8.
    [[nodiscard]] auto transient(std::size_t start, double t) const -> Result<std::vector<double>>;
    [[nodiscard]] auto stationary() const -> std::vector<double>;
    [[nodiscard]] auto mean_hitting_time(std::size_t from, std::size_t to) const -> Result<double>;
    // P(top is reached before bottom); bottom <= start <= top and bottom < top.
    [[nodiscard]] auto up_probability(std::size_t bottom, std::size_t start, std::size_t top) const -> Result<double>;

private:
    BirthDeathChain(std::vector<double> births, std::vector<double> deaths)
        : births_(std::move(births)), deaths_(std::move(deaths)) {}
    std::vector<double> births_;
    std::vector<double> deaths_;
};

// Galton-Watson: from one individual, each has independently k children with probability offspring[k].
class BranchingProcess {
public:
    // The probabilities must be at least 0 and add to 1 within 1e-12; they are then normalised. At
    // most 1000 of them.
    [[nodiscard]] static auto make(std::vector<double> offspring) -> Result<BranchingProcess>;
    [[nodiscard]] auto offspring_mean() const -> double;
    [[nodiscard]] auto offspring_variance() const -> double;
    // Mean and variance of the size of generation n; generation 0 is the one individual.
    [[nodiscard]] auto mean(std::int64_t n) const -> Result<double>;
    [[nodiscard]] auto variance(std::int64_t n) const -> Result<double>;
    // The probability that the family dies out, ever and by generation n <= 1e7.
    [[nodiscard]] auto extinction_probability() const -> Result<double>;
    [[nodiscard]] auto extinct_by(std::int64_t n) const -> Result<double>;
    // P(generation n has k individuals) and P(the whole family has k individuals), k < count <= 2000.
    // Generation at most 1000.
    [[nodiscard]] auto generation_masses(std::int64_t n, std::size_t count) const -> Result<std::vector<double>>;
    [[nodiscard]] auto family_masses(std::size_t count) const -> Result<std::vector<double>>;
    // The sizes of generations 0 .. generations. not_implemented once one exceeds 1e7.
    [[nodiscard]] auto path(std::size_t generations, Rng& rng) const -> Result<std::vector<std::int64_t>>;

private:
    explicit BranchingProcess(std::vector<double> offspring) : p_(std::move(offspring)) {}
    std::vector<double> p_;
};

// --- Random walks and stopping ---------------------------------------------------------------

// Independent steps +1 with probability p in (0, 1) and -1 otherwise, from 0. At most 1e9 steps.
class SimpleWalk {
public:
    [[nodiscard]] static auto make(double p) -> Result<SimpleWalk>;
    [[nodiscard]] auto position_mass(std::int64_t n, std::int64_t k) const -> Result<double>;
    // P(the first return to 0 is at step n >= 1), and P(there is one).
    [[nodiscard]] auto first_return_mass(std::int64_t n) const -> Result<double>;
    [[nodiscard]] auto return_probability() const -> double;
    // The first visit to k: at step n, by step n, and ever. The visit to 0 is at step 0.
    [[nodiscard]] auto hitting_mass(std::int64_t k, std::int64_t n) const -> Result<double>;
    [[nodiscard]] auto hitting_cdf(std::int64_t k, std::int64_t n) const -> Result<double>;
    [[nodiscard]] auto hitting_probability(std::int64_t k) const -> Result<double>;
    // P(the greatest position in steps 0 .. n is at least k).
    [[nodiscard]] auto maximum_survival(std::int64_t n, std::int64_t k) const -> Result<double>;
    // From `start` in [0, top], top <= 1e9: P(0 is reached before top), and the mean number of steps
    // until one of them is reached.
    [[nodiscard]] auto ruin_probability(std::int64_t start, std::int64_t top) const -> Result<double>;
    [[nodiscard]] auto mean_duration(std::int64_t start, std::int64_t top) const -> Result<double>;
    // Positions 0 .. n.
    [[nodiscard]] auto path(std::size_t n, Rng& rng) const -> std::vector<std::int64_t>;

private:
    explicit SimpleWalk(double p) : p_(p) {}
    double p_;
};

struct SumMoments {
    double mean;
    double variance;
};
// Mean and variance of X_1 + ... + X_N for independent X_i like x and an N >= 0 independent of them.
[[nodiscard]] auto random_sum_moments(const Distribution& x, const Distribution& count) -> Result<SumMoments>;
// Wald's equation: the mean of the same sum for a stopping time N with this mean.
[[nodiscard]] auto wald_mean(const Distribution& x, double mean_count) -> Result<double>;
// The r > 0 with E[exp(r X)] = 1, for a step X of negative mean. By optional stopping, the walk with
// these steps ever exceeds a level u >= 0 with probability at most exp(-r u) (Lundberg).
// domain_error for a mean that is not negative; undefined_value if there is no such r. X is limited
// as in cumulant_generating of nimblecas.random_variables.
[[nodiscard]] auto adjustment_coefficient(const Distribution& step) -> Result<double>;

// --- Diffusions ------------------------------------------------------------------------------

// X_t = drift t + volatility W_t, from 0.
class BrownianMotion {
public:
    [[nodiscard]] static auto make(double drift, double volatility) -> Result<BrownianMotion>;
    [[nodiscard]] auto drift() const -> double { return drift_; }
    [[nodiscard]] auto volatility() const -> double { return volatility_; }
    [[nodiscard]] auto position(double t) const -> Result<Distribution>;  // t > 0
    // The density of X_(s + t) at y given X_s = x, t > 0.
    [[nodiscard]] auto transition_density(double t, double x, double y) const -> Result<double>;
    [[nodiscard]] auto covariance(double s, double t) const -> Result<double>;
    // The first time at `level` != 0: P(T <= t), its density at t, P(T is finite) and E[T].
    [[nodiscard]] auto passage_cdf(double level, double t) const -> Result<double>;
    [[nodiscard]] auto passage_density(double level, double t) const -> Result<double>;
    [[nodiscard]] auto passage_probability(double level) const -> Result<double>;
    [[nodiscard]] auto mean_passage_time(double level) const -> Result<double>;
    // P(max over [0, t] <= m), P(min over [0, t] <= m), and P(max >= m and X_t <= x) for x <= m, m >= 0.
    [[nodiscard]] auto maximum_cdf(double t, double m) const -> Result<double>;
    [[nodiscard]] auto minimum_cdf(double t, double m) const -> Result<double>;
    [[nodiscard]] auto maximum_and_position(double t, double m, double x) const -> Result<double>;
    // The exit from (lower, upper), which contains 0: P(at the upper end), the mean time, and P(it is
    // later than t). The last has an absolute error of about 1e-13.
    [[nodiscard]] auto exit_up_probability(double lower, double upper) const -> Result<double>;
    [[nodiscard]] auto mean_exit_time(double lower, double upper) const -> Result<double>;
    [[nodiscard]] auto exit_survival(double lower, double upper, double t) const -> Result<double>;
    [[nodiscard]] auto path(std::span<const double> times, Rng& rng) const -> Result<std::vector<double>>;

private:
    BrownianMotion(double drift, double volatility) : drift_(drift), volatility_(volatility) {}
    double drift_;
    double volatility_;
};

// Brownian motion from `start` at time 0 that is known to be at `end` at time `duration`.
class BrownianBridge {
public:
    [[nodiscard]] static auto make(double start, double end, double duration, double volatility) -> Result<BrownianBridge>;
    [[nodiscard]] auto position(double t) const -> Result<Distribution>;  // 0 < t < duration
    [[nodiscard]] auto covariance(double s, double t) const -> Result<double>;
    // P(the maximum is at least m), and at most m for the minimum.
    [[nodiscard]] auto maximum_survival(double m) const -> Result<double>;
    [[nodiscard]] auto minimum_cdf(double m) const -> Result<double>;
    // Times increase and are at most the duration.
    [[nodiscard]] auto path(std::span<const double> times, Rng& rng) const -> Result<std::vector<double>>;

private:
    BrownianBridge(double start, double end, double duration, double volatility)
        : start_(start), end_(end), duration_(duration), volatility_(volatility) {}
    double start_;
    double end_;
    double duration_;
    double volatility_;
};

// dX = drift X dt + volatility X dW in the sense of Ito, from start > 0.
class GeometricBrownian {
public:
    [[nodiscard]] static auto make(double start, double drift, double volatility) -> Result<GeometricBrownian>;
    [[nodiscard]] auto position(double t) const -> Result<Distribution>;  // t > 0
    [[nodiscard]] auto mean(double t) const -> Result<double>;
    [[nodiscard]] auto covariance(double s, double t) const -> Result<double>;
    // The logarithm of X / start as a Brownian motion, which gives passage times and extremes.
    [[nodiscard]] auto logarithm() const -> Result<BrownianMotion>;
    // P(level > 0 is reached by time t), level != start.
    [[nodiscard]] auto passage_cdf(double level, double t) const -> Result<double>;
    [[nodiscard]] auto path(std::span<const double> times, Rng& rng) const -> Result<std::vector<double>>;

private:
    GeometricBrownian(double start, double drift, double volatility) : start_(start), drift_(drift), volatility_(volatility) {}
    double start_;
    double drift_;
    double volatility_;
};

// dX = reversion (mean - X) dt + volatility dW, reversion > 0.
class OrnsteinUhlenbeck {
public:
    [[nodiscard]] static auto make(double reversion, double mean, double volatility) -> Result<OrnsteinUhlenbeck>;
    [[nodiscard]] auto position(double start, double t) const -> Result<Distribution>;  // t > 0
    [[nodiscard]] auto stationary() const -> Result<Distribution>;
    // Cov(X_s, X_t) from a fixed start, and in the stationary process.
    [[nodiscard]] auto covariance(double s, double t) const -> Result<double>;
    [[nodiscard]] auto stationary_covariance(double lag) const -> Result<double>;
    // The mean time from `start` to `level`.
    [[nodiscard]] auto mean_passage_time(double start, double level) const -> Result<double>;
    [[nodiscard]] auto path(double start, std::span<const double> times, Rng& rng) const -> Result<std::vector<double>>;

private:
    OrnsteinUhlenbeck(double reversion, double mean, double volatility)
        : reversion_(reversion), mean_(mean), volatility_(volatility) {}
    double reversion_;
    double mean_;
    double volatility_;
};

// --- Gaussian processes ----------------------------------------------------------------------

using CovarianceFunction = std::function<double(double, double)>;

// amplitude^2 times a function of |s - t| / length. Amplitude and length are positive.
[[nodiscard]] auto squared_exponential_covariance(double amplitude, double length) -> Result<CovarianceFunction>;
// Smoothness 1/2, 3/2 or 5/2, given as 0, 1 or 2 derivatives.
[[nodiscard]] auto matern_covariance(double amplitude, double length, int derivatives) -> Result<CovarianceFunction>;
// (1 + (s - t)^2 / (2 a length^2))^-a.
[[nodiscard]] auto rational_quadratic_covariance(double amplitude, double length, double a) -> Result<CovarianceFunction>;
[[nodiscard]] auto periodic_covariance(double amplitude, double length, double period) -> Result<CovarianceFunction>;
// (s^2H + t^2H - |s - t|^2H) / 2 for times >= 0 and H in (0, 1); min(s, t) at H = 1/2.
[[nodiscard]] auto fractional_brownian_covariance(double hurst) -> Result<CovarianceFunction>;

struct GaussianPrediction {
    double mean;
    double variance;
};

class GaussianProcess {
public:
    [[nodiscard]] static auto make(RealFunction mean, CovarianceFunction covariance) -> Result<GaussianProcess>;
    // The joint law at distinct times. domain_error if the covariance matrix is not positive definite
    // in double precision, which happens for a smooth covariance at close times. At most 1000 times.
    [[nodiscard]] auto joint(std::span<const double> times) const -> Result<MultivariateNormal>;
    // The process given values at some times, each with an independent error of this variance >= 0.
    [[nodiscard]] auto given(std::span<const double> times, std::span<const double> values, double noise_variance) const
        -> Result<GaussianProcess>;
    [[nodiscard]] auto at(double t) const -> Result<GaussianPrediction>;
    [[nodiscard]] auto covariance(double s, double t) const -> Result<double>;
    [[nodiscard]] auto path(std::span<const double> times, Rng& rng) const -> Result<std::vector<double>>;

private:
    GaussianProcess(RealFunction mean, CovarianceFunction covariance)
        : mean_(std::move(mean)), covariance_(std::move(covariance)) {}
    RealFunction mean_;
    CovarianceFunction covariance_;
};

// --- Queues ----------------------------------------------------------------------------------

// The probability that all `servers` are busy with an offered load of `load` = arrival rate / service
// rate > 0, when blocked customers leave (B) and when they wait (C). At most 1e7 servers.
// erlang_c is undefined_value unless load < servers.
[[nodiscard]] auto erlang_b(std::int64_t servers, double load) -> Result<double>;
[[nodiscard]] auto erlang_c(std::int64_t servers, double load) -> Result<double>;
// Little's law: the mean number in a system that is entered at this rate for this mean time.
[[nodiscard]] auto little_number(double arrival_rate, double mean_time) -> Result<double>;

// Means in equilibrium. Times are those of the customers who enter.
struct QueueMeasures {
    double utilisation;    // the mean share of the servers that is busy
    double number;         // customers in the system
    double number_waiting;
    double time;           // in the system
    double waiting_time;
    double loss;           // the share of the customers who are turned away
};

// Poisson arrivals, exponential service, one queue, first come first served.
class MarkovQueue {
public:
    // M/M/c. undefined_value unless arrival_rate < servers * service_rate.
    [[nodiscard]] static auto make(double arrival_rate, double service_rate, std::int64_t servers) -> Result<MarkovQueue>;
    // M/M/c/K: at most `capacity` >= servers customers in the system, capacity <= 1e7.
    [[nodiscard]] static auto with_capacity(double arrival_rate, double service_rate, std::int64_t servers,
                                            std::int64_t capacity) -> Result<MarkovQueue>;
    [[nodiscard]] auto state_probability(std::int64_t n) const -> Result<double>;
    [[nodiscard]] auto measures() const -> Result<QueueMeasures>;
    // P(a customer who enters waits longer than t), t >= 0; and the same for the time in the system,
    // which is not_implemented with a capacity.
    [[nodiscard]] auto waiting_survival(double t) const -> Result<double>;
    [[nodiscard]] auto time_survival(double t) const -> Result<double>;

private:
    MarkovQueue(double arrival, double service, std::int64_t servers, std::optional<std::int64_t> capacity)
        : arrival_(arrival), service_(service), servers_(servers), capacity_(capacity) {}
    [[nodiscard]] auto weights() const -> std::vector<double>;
    double arrival_;
    double service_;
    std::int64_t servers_;
    std::optional<std::int64_t> capacity_;
};

// M/G/1 by the Pollaczek-Khinchine formula. undefined_value unless arrival_rate E[service] < 1, or if
// the second moment is infinite. domain_error for a service time that can be negative.
[[nodiscard]] auto pollaczek_khinchine(double arrival_rate, const Distribution& service) -> Result<QueueMeasures>;
// E[exp(-s W)] of the waiting time W in it, s >= 0.
[[nodiscard]] auto waiting_transform(double arrival_rate, const Distribution& service, double s) -> Result<double>;
// The waiting times of the first `count` customers of a queue with one server that starts empty, by
// Lindley's recursion.
[[nodiscard]] auto simulate_waits(const Distribution& between_arrivals, const Distribution& service, std::size_t count, Rng& rng)
    -> Result<std::vector<double>>;

// --- Levy processes --------------------------------------------------------------------------

// A process with stationary independent increments, given by its exponent: E exp(i u X_t) = exp(t psi(u)).
class LevyProcess {
public:
    [[nodiscard]] static auto brownian(double drift, double volatility) -> Result<LevyProcess>;
    [[nodiscard]] static auto compound_poisson(double rate, const Distribution& jump) -> Result<LevyProcess>;
    // X_1 is gamma(shape, scale), inverse_gaussian(mean, shape), cauchy(location, scale).
    [[nodiscard]] static auto gamma(double shape, double scale) -> Result<LevyProcess>;
    [[nodiscard]] static auto inverse_gaussian(double mean, double shape) -> Result<LevyProcess>;
    [[nodiscard]] static auto cauchy(double location, double scale) -> Result<LevyProcess>;
    // Brownian motion with this drift and volatility at a gamma time of mean t and variance `rate` t.
    [[nodiscard]] static auto variance_gamma(double drift, double volatility, double rate) -> Result<LevyProcess>;
    // psi(u) = scale (sqrt(a^2 - b^2) - sqrt(a^2 - (b + i u)^2)), |b| < a.
    [[nodiscard]] static auto normal_inverse_gaussian(double a, double b, double scale) -> Result<LevyProcess>;
    // The sum of two independent processes.
    [[nodiscard]] auto plus(const LevyProcess& other) const -> LevyProcess;

    [[nodiscard]] auto exponent(double u) const -> Result<std::complex<double>>;
    [[nodiscard]] auto characteristic(double t, double u) const -> Result<std::complex<double>>;
    [[nodiscard]] auto mean(double t) const -> Result<double>;
    [[nodiscard]] auto variance(double t) const -> Result<double>;
    // By inversion, t > 0. not_converged if the characteristic function decays too slowly, as it does
    // for a compound Poisson process alone or for a gamma process at a small time.
    [[nodiscard]] auto density(double t, double x) const -> Result<double>;
    [[nodiscard]] auto cdf(double t, double x) const -> Result<double>;
    [[nodiscard]] auto path(std::span<const double> times, Rng& rng) const -> Result<std::vector<double>>;

private:
    struct Part {
        std::function<std::complex<double>(double)> exponent;  // NaN for an error
        Result<double> mean;                                   // of X_1
        Result<double> variance;
        std::function<Result<double>(double, Rng&)> increment;  // over a time > 0
    };
    explicit LevyProcess(std::vector<Part> parts) : parts_(std::move(parts)) {}
    std::vector<Part> parts_;
};

}  // namespace nimblecas
