// Tests for nimblecas.processes.
// @author Olumuyiwa Oluwasanmi
//
// Where no other source is named, a reference value was computed with mpmath from the defining
// integral, series, matrix exponential or linear system, not from the formula in the module.
// Simulations have fixed seeds and are compared with the exact law within 5 standard errors.

import std;
import nimblecas.core;
import nimblecas.distributions;
import nimblecas.rng;
import nimblecas.processes;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr double pi = std::numbers::pi;

auto close(TestContext& t, const Result<double>& r, double expected, double tolerance, std::string_view what) -> void {
    t.expect(r && std::abs(*r - expected) <= tolerance * std::max(std::abs(expected), 1e-300),
             r ? std::format("{}: got {}, expected {}", what, *r, expected)
               : std::format("{}: refused with '{}'", what, to_string_view(r.error())));
}
template <class T>
auto refused(TestContext& t, const Result<T>& r, MathError error, std::string_view what) -> void {
    t.expect(r == std::unexpected(error), std::format("{}: {}", what, r ? "accepted" : to_string_view(r.error())));
}
// A member of a law that may have been refused.
auto of(const Result<Distribution>& d, auto f) -> Result<double> {
    return d.and_then([&](const Distribution& v) -> Result<double> { return f(v); });
}
auto cdf_at(double x) { return [x](const Distribution& d) { return d.cdf(x); }; }

// The mean of many values against an exact mean and variance, within 5 standard errors.
auto simulated(TestContext& t, std::size_t count, double mean, double variance, std::string_view what, auto draw) -> void {
    double sum = 0.0;
    for (std::size_t i = 0; i < count; ++i) {
        sum += draw();
    }
    const auto n = static_cast<double>(count);
    const double bound = 5.0 * std::sqrt(variance / n);
    t.expect(std::abs(sum / n - mean) <= bound, std::format("{}: mean {}, expected {} within {}", what, sum / n, mean, bound));
}
auto last(const Result<std::vector<double>>& path) -> double { return path && !path->empty() ? path->back() : kNan; }
auto share(double p) -> double { return p * (1.0 - p); }

auto poisson(TestContext& t) -> void {
    const auto x = PoissonProcess::make(2.0);
    if (!x) {
        t.expect(false, "a Poisson process");
        return;
    }
    close(t, of(x->count(1.5), [](const auto& d) { return d.density(3.0); }), 4.5 * std::exp(-3.0), 1e-14, "P(N = 3)");
    // Event 3 comes by time 1.5 if there are at least 3 events.
    close(t, of(x->arrival(3), cdf_at(1.5)), 1.0 - 8.5 * std::exp(-3.0), 1e-14, "arrival 3");
    close(t, of(x->count_given(1.0, 4.0, 2), [](const auto& d) { return d.density(1.0); }), 0.375, 1e-14, "uniform given the count");
    t.expect(x->rate() == 2.0 && x->thinned(0.25).transform([](const auto& p) { return p.rate(); }) == 0.5 &&
                 x->merged(*x).transform([](const auto& p) { return p.rate(); }) == 4.0, "thinned and merged");
    refused(t, x->thinned(0.0), MathError::domain_error, "thinning away");
    refused(t, PoissonProcess::make(-1.0), MathError::domain_error, "a negative rate");
    Rng rng = Rng::seeded(1);
    simulated(t, 4000, 6.0, 6.0, "events up to 3", [&] { return x->arrivals(3.0, rng).transform([](const auto& a) { return static_cast<double>(a.size()); }).value_or(kNan); });

    const auto wave = InhomogeneousPoisson::make([](double s) { return 1.0 + std::cos(s); });
    if (!wave) {
        t.expect(false, "an inhomogeneous process");
        return;
    }
    close(t, wave->mean_count(0.0, pi / 2.0), pi / 2.0 + 1.0, 1e-13, "the integral of 1 + cos");
    close(t, wave->arrival_cdf(1, 2.0), -std::expm1(-(2.0 + std::sin(2.0))), 1e-13, "the first event");
    close(t, of(wave->count(0.0, pi), [](const auto& d) { return d.mean(); }), pi, 1e-13, "mean count");
    simulated(t, 4000, 2.0 + std::sin(2.0), 2.0 + std::sin(2.0), "thinned events", [&] {
        return wave->arrivals(2.0, 2.0, rng).transform([](const auto& a) { return static_cast<double>(a.size()); }).value_or(kNan);
    });
    refused(t, wave->arrivals(20.0, 1.0, rng), MathError::domain_error, "a rate above the bound");
}

auto compound(TestContext& t) -> void {
    const auto claims = exponential_distribution(1.0).and_then([](const auto& d) { return CompoundPoisson::make(2.0, d); });
    if (!claims) {
        t.expect(false, "a compound process");
        return;
    }
    close(t, claims->mean(1.5), 3.0, 1e-15, "mean");
    close(t, claims->variance(1.5), 6.0, 1e-14, "variance");
    close(t, claims->cdf(1.5, 2.0), 0.414710585234129987, 1e-13, "cdf");
    close(t, claims->cdf(1.5, -1.0), 0.0, 1e-13, "no negative sums");
    close(t, claims->cdf(1.5, 0.0), std::exp(-3.0), 1e-14, "the atom at 0");
    refused(t, claims->masses(1.0, 5), MathError::domain_error, "masses of a continuous sum");
    // Jumps that count the failures before a success of probability 1/2: P(S = 0) = exp(-1/2), P(S = 1) = exp(-1/2) / 4 at rate 1, and
    // P(S = 2) = exp(-1/2) (1/8 + 1/32).
    const auto counts = negative_binomial_distribution(1.0, 0.5).and_then([](const auto& d) { return CompoundPoisson::make(1.0, d); });
    const auto p = counts.and_then([](const auto& c) { return c.masses(1.0, 3); }).value_or(std::vector{kNan, kNan, kNan});
    close(t, p.at(0), std::exp(-0.5), 1e-14, "S = 0");
    close(t, p.at(1), std::exp(-0.5) / 4.0, 1e-14, "S = 1");
    close(t, p.at(2), std::exp(-0.5) * 5.0 / 32.0, 1e-14, "S = 2");
    Rng rng = Rng::seeded(2);
    simulated(t, 5000, 3.0, 6.0, "claims", [&] { return last(claims->path(std::array{0.5, 1.5}, rng)); });
}

auto renewal(TestContext& t) -> void {
    const auto with = [](const Result<Distribution>& d, double s) { return of(d, [s](const auto& w) { return renewal_function(w, s); }); };
    close(t, with(exponential_distribution(3.0), 2.0), 6.0, 1e-14, "a Poisson process");
    // Waits of two exponential phases: t / 2 - 1/4 + exp(-2 t) / 4.
    close(t, with(gamma_distribution(2.0, 1.0), 1.5), 0.5 + 0.25 * std::exp(-3.0), 1e-13, "two phases");
    close(t, with(gamma_distribution(0.7, 1.0), 3.0), 4.49933152896532656, 1e-13, "gamma waits");
    close(t, with(gamma_distribution(1.5, 1.0), 3e9), 2e9 - 1.0 / 6.0, 1e-15, "a very long time");
    // Uniform waits on [0, 1]: exp(t) - 1 up to t = 1, and exp(t) - 1 - (t - 1) exp(t - 1) up to t = 2.
    close(t, with(uniform_distribution(0.0, 1.0), 1.0), std::numbers::e - 1.0, 1e-7, "uniform waits");
    close(t, with(weibull_distribution(1.0, 0.5), 2.0), 4.0, 1e-9, "an exponential wait as a Weibull one");
    // Dice: P(some sum of throws is n), added over n <= 3: 1/6 + 7/36 + 49/216.
    close(t, with(discrete_uniform_distribution(1, 6), 3.5), 127.0 / 216.0, 1e-14, "dice");
    close(t, of(gamma_distribution(2.0, 1.0), [](const auto& w) { return renewal_asymptote(w, 9.0); }), 4.25, 1e-14, "the asymptote");
    refused(t, with(normal_distribution(3.0, 1.0), 1.0), MathError::domain_error, "waits that can be negative");
    refused(t, with(poisson_distribution(3.0), 1.0), MathError::domain_error, "waits that can be 0");
}

auto birth_death(TestContext& t) -> void {
    const auto x = BirthDeathChain::make({1.0, 1.5, 2.0}, {2.0, 1.0, 0.5});
    if (!x) {
        t.expect(false, "a chain");
        return;
    }
    const auto p = x->transient(1, 0.8).value_or(std::vector(4, kNan));
    for (const auto& [got, expected] :
         std::views::zip(p, std::array{0.415090542007820911, 0.208765039535833965, 0.163064827081134481, 0.213079591375210643})) {
        close(t, got, expected, 1e-14, "the matrix exponential");
    }
    // Long after the mixing time the state is the equilibrium: weights 1, 1/2, 3/4, 3.
    close(t, x->transient(1, 5e6).transform([](const auto& v) { return v.front(); }), 4.0 / 21.0, 1e-13, "after a long time");
    for (const auto& [got, expected] : std::views::zip(x->stationary(), std::array{4.0 / 21.0, 2.0 / 21.0, 3.0 / 21.0, 12.0 / 21.0})) {
        close(t, got, expected, 1e-15, "equilibrium");
    }
    close(t, x->mean_hitting_time(0, 3), 4.5, 1e-14, "up");
    close(t, x->mean_hitting_time(3, 0), 11.25, 1e-14, "down");
    close(t, x->mean_hitting_time(2, 2), 0.0, 1e-14, "nowhere");
    close(t, x->up_probability(0, 1, 3), 1.0 / 3.0, 1e-14, "3 before 0");
    t.expect(x->size() == 4, "size");
    refused(t, x->transient(4, 1.0), MathError::domain_error, "a state outside");
    refused(t, x->up_probability(1, 0, 3), MathError::domain_error, "a start below the bottom");
}

auto branching(TestContext& t) -> void {
    const auto x = BranchingProcess::make({0.25, 0.25, 0.5});
    const auto fair = BranchingProcess::make({0.25, 0.5, 0.25});
    if (!x || !fair) {
        t.expect(false, "families");
        return;
    }
    close(t, x->offspring_mean(), 1.25, 1e-15, "mean offspring");
    close(t, x->offspring_variance(), 0.6875, 1e-15, "variance of the offspring");
    // The roots of 1/4 + s / 4 + s^2 / 2 = s are 1/2 and 1.
    close(t, x->extinction_probability(), 0.5, 1e-15, "extinction");
    close(t, fair->extinction_probability(), 1.0, 1e-15, "the critical case");
    close(t, x->extinct_by(3), 809.0 / 2048.0, 1e-15, "extinct by generation 3");
    close(t, x->mean(3), 1.953125, 1e-15, "mean of generation 3");
    close(t, x->variance(3), 0.6875 * 1.5625 * 3.8125, 1e-13, "variance of generation 3");
    close(t, fair->variance(7), 3.5, 1e-14, "variance in the critical case");
    const auto p = x->generation_masses(3, 10).value_or(std::vector(10, kNan));
    // Products of the polynomial with exact fractions.
    for (const auto& [got, expected] :
         std::views::zip(p, std::array{809.0 / 2048, 19.0 / 256, 179.0 / 1024, 7.0 / 64, 265.0 / 2048, 13.0 / 256, 11.0 / 256, 1.0 / 64,
                                       1.0 / 128, 0.0})) {
        close(t, got, expected, 1e-14, "generation 3");
    }
    // A family of 1 has no child; of 2 one child without one; of 3 in two shapes.
    const auto family = x->family_masses(4).value_or(std::vector(4, kNan));
    close(t, family.at(1), 0.25, 1e-15, "a family of 1");
    close(t, family.at(2), 0.0625, 1e-15, "a family of 2");
    close(t, family.at(3), 0.25 * 0.0625 + 0.5 * 0.0625, 1e-15, "a family of 3");
    Rng rng = Rng::seeded(3);
    simulated(t, 5000, *x->mean(3), *x->variance(3), "generation 3", [&] {
        return x->path(3, rng).transform([](const auto& s) { return static_cast<double>(s.back()); }).value_or(kNan);
    });
    refused(t, BranchingProcess::make({0.5, 0.4}), MathError::domain_error, "probabilities that do not add up");
}

auto walks(TestContext& t) -> void {
    const auto x = SimpleWalk::make(0.4);
    const auto fair = SimpleWalk::make(0.5);
    if (!x || !fair) {
        t.expect(false, "walks");
        return;
    }
    close(t, x->position_mass(4, 2), 4.0 * 0.064 * 0.6, 1e-14, "position");
    close(t, x->position_mass(4, 1), 0.0, 1e-14, "parity");
    // Enumeration of the paths with exact fractions.
    close(t, x->hitting_cdf(3, 15), 0.214518682353664, 1e-13, "3 within 15 steps");
    close(t, x->hitting_cdf(-2, 9), 0.70615296, 1e-13, "-2 within 9 steps");
    close(t, x->maximum_survival(15, 3), 0.214518682353664, 1e-13, "the maximum");
    close(t, x->hitting_probability(3), 8.0 / 27.0, 1e-14, "ever at 3");
    close(t, x->hitting_probability(-3), 1.0, 1e-15, "ever at -3");
    close(t, x->hitting_mass(1, 3), 0.4 * 0.4 * 0.6, 1e-14, "first at 1 at step 3");
    close(t, x->return_probability(), 0.8, 1e-15, "return");
    close(t, fair->first_return_mass(4), 0.125, 1e-14, "first return at 4");
    close(t, fair->first_return_mass(3), 0.0, 1e-14, "no return at 3");
    close(t, fair->ruin_probability(3, 10), 0.7, 1e-15, "fair ruin");
    close(t, fair->mean_duration(3, 10), 21.0, 1e-14, "fair duration");
    // Ratio 3/2: (1.5^10 - 1.5^3) / (1.5^10 - 1), and (start - 10 P(top)) / 0.2.
    const double ten = std::pow(1.5, 10.0);
    close(t, x->ruin_probability(3, 10), (ten - 3.375) / (ten - 1.0), 1e-14, "ruin");
    close(t, x->mean_duration(3, 10), (3.0 - 10.0 * 2.375 / (ten - 1.0)) / 0.2, 1e-13, "duration");
    Rng rng = Rng::seeded(4);
    simulated(t, 4000, 0.214518682353664, share(0.2145), "3 within 15 steps", [&] {
        return std::ranges::max(x->path(15, rng)) >= 3 ? 1.0 : 0.0;
    });

    const auto count = poisson_distribution(4.0);
    const auto step = normal_distribution(-0.3, 1.1);
    if (!count || !step) {
        t.expect(false, "families");
        return;
    }
    const auto sum = random_sum_moments(*step, *count);
    t.expect(sum && std::abs(sum->mean + 1.2) < 1e-14 && std::abs(sum->variance - 4.0 * 1.3) < 1e-13, "a random sum");
    close(t, wald_mean(*step, 5.0), -1.5, 1e-14, "Wald");
    close(t, adjustment_coefficient(*step), 0.6 / 1.21, 1e-13, "the coefficient of a normal step");
    // For a step +1 or -1 it is log(q / p).
    const std::array values{-1.0, 1.0};
    const std::array odds{0.6, 0.4};
    close(t, finite_distribution(values, odds).and_then(adjustment_coefficient), std::log(1.5), 1e-12, "a simple walk");
    refused(t, normal_distribution(0.3, 1.0).and_then(adjustment_coefficient), MathError::domain_error, "a step up on average");
    refused(t, uniform_distribution(-2.0, -1.0).and_then(adjustment_coefficient), MathError::undefined_value, "no step up");
}

auto brownian(TestContext& t) -> void {
    const auto x = BrownianMotion::make(0.3, 1.2);
    const auto w = BrownianMotion::make(0.0, 1.0);
    if (!x || !w) {
        t.expect(false, "Brownian motion");
        return;
    }
    t.expect(x->drift() == 0.3 && x->volatility() == 1.2, "parameters");
    close(t, of(x->position(2.0), cdf_at(0.6)), 0.5, 1e-15, "position");
    close(t, w->transition_density(2.0, 1.0, 2.0), std::exp(-0.25) / std::sqrt(4.0 * pi), 1e-14, "transition density");
    close(t, x->covariance(1.0, 3.0), 1.44, 1e-15, "covariance");
    close(t, x->passage_cdf(1.5, 2.0), 0.499641992424447178, 1e-13, "passage upwards");
    close(t, x->passage_cdf(-0.7, 2.0), 0.577786623143878663, 1e-13, "passage downwards");
    close(t, x->passage_density(1.5, 2.0), 0.153180126491548104, 1e-13, "passage density");
    close(t, x->passage_probability(-0.7), std::exp(-0.42 / 1.44), 1e-14, "against the drift");
    close(t, x->passage_probability(0.7), 1.0, 1e-14, "with the drift");
    close(t, x->mean_passage_time(1.5), 5.0, 1e-14, "mean passage time");
    refused(t, w->mean_passage_time(1.0), MathError::undefined_value, "an infinite mean");
    close(t, w->maximum_cdf(1.0, 1.0), std::erf(std::sqrt(0.5)), 1e-14, "the maximum is |W|");
    close(t, x->maximum_cdf(2.0, 1.5), 1.0 - 0.499641992424447178, 1e-13, "the maximum with a drift");
    close(t, x->minimum_cdf(2.0, -0.7), 0.577786623143878663, 1e-13, "the minimum");
    close(t, x->maximum_and_position(2.0, 1.0, 0.5), 0.163767924069309737, 1e-13, "maximum and position");
    close(t, x->exit_up_probability(-1.0, 2.0), 0.477591675879542262, 1e-14, "exit at the top");
    close(t, x->mean_exit_time(-1.0, 2.0), 1.44258342546208928, 1e-13, "mean exit time");
    close(t, w->mean_exit_time(-1.0, 2.0), 2.0, 1e-15, "mean exit time without a drift");
    close(t, x->exit_survival(-1.0, 2.0, 0.1), 0.993190504185264321, 1e-13, "early");
    close(t, x->exit_survival(-1.0, 2.0, 1.0), 0.535593125523652754, 1e-13, "later");
    close(t, x->exit_survival(-1.0, 2.0, 5.0), 0.0203848214218647296, 1e-12, "late");
    refused(t, x->mean_exit_time(1.0, 2.0), MathError::domain_error, "an interval without 0");
    refused(t, x->position(-1.0), MathError::domain_error, "a negative time");
    Rng rng = Rng::seeded(5);
    simulated(t, 20'000, 0.6, 2.88, "position at 2", [&] { return last(x->path(std::array{0.5, 0.5, 2.0}, rng)); });
    simulated(t, 20'000, 1.44, 5.0 * 1.44 * 1.44, "covariance of 1 and 3", [&] {
        const auto path = w->path(std::array{1.0, 3.0}, rng).value_or(std::vector{kNan, kNan});
        return 1.44 * path.front() * path.back();
    });
    refused(t, x->path(std::array{2.0, 1.0}, rng), MathError::domain_error, "times that go back");

    const auto bridge = BrownianBridge::make(1.0, 3.0, 4.0, 0.5);
    if (!bridge) {
        t.expect(false, "a bridge");
        return;
    }
    close(t, of(bridge->position(1.0), [](const auto& d) { return d.mean(); }), 1.5, 1e-15, "mean of the bridge");
    close(t, of(bridge->position(1.0), [](const auto& d) { return d.variance(); }), 0.1875, 1e-14, "its variance");
    close(t, bridge->covariance(1.0, 3.0), 0.0625, 1e-14, "its covariance");
    close(t, bridge->maximum_survival(3.5), std::exp(-2.5), 1e-14, "its maximum");
    close(t, bridge->minimum_cdf(0.5), std::exp(-2.5), 1e-14, "its minimum");
    simulated(t, 20'000, 2.5, 0.1875, "the bridge at 3", [&] {
        const auto path = bridge->path(std::array{1.0, 3.0, 4.0}, rng).value_or(std::vector{kNan, kNan, kNan});
        return path.back() == 3.0 ? path.at(1) : kNan;
    });
    simulated(t, 20'000, 0.1875, 2.0 * 0.1875 * 0.1875, "its variance at 3", [&] {
        return std::pow(bridge->path(std::array{1.0, 3.0}, rng).value_or(std::vector{kNan, kNan}).back() - 2.5, 2);
    });
}

auto diffusions(TestContext& t) -> void {
    const auto stock = GeometricBrownian::make(100.0, 0.05, 0.2);
    if (!stock) {
        t.expect(false, "geometric Brownian motion");
        return;
    }
    close(t, stock->mean(2.0), 100.0 * std::exp(0.1), 1e-14, "mean");
    close(t, of(stock->position(2.0), [](const auto& d) { return d.mean(); }), 100.0 * std::exp(0.1), 1e-13, "mean of the law");
    close(t, stock->covariance(1.0, 2.0), 1e4 * std::exp(0.15) * std::expm1(0.04), 1e-13, "covariance");
    close(t, of(stock->position(2.0), [](const auto& d) { return d.variance(); }), stock->covariance(2.0, 2.0).value_or(kNan), 1e-12, "variance");
    close(t, stock->passage_cdf(120.0, 1.0),
          stock->logarithm().and_then([](const auto& x) { return x.passage_cdf(std::log(1.2), 1.0); }).value_or(kNan), 1e-14, "passage");
    Rng rng = Rng::seeded(6);
    simulated(t, 20'000, 100.0 * std::exp(0.05), 1e4 * std::exp(0.1) * std::expm1(0.04), "the stock at 1", [&] {
        return last(stock->path(std::array{0.25, 1.0}, rng));
    });

    const auto x = OrnsteinUhlenbeck::make(0.8, 0.5, 0.6);
    if (!x) {
        t.expect(false, "an Ornstein-Uhlenbeck process");
        return;
    }
    close(t, of(x->position(2.0, 1.0), [](const auto& d) { return d.mean(); }), 0.5 + 1.5 * std::exp(-0.8), 1e-14, "mean");
    close(t, of(x->position(2.0, 1.0), [](const auto& d) { return d.variance(); }), 0.225 * -std::expm1(-1.6), 1e-13, "variance");
    close(t, of(x->stationary(), [](const auto& d) { return d.variance(); }), 0.225, 1e-14, "stationary variance");
    close(t, x->covariance(1.0, 2.0), 0.225 * std::exp(-0.8) * -std::expm1(-1.6), 1e-13, "covariance");
    close(t, x->stationary_covariance(-2.0), 0.225 * std::exp(-1.6), 1e-14, "stationary covariance");
    close(t, x->mean_passage_time(0.0, 1.0), 4.03141868141870513, 1e-12, "passage upwards");
    close(t, x->mean_passage_time(1.0, 0.2), 2.49974163643892125, 1e-12, "passage downwards");
    simulated(t, 20'000, 0.5 + 1.5 * std::exp(-0.8), 0.225, "the process at 1", [&] { return last(x->path(2.0, std::array{0.3, 1.0}, rng)); });
    const double v = 0.225 * -std::expm1(-1.6);
    simulated(t, 20'000, v, 2.0 * v * v, "its variance at 1", [&] {
        return std::pow(last(x->path(2.0, std::array{0.3, 1.0}, rng)) - 0.5 - 1.5 * std::exp(-0.8), 2);
    });
}

auto gaussian(TestContext& t) -> void {
    const auto zero = [](double) { return 0.0; };
    const auto k = squared_exponential_covariance(1.5, 0.7);
    const auto after = k.and_then([&](const auto& c) { return GaussianProcess::make(zero, c); }).and_then([](const GaussianProcess& g) {
        return g.given(std::array{0.0, 0.5, 1.2}, std::array{1.0, -0.5, 0.3}, 0.01);
    });
    const auto at = after.and_then([](const GaussianProcess& g) { return g.at(0.8); });
    close(t, at.transform([](const auto& p) { return p.mean; }), -0.537157494038307854, 1e-12, "prediction");
    close(t, at.transform([](const auto& p) { return p.variance; }), 0.0349692811622452357, 1e-11, "its variance");
    // Brownian motion that is known at 0.. 4 is a bridge.
    const auto w = fractional_brownian_covariance(0.5).and_then([&](const auto& c) { return GaussianProcess::make(zero, c); });
    const auto tied = w.and_then([](const GaussianProcess& g) { return g.given(std::array{4.0}, std::array{2.0}, 0.0); });
    close(t, tied.and_then([](const auto& g) { return g.at(1.0); }).transform([](const auto& p) { return p.mean; }), 0.5, 1e-14, "bridge");
    close(t, tied.and_then([](const auto& g) { return g.covariance(1.0, 3.0); }), 0.25, 1e-14, "covariance of the bridge");
    const auto value = [](const Result<CovarianceFunction>& c, double a, double b) { return c.transform([&](const auto& f) { return f(a, b); }); };
    close(t, value(matern_covariance(2.0, 0.5, 0), 0.0, 1.0), 4.0 * std::exp(-2.0), 1e-14, "Matern 1/2");
    close(t, value(matern_covariance(1.0, 1.0, 1), 0.0, 1.0), (1.0 + std::sqrt(3.0)) * std::exp(-std::sqrt(3.0)), 1e-14, "Matern 3/2");
    close(t, value(matern_covariance(1.0, 1.0, 2), 1.0, 0.0), (1.0 + std::sqrt(5.0) + 5.0 / 3.0) * std::exp(-std::sqrt(5.0)), 1e-14, "Matern 5/2");
    close(t, value(rational_quadratic_covariance(1.0, 1.0, 2.0), 0.0, 2.0), 0.25, 1e-14, "rational quadratic");
    close(t, value(periodic_covariance(1.0, 1.0, 3.0), 0.5, 3.5), 1.0, 1e-14, "periodic");
    close(t, value(periodic_covariance(1.0, 1.0, 4.0), 0.0, 2.0), std::exp(-2.0), 1e-14, "half a period");
    close(t, value(fractional_brownian_covariance(0.75), 1.0, 4.0), 0.5 * (1.0 + 8.0 - std::pow(3.0, 1.5)), 1e-14, "fractional");
    refused(t, matern_covariance(1e200, 1.0, 0), MathError::overflow, "an amplitude whose square overflows");
    refused(t, fractional_brownian_covariance(1.0), MathError::domain_error, "Hurst exponent 1");
    refused(t, w.and_then([](const auto& g) { return g.joint(std::array{1.0, 1.0}); }), MathError::domain_error, "a time twice");
    Rng rng = Rng::seeded(7);
    simulated(t, 20'000, 1.0, 5.0, "covariance of W at 1 and 3", [&] {
        const auto path = w.and_then([&](const auto& g) { return g.path(std::array{1.0, 3.0}, rng); }).value_or(std::vector{kNan, kNan});
        return path.front() * path.back();
    });
}

auto queues(TestContext& t) -> void {
    close(t, erlang_b(10, 7.0), 0.0787408829695702549, 1e-14, "B(10, 7)");
    close(t, erlang_b(200, 190.0), 0.0279681644587453437, 1e-13, "B(200, 190)");
    close(t, erlang_c(10, 7.0), 0.221731215883815448, 1e-14, "C(10, 7)");
    refused(t, erlang_c(3, 3.0), MathError::undefined_value, "too much load");
    close(t, little_number(2.0, 1.5), 3.0, 1e-15, "Little");

    const auto one = MarkovQueue::make(2.0, 3.0, 1);
    const auto three = MarkovQueue::make(2.0, 1.0, 3);
    const auto finite = MarkovQueue::with_capacity(3.0, 1.0, 2, 5);
    if (!one || !three || !finite) {
        t.expect(false, "queues");
        return;
    }
    // M/M/1: rho = 2/3, number rho / (1 - rho), time 1 / (mu - lambda).
    const auto m = one->measures();
    t.expect(m && std::abs(m->number - 2.0) < 1e-14 && std::abs(m->time - 1.0) < 1e-14 && std::abs(m->number_waiting - 4.0 / 3.0) < 1e-14 &&
                 std::abs(m->waiting_time - 2.0 / 3.0) < 1e-14 && std::abs(m->utilisation - 2.0 / 3.0) < 1e-15 && m->loss == 0.0, "M/M/1");
    close(t, one->time_survival(1.0), std::exp(-1.0), 1e-14, "the time in M/M/1 is exponential");
    close(t, one->time_survival(std::numeric_limits<double>::max()), 0.0, 1e-14, "nobody stays for ever");
    close(t, one->waiting_survival(1.0), 2.0 / 3.0 * std::exp(-1.0), 1e-14, "the wait in M/M/1");
    close(t, one->state_probability(2), 4.0 / 27.0, 1e-14, "two customers");
    // M/M/3 with load 2: 1/9, 2/9, 2/9, 4/27, ...
    close(t, three->state_probability(0), 1.0 / 9.0, 1e-13, "M/M/3 empty");
    close(t, three->state_probability(3), 4.0 / 27.0, 1e-13, "M/M/3 full");
    close(t, three->measures().transform([](const auto& q) { return q.number_waiting; }), 8.0 / 9.0, 1e-14, "M/M/3 waiting");
    close(t, three->time_survival(1.5), 0.371883600247383048, 1e-13, "equal exponents");
    close(t, MarkovQueue::make(1.5, 1.0, 3).and_then([](const auto& q) { return q.time_survival(1.5); }), 0.278897445426276641, 1e-13, "M/M/3");
    close(t, finite->measures().transform([](const auto& q) { return q.loss; }), 0.374422187981510015, 1e-14, "M/M/2/5 loss");
    close(t, finite->measures().transform([](const auto& q) { return q.number_waiting; }), 1.7889060092449923, 1e-14, "M/M/2/5 waiting");
    close(t, finite->waiting_survival(0.7), 0.533742729146123418, 1e-13, "M/M/2/5 wait");
    close(t, finite->state_probability(6), 0.0, 1e-15, "beyond the capacity");
    refused(t, finite->time_survival(1.0), MathError::not_implemented, "time with a capacity");
    refused(t, MarkovQueue::make(3.0, 1.0, 3), MathError::undefined_value, "an unstable queue");

    // Constant service: half the wait of exponential service.
    const auto constant = finite_distribution(std::array{1.0 / 3.0}, std::array{1.0});
    const auto exponential = exponential_distribution(3.0);
    const auto wait = [](const Result<Distribution>& s) {
        return s.and_then([](const auto& d) { return pollaczek_khinchine(2.0, d); }).transform([](const auto& q) { return q.waiting_time; });
    };
    close(t, wait(constant), 1.0 / 3.0, 1e-14, "M/D/1");
    close(t, wait(exponential), 2.0 / 3.0, 1e-14, "M/M/1 as M/G/1");
    // E exp(-s W) of M/M/1: (1 - rho)(mu + s) / (mu - lambda + s).
    close(t, of(exponential, [](const auto& d) { return waiting_transform(2.0, d, 1.0); }), 2.0 / 3.0, 1e-11, "the transform of the wait");
    refused(t, wait(pareto_distribution(0.1, 1.5)), MathError::undefined_value, "an infinite second moment");
    // Long after the start customer waits are in equilibrium.
    Rng rng = Rng::seeded(8);
    const auto gaps = exponential_distribution(1.0);
    simulated(t, 3000, 0.5, 1.25, "waits with load 1/2", [&] {
        return gaps.and_then([&](const auto& g) {
            return exponential_distribution(2.0).and_then([&](const auto& s) { return simulate_waits(g, s, 60, rng); });
        }).transform([](const auto& waits) { return waits.back(); }).value_or(kNan);
    });
}

auto levy(TestContext& t) -> void {
    const auto vg = LevyProcess::variance_gamma(0.2, 0.9, 0.5);
    const auto nig = LevyProcess::normal_inverse_gaussian(2.0, 0.5, 1.5);
    const auto w = LevyProcess::brownian(0.3, 1.2);
    const auto gamma = LevyProcess::gamma(2.0, 0.5);
    const auto jump = exponential_distribution(2.0);
    const auto jumps = jump.and_then([](const auto& d) { return LevyProcess::compound_poisson(3.0, d); });
    if (!vg || !nig || !w || !gamma || !jumps) {
        t.expect(false, "processes");
        return;
    }
    close(t, vg->density(2.0, 0.7), 0.314154192110612246, 1e-7, "variance gamma density");
    close(t, nig->density(0.8, 0.4), 0.536503008349308532, 1e-10, "normal inverse Gaussian density");
    close(t, nig->cdf(0.8, 0.4), 0.578268989856445899, 1e-10, "normal inverse Gaussian cdf");
    close(t, w->density(2.0, 0.6), 1.0 / std::sqrt(2.0 * pi * 2.88), 1e-11, "Brownian density");
    close(t, w->cdf(2.0, 0.6), 0.5, 1e-11, "Brownian cdf");
    close(t, vg->variance(2.0), 1.66, 1e-14, "variance gamma variance");
    close(t, nig->mean(1.0), 0.75 / std::sqrt(3.75), 1e-14, "normal inverse Gaussian mean");
    close(t, nig->variance(1.0), 6.0 / std::pow(3.75, 1.5), 1e-14, "normal inverse Gaussian variance");
    close(t, jumps->mean(2.0), 3.0, 1e-14, "compound Poisson mean");
    const LevyProcess all = w->plus(*jumps);
    close(t, all.mean(2.0), 3.6, 1e-14, "mean of a sum");
    close(t, all.variance(2.0), 2.88 + 3.0, 1e-14, "variance of a sum");
    // -2 log(1 - i / 2) at u = 1.
    const auto psi = gamma->exponent(1.0);
    t.expect(psi && std::abs(*psi - std::complex{-std::log(1.25), 2.0 * std::atan(0.5)}) < 1e-14, "the gamma exponent");
    refused(t, LevyProcess::cauchy(0.0, 1.0).and_then([](const auto& c) { return c.mean(1.0); }), MathError::undefined_value, "Cauchy mean");
    refused(t, jumps->density(1.0, 1.0), MathError::not_converged, "a law with an atom");
    refused(t, LevyProcess::normal_inverse_gaussian(1.0, 1.0, 1.0), MathError::domain_error, "|b| = a");
    Rng rng = Rng::seeded(9);
    simulated(t, 20'000, 0.4, 1.66, "variance gamma at 2", [&] { return last(vg->path(std::array{0.4, 2.0}, rng)); });
    // The fourth central moment of variance gamma is 3 v^2 + 3 t c (s^4 + 4 s^2 d^2 c + 2 d^4 c^2) for
    // drift d, volatility s, rate c and variance v.
    const double fourth = 3.0 * 1.66 * 1.66 + 3.0 * (0.6561 + 4.0 * 0.81 * 0.04 * 0.5 + 2.0 * 0.0016 * 0.25);
    simulated(t, 20'000, 1.66, fourth - 1.66 * 1.66, "its variance at 2", [&] { return std::pow(last(vg->path(std::array{0.4, 2.0}, rng)) - 0.4, 2); });
    simulated(t, 20'000, *nig->mean(2.0), *nig->variance(2.0), "normal inverse Gaussian at 2", [&] { return last(nig->path(std::array{2.0}, rng)); });
    simulated(t, 10'000, 3.6, 5.88, "Brownian motion with jumps", [&] { return last(all.path(std::array{1.0, 2.0}, rng)); });
    simulated(t, 20'000, 2.0, 1.0, "gamma at 2", [&] { return last(gamma->path(std::array{2.0}, rng)); });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.processes")
        .test("poisson", poisson)
        .test("compound", compound)
        .test("renewal", renewal)
        .test("birth_death", birth_death)
        .test("branching", branching)
        .test("walks", walks)
        .test("brownian", brownian)
        .test("diffusions", diffusions)
        .test("gaussian", gaussian)
        .test("queues", queues)
        .test("levy", levy)
        .run();
}
