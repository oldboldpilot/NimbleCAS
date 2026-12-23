// Queues with Poisson arrivals, and Lindley's recursion.
// @author Olumuyiwa Oluwasanmi

module nimblecas.processes;

import std;
import nimblecas.core;
import nimblecas.distributions;
import nimblecas.rng;
import :tools;

namespace nimblecas {

namespace {

constexpr std::int64_t kMaxServers = 10'000'000;

auto non_negative_time(const Distribution& x) -> bool { return x.support().lower.value_or(-kInf) >= 0.0; }

}  // namespace

auto erlang_b(std::int64_t servers, double load) -> Result<double> {
    return require(servers >= 0 && positive(load))
        .and_then([&] { return require(servers <= kMaxServers, MathError::not_implemented); })
        .transform([&] {
            double blocked = 1.0;
            for (std::int64_t n = 1; n <= servers; ++n) {
                blocked = load * blocked / (static_cast<double>(n) + load * blocked);
            }
            return blocked;
        });
}
auto erlang_c(std::int64_t servers, double load) -> Result<double> {
    const auto c = static_cast<double>(servers);
    return require(servers >= 1 && positive(load))
        .and_then([&] { return require(load < c, MathError::undefined_value); })
        .and_then([&] { return erlang_b(servers, load); })
        .transform([&](double blocked) { return c * blocked / (c - load + load * blocked); });
}
auto little_number(double arrival_rate, double mean_time) -> Result<double> {
    return require(not_negative(arrival_rate) && not_negative(mean_time)).and_then([&] { return finite(arrival_rate * mean_time); });
}

auto MarkovQueue::make(double arrival_rate, double service_rate, std::int64_t servers) -> Result<MarkovQueue> {
    return require(positive(arrival_rate) && positive(service_rate) && servers >= 1 && positive(arrival_rate / service_rate))
        .and_then([&] { return require(servers <= kMaxServers, MathError::not_implemented); })
        .and_then([&] { return require(arrival_rate / service_rate < static_cast<double>(servers), MathError::undefined_value); })
        .transform([&] { return MarkovQueue{arrival_rate, service_rate, servers, std::nullopt}; });
}
auto MarkovQueue::with_capacity(double arrival_rate, double service_rate, std::int64_t servers, std::int64_t capacity)
    -> Result<MarkovQueue> {
    return require(positive(arrival_rate) && positive(service_rate) && servers >= 1 && capacity >= servers &&
                   positive(arrival_rate / service_rate))
        .and_then([&] { return require(capacity <= kMaxServers, MathError::not_implemented); })
        .transform([&] { return MarkovQueue{arrival_rate, service_rate, servers, capacity}; });
}
// The equilibrium probabilities of all the states of a queue with a capacity.
auto MarkovQueue::weights() const -> std::vector<double> {
    const double load = arrival_ / service_;
    std::vector<double> all{1.0};
    double weight = 1.0;
    for (std::int64_t n = 1; n <= capacity_.value_or(servers_); ++n) {
        weight *= load / static_cast<double>(std::min(n, servers_));
        if (weight > 1e200) {
            std::ranges::transform(all, all.begin(), [](double v) { return v * 1e-200; });
            weight *= 1e-200;
        }
        all.push_back(weight);
    }
    const double total = std::ranges::fold_left(all, 0.0, std::plus<>{});
    std::ranges::transform(all, all.begin(), [total](double v) { return v / total; });
    return all;
}
auto MarkovQueue::state_probability(std::int64_t n) const -> Result<double> {
    return require(n >= 0).and_then([&]() -> Result<double> {
        if (capacity_) {
            return n > *capacity_ ? 0.0 : weights().at(static_cast<std::size_t>(n));
        }
        const double load = arrival_ / service_;
        const auto c = static_cast<double>(servers_);
        const auto k = static_cast<double>(n);
        return erlang_c(servers_, load).transform([&](double waiting) {
            // P(N >= servers) = waiting, and beyond the states fall geometrically.
            const double at_servers = std::log(waiting) + std::log1p(-load / c);
            return std::exp(at_servers + (n >= servers_ ? (k - c) * std::log(load / c)
                                                        : std::lgamma(c + 1.0) - std::lgamma(k + 1.0) - (c - k) * std::log(load)));
        });
    });
}
auto MarkovQueue::measures() const -> Result<QueueMeasures> {
    const double load = arrival_ / service_;
    const auto c = static_cast<double>(servers_);
    if (!capacity_) {
        return erlang_c(servers_, load).and_then([&](double waiting) {
            const double queue = waiting * load / (c - load);
            return finite(queue).transform([&](double number) {
                return QueueMeasures{.utilisation = load / c, .number = number + load, .number_waiting = number,
                                     .time = number / arrival_ + 1.0 / service_, .waiting_time = number / arrival_, .loss = 0.0};
            });
        });
    }
    const auto p = weights();
    double busy = 0.0;
    double queue = 0.0;
    double n = 0.0;
    for (const double weight : p) {
        busy += weight * std::min(n, c);
        queue += weight * std::max(n - c, 0.0);
        n += 1.0;
    }
    const double entering = arrival_ * std::ranges::fold_left(p | std::views::take(p.size() - 1), 0.0, std::plus<>{});
    return finite(queue / entering).transform([&](double wait) {
        return QueueMeasures{.utilisation = busy / c, .number = busy + queue, .number_waiting = queue,
                             .time = wait + 1.0 / service_, .waiting_time = wait, .loss = p.back()};
    });
}
auto MarkovQueue::waiting_survival(double t) const -> Result<double> {
    const double load = arrival_ / service_;
    const auto c = static_cast<double>(servers_);
    return require(not_negative(t)).and_then([&]() -> Result<double> {
        if (!capacity_) {
            return erlang_c(servers_, load).transform([&](double waiting) { return waiting * std::exp(-service_ * (c - load) * t); });
        }
        const auto p = weights();
        const double entering = std::ranges::fold_left(p | std::views::take(p.size() - 1), 0.0, std::plus<>{});
        // A customer who meets n >= servers others waits for n - servers + 1 services to end, which is
        // later than t if at most n - servers of them end by then.
        const double ended = c * service_ * t;
        const auto count = ended > 0.0 ? poisson_distribution(ended) : poisson_distribution(1.0);
        return count.and_then([&](const Distribution& services) {
            double sum = 0.0;
            double cdf = 0.0;
            double k = 0.0;
            for (const double weight : p | std::views::take(p.size() - 1) | std::views::drop(static_cast<std::size_t>(servers_))) {
                cdf = ended > 0.0 ? cdf + number(services.density(k)) : 1.0;
                sum += weight * std::min(cdf, 1.0);
                k += 1.0;
            }
            return finite(sum / entering);
        });
    });
}
auto MarkovQueue::time_survival(double t) const -> Result<double> {
    const double load = arrival_ / service_;
    return require(not_negative(t))
        .and_then([&] { return require(!capacity_, MathError::not_implemented); })
        .and_then([&] { return erlang_c(servers_, load); })
        .transform([&](double waiting) {
            // A wait at rate service (servers - load) and then a service: their two exponents may be equal.
            const double s = service_ * t;
            if (s > 1e300) {
                return 0.0;
            }
            const double x = s * (static_cast<double>(servers_) - 1.0 - load);
            return std::exp(-s) + waiting * s * (x >= 0.0 ? std::exp(-s) * decay_mean(x) : std::exp(-s - x) * decay_mean(-x));
        });
}

auto pollaczek_khinchine(double arrival_rate, const Distribution& service) -> Result<QueueMeasures> {
    return require(positive(arrival_rate) && non_negative_time(service)).and_then([&] { return service.mean(); }).and_then([&](double mean) {
        const double load = arrival_rate * mean;
        return require(load < 1.0, MathError::undefined_value).and_then([&] { return service.raw_moment(2); }).and_then([&](double second) {
            return finite(0.5 * arrival_rate * second / (1.0 - load)).transform([&](double wait) {
                return QueueMeasures{.utilisation = load, .number = load + arrival_rate * wait, .number_waiting = arrival_rate * wait,
                                     .time = wait + mean, .waiting_time = wait, .loss = 0.0};
            });
        });
    });
}
auto waiting_transform(double arrival_rate, const Distribution& service, double s) -> Result<double> {
    return require(positive(arrival_rate) && non_negative_time(service) && not_negative(s))
        .and_then([&] { return service.mean(); })
        .and_then([&](double mean) {
            const double load = arrival_rate * mean;
            return require(load < 1.0, MathError::undefined_value).and_then([&]() -> Result<double> {
                if (s == 0.0) {
                    return 1.0;
                }
                return service.expectation([s](double x) { return x * decay_mean(s * x); }).transform([&](double part) {
                    return (1.0 - load) / (1.0 - arrival_rate * part);
                });
            });
        });
}
auto simulate_waits(const Distribution& between_arrivals, const Distribution& service, std::size_t count, Rng& rng)
    -> Result<std::vector<double>> {
    return require(non_negative_time(between_arrivals) && non_negative_time(service)).and_then([&]() -> Result<std::vector<double>> {
        std::vector<double> waits;
        double wait = 0.0;
        for (std::size_t i = 0; i < count; ++i) {
            waits.push_back(wait);
            const auto next = service.sample(rng).and_then([&](double served) {
                return between_arrivals.sample(rng).and_then([&](double gap) { return finite(std::max(0.0, wait + served - gap)); });
            });
            if (!next) {
                return next.transform([](double) { return std::vector<double>{}; });
            }
            wait = *next;
        }
        return waits;
    });
}

}  // namespace nimblecas
