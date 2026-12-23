// Poisson processes, renewal functions, birth-death chains and branching processes.
// @author Olumuyiwa Oluwasanmi

module nimblecas.processes;

import std;
import nimblecas.core;
import nimblecas.distributions;
import nimblecas.quadrature;
import nimblecas.random_variables;
import nimblecas.rng;
import :tools;

namespace nimblecas {

namespace {

using Values = std::vector<double>;

auto draw_exponential(double rate, Rng& rng) -> double { return -std::log1p(-rng.next_unit()) / rate; }

}  // namespace

// --- Poisson ---

auto PoissonProcess::make(double rate) -> Result<PoissonProcess> {
    return require(positive(rate)).transform([&] { return PoissonProcess{rate}; });
}
auto PoissonProcess::count(double t) const -> Result<Distribution> {
    return require(positive(t)).and_then([&] { return poisson_distribution(rate_ * t); });
}
auto PoissonProcess::arrival(std::int64_t n) const -> Result<Distribution> {
    return require(n >= 1).and_then([&] { return gamma_distribution(static_cast<double>(n), 1.0 / rate_); });
}
auto PoissonProcess::count_given(double s, double t, std::int64_t n) const -> Result<Distribution> {
    return require(positive(s) && positive(t) && s < t && n >= 0).and_then([&] { return binomial_distribution(n, s / t); });
}
auto PoissonProcess::thinned(double p) const -> Result<PoissonProcess> {
    return require(p > 0.0 && p <= 1.0).and_then([&] { return make(rate_ * p); });
}
auto PoissonProcess::merged(const PoissonProcess& other) const -> Result<PoissonProcess> {
    return finite(rate_ + other.rate_).and_then(make);
}
auto PoissonProcess::arrivals(double horizon, Rng& rng) const -> Result<std::vector<double>> {
    return require(not_negative(horizon))
        .and_then([&] { return require(rate_ * horizon <= 1e8, MathError::not_implemented); })
        .transform([&] {
            Values times;
            for (double t = draw_exponential(rate_, rng); t <= horizon; t += draw_exponential(rate_, rng)) {
                times.push_back(t);
            }
            return times;
        });
}

auto InhomogeneousPoisson::make(RealFunction rate, std::vector<double> breakpoints) -> Result<InhomogeneousPoisson> {
    return require(static_cast<bool>(rate) && std::ranges::all_of(breakpoints, [](double b) { return std::isfinite(b); })).transform([&] {
        std::ranges::sort(breakpoints);
        breakpoints.erase(std::ranges::unique(breakpoints).begin(), breakpoints.end());
        return InhomogeneousPoisson{std::move(rate), std::move(breakpoints)};
    });
}
auto InhomogeneousPoisson::mean_count(double from, double to) const -> Result<double> {
    return require(std::isfinite(from) && std::isfinite(to) && from <= to).and_then([&]() -> Result<double> {
        if (from == to) {
            return 0.0;
        }
        QuadratureOptions options{.absolute = 1e-300, .relative = 1e-12};
        std::ranges::copy_if(breakpoints_, std::back_inserter(options.breakpoints), [&](double b) { return b > from && b < to; });
        const auto checked = [&](double t) {
            const double r = rate_(t);
            return r >= 0.0 ? r : kNan;
        };
        return integrate_adaptive(checked, from, to, options).transform([](const QuadratureResult& r) { return r.value; });
    });
}
auto InhomogeneousPoisson::count(double from, double to) const -> Result<Distribution> {
    return mean_count(from, to).and_then([](double mean) { return poisson_distribution(mean); });
}
auto InhomogeneousPoisson::arrival_cdf(std::int64_t n, double t) const -> Result<double> {
    return require(n >= 1 && not_negative(t)).and_then([&] { return mean_count(0.0, t); }).and_then([&](double mean) -> Result<double> {
        return mean == 0.0 ? Result<double>{0.0} : gamma_distribution(static_cast<double>(n), 1.0).and_then([&](const Distribution& d) {
            return d.cdf(mean);
        });
    });
}
auto InhomogeneousPoisson::arrivals(double horizon, double bound, Rng& rng) const -> Result<std::vector<double>> {
    return PoissonProcess::make(bound).and_then([&](const PoissonProcess& all) { return all.arrivals(horizon, rng); }).and_then([&](const Values& all) {
        Result<Values> kept{std::in_place};
        for (const double t : all) {
            const double rate = rate_(t);
            if (!(rate >= 0.0 && rate <= bound)) {
                return make_error<Values>(MathError::domain_error);
            }
            if (rng.next_unit() * bound < rate) {
                kept->push_back(t);
            }
        }
        return kept;
    });
}

auto CompoundPoisson::make(double rate, Distribution jump) -> Result<CompoundPoisson> {
    return require(positive(rate)).transform([&] { return CompoundPoisson{rate, std::move(jump)}; });
}
auto CompoundPoisson::mean(double t) const -> Result<double> {
    return require(not_negative(t)).and_then([&] { return jump_.mean(); }).and_then([&](double m) { return finite(rate_ * t * m); });
}
auto CompoundPoisson::variance(double t) const -> Result<double> {
    return require(not_negative(t)).and_then([&] { return jump_.raw_moment(2); }).and_then([&](double m) { return finite(rate_ * t * m); });
}
auto CompoundPoisson::cdf(double t, double x) const -> Result<double> {
    const double expected = rate_ * t;
    return require(not_negative(t) && std::isfinite(x))
        .and_then([&] { return require(expected <= 1e4, MathError::not_implemented); })
        .and_then([&]() -> Result<double> {
            // The sum over the number of jumps, up to where the remaining weight is below 1e-17.
            double sum = x >= 0.0 ? std::exp(-expected) : 0.0;
            if (expected == 0.0) {
                return sum;
            }
            return poisson_distribution(expected).and_then([&](const Distribution& count) {
                return count.survival_quantile(1e-17).and_then([&](double last) -> Result<double> {
                    Result<Distribution> total = jump_;
                    for (double n = 1.0; n <= last; n += 1.0) {
                        const auto term = total.and_then([&](const Distribution& s) { return s.cdf(x); }).and_then([&](double p) {
                            return count.density(n).transform([p](double weight) { return p * weight; });
                        });
                        if (!term) {
                            return term;
                        }
                        sum += *term;
                        if (n < last) {
                            total = total.and_then([&](const Distribution& s) { return closed_combination(Combination::sum, s, jump_); });
                        }
                    }
                    return std::min(sum, 1.0);
                });
            });
        });
}
auto CompoundPoisson::masses(double t, std::size_t count) const -> Result<std::vector<double>> {
    const double expected = rate_ * t;
    const double lowest = jump_.support().lower.value_or(-kInf);
    return require(not_negative(t) && jump_.is_discrete() && lowest >= 0.0)
        .and_then([&] { return require(expected <= 700.0 && count >= 1 && count <= 20'000, MathError::not_implemented); })
        .and_then([&]() -> Result<Values> {
            Values jump;
            double total = 0.0;
            for (std::size_t j = 0; j < count; ++j) {
                const auto mass = jump_.density(static_cast<double>(j));
                if (!mass) {
                    return mass.transform([](double) { return Values{}; });
                }
                jump.push_back(*mass);
                total += *mass;
            }
            // Mass between the integers shows as a CDF above the sum.
            return jump_.cdf(static_cast<double>(count - 1)).and_then([&](double all) -> Result<Values> {
                if (std::abs(all - total) > 1e-9) {
                    return make_error<Values>(MathError::domain_error);
                }
                Values result{std::exp(-expected * (1.0 - jump.front()))};
                for (std::size_t n = 1; n < count; ++n) {
                    double sum = 0.0;
                    double j = 1.0;
                    for (const auto& [f, g] : std::views::zip(jump | std::views::drop(1), result | std::views::reverse)) {
                        sum += j * f * g;
                        j += 1.0;
                    }
                    result.push_back(expected / static_cast<double>(n) * sum);
                }
                return result;
            });
        });
}
auto CompoundPoisson::path(std::span<const double> times, Rng& rng) const -> Result<std::vector<double>> {
    return walk_path(times, 0.0, [&](double at, double step) {
        return poisson_distribution(rate_ * step).and_then([&](const Distribution& d) { return d.sample(rng); }).and_then([&](double jumps) {
            Result<double> sum = at;
            for (double n = 0.0; sum && n < jumps; n += 1.0) {
                sum = jump_.sample(rng).and_then([&](double v) { return finite(*sum + v); });
            }
            return sum;
        });
    });
}

// --- Renewal ---

namespace {

// Waits on the positive integers: m(n) = the sum of f(k) (1 + m(n - k)) over k <= n.
auto lattice_renewals(const Distribution& wait, double t) -> Result<double> {
    const double last = std::floor(t);
    return require(last <= 20'000.0, MathError::not_implemented).and_then([&]() -> Result<double> {
        Values mass;
        for (double k = 1.0; k <= last; k += 1.0) {
            const auto f = wait.density(k);
            if (!f) {
                return f;
            }
            mass.push_back(*f);
        }
        return wait.cdf(last).and_then([&](double all) -> Result<double> {
            if (std::abs(all - std::ranges::fold_left(mass, 0.0, std::plus<>{})) > 1e-9) {
                return make_error<double>(MathError::domain_error);
            }
            Values m{0.0};
            for (std::size_t n = 0; n < mass.size(); ++n) {
                double sum = 0.0;
                for (const auto& [f, before] : std::views::zip(mass, m | std::views::reverse)) {
                    sum += f * (1.0 + before);
                }
                m.push_back(sum);
            }
            return m.back();
        });
    });
}

// The sum of the CDFs of gamma(n shape) at x.
auto gamma_renewals(double shape, double x) -> Result<double> {
    // The Laplace transform has the poles (1 + s)^shape = 1 and a cut from s = -1. Beyond the double pole
    // at 0, which gives the asymptote, they all add less than exp(-45).
    const double angle = shape > 2.0 ? 2.0 * kPi / shape : kPi;
    const double nearest = 2.0 * std::pow(std::sin(0.5 * angle), 2);
    if (x * std::min(nearest, 1.0) > 45.0) {
        return finite(x / shape + 0.5 * (1.0 / shape - 1.0));
    }
    double sum = 0.0;
    double before = 1.0;
    for (int n = 1; n <= 1'000'000; ++n) {
        const auto term = gamma_distribution(shape * n, 1.0).and_then([x](const Distribution& d) { return d.cdf(x); });
        if (!term) {
            return term;
        }
        sum += *term;
        // Past the mean the terms fall faster than a geometric series.
        const double ratio = *term / before;
        if (*term == 0.0 || (shape * n > x && ratio < 1.0 && *term * ratio < 1e-16 * sum * (1.0 - ratio))) {
            return sum;
        }
        before = *term;
    }
    return make_error<double>(MathError::not_converged);
}

// The renewal equation m = F + m * dF by the midpoint rule for the Stieltjes integral, with n steps.
auto stepped_renewals(const Distribution& wait, double t, std::size_t n) -> Result<double> {
    const double h = t / static_cast<double>(n);
    Values whole;  // F(i h), i = 1 .. n
    Values half;   // F((i - 1/2) h)
    for (std::size_t i = 1; i <= n; ++i) {
        const auto at = static_cast<double>(i);
        const auto pair = wait.cdf(at * h).and_then([&](double a) {
            return wait.cdf((at - 0.5) * h).transform([a](double b) { return std::pair{a, b}; });
        });
        if (!pair) {
            return pair.transform([](const auto& p) { return p.first; });
        }
        whole.push_back(pair->first);
        half.push_back(pair->second);
    }
    Values steps;  // m(i h) - m((i - 1) h)
    double m = 0.0;
    for (const double f : whole) {
        double sum = f - half.front() * m;
        for (const auto& [step, g] : std::views::zip(steps | std::views::reverse, half | std::views::drop(1))) {
            sum += step * g;
        }
        const double next = sum / (1.0 - half.front());
        steps.push_back(next - m);
        m = next;
    }
    return m;
}

}  // namespace

auto renewal_function(const Distribution& wait, double t) -> Result<double> {
    const double lowest = wait.support().lower.value_or(-kInf);
    const auto p = wait.parameters();
    const std::string name = wait.to_string();
    return require(not_negative(t) && lowest >= 0.0)
        .and_then([&] { return wait.cdf(0.0); })
        .and_then([](double zero) { return require(zero == 0.0); })
        .and_then([&]() -> Result<double> {
            if (t == 0.0) {
                return 0.0;
            }
            if (wait.is_discrete()) {
                return lattice_renewals(wait, t);
            }
            if (name.starts_with("exponential(")) {
                return finite(p.front() * t);
            }
            if (name.starts_with("gamma(")) {
                return gamma_renewals(p.front(), t / p.back());
            }
            if (name.starts_with("chi_squared(")) {
                return gamma_renewals(0.5 * p.front(), 0.5 * t);
            }
            // The error is a power series in the square of the step for a smooth density.
            Values row;
            for (std::size_t n = 64; n <= 8192; n *= 2) {
                const auto next = stepped_renewals(wait, t, n);
                if (!next) {
                    return next;
                }
                Values refined{*next};
                double power = 1.0;
                for (const double before : row) {
                    power *= 4.0;
                    refined.push_back(refined.back() + (refined.back() - before) / (power - 1.0));
                }
                // The last two extrapolations must agree twice over.
                if (row.size() >= 2 && std::abs(refined.back() - row.back()) <= 1e-7 * std::abs(refined.back()) &&
                    std::abs(refined.back() - refined.at(refined.size() - 2)) <= 1e-7 * std::abs(refined.back())) {
                    return refined.back();
                }
                row = std::move(refined);
            }
            return make_error<double>(MathError::not_converged);
        });
}
auto renewal_asymptote(const Distribution& wait, double t) -> Result<double> {
    return require(not_negative(t) && !wait.is_discrete() && wait.support().lower.value_or(-kInf) >= 0.0)
        .and_then([&] { return wait.mean(); })
        .and_then([&](double m) {
            return wait.variance().and_then([&](double v) { return finite(t / m + 0.5 * (v / m / m - 1.0)); });
        });
}

// --- Birth and death ---

namespace {

// log(sum of exp).
auto log_total(const Values& logs) -> double {
    const double top = std::ranges::max(logs);
    return top + std::log(std::ranges::fold_left(logs, 0.0, [top](double sum, double v) { return sum + std::exp(v - top); }));
}

}  // namespace

auto BirthDeathChain::make(std::vector<double> births, std::vector<double> deaths) -> Result<BirthDeathChain> {
    return require(births.size() == deaths.size() && !births.empty() && std::ranges::all_of(births, positive) &&
                   std::ranges::all_of(deaths, positive))
        .and_then([&] { return require(births.size() < 10'000, MathError::not_implemented); })
        .transform([&] { return BirthDeathChain{std::move(births), std::move(deaths)}; });
}
auto BirthDeathChain::transient(std::size_t start, double t) const -> Result<std::vector<double>> {
    Values up = births_;
    up.push_back(0.0);
    Values down{0.0};
    down.append_range(deaths_);
    const double rate = std::ranges::max(std::views::zip_transform(std::plus<>{}, up, down));
    return require(start < size() && not_negative(t))
        .and_then([&] { return require(static_cast<double>(size()) * rate * t <= 1e8, MathError::not_implemented); })
        .and_then([&]() -> Result<Values> {
            Values state(size(), 0.0);
            state.at(start) = 1.0;
            const double jumps = rate * t;
            if (jumps == 0.0) {
                return state;
            }
            return poisson_distribution(jumps).and_then([&](const Distribution& count) {
                return count.survival_quantile(1e-17).and_then([&](double last) -> Result<Values> {
                    Values result(size(), 0.0);
                    for (double n = 0.0; n <= last; n += 1.0) {
                        double weight = number(count.density(n));
                        const Values before = state;
                        double from_below = 0.0;
                        for (auto [i, total] : std::views::enumerate(result)) {
                            const auto k = static_cast<std::size_t>(i);
                            const double here = state.at(k);
                            total += weight * here;
                            const std::size_t after = k + 1;
                            const double from_above = after < size() ? state.at(after) * (down.at(after) / rate) : 0.0;
                            const double leaving = here * (up.at(k) / rate);
                            state.at(k) = here * std::max(0.0, 1.0 - (up.at(k) + down.at(k)) / rate) + from_below + from_above;
                            from_below = leaving;
                        }
                        if (state == before) {
                            // In equilibrium: the same state for all the jumps to come.
                            weight = number(count.survival(n));
                            for (auto [total, p] : std::views::zip(result, state)) {
                                total += weight * p;
                            }
                            break;
                        }
                    }
                    return result;
                });
            });
        });
}
auto BirthDeathChain::stationary() const -> std::vector<double> {
    Values logs{0.0};
    for (const auto& [up, down] : std::views::zip(births_, deaths_)) {
        logs.push_back(logs.back() + std::log(up / down));
    }
    const double total = log_total(logs);
    return logs | std::views::transform([total](double v) { return std::exp(v - total); }) | std::ranges::to<Values>();
}
auto BirthDeathChain::mean_hitting_time(std::size_t from, std::size_t to) const -> Result<double> {
    return require(from < size() && to < size()).and_then([&] {
        // The mean time of one step in the right direction, from the end of the chain that lies behind.
        const auto total = [](const auto& forward, const auto& back, std::size_t first, std::size_t last) {
            double step = 0.0;
            double sum = 0.0;
            double behind = 0.0;  // the rate from the present state away from the target
            std::size_t state = 0;
            for (const auto& [ahead, next_behind] : std::views::zip(forward, back)) {
                step = (1.0 + behind * step) / ahead;
                sum += state >= first && state < last ? step : 0.0;
                behind = next_behind;
                ++state;
            }
            return sum;
        };
        return finite(from <= to ? total(births_, deaths_, from, to)
                                 : total(deaths_ | std::views::reverse, births_ | std::views::reverse, size() - 1 - from, size() - 1 - to));
    });
}
auto BirthDeathChain::up_probability(std::size_t bottom, std::size_t start, std::size_t top) const -> Result<double> {
    return require(bottom <= start && start <= top && bottom < top && top < size()).transform([&] {
        // h(i + 1) - h(i) is proportional to the product of death over birth rates from bottom + 1 to i.
        Values logs{0.0};
        for (const auto& [down, up] : std::views::zip(deaths_ | std::views::drop(bottom), births_ | std::views::drop(bottom + 1)) |
                                          std::views::take(top - bottom - 1)) {
            logs.push_back(logs.back() + std::log(down / up));
        }
        if (start == bottom) {
            return 0.0;
        }
        const double all = log_total(logs);
        logs.resize(start - bottom);
        return std::exp(log_total(logs) - all);
    });
}

// --- Branching ---

namespace {

// a * b up to the size of a. b may be shorter.
auto truncated_product(const Values& a, const Values& b) -> Values {
    Values c(a.size(), 0.0);
    auto rest = std::span{c};
    for (const double factor : b | std::views::take(a.size())) {
        if (factor != 0.0) {
            for (auto [sum, v] : std::views::zip(rest, a)) {
                sum += factor * v;
            }
        }
        rest = rest.subspan(1);
    }
    return c;
}
auto generating(const Values& p, double s) -> double {
    return std::ranges::fold_right(p, 0.0, [s](double c, double sum) { return c + s * sum; });
}
auto resized(Values v, std::size_t count) -> Values {
    v.resize(count, 0.0);
    return v;
}

}  // namespace

auto BranchingProcess::make(std::vector<double> offspring) -> Result<BranchingProcess> {
    const double total = std::ranges::fold_left(offspring, 0.0, std::plus<>{});
    return require(!offspring.empty() && std::ranges::all_of(offspring, not_negative) && std::abs(total - 1.0) <= 1e-12)
        .and_then([&] { return require(offspring.size() <= 1000, MathError::not_implemented); })
        .transform([&] {
            std::ranges::transform(offspring, offspring.begin(), [total](double p) { return p / total; });
            return BranchingProcess{std::move(offspring)};
        });
}
auto BranchingProcess::offspring_mean() const -> double {
    double k = 0.0;
    return std::ranges::fold_left(p_, 0.0, [&k](double sum, double p) { return sum + p * k++; });
}
auto BranchingProcess::offspring_variance() const -> double {
    const double m = offspring_mean();
    double k = -m;
    return std::ranges::fold_left(p_, 0.0, [&k](double sum, double p) {
        const double v = k++;
        return sum + p * v * v;
    });
}
auto BranchingProcess::mean(std::int64_t n) const -> Result<double> {
    return require(n >= 0).and_then([&] { return finite(std::pow(offspring_mean(), static_cast<double>(n))); });
}
auto BranchingProcess::variance(std::int64_t n) const -> Result<double> {
    return require(n >= 0).and_then([&]() -> Result<double> {
        const double m = offspring_mean();
        const auto generations = static_cast<double>(n);
        if (n == 0 || m == 0.0) {
            return 0.0;
        }
        // s^2 m^(n - 1) (1 + m + ... + m^(n - 1))
        const double sum = m == 1.0 ? generations : std::expm1(generations * std::log(m)) / (m - 1.0);
        return finite(offspring_variance() * std::pow(m, generations - 1.0) * sum);
    });
}
auto BranchingProcess::extinction_probability() const -> Result<double> {
    if (p_.front() == 0.0) {
        return 0.0;
    }
    // (f(s) - s) / (1 - s) = 1 - the sum of P(more than k children) s^k. Without the root at s = 1 the
    // other one is well separated, and Newton's method falls to it from s = 1.
    Values more;
    double beyond = 0.0;
    for (const double p : p_ | std::views::drop(1) | std::views::reverse) {
        beyond += p;
        more.push_back(beyond);
    }
    std::ranges::reverse(more);
    double s = 1.0;
    for (int i = 0; i < 200; ++i) {
        double value = 0.0;
        double slope = 0.0;
        for (const double c : more | std::views::reverse) {
            slope = slope * s + value;
            value = value * s + c;
        }
        if (i == 0 && value <= 1.0) {
            return 1.0;  // at most one child on average
        }
        const double next = s - (value - 1.0) / slope;
        if (!(next < s)) {
            return s;
        }
        s = next;
    }
    return make_error<double>(MathError::not_converged);
}
auto BranchingProcess::extinct_by(std::int64_t n) const -> Result<double> {
    return require(n >= 0).and_then([&] { return require(n <= 10'000'000, MathError::not_implemented); }).transform([&] {
        double s = 0.0;
        for (std::int64_t i = 0; i < n; ++i) {
            const double next = generating(p_, s);
            if (next == s) {
                break;
            }
            s = next;
        }
        return s;
    });
}
auto BranchingProcess::generation_masses(std::int64_t n, std::size_t count) const -> Result<std::vector<double>> {
    const double work = static_cast<double>(n) * static_cast<double>(p_.size()) * static_cast<double>(count) * static_cast<double>(count);
    return require(n >= 0 && count >= 1)
        .and_then([&] { return require(n <= 1000 && count <= 2000 && work <= 2e10, MathError::not_implemented); })
        .transform([&] {
            Values s = resized({0.0, 1.0}, count);
            for (std::int64_t i = 0; i < n; ++i) {
                // The generating function of the offspring at the series s, by Horner's rule.
                Values sum(count, 0.0);
                for (const double p : p_ | std::views::reverse) {
                    sum = truncated_product(sum, s);
                    sum.front() += p;
                }
                s = std::move(sum);
            }
            return s;
        });
}
auto BranchingProcess::family_masses(std::size_t count) const -> Result<std::vector<double>> {
    return require(count >= 1).and_then([&] { return require(count <= 2000, MathError::not_implemented); }).transform([&] {
        // Dwass: P(family = n) = P(n independent offspring numbers add to n - 1) / n.
        Values power = resized({1.0}, count);
        Values result{0.0};
        for (std::size_t n = 1; n < count; ++n) {
            power = truncated_product(power, p_);
            const std::size_t children = n - 1;
            result.push_back(power.at(children) / static_cast<double>(n));
        }
        return result;
    });
}
auto BranchingProcess::path(std::size_t generations, Rng& rng) const -> Result<std::vector<std::int64_t>> {
    std::vector<std::int64_t> sizes{1};
    for (std::size_t g = 0; g < generations; ++g) {
        std::int64_t next = 0;
        for (std::int64_t i = 0; i < sizes.back(); ++i) {
            double u = rng.next_unit();
            std::int64_t children = 0;
            for (const double p : p_ | std::views::take(p_.size() - 1)) {
                if (u < p) {
                    break;
                }
                u -= p;
                ++children;
            }
            next += children;
            if (next > 10'000'000) {
                return make_error<std::vector<std::int64_t>>(MathError::not_implemented);
            }
        }
        sizes.push_back(next);
    }
    return sizes;
}

}  // namespace nimblecas
