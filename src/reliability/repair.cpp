// Repairable systems and demonstration tests for nimblecas.reliability.
// @author Olumuyiwa Oluwasanmi

module nimblecas.reliability;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using Values = std::vector<double>;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> { return make_error<T>(e); }
auto finite(double v) -> Result<double> { return std::isfinite(v) ? Result<double>{v} : fail<double>(MathError::overflow); }

// The ages over the end, without a failure that ended the watch.
struct Watch {
    Values shares;
    std::size_t failures{};  // all
};
auto watched(std::span<const double> failures, double end) -> Result<Watch> {
    if (!(end > 0.0) || !std::isfinite(end) || !std::ranges::all_of(failures, [&](double t) { return t > 0.0 && t <= end; }) || !std::ranges::is_sorted(failures)) {
        return fail<Watch>();
    }
    Watch out{.shares = failures | std::views::transform([&](double t) { return t / end; }) | std::ranges::to<Values>(), .failures = failures.size()};
    if (!failures.empty() && failures.back() == end) {
        out.shares.pop_back();
    }
    return out.shares.empty() ? fail<Watch>(MathError::undefined_value) : Result<Watch>{std::move(out)};
}
// sum ln(end / t).
auto sum_of_logarithms(const Watch& w) -> double {
    return std::ranges::fold_left(w.shares, 0.0, [](double sum, double s) { return sum - std::log(s); });
}

}  // namespace

auto laplace_trend_test(std::span<const double> failures, double end) -> Result<TrendTest> {
    return watched(failures, end).and_then([](const Watch& w) {
        const double n = static_cast<double>(w.shares.size());
        const double sum = std::ranges::fold_left(w.shares, 0.0, [](double total, double s) { return total + (s - 0.5); });
        const double z = sum * std::sqrt(12.0 / n);
        return normal_two_sided(z).transform([&](double p) { return TrendTest{.statistic = z, .p_value = p}; });
    });
}
auto power_law_trend_test(std::span<const double> failures, double end) -> Result<TrendTest> {
    return watched(failures, end).and_then([](const Watch& w) {
        const double half = sum_of_logarithms(w);
        return gammainc_tails(static_cast<double>(w.shares.size()), half).transform([&](const TailPair& t) {
            return TrendTest{.statistic = 2.0 * half, .p_value = std::min(2.0 * std::min(t.lower, t.upper), 1.0)};
        });
    });
}

auto fit_power_law_process(std::span<const double> failures, double end, double confidence) -> Result<PowerLawFit> {
    if (!(confidence > 0.0 && confidence < 1.0)) {
        return fail<PowerLawFit>();
    }
    return watched(failures, end).and_then([&](const Watch& w) {
        const double sum = sum_of_logarithms(w);
        const double used = static_cast<double>(w.shares.size());
        if (w.shares.size() < 2 || sum == 0.0) {
            return fail<PowerLawFit>(MathError::undefined_value);
        }
        // 2 shape * sum is chi-squared with 2 `used` degrees of freedom.
        const double risk = 0.5 * (1.0 - confidence);
        return zip_results(gammainc_p_inverse(used, risk), gammainc_p_inverse(used, 1.0 - risk)).and_then(unpacked([&](double low, double high) {
            const double n = static_cast<double>(w.failures);
            const double shape = n / sum;
            const PowerLawFit fit{.shape = shape, .scale = end * std::exp(-std::log(n) / shape), .unbiased_shape = (used - 1.0) / sum, .lower_shape = low / sum, .upper_shape = high / sum, .rate = n * shape / end};
            return std::isfinite(shape) && std::isfinite(fit.rate) && std::isfinite(fit.upper_shape) ? Result<PowerLawFit>{fit} : fail<PowerLawFit>(MathError::overflow);
        }));
    });
}

auto mean_cumulative_function(std::span<const EventHistory> systems) -> Result<std::vector<MeanCumulativePoint>> {
    Values ages;
    for (const EventHistory& h : systems) {
        if (!std::isfinite(h.end) || h.end < 0.0 || !std::ranges::all_of(h.events, [&](double t) { return t >= 0.0 && t <= h.end; })) {
            return fail<std::vector<MeanCumulativePoint>>();
        }
        ages.append_range(h.events);
    }
    if (systems.empty()) {
        return fail<std::vector<MeanCumulativePoint>>();
    }
    std::ranges::sort(ages);
    const auto repeated = std::ranges::unique(ages);
    ages.erase(repeated.begin(), repeated.end());
    if (static_cast<double>(ages.size()) * static_cast<double>(systems.size()) > 1e7) {
        return fail<std::vector<MeanCumulativePoint>>(MathError::not_implemented);
    }
    Values deviations(systems.size());  // of each system from the mean, over the numbers at risk
    double mean = 0.0;
    std::vector<MeanCumulativePoint> out;
    for (const double age : ages) {
        const auto here = [&](const EventHistory& h) { return static_cast<double>(std::ranges::count(h.events, age)); };
        const auto at_risk = static_cast<std::size_t>(std::ranges::count_if(systems, [&](const EventHistory& h) { return h.end >= age; }));
        const double risk = static_cast<double>(at_risk);
        const double step = std::ranges::fold_left(systems, 0.0, [&](double sum, const EventHistory& h) { return sum + here(h); }) / risk;
        mean += step;
        double variance = 0.0;
        for (std::size_t i = 0; i < systems.size(); ++i) {
            if (systems[i].end >= age) {
                deviations[i] += (here(systems[i]) - step) / risk;
            }
            variance += deviations[i] * deviations[i];
        }
        out.push_back({.age = age, .at_risk = at_risk, .mean = mean, .variance = variance});
    }
    return out;
}

auto demonstration_units(double reliability, double confidence, std::int64_t failures) -> Result<std::int64_t> {
    if (!(reliability > 0.0 && reliability < 1.0) || !(confidence > 0.0 && confidence < 1.0) || failures < 0) {
        return fail<std::int64_t>();
    }
    if (failures > 1'000'000) {
        return fail<std::int64_t>(MathError::not_implemented);
    }
    // P(at most c failures among n) = I_R(n - c, c + 1) falls with n. An equality counts as reached in spite of rounding.
    const double risk = (1.0 - confidence) * (1.0 + 1e-13);
    const auto shown = [&](std::int64_t n) { return betainc(static_cast<double>(n - failures), static_cast<double>(failures + 1), reliability).transform([&](double p) { return p <= risk; }); };
    struct Search {
        std::int64_t low;   // too few units
        std::int64_t high;  // enough, once `bounded`
        bool bounded = false;
    };
    return try_while(Search{.low = failures, .high = failures + 1}, [](const Search& s) { return !s.bounded || s.high - s.low > 1; },
                     [&](Search s) {
                         const std::int64_t at = s.bounded ? s.low + (s.high - s.low) / 2 : s.high;
                         if (at > (std::int64_t{1} << 52U)) {
                             return fail<Search>(MathError::overflow);
                         }
                         return shown(at).transform([&](bool enough) {
                             if (enough) {
                                 return Search{.low = s.low, .high = at, .bounded = true};
                             }
                             return Search{.low = at, .high = s.bounded ? s.high : failures + 2 * (at - failures), .bounded = s.bounded};
                         });
                     })
        .transform([](const Search& s) { return s.high; });
}

auto proportion_limits(std::int64_t successes, std::int64_t trials, double confidence) -> Result<ConfidenceLimits> {
    if (successes < 0 || trials < 1 || successes > trials || !(confidence > 0.0 && confidence < 1.0)) {
        return fail<ConfidenceLimits>();
    }
    const double risk = 0.5 * (1.0 - confidence);
    const double s = static_cast<double>(successes);
    const double f = static_cast<double>(trials - successes);
    return zip_results(successes == 0 ? Result<double>{0.0} : betainc_inverse(s, f + 1.0, risk), successes == trials ? Result<double>{0.0} : betainc_inverse(f, s + 1.0, risk))
        .transform(unpacked([](double low, double rest) { return ConfidenceLimits{.lower = low, .upper = 1.0 - rest}; }));
}

auto rate_limits(std::int64_t failures, double total_time, double confidence, bool at_failure) -> Result<ConfidenceLimits> {
    if (failures < (at_failure ? 1 : 0) || !(total_time > 0.0) || !std::isfinite(total_time) || !(confidence > 0.0 && confidence < 1.0)) {
        return fail<ConfidenceLimits>();
    }
    const double risk = 0.5 * (1.0 - confidence);
    const double r = static_cast<double>(failures);
    return zip_results(failures == 0 ? Result<double>{0.0} : gammainc_p_inverse(r, risk), gammainc_p_inverse(at_failure ? r : r + 1.0, 1.0 - risk))
        .and_then(unpacked([&](double low, double high) { return finite(high / total_time).transform([&](double upper) { return ConfidenceLimits{.lower = low / total_time, .upper = upper}; }); }));
}

}  // namespace nimblecas
