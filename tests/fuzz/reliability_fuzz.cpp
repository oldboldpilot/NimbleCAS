// Fuzz tests for nimblecas.reliability (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws: sums over all states of a few events, the minimal sets by trying all sets, coverage of the limits by exact sums, and
// what a change of the unit of time does.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.railway;
import nimblecas.reliability;

using namespace nimblecas;

namespace {

using Values = std::vector<double>;
using Sets = std::vector<std::vector<std::size_t>>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto near(double a, double b, double tolerance = 1e-12) -> bool { return std::abs(a - b) <= tolerance * std::max({1e-300, std::abs(a), std::abs(b)}); }

struct Tree {
    std::size_t events{};
    std::vector<SystemGate> gates;
    // The top in the state whose bit i says whether event i happens.
    [[nodiscard]] auto top(std::uint32_t state) const -> bool {
        std::vector<bool> known;
        for (std::size_t i = 0; i < events; ++i) {
            known.push_back((state >> i & 1U) != 0);
        }
        for (const SystemGate& g : gates) {
            known.push_back(static_cast<std::size_t>(std::ranges::count_if(g.inputs, [&](std::size_t i) { return known[i]; })) >= g.least);
        }
        return known.back();
    }
};
auto tree_of(fuzz::Source& s) -> Tree {
    Tree t{.events = 1 + s.below(6), .gates = {}};
    const std::size_t gates = 1 + s.below(5);
    for (std::size_t g = 0; g < gates; ++g) {
        SystemGate gate;
        for (std::size_t i = 0; i < t.events + g; ++i) {
            if (s.chance(0.45)) {
                gate.inputs.push_back(i);
            }
        }
        if (gate.inputs.empty()) {
            gate.inputs.push_back(s.below(t.events + g));
        }
        gate.least = 1 + s.below(gate.inputs.size());
        t.gates.push_back(std::move(gate));
    }
    return t;
}
auto chances(fuzz::Source& s, std::size_t n) -> Values {
    Values p(n);
    std::ranges::generate(p, [&] { return s.chance(0.2) ? 1e-9 * s.unit() : s.unit(); });
    return p;
}
// The sum of the probabilities of the states with this property.
template <class Property>
auto total(const Values& p, Property property) -> double {
    double sum = 0.0;
    for (std::uint32_t state = 0; state < (1U << p.size()); ++state) {
        if (property(state)) {
            double weight = 1.0;
            for (std::size_t i = 0; i < p.size(); ++i) {
                weight *= (state >> i & 1U) != 0 ? p[i] : 1.0 - p[i];
            }
            sum += weight;
        }
    }
    return sum;
}
auto bits(const std::vector<std::size_t>& set) -> std::uint32_t {
    return std::ranges::fold_left(set, 0U, [](std::uint32_t b, std::size_t i) { return b | 1U << i; });
}

auto states(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Tree t = tree_of(s);
    const Values p = chances(s, t.events);
    const std::uint32_t all = (1U << t.events) - 1U;
    const auto top = [&](std::uint32_t state) { return t.top(state); };
    return EventSystem::from_gates(t.events, t.gates)
        .and_then([&](const EventSystem& system) {
            return zip_results(system.probability(p), system.minimal_sets(), system.preventing_sets(), system.happens(std::vector<bool>(t.events, true)))
                .transform(unpacked([&](double probability, const Sets& makes, const Sets& prevents, bool always) {
                    if (!near(probability, total(p, top)) || always != t.top(all)) {
                        return fuzz::Verdict{"the probability of the top"};
                    }
                    // A set is minimal when the top happens with it, and not without any of its events.
                    std::size_t count = 0;
                    std::size_t dual_count = 0;
                    for (std::uint32_t set = 0; set <= all; ++set) {
                        const auto minimal = [&](auto f) {
                            return f(set) && std::ranges::none_of(std::views::iota(std::size_t{0}, t.events), [&](std::size_t i) { return (set >> i & 1U) != 0 && f(set & ~(1U << i)); });
                        };
                        count += minimal(top) ? 1 : 0;
                        dual_count += minimal([&](std::uint32_t failed) { return !t.top(all & ~failed); }) ? 1 : 0;
                    }
                    const bool good = count == makes.size() && dual_count == prevents.size() && std::ranges::all_of(makes, [&](const auto& m) { return t.top(bits(m)); }) &&
                                      std::ranges::none_of(prevents, [&](const auto& m) { return t.top(all & ~bits(m)); });
                    return holds(good, "the minimal sets");
                }));
        })
        .value_or("an error");
}
auto importances(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Tree t = tree_of(s);
    const Values p = chances(s, t.events);
    return EventSystem::from_gates(t.events, t.gates)
        .and_then([&](const EventSystem& system) { return zip_results(system.importance(p), system.minimal_sets()); })
        .transform(unpacked([&](const std::vector<EventImportance>& importance, const Sets& sets) {
            const double top = total(p, [&](std::uint32_t state) { return t.top(state); });
            for (std::size_t i = 0; i < t.events; ++i) {
                Values with = p;
                Values without = p;
                with[i] = 1.0;
                without[i] = 0.0;
                const double high = total(with, [&](std::uint32_t state) { return t.top(state); });
                const double low = total(without, [&](std::uint32_t state) { return t.top(state); });
                const double through = total(p, [&](std::uint32_t state) {
                    return std::ranges::any_of(sets, [&](const auto& m) { return std::ranges::contains(m, i) && (state & bits(m)) == bits(m); });
                });
                const EventImportance& e = importance[i];
                if (std::abs(e.birnbaum - (high - low)) > 1e-12 * high || !near(e.achievement, high / top) || !near(e.prevented, low / top) || !near(e.fussell_vesely, through / top) ||
                    std::abs(e.criticality - (high - low) * p[i] / top) > 1e-12 * high / top) {
                    return fuzz::Verdict{"a measure"};
                }
            }
            return fuzz::pass();
        }))
        .value_or("an error");
}
auto lines(std::uint64_t seed, std::size_t k) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Values p = chances(s, 1 + s.below(9));
    return zip_results(success_count_law(p), run_probability(p, k))
        .transform(unpacked([&](const Values& law, double run) {
            for (std::size_t c = 0; c < law.size(); ++c) {
                if (!near(law[c], total(p, [&](std::uint32_t state) { return static_cast<std::size_t>(std::popcount(state)) == c; }))) {
                    return fuzz::Verdict{"the count"};
                }
            }
            const double want = total(p, [&](std::uint32_t state) {
                std::size_t length = 0;
                std::size_t longest = 0;
                for (std::size_t i = 0; i < p.size(); ++i) {
                    length = (state >> i & 1U) != 0 ? length + 1 : 0;
                    longest = std::max(longest, length);
                }
                return longest >= k;
            });
            return holds(near(run, want), "a run");
        }))
        .value_or("an error");
}
auto binomial(std::int64_t n, std::int64_t most, double p) -> double {
    double term = std::pow(1.0 - p, static_cast<double>(n));
    double sum = 0.0;
    for (std::int64_t k = 0; k <= most; ++k) {
        sum += term;
        term *= static_cast<double>(n - k) / static_cast<double>(k + 1) * p / (1.0 - p);
    }
    return sum;
}
// The chance of so few failures is within the risk for that many units, and not for one less.
auto units(double reliability, double confidence, std::int64_t failures) -> fuzz::Verdict {
    return demonstration_units(reliability, confidence, failures)
        .transform([&](std::int64_t n) {
            const double risk = 1.0 - confidence;
            return holds(binomial(n, failures, 1.0 - reliability) <= risk * (1.0 + 1e-10) && (n == failures + 1 || binomial(n - 1, failures, 1.0 - reliability) > risk * (1.0 - 1e-10)), "the smallest number");
        })
        .value_or("an error");
}
// At each limit the tail beyond the count has the risk asked for.
auto limits(std::int64_t trials, std::int64_t part, double confidence) -> fuzz::Verdict {
    const std::int64_t successes = part % (trials + 1);
    const double risk = 0.5 * (1.0 - confidence);
    const double count = static_cast<double>(successes);
    const auto poisson = [](std::int64_t most, double mean) {
        double term = std::exp(-mean);
        double sum = 0.0;
        for (std::int64_t k = 0; k <= most; ++k) {
            sum += term;
            term *= mean / static_cast<double>(k + 1);
        }
        return sum;
    };
    return zip_results(proportion_limits(successes, trials, confidence), rate_limits(successes, 7.0, confidence))
        .transform(unpacked([&](const ConfidenceLimits& p, const ConfidenceLimits& r) {
            const bool low = successes == 0 ? p.lower == 0.0 && r.lower == 0.0
                                            : near(1.0 - binomial(trials, successes - 1, p.lower), risk, 1e-7) && near(1.0 - poisson(successes - 1, 7.0 * r.lower), risk, 1e-7);
            const bool high = (successes == trials ? p.upper == 1.0 : near(binomial(trials, successes, p.upper), risk, 1e-7)) && near(poisson(successes, 7.0 * r.upper), risk, 1e-7);
            return holds(low && high && p.lower <= count / static_cast<double>(trials) && count / static_cast<double>(trials) <= p.upper, "the risks");
        }))
        .value_or("an error");
}
// With ages t^(1/a) the shape is a times as large, and the unit of time changes nothing but the scale and the rate.
auto growth(std::uint64_t seed, double a, double unit) -> fuzz::Verdict {
    fuzz::Source s(seed);
    Values ages(3 + s.below(20));
    std::ranges::generate(ages, [&] { return 0.001 + 0.99 * s.unit(); });
    std::ranges::sort(ages);
    const double end = s.chance(0.5) ? 1.0 : ages.back();
    Values changed = ages;
    std::ranges::transform(changed, changed.begin(), [&](double t) { return unit * std::pow(t, 1.0 / a); });
    const double changed_end = end == 1.0 ? unit : changed.back();
    return zip_results(fit_power_law_process(ages, end), fit_power_law_process(changed, changed_end), power_law_trend_test(ages, end), power_law_trend_test(changed, changed_end), laplace_trend_test(ages, end))
        .transform(unpacked([&](const PowerLawFit& f, const PowerLawFit& g, const TrendTest& c, const TrendTest& d, const TrendTest& l) {
            const double n = static_cast<double>(ages.size());
            const bool same = near(g.shape, a * f.shape, 1e-9) && near(g.unbiased_shape, a * f.unbiased_shape, 1e-9) && near(g.lower_shape, a * f.lower_shape, 1e-9) && near(c.statistic, a * d.statistic, 1e-9);
            // The expected number of failures at the end is their number.
            const bool number = near(std::pow(end / f.scale, f.shape), n, 1e-9) && near(f.rate, n * f.shape / end, 1e-12);
            return holds(same && number && f.lower_shape < f.upper_shape && l.p_value > 0.0 && l.p_value <= 1.0, "the change of time");
        }))
        .value_or("an error");
}
// Systems watched to one end: the mean at the end is the number of events per system, and the variance that of the counts.
auto cumulative(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    std::vector<EventHistory> systems(1 + s.below(8));
    double events = 0.0;
    double squares = 0.0;
    for (EventHistory& h : systems) {
        h.end = 5.0;
        h.events.resize(s.below(6));
        std::ranges::generate(h.events, [&] { return std::floor(12.0 * s.unit()) / 2.4; });
        const double count = static_cast<double>(h.events.size());
        events += count;
        squares += count * count;
    }
    const double n = static_cast<double>(systems.size());
    return mean_cumulative_function(systems)
        .transform([&](const std::vector<MeanCumulativePoint>& m) {
            return m.empty() ? holds(events == 0.0, "no event")
                             : holds(near(m.back().mean, events / n) && std::abs(m.back().variance - (squares / n - events * events / n / n) / n) <= 1e-12 * squares && std::ranges::is_sorted(m, {}, &MeanCumulativePoint::mean), "the end");
        })
        .value_or("an error");
}
auto working(double failure, double repair, double t) -> fuzz::Verdict {
    const double h = 1e-5;
    return zip_results(availability(failure, repair, t), availability(failure, repair, t + h), availability(failure, repair, 1e9))
        .transform(unpacked([&](double a, double b, double late) {
            // The rate of change is repair (1 - A) - failure A.
            return holds(std::abs((b - a) / h - (repair * (1.0 - a) - failure * a)) < 1e-3 && near(late, repair / (failure + repair)), "the equation of the rates");
        }))
        .value_or("an error");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto small = fuzz::mapped(fuzz::integers(1, 5), [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto any = fuzz::any_real();
    const auto share = fuzz::mixed(fuzz::reals(0.0, 1.0), any, 0.1);
    const auto many = fuzz::vectors_of(fuzz::mixed(fuzz::reals(0.0, 9.0), any, 0.05), 0, 8);
    const auto sorted = fuzz::mapped(many, [](Values v) {
        std::erase_if(v, [](double x) { return std::isnan(x); });
        std::ranges::sort(v);
        return v;
    });
    return fuzz::Suite("fuzz: nimblecas.reliability", 200)
        .law("states", states, seeds)
        .law("importances", importances, seeds)
        .function("success_count_law", lines, seeds, small)
        .function("run_probability", lines, seeds, small)
        .function("demonstration_units", units, fuzz::reals(0.02, 0.995), fuzz::reals(0.01, 0.99), fuzz::integers(0, 4))
        .function("proportion_limits", limits, fuzz::integers(1, 60), fuzz::integers(0, 60), fuzz::reals(0.1, 0.99))
        .function("rate_limits", limits, fuzz::integers(1, 60), fuzz::integers(0, 60), fuzz::reals(0.1, 0.99))
        .function("fit_power_law_process", growth, seeds, fuzz::reals(0.3, 4.0), fuzz::reals(0.01, 100.0))
        .function("power_law_trend_test", growth, seeds, fuzz::reals(0.3, 4.0), fuzz::reals(0.01, 100.0))
        .function("laplace_trend_test", growth, seeds, fuzz::reals(0.3, 4.0), fuzz::reals(0.01, 100.0))
        .function("mean_cumulative_function", cumulative, seeds)
        .function("availability", working, fuzz::reals(0.01, 3.0), fuzz::reals(0.01, 3.0), fuzz::reals(0.0, 5.0))
        .function("success_count_law", success_count_law, fuzz::vectors_of(share, 0, 6))
        .function("run_probability", run_probability, fuzz::vectors_of(share, 0, 6), small)
        .function("availability", availability)
        .function("demonstration_units", demonstration_units, share, share, fuzz::integers(-1, 9))
        .function("proportion_limits", proportion_limits, fuzz::integers(-1, 40), fuzz::integers(-1, 60), share)
        .function("rate_limits", rate_limits, fuzz::integers(-1, 40), fuzz::mixed(fuzz::reals(0.1, 9.0), any, 0.2), share, fuzz::one_of(std::vector<bool>{false, true}))
        .function("laplace_trend_test", laplace_trend_test, sorted, fuzz::mixed(fuzz::reals(9.0, 12.0), any, 0.2))
        .function("power_law_trend_test", power_law_trend_test, sorted, fuzz::mixed(fuzz::reals(9.0, 12.0), any, 0.2))
        .function("fit_power_law_process", fit_power_law_process, sorted, fuzz::mixed(fuzz::reals(9.0, 12.0), any, 0.2), share)
        .run();
}
