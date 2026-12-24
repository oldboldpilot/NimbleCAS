// Fuzz tests for nimblecas.robust_statistics (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws are the definitions by all pairs or all subsets, the equations that an estimate solves, what a shift, a factor and
// another order do to it, and its breakdown point.

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.fuzz;
import nimblecas.railway;
import nimblecas.robust_statistics;

using namespace nimblecas;

namespace {

using Values = std::vector<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto near(double a, double b, double size, double tolerance = 1e-11) -> bool { return std::abs(a - b) <= tolerance * size; }
auto size_of(const Values& x) -> double { return std::ranges::fold_left(x, 1e-300, [](double m, double v) { return std::max(m, std::abs(v)); }); }

// Numbers of one size with ties, now and then one far away.
auto sample(std::uint64_t seed, std::size_t least, std::size_t most) -> Values {
    fuzz::Source s(seed);
    const std::size_t n = least + s.below(most - least + 1);
    const bool ties = s.chance(0.4);
    Values out(n);
    for (double& v : out) {
        const double u = 8.0 * s.unit() - 4.0;
        v = ties ? std::round(u) : u;
        if (s.chance(0.1)) {
            v *= 1000.0;
        }
    }
    return out;
}
auto kth(Values v, std::size_t k) -> double {
    std::ranges::sort(v);
    return v[k];
}
auto median(Values v) -> double {
    std::ranges::sort(v);
    const std::size_t half = v.size() / 2;
    const std::size_t before = half - (v.size() % 2 == 0 ? 1 : 0);
    return 0.5 * v[before] + 0.5 * v[half];
}

auto pairs(std::uint64_t seed) -> fuzz::Verdict {
    const Values x = sample(seed, 1, 24);
    const Values y = sample(seed + 1, 1, 20);
    Values averages;
    Values differences;
    for (std::size_t i = 0; i < x.size(); ++i) {
        for (std::size_t j = i; j < x.size(); ++j) {
            averages.push_back(0.5 * x[i] + 0.5 * x[j]);
        }
        std::ranges::transform(y, std::back_inserter(differences), [&](double v) { return x[i] - v; });
    }
    const double size = size_of(x) + size_of(y);
    if (!hodges_lehmann(x).transform([&](double v) { return near(v, median(averages), size, 1e-15); }).value_or(false)) {
        return "the median of the averages";
    }
    return holds(hodges_lehmann_shift(x, y).transform([&](double v) { return near(v, median(differences), size, 1e-15); }).value_or(false), "the median of the differences");
}
auto pair_scales(std::uint64_t seed) -> fuzz::Verdict {
    const Values x = sample(seed, 2, 30);
    const std::size_t n = x.size();
    Values all;
    Values inner;
    for (std::size_t i = 0; i < n; ++i) {
        Values from_here;
        for (std::size_t j = 0; j < n; ++j) {
            from_here.push_back(std::abs(x[i] - x[j]));
            if (j < i) {
                all.push_back(std::abs(x[i] - x[j]));
            }
        }
        inner.push_back(kth(std::move(from_here), n / 2));
    }
    const std::size_t h = n / 2 + 1;
    const double size = size_of(x);
    if (!qn_scale(x).transform([&](double v) { return near(v, 2.21914446598507579 * kth(all, h * (h - 1) / 2 - 1), size, 1e-14); }).value_or(false)) {
        return "Q_n by all pairs";
    }
    return holds(sn_scale(x).transform([&](double v) { return near(v, 1.19259855312320848 * kth(inner, (n - 1) / 2), size, 1e-14); }).value_or(false), "S_n by all pairs");
}
auto medcouples(std::uint64_t seed) -> fuzz::Verdict {
    const Values x = sample(seed, 1, 25);
    const double m = median(x);
    // By the definition with the kernel for ties at the median, over indices.
    Values up;
    Values down;
    std::ranges::copy_if(x, std::back_inserter(up), [&](double v) { return v >= m; });
    std::ranges::copy_if(x, std::back_inserter(down), [&](double v) { return v <= m; });
    std::ranges::sort(up);
    std::ranges::sort(down);
    const auto equal = static_cast<std::ptrdiff_t>(std::ranges::count(x, m));
    const auto first = static_cast<std::ptrdiff_t>(down.size()) - equal;
    Values kernel;
    for (std::size_t i = 0; i < up.size(); ++i) {
        for (std::size_t j = 0; j < down.size(); ++j) {
            const auto order = static_cast<std::ptrdiff_t>(i) + static_cast<std::ptrdiff_t>(j) - first + 1 - equal;
            kernel.push_back(up[i] == down[j] ? static_cast<double>((order > 0) - (order < 0)) : ((up[i] - m) - (m - down[j])) / (up[i] - down[j]));
        }
    }
    Values mirrored = x;
    std::ranges::transform(mirrored, mirrored.begin(), std::negate{});
    return holds(medcouple(x).transform([&](double v) { return near(v, median(kernel), 1.0) && std::abs(v) <= 1.0; }).value_or(false) &&
                     medcouple(mirrored).transform([&](double v) { return near(v, -median(kernel), 1.0); }).value_or(false),
                 "the median of the kernel, and its sign for -x");
}
auto huber_equations(std::uint64_t seed, double tuning) -> fuzz::Verdict {
    const Values x = sample(seed, 3, 40);
    const auto r = huber_location_scale(x, tuning);
    return r
        .transform([&](const LocationScale& h) {
            double sum = 0.0;
            double squares = 0.0;
            for (const double v : x) {
                const double cut = std::clamp((v - h.location) / h.scale, -tuning, tuning);
                sum += cut;
                squares += cut * cut;
            }
            // E psi(Z)^2 by the rule of Simpson on both sides of the cut, for an integrand that is smooth there.
            const auto simpson = [&](double from, double to) {
                double total = 0.0;
                constexpr int kSteps = 4000;
                for (int k = 0; k <= kSteps; ++k) {
                    const double z = from + (to - from) * k / kSteps;
                    const double c = std::min(z, tuning);
                    total += (k == 0 || k == kSteps ? 1.0 : k % 2 == 1 ? 4.0 : 2.0) * c * c * std::exp(-0.5 * z * z);
                }
                return total * (to - from) / kSteps / 3.0;
            };
            const double goal = 2.0 * (simpson(0.0, tuning) + simpson(tuning, 12.0)) / std::sqrt(2.0 * std::numbers::pi);
            const double n = static_cast<double>(x.size());
            return near(sum, 0.0, n * (1.0 + size_of(x) / h.scale), 1e-10) && near(squares, (n - 1.0) * goal, n * (1.0 + size_of(x) / h.scale), 1e-9) ? fuzz::pass() : fuzz::Verdict{"the two equations"};
        })
        .value_or(r == std::unexpected(MathError::undefined_value) ? fuzz::skip() : fuzz::Verdict{"an error"});
}
// f(a x + b) = a f(x) + b for a location and |a| f(x) for a scale, for another order of the values too.
auto equivariance(std::uint64_t seed, double factor, double shift) -> fuzz::Verdict {
    const Values x = sample(seed, 3, 40);
    Values z = x;
    std::ranges::reverse(z);
    std::ranges::transform(z, z.begin(), [&](double v) { return factor * v + shift; });
    const double size = std::abs(factor) * size_of(x) + std::abs(shift);
    const auto moved = [&](const Result<double>& before, const Result<double>& after, bool location) {
        return zip_results(before, after).transform([&](const auto& v) { return near(std::get<1>(v), location ? factor * std::get<0>(v) + shift : std::abs(factor) * std::get<0>(v), size, 1e-9); }).value_or(before == after);
    };
    const auto mean = [](const Values& v) { return trimmed_mean(v, 0.25).transform([](const TrimmedMean& m) { return m.mean; }); };
    const auto error = [](const Values& v) { return trimmed_mean(v, 0.25).transform([](const TrimmedMean& m) { return m.standard_error; }); };
    const auto huber = [](const Values& v) { return huber_location_scale(v).transform([](const LocationScale& h) { return h.location; }); };
    const bool locations = moved(mean(x), mean(z), true) && moved(hodges_lehmann(x), hodges_lehmann(z), true) && moved(huber(x), huber(z), true);
    const bool scales = moved(error(x), error(z), false) && moved(median_absolute_deviation(x), median_absolute_deviation(z), false) && moved(qn_scale(x), qn_scale(z), false) &&
                        moved(sn_scale(x), sn_scale(z), false);
    return !locations ? fuzz::Verdict{"a location"} : holds(scales, "a scale");
}
auto trimming(std::uint64_t seed, double share) -> fuzz::Verdict {
    const Values x = sample(seed, 4, 40);
    const Values y = sample(seed + 1, 4, 40);
    const auto cut = static_cast<std::size_t>(std::floor(share * static_cast<double>(x.size())));
    Values sorted = x;
    std::ranges::sort(sorted);
    const auto kept = std::span{sorted}.subspan(cut, sorted.size() - 2 * cut);
    const double mean = std::ranges::fold_left(kept, 0.0, std::plus{}) / static_cast<double>(kept.size());
    const auto w = winsorized(x, share);
    const auto t = trimmed_mean(x, share);
    if (kept.size() < 2) {
        return holds(!w && !t, "too few values stay");
    }
    if (!t.transform([&](const TrimmedMean& m) { return near(m.mean, mean, size_of(x)) && m.trimmed == cut; }).value_or(false)) {
        return "the mean of what stays";
    }
    if (!w.transform([&](const Values& v) { return std::ranges::equal(v, x, [&](double a, double b) { return a == std::clamp(b, kept.front(), kept.back()); }); }).value_or(false)) {
        return "the winsorized values";
    }
    const auto there = yuen_test(x, y, share);
    const auto back = yuen_test(y, x, share);
    return zip_results(there, back)
        .transform([](const auto& v) {
            const auto& [a, b] = v;
            return holds(a.statistic == -b.statistic && near(a.p_value, b.p_value, 1.0) && a.p_value >= 0.0 && a.p_value <= 1.0 && near(a.degrees_of_freedom, b.degrees_of_freedom, 100.0), "the samples exchanged");
        })
        .value_or(there == std::unexpected(MathError::undefined_value) || there == std::unexpected(MathError::domain_error) ? fuzz::skip() : fuzz::Verdict{"an error"});
}
// Fewer spoiled values than the breakdown point move an estimate by no more than the good ones are apart.
auto breakdown(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 9 + s.below(30);
    Values x(n);
    std::ranges::generate(x, [&] { return s.unit(); });
    const auto spoil = [&](std::size_t count) {
        Values out = x;
        for (double& v : std::span{out}.first(count)) {
            v = s.chance(0.5) ? 1e200 * s.unit() : -1e200 * s.unit();
        }
        return out;
    };
    const Values half = spoil((n - 1) / 2);
    const Values quarter = spoil(n / 4);
    const auto bounded = [](const Result<double>& r) { return r.transform([](double v) { return std::abs(v) <= 5.0; }).value_or(false); };
    return holds(bounded(median_absolute_deviation(half)) && bounded(sn_scale(half)) && bounded(qn_scale(half)) && bounded(hodges_lehmann(quarter)) &&
                     bounded(trimmed_mean(quarter, 0.3).transform([](const TrimmedMean& m) { return m.mean; })),
                 "spoiled");
}
// No subset of h rows that is drawn has a smaller determinant, and a linear map takes everything with it.
auto determinants(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t p = 1 + s.below(2);
    const std::size_t n = p + 3 + s.below(7);
    RealMatrix data(n, p);
    RealMatrix mapped(n, p);
    for (std::size_t i = 0; i < n; ++i) {
        for (double& v : data.row(i)) {
            v = 4.0 * s.unit() + (i < n / 4 ? 30.0 : 0.0);
        }
        mapped(i, 0) = 2.0 * data(i, 0) - 1.0;
        if (p == 2) {
            mapped(i, 1) = data(i, 0) - 3.0 * data(i, 1);
        }
    }
    const auto log_determinant = [&](const std::vector<std::size_t>& rows) {
        const double h = static_cast<double>(rows.size());
        std::array<double, 2> mean{};
        std::array<double, 3> c{};
        for (const std::size_t i : rows) {
            mean[0] += data(i, 0) / h;
            mean[1] += p == 2 ? data(i, 1) / h : 0.0;
        }
        for (const std::size_t i : rows) {
            const double a = data(i, 0) - mean[0];
            const double b = p == 2 ? data(i, 1) - mean[1] : 0.0;
            c[0] += a * a / (h - 1.0);
            c[1] += a * b / (h - 1.0);
            c[2] += b * b / (h - 1.0);
        }
        return std::log(p == 2 ? c[0] * c[2] - c[1] * c[1] : c[0]);
    };
    return zip_results(minimum_covariance_determinant(data), minimum_covariance_determinant(mapped))
        .transform([&](const auto& v) {
            const auto& [a, b] = v;
            const std::size_t h = (n + p + 1) / 2;
            if (a.subset.size() != h || !near(log_determinant(a.subset), a.log_determinant, 1.0, 1e-8)) {
                return fuzz::Verdict{"the determinant of the subset"};
            }
            for (std::uint32_t mask = 0; mask < (1U << n); ++mask) {
                if (static_cast<std::size_t>(std::popcount(mask)) == h) {
                    std::vector<std::size_t> rows;
                    for (std::size_t i = 0; i < n; ++i) {
                        if ((mask >> i & 1U) != 0) {
                            rows.push_back(i);
                        }
                    }
                    if (log_determinant(rows) < a.log_determinant - 1e-8) {
                        return fuzz::Verdict{"a smaller determinant"};
                    }
                }
            }
            const bool same = std::ranges::equal(a.distances, b.distances, [](double x, double y) { return near(x, y, 1.0 + x, 1e-7); });
            return holds(same && near(b.center[0], 2.0 * a.center[0] - 1.0, 100.0), "a linear map");
        })
        .value_or("an error");
}

// With random starts the result is a fixed point: its h rows are the h nearest to their own center.
auto concentrated(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 30 + s.below(40);
    RealMatrix data(n, 2);
    for (std::size_t i = 0; i < n; ++i) {
        const double u = s.unit();
        const double v = s.unit();
        data(i, 0) = std::log((u + 1e-9) / (1.0 + 1e-9 - u));
        data(i, 1) = 0.5 * data(i, 0) + 3.0 * v;
    }
    return minimum_covariance_determinant(data, {.starts = 1, .seed = seed})
        .transform([&](const RobustCovariance& r) {
            const double h = static_cast<double>(r.subset.size());
            std::array<double, 2> mean{};
            std::array<double, 3> c{};
            for (const std::size_t i : r.subset) {
                mean[0] += data(i, 0) / h;
                mean[1] += data(i, 1) / h;
            }
            for (const std::size_t i : r.subset) {
                const double a = data(i, 0) - mean[0];
                const double b = data(i, 1) - mean[1];
                c[0] += a * a;
                c[1] += a * b;
                c[2] += b * b;
            }
            Values distances(n);
            for (std::size_t i = 0; i < n; ++i) {
                const double a = data(i, 0) - mean[0];
                const double b = data(i, 1) - mean[1];
                distances[i] = (c[2] * a * a - 2.0 * c[1] * a * b + c[0] * b * b) / (c[0] * c[2] - c[1] * c[1]);
            }
            const double farthest = std::ranges::fold_left(r.subset, 0.0, [&](double m, std::size_t i) { return std::max(m, distances[i]); });
            const auto nearer = std::ranges::count_if(distances, [&](double d) { return d < farthest * (1.0 - 1e-9); });
            return holds(!r.exact && nearer < static_cast<std::ptrdiff_t>(r.subset.size()), "a row outside is nearer than one inside");
        })
        .value_or("an error");
}
// Whatever stands in the matrix: a value or an error.
auto any_matrix(std::uint64_t seed, const Values& values, std::int64_t columns) -> Result<RobustCovariance> {
    const auto p = static_cast<std::size_t>(columns);
    RealMatrix data(values.size() / p, p);
    for (std::size_t i = 0; i < data.rows(); ++i) {
        std::ranges::copy(std::span{values}.subspan(i * p, p), data.row(i).begin());
    }
    return minimum_covariance_determinant(data, {.starts = 20, .seed = seed});
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.robust_statistics", 300)
        .function("hodges_lehmann", pairs, seeds)
        .function("hodges_lehmann_shift", pairs, seeds)
        .function("qn_scale", pair_scales, seeds)
        .function("sn_scale", pair_scales, seeds)
        .function("medcouple", medcouples, seeds)
        .function("huber_location_scale", huber_equations, seeds, fuzz::reals(0.7, 3.0))
        .function("trimmed_mean", trimming, seeds, fuzz::reals(0.0, 0.49))
        .function("winsorized", trimming, seeds, fuzz::reals(0.0, 0.49))
        .function("yuen_test", trimming, seeds, fuzz::reals(0.0, 0.3))
        .function("median_absolute_deviation", breakdown, seeds)
        .function("minimum_covariance_determinant", determinants, seeds)
        .law("concentrated", concentrated, seeds)
        .law("equivariance", equivariance, seeds, fuzz::mixed(fuzz::reals(-5.0, -0.1), fuzz::reals(0.1, 5.0), 0.5), fuzz::reals(-50.0, 50.0))
        .function("trimmed_mean", trimmed_mean)
        .function("winsorized", winsorized)
        .function("hodges_lehmann", hodges_lehmann)
        .function("hodges_lehmann_shift", hodges_lehmann_shift)
        .function("huber_location_scale", huber_location_scale)
        .function("yuen_test", yuen_test)
        .function("median_absolute_deviation", median_absolute_deviation)
        .function("sn_scale", sn_scale)
        .function("qn_scale", qn_scale)
        .function("medcouple", medcouple)
        .function("minimum_covariance_determinant", any_matrix, seeds, fuzz::vectors_of(fuzz::any_real(), 6, 24), fuzz::integers(1, 3))
        .run();
}
