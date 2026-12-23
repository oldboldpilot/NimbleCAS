// Fuzz tests for nimblecas.nonparametric (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.nonparametric;
import nimblecas.statbase;

using namespace nimblecas;

namespace {

using Values = std::vector<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto near(double a, double b, double tolerance = 1e-9) -> bool {
    return std::abs(a - b) <= tolerance * std::max(std::abs(b), 1e-30) + 1e-13;
}

auto p_of(const Result<RankTest>& r) -> Result<double> {
    return r ? Result<double>{r->p_value} : make_error<double>(r.error());
}

auto wild() -> fuzz::Domain<double> {
    return fuzz::mixed(fuzz::reals(-4, 4), fuzz::any_real(), 0.02);
}
// Few distinct values, so that ties are common.
auto tied() -> fuzz::Domain<double> {
    return fuzz::mapped(fuzz::integers(-3, 3), [](std::int64_t v) { return double(v); });
}
auto reals() -> fuzz::Domain<double> { return fuzz::reals(-4, 4); }
auto sample(fuzz::Domain<double> d, std::size_t lo, std::size_t hi) -> fuzz::Domain<Values> {
    return fuzz::vectors_of(std::move(d), lo, hi);
}
auto alternatives() -> fuzz::Domain<std::int64_t> { return fuzz::integers(0, 2); }
auto methods() -> fuzz::Domain<std::int64_t> { return fuzz::integers(0, 2); }
auto alternative(std::int64_t i) -> Alternative { return static_cast<Alternative>(i); }
auto method(std::int64_t i) -> PValueMethod { return static_cast<PValueMethod>(i); }

auto normal(double v) -> double { return 0.5 * std::erfc(-v / std::numbers::sqrt2); }

// Calls f(mask) for every subset of {0..n-1} of size k.
template <class F>
auto for_subsets(std::size_t n, std::size_t k, F f) -> void {
    for (std::uint32_t mask = 0; mask < (1U << n); ++mask) {
        if (static_cast<std::size_t>(std::popcount(mask)) == k) {
            f(mask);
        }
    }
}

// P(U >= u) over all relabellings, against the dynamic programme.
auto mann_whitney_by_enumeration(const Values& x, const Values& y) -> fuzz::Verdict {
    Values pool = x;
    pool.insert(pool.end(), y.begin(), y.end());
    const auto u_of = [&](std::uint32_t mask) {
        double u = 0.0;
        for (std::size_t i = 0; i < pool.size(); ++i) {
            for (std::size_t j = 0; j < pool.size(); ++j) {
                if ((mask >> i & 1U) != 0 && (mask >> j & 1U) == 0) {
                    u += pool[i] > pool[j] ? 1.0 : (pool[i] == pool[j] ? 0.5 : 0.0);
                }
            }
        }
        return u;
    };
    const double observed = u_of((1U << x.size()) - 1U);
    double at_least = 0.0;
    double total = 0.0;
    for_subsets(pool.size(), x.size(), [&](std::uint32_t mask) {
        at_least += u_of(mask) >= observed ? 1.0 : 0.0;
        total += 1.0;
    });
    const auto r = mann_whitney(x, y, Alternative::greater, PValueMethod::exact);
    if (!r) {
        return "refused";
    }
    if (!near(r->statistic, observed) || !near(r->p_value, at_least / total)) {
        return std::format("U {} p {} instead of {} {}", r->statistic, r->p_value, observed,
                           at_least / total);
    }
    const auto mirrored = mann_whitney(y, x, Alternative::less, PValueMethod::exact);
    if (!mirrored || !near(mirrored->p_value, r->p_value)) {
        return "swapping the samples changes the answer";
    }
    // The permutation test of the difference of mean ranks is the same test.
    const auto ranks = *average_ranks(pool);
    const auto split = ranks.begin() + static_cast<std::ptrdiff_t>(x.size());
    const auto permutation =
        permutation_test(Values(ranks.begin(), split), Values(split, ranks.end()),
                         mean_difference, Alternative::greater, 100000);
    return holds(permutation && permutation->exact && near(permutation->p_value, r->p_value),
                 "the permutation test of the ranks differs");
}

auto signed_rank_by_enumeration(const Values& x) -> fuzz::Verdict {
    Values d;
    for (const double v : x) {
        if (v != 0.0) {
            d.push_back(v);
        }
    }
    if (d.empty()) {
        return fuzz::skip();
    }
    Values magnitude = d;
    for (double& v : magnitude) {
        v = std::abs(v);
    }
    const auto ranks = *average_ranks(magnitude);
    double w = 0.0;
    for (std::size_t i = 0; i < d.size(); ++i) {
        w += d[i] > 0 ? ranks[i] : 0.0;
    }
    double at_most = 0.0;
    for (std::uint32_t mask = 0; mask < (1U << d.size()); ++mask) {
        double s = 0.0;
        for (std::size_t i = 0; i < d.size(); ++i) {
            s += (mask >> i & 1U) != 0 ? ranks[i] : 0.0;
        }
        at_most += s <= w ? 1.0 : 0.0;
    }
    const auto r = wilcoxon_signed_rank(x, Alternative::less, PValueMethod::exact);
    return holds(r && near(r->statistic, w) &&
                     near(r->p_value, at_most / std::ldexp(1.0, static_cast<int>(d.size()))),
                 "differs from the enumeration");
}

auto two_sample_ks_by_enumeration(const Values& x, const Values& y) -> fuzz::Verdict {
    // Distinct values, as the exact distribution assumes.
    Values pool = x;
    pool.insert(pool.end(), y.begin(), y.end());
    std::ranges::sort(pool);
    if (std::ranges::adjacent_find(pool) != pool.end()) {
        return fuzz::skip();
    }
    const std::size_t n = x.size();
    const std::size_t m = y.size();
    const auto distance = [&](std::uint32_t mask) {
        std::int64_t i = 0;
        std::int64_t j = 0;
        std::int64_t most = 0;
        for (std::size_t k = 0; k < n + m; ++k) {
            ((mask >> k & 1U) != 0 ? i : j) += 1;
            most = std::max(most, std::abs(i * static_cast<std::int64_t>(m) -
                                           j * static_cast<std::int64_t>(n)));
        }
        return most;
    };
    std::uint32_t observed_mask = 0;
    for (std::size_t k = 0; k < n + m; ++k) {
        if (std::ranges::find(x, pool[k]) != x.end()) {
            observed_mask |= 1U << k;
        }
    }
    const std::int64_t observed = distance(observed_mask);
    double count = 0.0;
    double total = 0.0;
    for_subsets(n + m, n, [&](std::uint32_t mask) {
        count += distance(mask) >= observed ? 1.0 : 0.0;
        total += 1.0;
    });
    const auto r = ks_two_sample(x, y, PValueMethod::exact);
    return holds(r && near(r->statistic, double(observed) / double(n * m)) &&
                     near(r->p_value, count / total),
                 "differs from the enumeration");
}

// P(D_n >= d) for the uniform distribution by a Poisson process recursion: the counting
// process must stay between n (t - d) and n (t + d).
auto uniform_ks(std::size_t n, double d) -> double {
    const double dn = static_cast<double>(n);
    Values events{0.0, 1.0};
    for (std::size_t i = 0; i <= n; ++i) {
        for (const double t : {static_cast<double>(i) / dn - d, static_cast<double>(i) / dn + d}) {
            if (t > 0.0 && t < 1.0) {
                events.push_back(t);
            }
        }
    }
    std::ranges::sort(events);
    Values state(n + 1, 0.0);
    state.front() = 1.0;
    for (std::size_t e = 1; e < events.size(); ++e) {
        const std::size_t before = e - 1;
        const double width = events[e] - events[before];
        if (width < 1e-12) {
            continue;
        }
        const double middle = std::midpoint(events[e], events[before]);
        const double lowest = std::floor(dn * (middle - d)) + 1.0;
        const double highest = std::ceil(dn * (middle + d)) - 1.0;
        Values next(n + 1, 0.0);
        for (std::size_t from = 0; from <= n; ++from) {
            if (static_cast<double>(from) < lowest) {
                continue;
            }
            double term = std::exp(-dn * width);
            for (std::size_t to = from; to <= n && static_cast<double>(to) <= highest; ++to) {
                next[to] += state[from] * term;
                term *= dn * width / static_cast<double>(to - from + 1);
            }
        }
        state = std::move(next);
    }
    double point = std::exp(-dn);  // P(N(1) = n)
    for (std::size_t i = 1; i <= n; ++i) {
        point *= dn / static_cast<double>(i);
    }
    return 1.0 - state.back() / point;
}

auto one_sample_ks_is_exact(const Values& u) -> fuzz::Verdict {
    const auto r = ks_one_sample(u, [](double v) { return std::clamp(v, 0.0, 1.0); },
                                 PValueMethod::exact);
    if (!r) {
        return "refused";
    }
    const double expected = uniform_ks(u.size(), r->statistic);
    return holds(std::abs(r->p_value - expected) <= 1e-9,
                 std::format("p {} and the recursion gives {}", r->p_value, expected));
}

auto runs_by_enumeration(const Values& x) -> fuzz::Verdict {
    std::vector<int> side;
    for (const double v : x) {
        if (v != 0.0) {
            side.push_back(v > 0 ? 1 : 0);
        }
    }
    const auto ones = static_cast<std::size_t>(std::ranges::count(side, 1));
    if (ones == 0 || ones == side.size()) {
        return fuzz::skip();
    }
    const auto runs_of = [&](std::uint32_t mask) {
        double runs = 1.0;
        for (std::size_t i = 1; i < side.size(); ++i) {
            runs += ((mask >> i) & 1U) != ((mask >> (i - 1)) & 1U) ? 1.0 : 0.0;
        }
        return runs;
    };
    std::uint32_t observed_mask = 0;
    for (std::size_t i = 0; i < side.size(); ++i) {
        observed_mask |= static_cast<std::uint32_t>(side[i]) << i;
    }
    double count = 0.0;
    double total = 0.0;
    for_subsets(side.size(), ones, [&](std::uint32_t mask) {
        count += runs_of(mask) <= runs_of(observed_mask) ? 1.0 : 0.0;
        total += 1.0;
    });
    const auto r = runs_test(x, 0.0, Alternative::less, PValueMethod::exact);
    return holds(r && near(r->statistic, runs_of(observed_mask)) &&
                     near(r->p_value, count / total),
                 "differs from the enumeration");
}

// Kendall's and Spearman's exact p against all pairings, and invariance under monotone maps.
auto rank_correlation_by_enumeration(const Values& x, Values y) -> fuzz::Verdict {
    y.resize(x.size(), 0.5);
    const auto k = kendall(x, y, Alternative::greater, PValueMethod::exact);
    const auto s = spearman(x, y, Alternative::two_sided, PValueMethod::exact);
    if (!k || !s) {
        return fuzz::skip();
    }
    std::vector<std::size_t> order(x.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    Values shuffled(x.size());
    const auto score = [&](const Values& z) {
        double total = 0.0;
        for (std::size_t i = 0; i < z.size(); ++i) {
            for (std::size_t j = 0; j < i; ++j) {
                const double a = (x[i] - x[j]) * (z[i] - z[j]);
                total += a > 0 ? 1.0 : (a < 0 ? -1.0 : 0.0);
            }
        }
        return total;
    };
    const double observed = score(y);
    double count = 0.0;
    double total = 0.0;
    do {
        for (std::size_t i = 0; i < x.size(); ++i) {
            shuffled[i] = y[order[i]];
        }
        count += score(shuffled) >= observed ? 1.0 : 0.0;
        total += 1.0;
    } while (std::ranges::next_permutation(order).found);
    if (!near(k->p_value, count / total)) {
        return std::format("Kendall p {} instead of {}", k->p_value, count / total);
    }
    Values cubed = x;
    for (double& v : cubed) {
        v = v * v * v + 2.0 * v;
    }
    const auto again = spearman(cubed, y, Alternative::two_sided, PValueMethod::exact);
    const auto swapped = spearman(y, x, Alternative::two_sided, PValueMethod::exact);
    return holds(again && swapped && near(again->p_value, s->p_value) &&
                     near(swapped->statistic, s->statistic) && near(swapped->p_value, s->p_value),
                 "Spearman is not invariant");
}

auto fisher_agrees_with_enumeration(std::int64_t a, std::int64_t b, std::int64_t c,
                                    std::int64_t d) -> fuzz::Verdict {
    const auto two = fisher_exact(a, b, c, d);
    const auto table = fisher_exact_table({{a, b}, {c, d}});
    if (!two || !table) {
        return fuzz::skip();
    }
    if (!near(two->p_value, table->p_value)) {
        return std::format("2 x 2 gives {}, r x c gives {}", two->p_value, table->p_value);
    }
    const auto swapped = fisher_exact(c, d, a, b);
    const auto greater = fisher_exact(a, b, c, d, Alternative::greater);
    const auto less = fisher_exact(b, a, d, c, Alternative::less);
    return holds(swapped && greater && less && near(swapped->p_value, two->p_value) &&
                     near(less->p_value, greater->p_value),
                 "not symmetric");
}

// Exact and asymptotic Kruskal-Wallis share H; with two groups it is the rank sum test.
auto kruskal_is_mann_whitney(const Values& x, const Values& y) -> fuzz::Verdict {
    const auto k = kruskal_wallis({x, y}, PValueMethod::asymptotic);
    const auto m = mann_whitney(x, y, Alternative::two_sided, PValueMethod::asymptotic);
    if (!k || !m) {
        return fuzz::skip();
    }
    const double a = static_cast<double>(x.size());
    const double b = static_cast<double>(y.size());
    if (std::abs(m->statistic - a * b / 2.0) <= 0.5) {
        return fuzz::skip();
    }
    // z^2 without the continuity correction equals H.
    const auto z = std::sqrt(k->statistic);
    const double plain = std::erfc(z / std::numbers::sqrt2);
    return holds(near(k->p_value, plain, 1e-8) && m->p_value >= plain * (1 - 1e-9),
                 "H is not z squared");
}

// W is unchanged by a change of origin and unit, and A^2 of normality too.
auto normality_is_invariant(const Values& x, double shift, double scale) -> fuzz::Verdict {
    Values y = x;
    for (double& v : y) {
        v = shift + scale * v;
    }
    const auto a = shapiro_wilk(x);
    const auto b = shapiro_wilk(y);
    if (!a || !b) {
        return fuzz::skip();
    }
    const double range = std::ranges::max(x) - std::ranges::min(x);
    if (range < 1e-3) {
        return fuzz::skip();
    }
    if (std::abs(a->statistic - b->statistic) > 1e-9 || a->statistic > 1.0 ||
        std::abs(a->p_value - b->p_value) > 1e-6) {
        return std::format("W {} and {}", a->statistic, b->statistic);
    }
    const auto c = anderson_darling_normal(x);
    const auto d = anderson_darling_normal(y);
    return holds(!c || !d || std::abs(c->statistic - d->statistic) <= 1e-7 * (1 + c->statistic),
                 "A^2 changed");
}

auto cochran_is_mcnemar(const Values& x) -> fuzz::Verdict {
    std::vector<std::vector<int>> table;
    std::int64_t b = 0;
    std::int64_t c = 0;
    for (std::size_t i = 0; i + 1 < x.size(); i += 2) {
        const std::size_t next = i + 1;
        const int u = x[i] > 0 ? 1 : 0;
        const int v = x[next] > 0 ? 1 : 0;
        table.push_back({u, v});
        b += u > v ? 1 : 0;
        c += v > u ? 1 : 0;
    }
    const auto q = cochran_q(table);
    const auto m = mcnemar(b, c, PValueMethod::asymptotic);
    if (!q || !m) {
        return fuzz::skip();
    }
    return holds(near(q->statistic, m->statistic) && near(q->p_value, m->p_value), "differ");
}

auto bootstrap_is_equivariant(const Values& x, std::int64_t shift, std::int64_t seed)
    -> fuzz::Verdict {
    Values y = x;
    for (double& v : y) {
        v += static_cast<double>(shift);
    }
    const Statistic mean = [](std::span<const double> v) { return real_mean(v).value_or(0.0); };
    const auto s = static_cast<std::uint64_t>(seed);
    const auto a = bootstrap_interval(x, mean, s, 0.9, BootstrapMethod::percentile, 200);
    const auto b = bootstrap_interval(y, mean, s, 0.9, BootstrapMethod::percentile, 200);
    if (!a || !b) {
        return "refused";
    }
    const double d = static_cast<double>(shift);
    const double lo = std::ranges::min(x);
    const double hi = std::ranges::max(x);
    return holds(std::abs(b->lower - a->lower - d) < 1e-9 &&
                     std::abs(b->upper - a->upper - d) < 1e-9 && a->lower <= a->upper &&
                     a->lower >= lo - 1e-12 && a->upper <= hi + 1e-12,
                 "not equivariant or outside the data");
}

auto density_integrates_to_one(const Values& x, double h) -> fuzz::Verdict {
    Values grid;
    const double step = h / 4.0;
    for (double t = -5.0 - 8.0 * h; t <= 5.0 + 8.0 * h; t += step) {
        grid.push_back(t);
    }
    const auto f = kernel_density(x, grid, h);
    if (!f) {
        return "refused";
    }
    double total = 0.0;
    for (const double v : *f) {
        total += v * step;
    }
    return holds(std::abs(total - 1.0) < 1e-9, std::format("integral {}", total));
}

auto ecdf_counts(const Values& x) -> fuzz::Verdict {
    const auto e = empirical_distribution(x);
    if (!e) {
        return "refused";
    }
    for (std::size_t i = 0; i < e->points.size(); ++i) {
        const auto at = std::ranges::count_if(x, [&](double v) { return v <= e->points[i]; });
        if (!near(e->cdf[i], double(at) / double(x.size())) || e->lower[i] > e->cdf[i] ||
            e->upper[i] < e->cdf[i]) {
            return "wrong count or band";
        }
    }
    return holds(std::ranges::is_sorted(e->points) && e->cdf.back() == 1.0, "not a cdf");
}

auto groups() -> fuzz::Domain<std::vector<Values>> {
    return fuzz::vectors_of(sample(wild(), 0, 4), 0, 4);
}

auto table_domain() -> fuzz::Domain<CountTable> {
    const auto cell = fuzz::mixed(fuzz::integers(0, 6), fuzz::integers(-1, 100001), 0.02);
    return fuzz::vectors_of(fuzz::vectors_of(cell, 3, 3), 1, 3);
}

// Turning y over exchanges the two tails, small ones too.
auto spearman_reflects(const Values& x, const Values& y, double slope) -> fuzz::Verdict {
    const auto n = static_cast<std::ptrdiff_t>(std::min(x.size(), y.size()));
    const Values a(x.begin(), x.begin() + n);
    Values b(y.begin(), y.begin() + n);
    std::ranges::transform(a, b, b.begin(), [slope](double u, double v) { return slope * u + v; });
    const auto less = spearman(a, b, Alternative::less, PValueMethod::asymptotic);
    for (double& v : b) {
        v = -v;
    }
    const auto greater = spearman(a, b, Alternative::greater, PValueMethod::asymptotic);
    if (!less || !greater) {
        return fuzz::skip();
    }
    return fuzz::agree(less->p_value, greater->p_value, 1e-9);
}
// A permutation p-value does not depend on the unit of the data.
auto permutation_has_no_unit(const Values& x, const Values& y, std::int64_t a, std::int64_t exponent)
    -> fuzz::Verdict {
    const auto scaled = [exponent](Values v) {
        for (double& e : v) {
            e = std::ldexp(e, static_cast<int>(exponent));
        }
        return v;
    };
    const auto one = permutation_test(x, y, mean_difference, alternative(a), 300);
    const auto two = permutation_test(scaled(x), scaled(y), mean_difference, alternative(a), 300);
    return holds(one && two && one->p_value == two->p_value, "the p-value changes with the unit");
}

}  // namespace

auto main() -> int {
    const auto any_sample = sample(wild(), 0, 9);
    const auto counts = fuzz::mixed(fuzz::integers(0, 12), fuzz::integers(-2, 20000001), 0.03);
    return fuzz::Suite("fuzz: nimblecas.nonparametric", 200)
        .function("mann_whitney", [](const Values& x, const Values& y, std::int64_t a,
                                     std::int64_t m) {
            return p_of(mann_whitney(x, y, alternative(a), method(m)));
        }, any_sample, any_sample, alternatives(), methods())
        .law("mann_whitney_by_enumeration", mann_whitney_by_enumeration, sample(tied(), 1, 6),
             sample(tied(), 1, 6))
        .function("wilcoxon_signed_rank", [](const Values& x, std::int64_t a, std::int64_t m) {
            return p_of(wilcoxon_signed_rank(x, alternative(a), method(m)));
        }, any_sample, alternatives(), methods())
        .law("signed_rank_by_enumeration", signed_rank_by_enumeration, sample(tied(), 1, 10))
        .function("sign_test", [](const Values& x, std::int64_t a) {
            return p_of(sign_test(x, alternative(a)));
        }, any_sample, alternatives())
        .function("kruskal_wallis", [](const std::vector<Values>& g, std::int64_t m) {
            return p_of(kruskal_wallis(g, method(m)));
        }, groups(), methods())
        .law("kruskal_is_mann_whitney", kruskal_is_mann_whitney, sample(tied(), 2, 8),
             sample(tied(), 2, 8))
        .function("friedman", [](const Values& v, std::int64_t k, std::int64_t m) {
            const auto cols = static_cast<std::size_t>(k);
            RealMatrix b(v.size() / cols, cols);
            auto it = v.begin();
            for (std::size_t i = 0; i < b.rows(); ++i) {
                for (double& e : b.row(i)) {
                    e = *it++;
                }
            }
            return p_of(friedman(b, method(m)));
        }, sample(wild(), 0, 12), fuzz::integers(1, 4), methods())
        .function("runs_test", [](const Values& x, double t, std::int64_t a, std::int64_t m) {
            return p_of(runs_test(x, t, alternative(a), method(m)));
        }, any_sample, wild(), alternatives(), methods())
        .law("runs_by_enumeration", runs_by_enumeration, sample(tied(), 2, 12))
        .function("ks_one_sample", [](const Values& x, std::int64_t m) {
            return p_of(ks_one_sample(x, normal, method(m)));
        }, any_sample, methods())
        .law("one_sample_ks_is_exact", one_sample_ks_is_exact, sample(fuzz::reals(0, 1), 1, 14))
        .function("ks_two_sample", [](const Values& x, const Values& y, std::int64_t m) {
            return p_of(ks_two_sample(x, y, method(m)));
        }, any_sample, any_sample, methods())
        .law("two_sample_ks_by_enumeration", two_sample_ks_by_enumeration, sample(reals(), 1, 7),
             sample(reals(), 1, 7))
        .function("anderson_darling", [](const Values& x) {
            return p_of(anderson_darling(x, normal));
        }, any_sample)
        .function("anderson_darling_normal", [](const Values& x) {
            return p_of(anderson_darling_normal(x));
        }, sample(wild(), 0, 14))
        .function("shapiro_wilk", [](const Values& x) { return p_of(shapiro_wilk(x)); },
                  sample(wild(), 0, 20))
        .law("normality_is_invariant", normality_is_invariant, sample(reals(), 3, 20), reals(),
             fuzz::reals(0.25, 8))
        .function("spearman", [](const Values& x, Values y, std::int64_t a, std::int64_t m) {
            y.resize(x.size(), 1.0);
            return p_of(spearman(x, y, alternative(a), method(m)));
        }, sample(wild(), 0, 8), sample(wild(), 0, 8), alternatives(), methods())
        .function("kendall", [](const Values& x, Values y, std::int64_t a, std::int64_t m) {
            y.resize(x.size(), 1.0);
            return p_of(kendall(x, y, alternative(a), method(m)));
        }, sample(wild(), 0, 8), sample(wild(), 0, 8), alternatives(), methods())
        .law("rank_correlation_with_ties", rank_correlation_by_enumeration, sample(tied(), 3, 7),
             sample(tied(), 0, 7))
        .law("rank_correlation_without_ties", rank_correlation_by_enumeration,
             sample(reals(), 3, 7), sample(reals(), 7, 7))
        .function("fisher_exact", [](std::int64_t a, std::int64_t b, std::int64_t c,
                                     std::int64_t d, std::int64_t alt) {
            return p_of(fisher_exact(a, b, c, d, alternative(alt)));
        }, counts, counts, counts, counts, alternatives())
        .law("fisher_agrees_with_enumeration", fisher_agrees_with_enumeration,
             fuzz::integers(0, 25), fuzz::integers(0, 25), fuzz::integers(0, 25),
             fuzz::integers(0, 25))
        .function("fisher_exact_table", [](const CountTable& t) {
            return p_of(fisher_exact_table(t));
        }, table_domain())
        .function("mcnemar", [](std::int64_t b, std::int64_t c, std::int64_t m, bool correct) {
            return p_of(mcnemar(b, c, method(m), correct));
        }, counts, counts, methods(), fuzz::Arbitrary<bool>::make())
        .function("cochran_q", [](const Values& x, std::int64_t k) {
            std::vector<std::vector<int>> t;
            std::vector<int> line;
            for (const double v : x) {
                line.push_back(v > 1.5 ? 2 : (v > 0 ? 1 : 0));
                if (line.size() == static_cast<std::size_t>(k)) {
                    t.push_back(line);
                    line.clear();
                }
            }
            return p_of(cochran_q(t));
        }, sample(reals(), 0, 16), fuzz::integers(1, 4))
        .law("cochran_is_mcnemar", cochran_is_mcnemar, sample(reals(), 4, 30))
        .function("mean_difference", [](const Values& x, const Values& y) -> Result<double> {
            const double v = mean_difference(x, y);
            if (std::isnan(v)) {
                return make_error<double>(MathError::domain_error);
            }
            return v;
        }, sample(fuzz::reals(-4, 4), 0, 6), sample(fuzz::reals(-4, 4), 0, 6))
        .function("permutation_test", [](const Values& x, const Values& y, std::int64_t a,
                                         std::int64_t r, std::int64_t seed) {
            const auto p = permutation_test(x, y, mean_difference, alternative(a),
                                            static_cast<std::size_t>(r),
                                            static_cast<std::uint64_t>(seed));
            return p ? Result<double>{p->p_value} : make_error<double>(p.error());
        }, sample(wild(), 0, 5), sample(wild(), 0, 5), alternatives(), fuzz::integers(0, 300),
           fuzz::integers(0, 100))
        .law("permutation_has_no_unit", permutation_has_no_unit, sample(fuzz::reals(-4, 4), 1, 5),
             sample(fuzz::reals(-4, 4), 1, 5), alternatives(), fuzz::integers(-900, 900))
        .law("spearman_reflects", spearman_reflects, sample(fuzz::reals(-4, 4), 3, 40),
             sample(fuzz::reals(-4, 4), 3, 40), fuzz::reals(-20, 20))
        .function("bootstrap_interval", [](const Values& x, std::int64_t m, double confidence) {
            const auto b = bootstrap_interval(
                x, [](std::span<const double> v) { return real_mean(v).value_or(0.0); }, 3,
                confidence, static_cast<BootstrapMethod>(m), 100);
            return b ? Result<double>{b->lower} : make_error<double>(b.error());
        }, sample(wild(), 0, 8), fuzz::integers(0, 2),
           fuzz::mixed(fuzz::reals(0.5, 0.999), fuzz::any_real(), 0.1))
        .law("bootstrap_is_equivariant", bootstrap_is_equivariant, sample(reals(), 2, 12),
             fuzz::integers(-50, 50), fuzz::integers(0, 1000))
        .function("kernel_bandwidth", [](const Values& x, std::int64_t rule) {
            return kernel_bandwidth(x, static_cast<BandwidthRule>(rule));
        }, any_sample, fuzz::integers(0, 2))
        .function("kernel_density", [](const Values& x, const Values& at, double h) {
            return kernel_density(x, at, h);
        }, any_sample, sample(wild(), 0, 4), wild())
        .law("density_integrates_to_one", density_integrates_to_one, sample(reals(), 1, 8),
             fuzz::reals(0.05, 2))
        .function("empirical_distribution", [](const Values& x, double c) {
            const auto e = empirical_distribution(x, c);
            return e ? Result<Values>{e->upper} : make_error<Values>(e.error());
        }, any_sample, fuzz::mixed(fuzz::reals(0.5, 0.999), fuzz::any_real(), 0.1))
        .law("ecdf_counts", ecdf_counts, sample(tied(), 1, 12))
        .run();
}
