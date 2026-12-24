// Analysis of variance, contrasts and multiple comparisons.
// @author Olumuyiwa Oluwasanmi
module nimblecas.regression;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using Values = std::vector<double>;

struct OneWay {
    Values means;
    Values sizes;
    double between{};
    double within{};
    double df_between{};
    double df_within{};
};

// A residual sum of squares that is only the rounding of the data is zero.
[[nodiscard]] auto negligible(double residual, double squares) -> bool {
    return !(residual > 1e-26 * squares);
}

[[nodiscard]] auto one_way(const SampleGroups& groups) -> Result<OneWay> {
    OneWay out;
    double count = 0.0;
    return try_for_each(groups, [&](const auto& g) -> Result<void> {
        return real_mean(g).transform([&](const auto& mean) {
            out.means.push_back(mean);
            out.sizes.push_back(static_cast<double>(g.size()));
            count += static_cast<double>(g.size());
        });
    }).and_then([&]() -> Result<OneWay> {
        const double k = static_cast<double>(groups.size());
        if (groups.size() < 2 || !(count > k)) {
            return make_error<OneWay>(MathError::domain_error);
        }
        double grand = 0.0;
        for (std::size_t i = 0; i < groups.size(); ++i) {
            grand += out.means[i] * (out.sizes[i] / count);
        }
        double squares = 0.0;
        return try_for_each(std::views::iota(0UZ, groups.size()), [&](std::size_t i) -> Result<void> {
            const double d = out.means[i] - grand;
            out.between += out.sizes[i] * d * d;
            return real_variance(groups[i], 0).transform([&](const auto& var) {
                out.within += var * out.sizes[i];
                squares += (var + out.means[i] * out.means[i]) * out.sizes[i];
            });
        }).and_then([&]() -> Result<OneWay> {
            out.df_between = k - 1.0;
            out.df_within = count - k;
            if (!std::isfinite(out.between) || !std::isfinite(squares)) {
                return make_error<OneWay>(MathError::overflow);
            }
            if (negligible(out.within, squares)) {
                return make_error<OneWay>(MathError::undefined_value);
            }
            return std::move(out);
        });
    });
}

// An effect row, tested against a residual mean square.
[[nodiscard]] auto effect(std::string source, double ss, double df, double mse, double df_error)
    -> Result<AnovaRow> {
    AnovaRow row{std::move(source), ss, df, ss / df};
    row.f = row.mean_square / mse;
    const auto p = f_sf(row.f, df, df_error);
    if (!p || !std::isfinite(row.f)) {
        return make_error<AnovaRow>(p ? MathError::overflow : p.error());
    }
    row.p_value = *p;
    return row;
}

[[nodiscard]] auto residual_row(double ss, double df) -> AnovaRow {
    return {"residual", ss, df, ss / df};
}

// ---- Tail probabilities of a studentized statistic ---------------------------

[[nodiscard]] auto phi_cdf(double z) -> double { return 0.5 * std::erfc(-z / std::numbers::sqrt2); }
[[nodiscard]] auto phi_density(double z) -> double {
    return std::exp(-0.5 * z * z) * std::numbers::inv_sqrtpi / std::numbers::sqrt2;
}

// Trapezoidal rule. Spectrally accurate for the smooth, rapidly decaying integrands used here.
template <class F>
[[nodiscard]] auto trapezoid(double lo, double hi, double step, F f) -> double {
    const auto count = static_cast<std::size_t>(std::ceil((hi - lo) / step));
    double sum = 0.0;
    for (std::size_t i = 0; i <= count; ++i) {
        sum += f(lo + static_cast<double>(i) * step);
    }
    return sum * step;
}

// P(range of k standard normals >= w), or < w.
[[nodiscard]] auto normal_range(double w, std::size_t k, bool upper) -> double {
    const double others = static_cast<double>(k) - 1.0;
    const auto integrand = [&](double z) {
        const double a = phi_cdf(z);
        if (a == 0.0) {
            return 0.0;
        }
        // Phi(z) - Phi(z - w) without cancellation on either side of zero.
        if (upper) {
            const double ratio = std::min(phi_cdf(z - w) / a, 1.0);
            return phi_density(z) * std::pow(a, others) *
                   -std::expm1(others * std::log1p(-ratio));
        }
        const double mass = z - w > 0.0 ? phi_cdf(w - z) - phi_cdf(-z) : a - phi_cdf(z - w);
        return phi_density(z) * std::pow(std::max(mass, 0.0), others);
    };
    return static_cast<double>(k) * trapezoid(-9.0, 9.0 + 0.5 * w, 0.2, integrand);
}

// E[inner(d S)] with S = sqrt(chi^2_df / df), integrated in log S. `d` places the lower end.
template <class F>
[[nodiscard]] auto studentize(double d, double df, F inner) -> double {
    // The tail differs from that of the normal distribution by a relative d^4 / df at most, and d is
    // below 80 where the tail is not 0.
    if (df > 1e18) {
        return inner(d);
    }
    // The density of log S, up to a constant that the same quadrature supplies.
    const auto log_density = [df](double u) {
        return std::abs(u) < 1e-3 ? -df * u * u * (1.0 + u * (2.0 / 3.0 + u * (1.0 / 3.0 + u * 2.0 / 15.0)))
                                  : 0.5 * df * (2.0 * u - std::expm1(2.0 * u));
    };
    const double spread = 1.0 / std::sqrt(df);
    const double centre = -0.5 * std::log1p(d * d / (2.0 * df));
    double lo = centre - std::max(45.0 / df, 12.0 * spread);
    if (df > 1e4) {
        lo = std::max(lo, -40.0 * spread);  // the density is 0 in double precision below
    }
    double hi = 4.0 * spread;
    while (log_density(hi) > -45.0) {
        hi += spread;
    }
    const double step = std::min(0.08, 0.35 * spread);
    const auto count = static_cast<std::size_t>(std::ceil((hi - lo) / step));
    double sum = 0.0;
    double norm = 0.0;
    for (std::size_t i = 0; i <= count; ++i) {
        const double u = lo + static_cast<double>(i) * step;
        const double weight = std::exp(log_density(u));
        norm += weight;
        if (weight > 0.0) {
            sum += weight * inner(d * std::exp(u));
        }
    }
    return sum / norm;
}

[[nodiscard]] auto range_arguments(std::size_t k, double df) -> bool {
    return k >= 2 && k <= 200 && df >= 1.0;
}

[[nodiscard]] auto range_tail(double q, std::size_t k, double df, bool upper) -> double {
    if (q <= 0.0) {
        return upper ? 1.0 : 0.0;
    }
    if (std::isinf(q)) {
        return upper ? 0.0 : 1.0;
    }
    const double v =
        studentize(std::min(q, 1e150), df, [&](double w) {
            // Beyond 80 the upper tail of the range is below the smallest double.
            return w > 80.0 ? (upper ? 0.0 : 1.0) : normal_range(w, k, upper);
        });
    return std::clamp(v, 0.0, 1.0);
}

// The d with tail(d) = alpha for a decreasing tail, by the Illinois method on log tail.
template <class F>
[[nodiscard]] auto solve_tail(F tail, double alpha) -> Result<double> {
    const double target = std::log(alpha);
    const auto excess = [&](double d) { return std::log(std::max(tail(d), 1e-300)) - target; };
    double lo = 0.0;
    double flo = -target;
    double hi = 4.0;
    double fhi = excess(hi);
    for (int i = 0; fhi > 0.0; ++i) {
        if (i == 60) {
            return make_error<double>(MathError::overflow);
        }
        lo = hi;
        flo = fhi;
        hi *= 2.0;
        fhi = excess(hi);
    }
    int side = 0;
    for (int i = 0; i < 200; ++i) {
        double d = (lo * fhi - hi * flo) / (fhi - flo);
        if (!(d > lo && d < hi)) {
            d = 0.5 * (lo + hi);
        }
        const double fd = excess(d);
        if (std::abs(fd) < 1e-12 || hi - lo < 1e-13 * hi) {
            return d;
        }
        if (fd > 0.0) {
            lo = d;
            flo = fd;
            if (side == 1) {
                fhi *= 0.5;
            }
            side = 1;
        } else {
            hi = d;
            fhi = fd;
            if (side == -1) {
                flo *= 0.5;
            }
            side = -1;
        }
    }
    return make_error<double>(MathError::not_converged);
}

[[nodiscard]] auto confidence_ok(double c) -> bool { return c >= 0.5 && c <= 0.9999; }

}  // namespace

auto anova_one_way(const SampleGroups& groups) -> Result<AnovaTable> {
    return one_way(groups).and_then([&](const auto& w) -> Result<AnovaTable> {
        const double mse = w.within / w.df_within;
        return effect("groups", w.between, w.df_between, mse, w.df_within).and_then([&](const auto& row) -> Result<AnovaTable> { return AnovaTable{{row, residual_row(w.within, w.df_within)}}; });
    });
}

auto anova_two_way(std::span<const TwoWayObservation> data, SumsOfSquares type)
    -> Result<AnovaTable> {
    const auto bad = [] { return make_error<AnovaTable>(MathError::domain_error); };
    std::size_t a = 0;
    std::size_t b = 0;
    for (const auto& o : data) {
        if (!std::isfinite(o.y) || o.a >= 500 || o.b >= 500) {
            return bad();
        }
        a = std::max(a, o.a + 1);
        b = std::max(b, o.b + 1);
    }
    const std::size_t n = data.size();
    if (a < 2 || b < 2 || a * b > 500 || n <= a * b) {
        return bad();
    }
    std::vector<Values> cells(a * b);
    Values y;
    y.reserve(n);
    for (const auto& o : data) {
        const std::size_t cell = o.a * b + o.b;
        cells[cell].push_back(o.y);
        y.push_back(o.y);
    }
    const auto grand = real_mean(y);
    double residual = 0.0;
    double squares = 0.0;
    for (const auto& cell : cells) {
        const auto var = real_variance(cell, 0);
        if (!var) {
            return bad();  // an empty cell
        }
        residual += *var * static_cast<double>(cell.size());
    }
    for (double& v : y) {
        squares += v * v;
        v -= *grand;
    }
    if (negligible(residual, squares)) {
        return make_error<AnovaTable>(MathError::undefined_value);
    }
    // Residual sum of squares of the additive sub-models.
    const auto rss = [&](bool with_a, bool with_b) -> Result<double> {
        const std::size_t first_b = 1 + (with_a ? a - 1 : 0);
        RealMatrix x(n, first_b + (with_b ? b - 1 : 0));
        for (std::size_t i = 0; i < n; ++i) {
            const auto row = x.row(i);
            row.front() = 1.0;
            if (with_a && data[i].a > 0) {
                row[data[i].a] = 1.0;
            }
            if (with_b && data[i].b > 0) {
                row.subspan(first_b)[data[i].b - 1] = 1.0;
            }
        }
        return householder_least_squares(x, y).and_then([&](const auto& fit) -> Result<double> { return fit.residual_sum_squares; });
    };
    const auto none = rss(false, false);
    const auto only_a = rss(true, false);
    const auto only_b = rss(false, true);
    const auto both = rss(true, true);
    if (!none || !only_a || !only_b || !both) {
        return make_error<AnovaTable>(MathError::overflow);
    }
    const bool sequential = type == SumsOfSquares::sequential;
    const double ss_a = std::max(sequential ? *none - *only_a : *only_b - *both, 0.0);
    const double ss_b = std::max(*only_a - *both, 0.0);
    const double ss_ab = std::max(*both - residual, 0.0);
    const double df_a = static_cast<double>(a - 1);
    const double df_b = static_cast<double>(b - 1);
    const double df_error = static_cast<double>(n - a * b);
    const double mse = residual / df_error;
    AnovaTable table;
    return try_for_each(std::array{std::tuple{"A", ss_a, df_a}, std::tuple{"B", ss_b, df_b},
          std::tuple{"A:B", ss_ab, df_a * df_b}}, [&](const auto& entry) -> Result<void> {
        const auto& [source, ss, df] = entry;
        return effect(source, ss, df, mse, df_error).transform([&](const auto& row) { table.rows.push_back(row); });
    }).and_then([&]() -> Result<AnovaTable> {
        table.rows.push_back(residual_row(residual, df_error));
        return std::move(table);
    });
}

auto anova_repeated_measures(const RealMatrix& data) -> Result<RepeatedMeasuresAnova> {
    using Out = RepeatedMeasuresAnova;
    const std::size_t n = data.rows();
    const std::size_t k = data.cols();
    if (n < 2 || k < 2 || !data.finite()) {
        return make_error<Out>(MathError::domain_error);
    }
    const double dn = static_cast<double>(n);
    const double dk = static_cast<double>(k);
    Values row_mean(n, 0.0);
    Values column_mean(k, 0.0);
    double grand = 0.0;
    double squares = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < k; ++j) {
            const double v = data.at(i, j);
            row_mean[i] += v / dk;
            column_mean[j] += v / dn;
            grand += v / (dn * dk);
            squares += v * v;
        }
    }
    double ss_condition = 0.0;
    double ss_subject = 0.0;
    double ss_error = 0.0;
    for (const double m : column_mean) {
        ss_condition += dn * (m - grand) * (m - grand);
    }
    for (const double m : row_mean) {
        ss_subject += dk * (m - grand) * (m - grand);
    }
    RealMatrix centred(n, k);  // doubly centred data: the residuals
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < k; ++j) {
            const double r = data.at(i, j) - row_mean[i] - column_mean[j] + grand;
            centred.set(i, j, r);
            ss_error += r * r;
        }
    }
    if (!std::isfinite(squares)) {
        return make_error<Out>(MathError::overflow);
    }
    if (negligible(ss_error, squares)) {
        return make_error<Out>(MathError::undefined_value);
    }
    // Box's epsilon from the covariance of the doubly centred columns.
    return real_product(real_transpose(centred), centred).and_then([&](const auto& gram) -> Result<Out> {
        double trace = 0.0;
        double trace_square = 0.0;
        for (std::size_t i = 0; i < k; ++i) {
            trace += gram.at(i, i) / ss_error;
            for (std::size_t j = 0; j < k; ++j) {
                const double e = gram.at(i, j) / ss_error;
                trace_square += e * e;
            }
        }
        Out out;
        const double df_condition = dk - 1.0;
        const double df_error = df_condition * (dn - 1.0);
        const double mse = ss_error / df_error;
        return effect("condition", ss_condition, df_condition, mse, df_error).and_then([&](const auto& row) -> Result<Out> {
            out.table.rows = {row,
                              {"subject", ss_subject, dn - 1.0, ss_subject / (dn - 1.0)},
                              residual_row(ss_error, df_error)};
            out.epsilon_greenhouse_geisser =
                std::min(trace * trace / (df_condition * trace_square), 1.0);
            const double eps = out.epsilon_greenhouse_geisser;
            const double denominator = df_condition * (dn - 1.0 - df_condition * eps);
            out.epsilon_huynh_feldt =
                denominator > 0.0 ? std::min((dn * df_condition * eps - 2.0) / denominator, 1.0) : 1.0;
            // With two subjects the formula can fall to zero or below; the lower bound of epsilon holds.
            out.epsilon_huynh_feldt = std::max(out.epsilon_huynh_feldt, 1.0 / df_condition);
            return zip_results(f_sf(row.f, df_condition * eps, df_error * eps), f_sf(row.f, df_condition * out.epsilon_huynh_feldt,
                                 df_error * out.epsilon_huynh_feldt)).and_then(unpacked([&](const auto& gg, const auto& hf) -> Result<Out> {
                out.p_greenhouse_geisser = gg;
                out.p_huynh_feldt = hf;
                return std::move(out);
            }));
        });
    });
}

auto linear_contrast(const SampleGroups& groups, std::span<const double> c)
    -> Result<ContrastResult> {
    const auto bad = [] { return make_error<ContrastResult>(MathError::domain_error); };
    double sum = 0.0;
    double size = 0.0;
    for (const double v : c) {
        sum += v;
        size += std::abs(v);
    }
    if (c.size() != groups.size() || !std::isfinite(size) || !(size > 0.0) ||
        std::abs(sum) > 1e-9 * size) {
        return bad();
    }
    return one_way(groups).and_then([&](const auto& w) -> Result<ContrastResult> {
        ContrastResult out;
        out.df = w.df_within;
        double spread = 0.0;
        for (std::size_t i = 0; i < c.size(); ++i) {
            out.estimate += c[i] * w.means[i];
            spread += c[i] * c[i] / w.sizes[i];
        }
        out.standard_error = std::sqrt(w.within / w.df_within * spread);
        out.t = out.estimate / out.standard_error;
        if (!std::isfinite(out.t) || !std::isfinite(out.standard_error)) {
            return make_error<ContrastResult>(MathError::overflow);
        }
        return zip_results(student_t_two_sided(out.t, out.df), f_sf(out.t * out.t / w.df_between, w.df_between, w.df_within)).and_then(unpacked([&](const auto& p, const auto& s) -> Result<ContrastResult> {
            out.p_value = p;
            out.p_value_scheffe = s;
            return std::move(out);
        }));
    });
}

auto adjust_p_values(std::span<const double> p, PAdjust method) -> Result<std::vector<double>> {
    if (p.empty() ||
        !std::ranges::all_of(p, [](double v) { return v >= 0.0 && v <= 1.0; })) {
        return make_error<Values>(MathError::domain_error);
    }
    const std::size_t m = p.size();
    std::vector<std::size_t> order(m);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::stable_sort(order, {}, [&](std::size_t i) { return p[i]; });
    const double dm = static_cast<double>(m);
    double harmonic = 0.0;
    for (std::size_t i = 1; i <= m; ++i) {
        harmonic += 1.0 / static_cast<double>(i);
    }
    Values out(m);
    // `rank` counts from 1, the smallest p-value.
    const auto raw = [&](std::size_t rank) {
        const std::size_t index = rank - 1;
        const double v = p[order[index]];
        const double r = static_cast<double>(rank);
        switch (method) {
            case PAdjust::bonferroni: return dm * v;
            case PAdjust::holm:
            case PAdjust::hochberg: return (dm - r + 1.0) * v;
            case PAdjust::benjamini_hochberg: return dm / r * v;
            case PAdjust::benjamini_yekutieli: return harmonic * dm / r * v;
        }
        return 1.0;
    };
    if (method == PAdjust::bonferroni || method == PAdjust::holm) {
        double running = 0.0;
        for (std::size_t rank = 1; rank <= m; ++rank) {
            const double v = std::min(raw(rank), 1.0);
            running = std::max(running, v);
            const std::size_t index = rank - 1;
            out[order[index]] = method == PAdjust::holm ? running : v;
        }
    } else {
        double running = 1.0;
        for (std::size_t rank = m; rank >= 1; --rank) {
            running = std::min(running, raw(rank));
            const std::size_t index = rank - 1;
            out[order[index]] = running;
        }
    }
    return out;
}

auto studentized_range_cdf(double q, std::size_t k, double df) -> Result<double> {
    if (std::isnan(q) || !range_arguments(k, df)) {
        return make_error<double>(MathError::domain_error);
    }
    return range_tail(q, k, df, false);
}

auto studentized_range_sf(double q, std::size_t k, double df) -> Result<double> {
    if (std::isnan(q) || !range_arguments(k, df)) {
        return make_error<double>(MathError::domain_error);
    }
    return range_tail(q, k, df, true);
}

auto studentized_range_quantile(double p, std::size_t k, double df) -> Result<double> {
    if (!(p >= 1e-8 && p <= 1.0 - 1e-8) || !range_arguments(k, df)) {
        return make_error<double>(MathError::domain_error);
    }
    return solve_tail([&](double q) { return range_tail(q, k, df, true); }, 1.0 - p);
}

auto tukey_hsd(const SampleGroups& groups, double confidence)
    -> Result<std::vector<PairComparison>> {
    using Out = std::vector<PairComparison>;
    if (!confidence_ok(confidence) || groups.size() > 50) {
        return make_error<Out>(MathError::domain_error);
    }
    return one_way(groups).and_then([&](const auto& w) -> Result<Out> {
        const std::size_t k = groups.size();
        return studentized_range_quantile(confidence, k, w.df_within).and_then([&](const auto& critical) -> Result<Out> {
            const double mse = w.within / w.df_within;
            Out out;
            for (std::size_t i = 0; i < k; ++i) {
                for (std::size_t j = i + 1; j < k; ++j) {
                    PairComparison c{.first = i, .second = j, .difference = w.means[i] - w.means[j]};
                    c.standard_error = std::sqrt(mse * (1.0 / w.sizes[i] + 1.0 / w.sizes[j]));
                    const double q = std::abs(c.difference) * std::numbers::sqrt2 / c.standard_error;
                    c.p_value = range_tail(q, k, w.df_within, true);
                    const double half = critical * c.standard_error / std::numbers::sqrt2;
                    c.lower = c.difference - half;
                    c.upper = c.difference + half;
                    if (!std::isfinite(c.lower) || !std::isfinite(c.upper) || std::isnan(c.p_value)) {
                        return make_error<Out>(MathError::overflow);
                    }
                    out.push_back(c);
                }
            }
            return std::move(out);
        });
    });
}

auto dunnett(const SampleGroups& groups, std::size_t control, double confidence)
    -> Result<std::vector<PairComparison>> {
    using Out = std::vector<PairComparison>;
    if (!confidence_ok(confidence) || control >= groups.size() || groups.size() > 50) {
        return make_error<Out>(MathError::domain_error);
    }
    return one_way(groups).and_then([&](const auto& w) -> Result<Out> {
        // T_i = (l_i Z_0 + sqrt(1 - l_i^2) Z_i) / S with l_i^2 = n_i / (n_i + n_control), so the
        // maximum factorizes given Z_0 and S.
        Values loading;
        Values rest;
        double step = 0.2;
        for (std::size_t i = 0; i < groups.size(); ++i) {
            if (i == control) {
                continue;
            }
            const double total = w.sizes[i] + w.sizes[control];
            loading.push_back(std::sqrt(w.sizes[i] / total));
            rest.push_back(std::sqrt(w.sizes[control] / total));
            step = std::min(step, 0.5 * std::sqrt(w.sizes[control] / w.sizes[i]));
        }
        if (step < 0.02) {
            // A group more than 625 times the control: the quadrature is not verified there.
            return make_error<Out>(MathError::not_implemented);
        }
        const auto exceed = [&](double d) {
            const auto integrand = [&](double z) {
                double log_inside = 0.0;
                for (std::size_t i = 0; i < loading.size(); ++i) {
                    const double outside = phi_cdf(-(d + loading[i] * z) / rest[i]) +
                                           phi_cdf((loading[i] * z - d) / rest[i]);
                    log_inside += std::log1p(-std::min(outside, 1.0));
                }
                return phi_density(z) * -std::expm1(log_inside);
            };
            const double reach = 9.0 + std::min(d, 80.0);
            return trapezoid(-reach, reach, step, integrand);
        };
        const auto tail = [&](double d) {
            if (d <= 0.0) {
                return 1.0;
            }
            const double v = studentize(std::min(d, 1e150), w.df_within, [&](double t) {
                return t > 80.0 ? 0.0 : exceed(t);
            });
            return std::clamp(v, 0.0, 1.0);
        };
        return solve_tail(tail, 1.0 - confidence).and_then([&](const auto& critical) -> Result<Out> {
            const double mse = w.within / w.df_within;
            Out out;
            for (std::size_t i = 0; i < groups.size(); ++i) {
                if (i == control) {
                    continue;
                }
                PairComparison c{.first = i, .second = control,
                                 .difference = w.means[i] - w.means[control]};
                c.standard_error = std::sqrt(mse * (1.0 / w.sizes[i] + 1.0 / w.sizes[control]));
                c.p_value = tail(std::abs(c.difference) / c.standard_error);
                c.lower = c.difference - critical * c.standard_error;
                c.upper = c.difference + critical * c.standard_error;
                if (!std::isfinite(c.lower) || !std::isfinite(c.upper) || std::isnan(c.p_value)) {
                    return make_error<Out>(MathError::overflow);
                }
                out.push_back(c);
            }
            return std::move(out);
        });
    });
}

}  // namespace nimblecas
