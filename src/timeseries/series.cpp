// Correlations, smoothing, unit root tests, vector autoregression and decomposition.
// @author Olumuyiwa Oluwasanmi
module nimblecas.timeseries;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.optimize;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using Values = std::vector<double>;

// Element i of a view: std::span has no at() before C++26.
[[nodiscard]] auto item(std::span<const double> v, std::size_t i) -> double {
    return v.subspan(i, 1).front();
}

[[nodiscard]] auto finite_all(std::span<const double> x) -> bool {
    return std::ranges::all_of(x, [](double v) { return std::isfinite(v); });
}

[[nodiscard]] auto mean_of(std::span<const double> x) -> double {
    return std::accumulate(x.begin(), x.end(), 0.0) / static_cast<double>(x.size());
}

// y less its first value. A large level would cost the digits of the variation in what follows.
[[nodiscard]] auto from_first(std::span<const double> y) -> Values {
    Values out;
    for (const double v : y) {
        out.push_back(v - y.front());
    }
    return out;
}

[[nodiscard]] auto constant(std::span<const double> x) -> bool {
    return std::ranges::adjacent_find(x, std::ranges::not_equal_to{}) == x.end();
}

}  // namespace

auto sample_autocovariance(std::span<const double> x, std::size_t max_lag) -> Result<Values> {
    if (x.empty() || max_lag >= x.size() || !finite_all(x)) {
        return make_error<Values>(MathError::domain_error);
    }
    Values d = from_first(x);
    const double mean = mean_of(d);
    for (double& v : d) {
        v -= mean;
    }
    Values out;
    for (std::size_t lag = 0; lag <= max_lag; ++lag) {
        const auto later = std::span<const double>(d).subspan(lag);
        out.push_back(std::inner_product(later.begin(), later.end(), d.begin(), 0.0) /
                      static_cast<double>(x.size()));
    }
    if (!finite_all(out)) {
        return make_error<Values>(MathError::overflow);
    }
    return out;
}

auto sample_acf(std::span<const double> x, std::size_t max_lag) -> Result<Values> {
    return sample_autocovariance(x, max_lag).and_then([&](auto g) -> Result<Values> {
        const double g0 = g.front();
        if (!(g0 > 0.0)) {
            return make_error<Values>(MathError::undefined_value);
        }
        for (double& v : g) {
            v /= g0;
        }
        return g;
    });
}

auto levinson_durbin(std::span<const double> r) -> Result<LevinsonDurbin> {
    using Out = LevinsonDurbin;
    if (r.empty() || !finite_all(r) || !(r.front() > 0.0)) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out;
    double error = r.front();
    out.error_variances.push_back(error);
    for (std::size_t k = 1; k < r.size(); ++k) {
        double s = r[k];
        for (std::size_t i = 0; i < out.coefficients.size(); ++i) {
            s -= out.coefficients[i] * item(r, k - 1 - i);
        }
        const double kappa = s / error;
        if (!(std::abs(kappa) < 1.0)) {
            return make_error<Out>(MathError::domain_error);
        }
        const Values previous = out.coefficients;
        for (std::size_t i = 0; i < previous.size(); ++i) {
            out.coefficients[i] -= kappa * previous.at(previous.size() - 1 - i);
        }
        out.coefficients.push_back(kappa);
        out.reflection.push_back(kappa);
        error *= (1.0 - kappa) * (1.0 + kappa);
        out.error_variances.push_back(error);
    }
    return finite_all(out.coefficients) ? Result<Out>{std::move(out)} : make_error<Out>(MathError::overflow);
}

auto sample_pacf(std::span<const double> x, std::size_t max_lag) -> Result<Values> {
    return sample_acf(x, max_lag).and_then([&](const auto& r) -> Result<Values> {
        const auto solved = levinson_durbin(r);
        if (!solved) {
            return make_error<Values>(MathError::undefined_value);
        }
        Values out{1.0};
        out.insert(out.end(), solved->reflection.begin(), solved->reflection.end());
        return std::move(out);
    });
}

auto yule_walker_fit(std::span<const double> x, std::size_t p) -> Result<LevinsonDurbin> {
    return sample_autocovariance(x, p).and_then([&](const auto& g) -> Result<LevinsonDurbin> {
        if (!(g.front() > 0.0)) {
            return make_error<LevinsonDurbin>(MathError::undefined_value);
        }
        return levinson_durbin(g);
    });
}

auto ljung_box(std::span<const double> x, std::size_t lags, std::size_t fitted)
    -> Result<PortmanteauTest> {
    if (lags == 0 || fitted >= lags) {
        return make_error<PortmanteauTest>(MathError::domain_error);
    }
    return sample_acf(x, lags).and_then([&](const auto& r) -> Result<PortmanteauTest> {
        const double n = static_cast<double>(x.size());
        double q = 0.0;
        for (std::size_t k = 1; k <= lags; ++k) {
            q += r[k] * r[k] / (n - static_cast<double>(k));
        }
        q *= n * (n + 2.0);
        const double df = static_cast<double>(lags - fitted);
        return chi_square_sf(q, df).and_then([&](const auto& p) -> Result<PortmanteauTest> { return PortmanteauTest{q, df, p}; });
    });
}

// --- Exponential smoothing ----------------------------------------------------------

namespace {

[[nodiscard]] auto smooth(std::span<const double> y, const SmoothingSpec& spec, double alpha,
                          double beta, double gamma) -> SmoothingFit {
    const bool seasonal = spec.seasonality != Seasonality::none;
    const bool times = spec.seasonality == Seasonality::multiplicative;
    const std::size_t m = seasonal ? spec.period : 1;
    SmoothingFit out;
    out.alpha = alpha;
    out.beta = spec.trend ? beta : 0.0;
    out.gamma = seasonal ? gamma : 0.0;
    out.seasonality = spec.seasonality;
    Values season(m, times ? 1.0 : 0.0);
    if (seasonal) {
        out.level = mean_of(y.first(m));
        out.trend = spec.trend
                        ? (mean_of(y.subspan(m, m)) - out.level) / static_cast<double>(m)
                        : 0.0;
        for (std::size_t i = 0; i < m; ++i) {
            season[i] = times ? y[i] / out.level : y[i] - out.level;
        }
        out.first_fitted = m;
    } else {
        out.level = y[0];
        out.trend = spec.trend ? y[1] - y[0] : 0.0;
        out.first_fitted = 1;
    }
    for (std::size_t t = out.first_fitted; t < y.size(); ++t) {
        double& s = season.at(t % m);
        const double carried = out.level + out.trend;
        const double predicted = times ? carried * s : carried + s;
        out.fitted.push_back(predicted);
        const double e = y[t] - predicted;
        out.sum_squared_errors += e * e;
        const double level = alpha * (times ? y[t] / s : y[t] - s) + (1.0 - alpha) * carried;
        if (spec.trend) {
            out.trend = out.beta * (level - out.level) + (1.0 - out.beta) * out.trend;
        }
        if (seasonal) {
            s = out.gamma * (times ? y[t] / level : y[t] - level) + (1.0 - out.gamma) * s;
        }
        out.level = level;
    }
    if (seasonal) {
        for (std::size_t h = 0; h < m; ++h) {
            out.seasonals.push_back(season.at((y.size() + h) % m));
        }
    }
    return out;
}

}  // namespace

auto exponential_smoothing(std::span<const double> y, const SmoothingSpec& spec)
    -> Result<SmoothingFit> {
    const auto bad = make_error<SmoothingFit>(MathError::domain_error);
    const bool seasonal = spec.seasonality != Seasonality::none;
    if (!finite_all(y) || y.size() < 3 ||
        (seasonal && (spec.period < 2 || spec.period > y.size() / 2))) {
        return bad;
    }
    if (spec.seasonality == Seasonality::multiplicative &&
        !std::ranges::all_of(y, [](double v) { return v > 0.0; })) {
        return bad;
    }
    const std::array<std::optional<double>, 3> given{spec.alpha, spec.beta, spec.gamma};
    const std::array<bool, 3> used{true, spec.trend, seasonal};
    std::vector<std::size_t> free;
    std::size_t index = 0;
    for (const auto& g : given) {
        if (g && !(*g >= 0.0 && *g <= 1.0)) {
            return bad;
        }
        if (!g && used.at(index)) {
            free.push_back(index);
        }
        ++index;
    }
    const auto run = [&](std::span<const double> u) {
        std::array<double, 3> c{given[0].value_or(0.0), given[1].value_or(0.0),
                                given[2].value_or(0.0)};
        std::size_t at = 0;
        for (const std::size_t which : free) {
            const double s = std::sin(u[at++]);
            c.at(which) = s * s;  // covers [0, 1], ends included
        }
        return smooth(y, spec, c[0], c[1], c[2]);
    };
    double size = 0.0;
    for (const double v : y) {
        size += v * v;
    }
    size = size > 0.0 ? size : 1.0;
    Values best(free.size(), 0.6);
    if (!free.empty()) {
        const auto objective = [&](std::span<const double> u) {
            const double value = run(u).sum_squared_errors / size;
            return std::isfinite(value) ? value : 1e100;
        };
        double least = objective(best);
        optimize::Options options;
        options.grad_tol = 1e-12;
        options.max_iterations = 3000;
        for (const double start : {0.35, 0.7, 1.2}) {
            const auto coarse = optimize::nelder_mead(objective, Values(free.size(), start), options);
            if (!coarse) {
                continue;
            }
            const auto fine = optimize::bfgs(objective, coarse->x, {}, options);
            const auto& chosen = fine && fine->fx <= coarse->fx ? *fine : *coarse;
            if (chosen.fx < least) {
                least = chosen.fx;
                best = chosen.x;
            }
        }
    }
    SmoothingFit out = run(best);
    if (!std::isfinite(out.sum_squared_errors) || !std::isfinite(out.level) ||
        !std::isfinite(out.trend) || !finite_all(out.seasonals)) {
        return make_error<SmoothingFit>(MathError::overflow);
    }
    return out;
}

auto smoothing_forecast(const SmoothingFit& fit, std::size_t horizon) -> Result<Values> {
    const bool times = fit.seasonality == Seasonality::multiplicative;
    if (horizon == 0 || horizon > 100000 ||
        (fit.seasonality != Seasonality::none && fit.seasonals.empty())) {
        return make_error<Values>(MathError::domain_error);
    }
    Values out;
    for (std::size_t h = 1; h <= horizon; ++h) {
        double value = fit.level + static_cast<double>(h) * fit.trend;
        if (fit.seasonality != Seasonality::none) {
            const double s = fit.seasonals.at((h - 1) % fit.seasonals.size());
            value = times ? value * s : value + s;
        }
        if (!std::isfinite(value)) {
            return make_error<Values>(MathError::overflow);
        }
        out.push_back(value);
    }
    return out;
}

// --- Unit roots ---------------------------------------------------------------------

auto adf_test(std::span<const double> y, std::size_t lags, Deterministic terms)
    -> Result<UnitRootTest> {
    const auto bad = make_error<UnitRootTest>(MathError::domain_error);
    const std::size_t fixed = terms == Deterministic::none ? 0
                              : terms == Deterministic::constant ? 1
                                                                 : 2;
    if (lags > 200 || y.size() < 2 * lags + fixed + 8 || !finite_all(y)) {
        return bad;
    }
    const std::size_t rows = y.size() - 1 - lags;
    const std::size_t columns = fixed + 1 + lags;
    // With a constant term the statistic does not depend on the level.
    const Values level = fixed >= 1 ? from_first(y) : Values(y.begin(), y.end());
    RealMatrix x(rows, columns);
    Values change(rows);
    for (std::size_t r = 0; r < rows; ++r) {
        const std::size_t t = r + lags + 1;
        change[r] = y[t] - item(y, t - 1);
        std::size_t c = 0;
        if (fixed >= 1) {
            x.set(r, c++, 1.0);
        }
        if (fixed == 2) {
            x.set(r, c++, static_cast<double>(t));
        }
        x.set(r, c++, item(level, t - 1));
        for (std::size_t i = 1; i <= lags; ++i) {
            x.set(r, c++, item(y, t - i) - item(y, t - i - 1));
        }
    }
    const auto fit = householder_least_squares(x, change);
    double total = 0.0;
    for (const double v : change) {
        total += v * v;
    }
    if (!fit || !(fit->residual_sum_squares > 1e-24 * total)) {
        return make_error<UnitRootTest>(MathError::undefined_value);
    }
    const double variance =
        fit->residual_sum_squares / static_cast<double>(rows - columns);
    const double se = std::sqrt(variance * fit->unscaled_covariance.at(fixed, fixed));
    // MacKinnon (2010), Table 2: b0 + b1/T + b2/T^2 + b3/T^3 for one variable.
    using Row = std::array<double, 4>;
    static constexpr std::array<std::array<Row, 3>, 3> surface{{
        {{{-2.56574, -2.2358, -3.627, 0.0},
          {-1.94100, -0.2686, -3.365, 31.223},
          {-1.61682, 0.2656, -2.714, 25.364}}},
        {{{-3.43035, -6.5393, -16.786, -79.433},
          {-2.86154, -2.8903, -4.234, -40.040},
          {-2.56677, -1.5384, -2.809, 0.0}}},
        {{{-3.95877, -9.0531, -28.428, -134.155},
          {-3.41049, -4.3904, -9.036, -45.374},
          {-3.12705, -2.5856, -3.925, -22.380}}},
    }};
    const double inverse = 1.0 / static_cast<double>(rows);
    const auto critical = [&](std::size_t level) {
        const Row& b = surface.at(fixed).at(level);
        return b[0] + inverse * (b[1] + inverse * (b[2] + inverse * b[3]));
    };
    UnitRootTest out{fit->coefficients[fixed] / se, critical(0), critical(1), critical(2), lags};
    if (!std::isfinite(out.statistic)) {
        return make_error<UnitRootTest>(MathError::undefined_value);
    }
    return out;
}

auto kpss_test(std::span<const double> series, Deterministic terms, std::optional<std::size_t> lags)
    -> Result<UnitRootTest> {
    const std::size_t n = series.size();
    const std::size_t l = lags.value_or(static_cast<std::size_t>(
        std::floor(4.0 * std::pow(static_cast<double>(n) / 100.0, 0.25))));
    if (terms == Deterministic::none || n < 4 || l >= n || !finite_all(series)) {
        return make_error<UnitRootTest>(MathError::domain_error);
    }
    const Values y = from_first(series);
    const bool trend = terms == Deterministic::trend;
    const double mean = mean_of(y);
    const double middle = static_cast<double>(n - 1) / 2.0;
    double slope = 0.0;
    if (trend) {
        double sxy = 0.0;
        double sxx = 0.0;
        for (std::size_t t = 0; t < n; ++t) {
            const double d = static_cast<double>(t) - middle;
            sxy += d * (y[t] - mean);
            sxx += d * d;
        }
        slope = sxy / sxx;
    }
    Values e;
    double total = 0.0;
    double residual = 0.0;
    for (std::size_t t = 0; t < n; ++t) {
        e.push_back(y[t] - mean - slope * (static_cast<double>(t) - middle));
        total += y[t] * y[t];
        residual += e.back() * e.back();
    }
    if (constant(y) || !(residual > 1e-24 * total)) {
        return make_error<UnitRootTest>(MathError::undefined_value);
    }
    double partial = 0.0;
    double numerator = 0.0;
    for (const double v : e) {
        partial += v;
        numerator += partial * partial;
    }
    double variance = residual;
    for (std::size_t k = 1; k <= l; ++k) {
        const auto later = std::span<const double>(e).subspan(k);
        const double weight = 1.0 - static_cast<double>(k) / static_cast<double>(l + 1);
        variance += 2.0 * weight * std::inner_product(later.begin(), later.end(), e.begin(), 0.0);
    }
    const double size = static_cast<double>(n);
    variance /= size;
    const double statistic = numerator / (size * size * variance);
    if (!(variance > 0.0) || !std::isfinite(statistic)) {
        return make_error<UnitRootTest>(MathError::undefined_value);
    }
    return trend ? UnitRootTest{statistic, 0.216, 0.146, 0.119, l}
                 : UnitRootTest{statistic, 0.739, 0.463, 0.347, l};
}

// --- Vector autoregression ----------------------------------------------------------

namespace {

// Rows t = lags.. of the constant and the lags of every column not in `without`.
[[nodiscard]] auto var_design(const RealMatrix& data, std::size_t lags,
                              std::span<const std::size_t> without) -> RealMatrix {
    std::vector<std::size_t> kept;
    for (std::size_t j = 0; j < data.cols(); ++j) {
        if (std::ranges::find(without, j) == without.end()) {
            kept.push_back(j);
        }
    }
    RealMatrix x(data.rows() - lags, 1 + lags * data.cols() - lags * (data.cols() - kept.size()));
    for (std::size_t r = 0; r < x.rows(); ++r) {
        std::size_t c = 0;
        x.set(r, c++, 1.0);
        for (std::size_t i = 1; i <= lags; ++i) {
            for (const std::size_t j : kept) {
                x.set(r, c++, data.at(r + lags - i, j));
            }
        }
    }
    return x;
}

[[nodiscard]] auto var_usable(const RealMatrix& data, std::size_t lags) -> bool {
    return data.cols() >= 1 && data.cols() <= 50 && lags >= 1 && lags <= 100 && data.finite() &&
           data.rows() > lags + lags * data.cols() + data.cols() + 1;
}

[[nodiscard]] auto tail_of(const RealMatrix& data, std::size_t lags, std::size_t column)
    -> Values {
    Values y;
    for (std::size_t t = lags; t < data.rows(); ++t) {
        y.push_back(data.at(t, column));
    }
    return y;
}

}  // namespace

auto fit_var(const RealMatrix& data, std::size_t lags) -> Result<VarFit> {
    if (!var_usable(data, lags)) {
        return make_error<VarFit>(MathError::domain_error);
    }
    const std::size_t k = data.cols();
    const RealMatrix x = var_design(data, lags, {});
    const std::size_t t = x.rows();
    VarFit out;
    out.lags = lags;
    out.coefficients.assign(lags, RealMatrix(k, k));
    out.residuals = RealMatrix(t, k);
    return try_for_each(std::views::iota(0UZ, k), [&](std::size_t e) -> Result<void> {
        const Values y = tail_of(data, lags, e);
        return householder_least_squares(x, y).transform([&](const auto& fit) {
            out.intercept.push_back(fit.coefficients.front());
            std::size_t c = 1;
            for (auto& a : out.coefficients) {
                for (std::size_t j = 0; j < k; ++j) {
                    a.set(e, j, fit.coefficients[c++]);
                }
            }
            for (std::size_t r = 0; r < t; ++r) {
                const auto row = x.row(r);
                out.residuals.set(r, e,
                                  y[r] - std::inner_product(row.begin(), row.end(),
                                                            fit.coefficients.begin(), 0.0));
            }
        });
    }).and_then([&] { return real_product(real_transpose(out.residuals), out.residuals); }).and_then([&](const auto& cross) -> Result<VarFit> {
        out.covariance = cross;
        RealMatrix ml = cross;
        const double rows = static_cast<double>(t);
        for (std::size_t i = 0; i < k; ++i) {
            for (std::size_t j = 0; j < k; ++j) {
                out.covariance.set(i, j,
                                   cross.at(i, j) / static_cast<double>(t - x.cols()));
                ml.set(i, j, cross.at(i, j) / rows);
            }
        }
        const auto determinant = spd_log_determinant(ml);
        if (!determinant) {
            return make_error<VarFit>(MathError::undefined_value);
        }
        const double dk = static_cast<double>(k);
        const double m = dk * static_cast<double>(x.cols());
        out.log_likelihood =
            -0.5 * rows * (dk * std::log(2.0 * std::numbers::pi) + *determinant + dk);
        out.aic = *determinant + 2.0 * m / rows;
        out.bic = *determinant + std::log(rows) * m / rows;
        return std::move(out);
    });
}

auto var_forecast(const RealMatrix& data, const VarFit& fit, std::size_t horizon)
    -> Result<VarForecast> {
    const std::size_t k = fit.intercept.size();
    const std::size_t p = fit.coefficients.size();
    const auto square = [k](const RealMatrix& m) { return m.rows() == k && m.cols() == k; };
    if (k == 0 || data.cols() != k || data.rows() < p || p == 0 || !data.finite() ||
        horizon == 0 || horizon > 1000 || !square(fit.covariance) ||
        !std::ranges::all_of(fit.coefficients, square)) {
        return make_error<VarForecast>(MathError::domain_error);
    }
    std::vector<Values> history;
    for (std::size_t t = data.rows() - p; t < data.rows(); ++t) {
        const auto row = data.row(t);
        history.emplace_back(row.begin(), row.end());
    }
    VarForecast out;
    out.mean = RealMatrix(horizon, k);
    std::vector<RealMatrix> psi;
    RealMatrix total(k, k);
    return try_for_each(std::views::iota(0UZ, horizon), [&](std::size_t h) -> Result<void> {
        Values next = fit.intercept;
        for (std::size_t i = 0; i < p; ++i) {
            const Values& past = history.at(history.size() - 1 - i);
            for (std::size_t e = 0; e < k; ++e) {
                const auto row = fit.coefficients[i].row(e);
                next[e] += std::inner_product(row.begin(), row.end(), past.begin(), 0.0);
            }
        }
        std::ranges::copy(next, out.mean.row(h).begin());
        history.push_back(std::move(next));

        RealMatrix now(k, k);
        if (h == 0) {
            for (std::size_t i = 0; i < k; ++i) {
                now.set(i, i, 1.0);
            }
        }
        return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, std::min(h, p) + 1)), [&](std::size_t j) -> Result<void> {
            return real_product(psi.at(h - j), fit.coefficients.at(j - 1)).transform([&](const auto& term) {
                for (std::size_t a = 0; a < k; ++a) {
                    for (std::size_t b = 0; b < k; ++b) {
                        now.set(a, b, now.at(a, b) + term.at(a, b));
                    }
                }
            });
        }).and_then([&] { return real_product(now, fit.covariance); }).and_then([&](const auto& left) { return real_product(left, real_transpose(now)); }).and_then([&](const auto& both) -> Result<void> {
            for (std::size_t a = 0; a < k; ++a) {
                for (std::size_t b = 0; b < k; ++b) {
                    total.set(a, b, total.at(a, b) + both.at(a, b));
                }
            }
            psi.push_back(std::move(now));
            out.mean_square.push_back(total);
            if (!out.mean.finite() || !total.finite()) {
                return make_error<void>(MathError::overflow);
            }
            return {};
        });
    }).and_then([&]() -> Result<VarForecast> { return std::move(out); });
}

auto granger_causality(const RealMatrix& data, std::size_t lags, std::size_t caused,
                       std::span<const std::size_t> causing) -> Result<GrangerTest> {
    const auto bad = make_error<GrangerTest>(MathError::domain_error);
    if (!var_usable(data, lags) || caused >= data.cols() || causing.empty()) {
        return bad;
    }
    std::set<std::size_t> seen;
    for (const std::size_t c : causing) {
        if (c >= data.cols() || c == caused || !seen.insert(c).second) {
            return bad;
        }
    }
    // The intercept takes up the level of each column.
    RealMatrix moved = data;
    for (std::size_t i = 0; i < data.rows(); ++i) {
        std::ranges::transform(data.row(i), data.row(0), moved.row(i).begin(), std::minus{});
    }
    const Values y = tail_of(moved, lags, caused);
    const RealMatrix full = var_design(moved, lags, {});
    return zip_results(householder_least_squares(full, y), householder_least_squares(var_design(moved, lags, causing), y)).and_then(unpacked([&](const auto& with, const auto& without) -> Result<GrangerTest> {
        double total = 0.0;
        for (const double v : y) {
            total += v * v;
        }
        if (!(with.residual_sum_squares > 1e-24 * total)) {
            return make_error<GrangerTest>(MathError::undefined_value);
        }
        GrangerTest out;
        out.df1 = static_cast<double>(lags * causing.size());
        out.df2 = static_cast<double>(full.rows() - full.cols());
        out.f = std::max(without.residual_sum_squares - with.residual_sum_squares, 0.0) / out.df1 /
                (with.residual_sum_squares / out.df2);
        return f_sf(out.f, out.df1, out.df2).and_then([&](const auto& p) -> Result<GrangerTest> {
            out.p_value = p;
            return std::move(out);
        });
    }));
}

// --- Decomposition ------------------------------------------------------------------

namespace {

// Local linear fit with tricube weights to (i, y[i]) at position x, over the q nearest
// points.
[[nodiscard]] auto loess(std::span<const double> y, std::span<const double> robust, double x,
                         std::size_t q) -> double {
    const std::size_t n = y.size();
    const std::size_t width = std::min(q, n);
    // The window of the `width` nearest integers.
    const double left = std::ceil(x - static_cast<double>(width) / 2.0);
    const auto first = static_cast<std::size_t>(
        std::clamp(left, 0.0, static_cast<double>(n - width)));
    double h = std::max(std::abs(x - static_cast<double>(first)),
                        std::abs(x - static_cast<double>(first + width - 1)));
    if (q > n) {
        h += static_cast<double>((q - n) / 2);
    }
    h = std::max(h, 1.0);
    double sw = 0.0;
    double sx = 0.0;
    double sy = 0.0;
    double sxx = 0.0;
    double sxy = 0.0;
    for (std::size_t i = first; i < first + width; ++i) {
        const double d = static_cast<double>(i) - x;
        const double u = std::abs(d) / h;
        if (u >= 0.999) {
            continue;
        }
        const double c = 1.0 - u * u * u;
        const double w = c * c * c * robust[i];
        sw += w;
        sx += w * d;
        sy += w * y[i];
        sxx += w * d * d;
        sxy += w * d * y[i];
    }
    if (!(sw > 0.0)) {
        const auto nearest = static_cast<std::size_t>(
            std::clamp(std::round(x), 0.0, static_cast<double>(n - 1)));
        return y[nearest];
    }
    const double det = sw * sxx - sx * sx;
    if (!(det > 1e-12 * sw * sxx)) {
        return sy / sw;
    }
    return (sxx * sy - sx * sxy) / det;
}

[[nodiscard]] auto moving_average(std::span<const double> x, std::size_t m) -> Values {
    Values out;
    for (std::size_t first = 0; first + m <= x.size(); ++first) {
        out.push_back(mean_of(x.subspan(first, m)));
    }
    return out;
}

}  // namespace

auto stl_decompose(std::span<const double> y, const StlSpec& spec) -> Result<Decomposition> {
    const std::size_t n = y.size();
    const std::size_t m = spec.period;
    const std::size_t ns = spec.seasonal_window;
    const auto odd = [](std::size_t v) { return v % 2 == 1; };
    if (m < 2 || n < 2 * m || n > 100000 || ns < 3 || !odd(ns) ||
        (spec.trend_window != 0 && (spec.trend_window < 3 || !odd(spec.trend_window))) ||
        spec.robust_iterations > 50 || !finite_all(y)) {
        return make_error<Decomposition>(MathError::domain_error);
    }
    std::size_t nt = spec.trend_window;
    if (nt == 0) {
        nt = static_cast<std::size_t>(std::ceil(
            1.5 * static_cast<double>(m) / (1.0 - 1.5 / static_cast<double>(ns))));
        nt += nt % 2 == 0 ? 1 : 0;
    }
    const std::size_t nl = m % 2 == 1 ? m : m + 1;
    Values robust(n, 1.0);
    Values ones(n, 1.0);
    Decomposition out{Values(n, 0.0), Values(n, 0.0), Values(n, 0.0)};
    for (std::size_t outer = 0; outer <= spec.robust_iterations; ++outer) {
        for (int inner = 0; inner < 2; ++inner) {
            // Cycle subseries, smoothed and extended one step each way.
            Values cycle(n + 2 * m, 0.0);
            for (std::size_t phase = 0; phase < m; ++phase) {
                Values series;
                Values weight;
                for (std::size_t t = phase; t < n; t += m) {
                    series.push_back(y[t] - out.trend[t]);
                    weight.push_back(robust[t]);
                }
                for (std::size_t i = 0; i < series.size() + 2; ++i) {
                    cycle.at(phase + i * m) =
                        loess(series, weight, static_cast<double>(i) - 1.0, ns);
                }
            }
            const Values pass = moving_average(moving_average(moving_average(cycle, m), m), 3);
            for (std::size_t t = 0; t < n; ++t) {
                out.seasonal[t] =
                    cycle.at(t + m) - loess(pass, ones, static_cast<double>(t), nl);
            }
            Values adjusted(n);
            for (std::size_t t = 0; t < n; ++t) {
                adjusted[t] = y[t] - out.seasonal[t];
            }
            for (std::size_t t = 0; t < n; ++t) {
                out.trend[t] = loess(adjusted, robust, static_cast<double>(t), nt);
            }
        }
        for (std::size_t t = 0; t < n; ++t) {
            out.remainder[t] = y[t] - out.trend[t] - out.seasonal[t];
        }
        if (outer == spec.robust_iterations) {
            break;
        }
        Values size;
        for (const double r : out.remainder) {
            size.push_back(std::abs(r));
        }
        const auto median = sample_median(size);
        const double h = median ? 6.0 * *median : 0.0;
        for (std::size_t t = 0; t < n; ++t) {
            const double u = h > 0.0 ? size[t] / h : 0.0;
            robust[t] = u < 1.0 ? std::pow(1.0 - u * u, 2) : 0.0;
        }
    }
    if (!finite_all(out.trend) || !finite_all(out.seasonal) || !finite_all(out.remainder)) {
        return make_error<Decomposition>(MathError::overflow);
    }
    return out;
}

}  // namespace nimblecas
