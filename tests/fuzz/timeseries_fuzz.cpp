// Fuzz tests for nimblecas.timeseries (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.statbase;
import nimblecas.timeseries;

using namespace nimblecas;

namespace {

using Values = std::vector<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto near(double a, double b, double tolerance = 1e-8) -> bool {
    return std::abs(a - b) <= tolerance * (std::abs(b) + 1.0);
}

auto wild() -> fuzz::Domain<double> {
    return fuzz::mixed(fuzz::reals(-4, 4), fuzz::any_real(), 0.02);
}
auto lattice() -> fuzz::Domain<double> {
    return fuzz::mapped(fuzz::integers(-2, 2), [](std::int64_t v) { return double(v); });
}
auto values(fuzz::Domain<double> d, std::size_t lo, std::size_t hi) -> fuzz::Domain<Values> {
    return fuzz::vectors_of(std::move(d), lo, hi);
}
auto any_series() -> fuzz::Domain<Values> {
    return values(fuzz::mixed(wild(), lattice(), 0.4), 0, 30);
}
auto small() -> fuzz::Domain<std::int64_t> { return fuzz::integers(0, 3); }
auto size(std::int64_t v) -> std::size_t { return static_cast<std::size_t>(v); }
auto terms(std::int64_t v) -> Deterministic { return static_cast<Deterministic>(v); }

auto order(std::int64_t p, std::int64_t d, std::int64_t q, std::int64_t seasonal) -> ArimaOrder {
    ArimaOrder o{.p = size(p), .d = size(d), .q = size(q), .period = 3};
    o.seasonal_p = seasonal == 1 ? 1 : 0;
    o.seasonal_q = seasonal == 2 ? 1 : 0;
    o.seasonal_d = seasonal == 3 ? 1 : 0;
    return o;
}

// Coefficients of the orders, filled in turn from `raw`, kept within (-0.45, 0.45) so that the
// autoregressive parts are stationary.
auto coefficients(const ArimaOrder& o, const Values& raw, double mean, double variance)
    -> ArimaCoefficients {
    std::size_t at = 0;
    const auto take = [&](std::size_t n) {
        Values out;
        for (std::size_t i = 0; i < n; ++i) {
            const double v = at < raw.size() ? raw[at] : 0.1;
            ++at;
            out.push_back(0.45 * std::tanh(v));
        }
        return out;
    };
    ArimaCoefficients c;
    c.ar = take(o.p);
    c.ma = take(o.q);
    c.seasonal_ar = take(o.seasonal_p);
    c.seasonal_ma = take(o.seasonal_q);
    c.mean = mean;
    c.variance = variance;
    return c;
}

auto gaussian_log_density(const RealMatrix& covariance, const Values& v) -> std::optional<double> {
    const auto solved = spd_solve(covariance, v);
    const auto determinant = spd_log_determinant(covariance);
    if (!solved || !determinant) {
        return std::nullopt;
    }
    return -0.5 * (static_cast<double>(v.size()) * std::log(2.0 * std::numbers::pi) +
                   *determinant +
                   std::inner_product(v.begin(), v.end(), solved->begin(), 0.0));
}

// The Kalman likelihood against the dense normal density with autocovariances from psi weights.
auto likelihood_is_dense_normal(const Values& y, std::int64_t p, std::int64_t q,
                                std::int64_t seasonal, const Values& raw, double mean)
    -> fuzz::Verdict {
    if (seasonal == 3 || (q == 0 && seasonal != 2 && p == 0)) {
        return fuzz::skip();
    }
    const auto o = order(p, 0, q, seasonal);
    const auto c = coefficients(o, raw, mean, 1.5);
    const auto value = arima_log_likelihood(y, o, c);
    if (!value) {
        return fuzz::skip();
    }
    // Multiply the polynomials out.
    Values ar(10, 0.0);
    Values ma(10, 0.0);
    ma[0] = 1.0;
    for (std::size_t i = 0; i < c.ar.size(); ++i) {
        ar[i] += c.ar[i];
    }
    for (std::size_t i = 0; i < c.ma.size(); ++i) {
        ma.at(i + 1) += c.ma[i];
    }
    if (!c.seasonal_ar.empty()) {
        ar[2] += c.seasonal_ar[0];
        for (std::size_t i = 0; i < c.ar.size(); ++i) {
            ar.at(i + 3) -= c.ar[i] * c.seasonal_ar[0];
        }
    }
    if (!c.seasonal_ma.empty()) {
        ma[3] += c.seasonal_ma[0];
        for (std::size_t i = 0; i < c.ma.size(); ++i) {
            ma.at(i + 4) += c.ma[i] * c.seasonal_ma[0];
        }
    }
    Values psi(600, 0.0);
    for (std::size_t j = 0; j < psi.size(); ++j) {
        psi[j] = j < ma.size() ? ma[j] : 0.0;
        for (std::size_t i = 0; i < ar.size() && i < j; ++i) {
            psi[j] += ar[i] * psi.at(j - 1 - i);
        }
    }
    if (std::abs(psi.back()) > 1e-9) {
        return fuzz::skip();
    }
    RealMatrix covariance(y.size(), y.size());
    for (std::size_t lag = 0; lag < y.size(); ++lag) {
        const auto later = std::span<const double>(psi).subspan(lag);
        const double g =
            1.5 * std::inner_product(later.begin(), later.end(), psi.begin(), 0.0);
        for (std::size_t i = lag; i < y.size(); ++i) {
            covariance.set(i, i - lag, g);
            covariance.set(i - lag, i, g);
        }
    }
    Values centred = y;
    for (double& v : centred) {
        v -= mean;
    }
    const auto dense = gaussian_log_density(covariance, centred);
    if (!dense) {
        return fuzz::skip();
    }
    return near(*value, *dense, 1e-7) ? fuzz::pass()
                                      : fuzz::Verdict{std::format("{} against {}", *value, *dense)};
}

// Appending the forecast mean adds exactly the log density at its mode, and the next forecast
// does not move.
auto forecast_is_the_conditional(const Values& y, std::int64_t p, std::int64_t d, std::int64_t q,
                                 std::int64_t seasonal, const Values& raw) -> fuzz::Verdict {
    const auto o = order(p, d, q, seasonal);
    const auto c = coefficients(o, raw, 0.25, 2.0);
    const auto f = arima_forecast(y, o, c, 3);
    const auto before = arima_log_likelihood(y, o, c);
    if (!f || !before) {
        return fuzz::skip();
    }
    Values longer = y;
    longer.push_back(f->mean[0]);
    const auto after = arima_log_likelihood(longer, o, c);
    const auto next = arima_forecast(longer, o, c, 1);
    if (!after || !next) {
        return "refused one more observation";
    }
    const double expected = -0.5 * std::log(2.0 * std::numbers::pi * f->variance[0]);
    if (!near(*after - *before, expected, 1e-7)) {
        return std::format("one step density {} against {}", *after - *before, expected);
    }
    if (!near(next->mean[0], f->mean[1], 1e-7) || next->variance[0] > f->variance[1] * (1 + 1e-9)) {
        return std::format("second step {} {} against {} {}", next->mean[0], next->variance[0],
                           f->mean[1], f->variance[1]);
    }
    return fuzz::pass();
}

auto levinson_solves_toeplitz(const Values& x, std::int64_t p) -> fuzz::Verdict {
    const auto r = sample_autocovariance(x, size(p) + 1);
    if (!r) {
        return fuzz::skip();
    }
    const auto s = levinson_durbin(*r);
    if (!s) {
        return fuzz::skip();
    }
    const std::size_t n = s->coefficients.size();
    for (std::size_t i = 1; i <= n; ++i) {
        double total = 0.0;
        for (std::size_t j = 1; j <= n; ++j) {
            total += s->coefficients.at(j - 1) * (*r).at(i > j ? i - j : j - i);
        }
        if (std::abs(total - (*r)[i]) > 1e-7 * r->front()) {
            return "not a solution";
        }
    }
    return fuzz::pass();
}

auto garch_forecast_is_the_next_variance(const Values& y, double alpha, double beta, double omega)
    -> fuzz::Verdict {
    const GarchCoefficients c{.mean = 0.0, .omega = omega, .alpha = {alpha}, .beta = {beta}};
    const auto f = garch_forecast(y, c, 1);
    if (!f) {
        return fuzz::skip();
    }
    // One more value whose square is the mean square leaves the presample variance unchanged.
    double mean_square = 0.0;
    for (const double v : y) {
        mean_square += v * v / static_cast<double>(y.size());
    }
    Values longer = y;
    longer.push_back(std::sqrt(mean_square));
    const auto g = garch_filter(longer, c);
    return holds(g && near(g->variances.back(), f->front()), "forecast is not the next variance");
}

auto smoothing_is_equivariant(const Values& y, bool trend, std::int64_t kind, double alpha,
                              double beta, double gamma) -> fuzz::Verdict {
    const SmoothingSpec spec{.trend = trend, .seasonality = static_cast<Seasonality>(kind),
                             .period = 3, .alpha = alpha, .beta = beta, .gamma = gamma};
    Values positive = y;
    for (double& v : positive) {
        v += 20.0;
    }
    // Shifting suits the additive forms, scaling the multiplicative one.
    const bool times = spec.seasonality == Seasonality::multiplicative;
    Values moved = positive;
    for (double& v : moved) {
        v = times ? 3.0 * v : 3.0 * v + 7.0;
    }
    const auto a = exponential_smoothing(positive, spec);
    const auto b = exponential_smoothing(moved, spec);
    if (!a || !b) {
        return fuzz::skip();
    }
    const auto fa = smoothing_forecast(*a, 4);
    const auto fb = smoothing_forecast(*b, 4);
    if (!fa || !fb) {
        return fuzz::skip();
    }
    for (std::size_t i = 0; i < fa->size(); ++i) {
        const double expected = times ? 3.0 * (*fa)[i] : 3.0 * (*fa)[i] + 7.0;
        if (std::abs(expected) > 1e6) {
            return fuzz::skip();
        }
        if (!near((*fb)[i], expected, 1e-6)) {
            return std::format("{} against {}", (*fb)[i], expected);
        }
    }
    return fuzz::pass();
}

auto unit_root_statistics_are_invariant(const Values& y, std::int64_t lags, std::int64_t which)
    -> fuzz::Verdict {
    Values moved = y;
    for (double& v : moved) {
        v = -2.5 * v + (which == 0 ? 0.0 : 3.0);
    }
    const auto a = adf_test(y, size(lags), terms(which));
    const auto b = adf_test(moved, size(lags), terms(which));
    if (a && b && std::abs(a->statistic) < 50 && !near(b->statistic, a->statistic, 1e-6)) {
        return std::format("ADF {} against {}", b->statistic, a->statistic);
    }
    if (which == 0) {
        return fuzz::pass();
    }
    const auto k = kpss_test(y, terms(which), size(lags));
    const auto l = kpss_test(moved, terms(which), size(lags));
    return holds(!k || !l || near(l->statistic, k->statistic, 1e-6), "KPSS changes");
}

auto two_columns(const Values& v) -> RealMatrix {
    RealMatrix m(v.size() / 2, 2);
    for (std::size_t i = 0; i < m.rows(); ++i) {
        m.set(i, 0, v.at(2 * i));
        m.set(i, 1, v.at(2 * i + 1));
    }
    return m;
}

// A level added without rounding changes nothing, although it dwarfs the variation.
auto levels_do_not_matter(const std::vector<std::int64_t>& eighths, std::int64_t exponent)
    -> fuzz::Verdict {
    const double level = std::ldexp(1.0, static_cast<int>(exponent));
    Values y;
    Values high;
    for (const std::int64_t k : eighths) {
        y.push_back(static_cast<double>(k) / 8.0);
        high.push_back(y.back() + level);
    }
    const auto same = [](double a, double b) { return std::abs(a - b) <= 1e-12 * (1.0 + std::abs(b)); };
    const auto r = ljung_box(y, 3);
    const auto s = ljung_box(high, 3);
    if (r && !(s && same(s->statistic, r->statistic))) {
        return std::string{"Ljung-Box"};
    }
    const auto a = adf_test(y, 1, Deterministic::constant);
    const auto b = adf_test(high, 1, Deterministic::constant);
    if (a && !(b && same(b->statistic, a->statistic))) {
        return std::string{"ADF"};
    }
    const auto k = kpss_test(y, Deterministic::trend, 2);
    const auto l = kpss_test(high, Deterministic::trend, 2);
    if (k && !(l && same(l->statistic, k->statistic))) {
        return std::string{"KPSS"};
    }
    const std::vector<std::size_t> causing{1};
    const auto f = granger_causality(two_columns(y), 1, 0, causing);
    const auto g = granger_causality(two_columns(high), 1, 0, causing);
    return holds(!f || (g && same(g->f, f->f)), "Granger");
}

auto var_residuals_are_orthogonal(const Values& v, std::int64_t lags) -> fuzz::Verdict {
    const auto data = two_columns(v);
    const std::size_t p = size(lags);
    const auto f = fit_var(data, p);
    if (!f) {
        return fuzz::skip();
    }
    for (std::size_t e = 0; e < 2; ++e) {
        double constant = 0.0;
        for (std::size_t r = 0; r < f->residuals.rows(); ++r) {
            constant += f->residuals.at(r, e);
        }
        if (std::abs(constant) > 1e-7) {
            return "residuals do not sum to zero";
        }
        for (std::size_t i = 1; i <= p; ++i) {
            for (std::size_t j = 0; j < 2; ++j) {
                double dot = 0.0;
                for (std::size_t r = 0; r < f->residuals.rows(); ++r) {
                    dot += f->residuals.at(r, e) * data.at(r + p - i, j);
                }
                if (std::abs(dot) > 1e-6) {
                    return "residuals are not orthogonal to the lags";
                }
            }
        }
    }
    // The one-step forecast is the fitted equation at the end of the data.
    const auto ahead = var_forecast(data, *f, 1);
    if (!ahead) {
        return fuzz::skip();
    }
    for (std::size_t e = 0; e < 2; ++e) {
        double value = f->intercept[e];
        for (std::size_t i = 0; i < p; ++i) {
            for (std::size_t j = 0; j < 2; ++j) {
                value += f->coefficients[i].at(e, j) * data.at(data.rows() - 1 - i, j);
            }
        }
        if (!near(ahead->mean.at(0, e), value) ||
            !near(ahead->mean_square[0].at(e, e), f->covariance.at(e, e))) {
            return "forecast";
        }
    }
    return fuzz::pass();
}

auto granger_is_scale_free(const Values& v, std::int64_t lags) -> fuzz::Verdict {
    const auto data = two_columns(v);
    auto moved = data;
    for (std::size_t i = 0; i < moved.rows(); ++i) {
        moved.set(i, 0, 3.0 * data.at(i, 0) - 1.0);
        moved.set(i, 1, 0.5 * data.at(i, 1) + 2.0);
    }
    const std::vector<std::size_t> other{1};
    const auto a = granger_causality(data, size(lags), 0, other);
    const auto b = granger_causality(moved, size(lags), 0, other);
    if (!a || !b || a->f > 1e4) {
        return fuzz::skip();
    }
    return holds(a->f >= 0 && near(b->f, a->f, 1e-6) && near(b->p_value, a->p_value, 1e-6),
                 "depends on units");
}

auto stl_adds_up_and_shifts(const Values& y, std::int64_t robust) -> fuzz::Verdict {
    const StlSpec spec{.period = 4, .seasonal_window = 7, .robust_iterations = size(robust)};
    const auto a = stl_decompose(y, spec);
    Values moved = y;
    for (double& v : moved) {
        v += 16.0;
    }
    const auto b = stl_decompose(moved, spec);
    if (!a || !b) {
        return fuzz::skip();
    }
    for (std::size_t i = 0; i < y.size(); ++i) {
        if (!near(a->trend[i] + a->seasonal[i] + a->remainder[i], y[i])) {
            return "parts do not add up";
        }
        if (robust == 0 && !near(b->trend[i], a->trend[i] + 16.0)) {
            return "trend does not follow a shift";
        }
    }
    return fuzz::pass();
}

// The differences of a structural model are a moving average with known autocovariances.
auto structural_is_dense_normal(const Values& y, bool trend, double se, double sn, double sz)
    -> fuzz::Verdict {
    const auto model =
        trend ? StructuralModel::local_linear_trend : StructuralModel::local_level;
    const auto f = structural_filter(y, model, {se, sn, sz});
    if (!f) {
        return fuzz::skip();
    }
    Values d = y;
    for (int pass = 0; pass < (trend ? 2 : 1); ++pass) {
        for (std::size_t i = 0; i + 1 < d.size(); ++i) {
            d[i] = d.at(i + 1) - d[i];
        }
        d.pop_back();
    }
    const std::array<double, 3> g =
        trend ? std::array{sz + 2 * sn + 6 * se, -sn - 4 * se, se}
              : std::array{sn + 2 * se, -se, 0.0};
    RealMatrix covariance(d.size(), d.size());
    for (std::size_t i = 0; i < d.size(); ++i) {
        for (std::size_t j = 0; j < d.size(); ++j) {
            const std::size_t lag = i > j ? i - j : j - i;
            covariance.set(i, j, lag < 3 ? g.at(lag) : 0.0);
        }
    }
    const auto dense = gaussian_log_density(covariance, d);
    if (!dense) {
        return fuzz::skip();
    }
    return near(f->log_likelihood, *dense, 1e-7)
               ? fuzz::pass()
               : fuzz::Verdict{std::format("{} against {}", f->log_likelihood, *dense)};
}

// The smoothed local level minimizes the sum of squared noises over their variances.
auto smoother_is_stationary(const Values& y, bool trend, double se, double sn, double sz)
    -> fuzz::Verdict {
    const auto model =
        trend ? StructuralModel::local_linear_trend : StructuralModel::local_level;
    const auto f = structural_filter(y, model, {se, sn, sz});
    if (!f) {
        return fuzz::skip();
    }
    const std::size_t n = y.size();
    if (f->level.size() != n || f->slope.size() != (trend ? n : 0)) {
        return "lengths";
    }
    const auto level_noise = [&](std::size_t t) {
        return (f->level.at(t + 1) - f->level[t] - (trend ? f->slope[t] : 0.0)) / sn;
    };
    const auto slope_noise = [&](std::size_t t) { return (f->slope.at(t + 1) - f->slope[t]) / sz; };
    for (std::size_t t = 0; t < n; ++t) {
        double g = (f->level[t] - y[t]) / se;
        g += t > 0 ? level_noise(t - 1) : 0.0;
        g -= t + 1 < n ? level_noise(t) : 0.0;
        if (std::abs(g) > 1e-5) {
            return std::format("level gradient {} at {}", g, t);
        }
        if (trend) {
            double h = 0.0;
            h += t > 0 ? slope_noise(t - 1) : 0.0;
            h -= t + 1 < n ? slope_noise(t) + level_noise(t) : 0.0;
            if (std::abs(h) > 1e-5) {
                return std::format("slope gradient {} at {}", h, t);
            }
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto flags =
        fuzz::mapped(fuzz::integers(0, 1), [](std::int64_t v) { return v == 1; });
    const auto plain = values(fuzz::reals(-4, 4), 8, 30);
    const auto longer = values(fuzz::reals(-4, 4), 20, 60);
    const auto raw = values(fuzz::reals(-3, 3), 4, 6);
    const auto variance = fuzz::reals(0.2, 3);
    // The maximizations are slow; most cases stop before them.
    const auto rarely = fuzz::integers(0, 19);
    return fuzz::Suite("nimblecas.timeseries")
        .function("sample_autocovariance", [](const Values& x, std::int64_t k) {
            return sample_autocovariance(x, size(k)).has_value();
        }, any_series(), small())
        .function("sample_acf", [](const Values& x, std::int64_t k) {
            return sample_acf(x, size(k)).has_value();
        }, any_series(), small())
        .function("sample_pacf", [](const Values& x, std::int64_t k) {
            return sample_pacf(x, size(k)).has_value();
        }, any_series(), small())
        .function("levinson_durbin", [](const Values& r) {
            return levinson_durbin(r).has_value();
        }, any_series())
        .function("yule_walker_fit", [](const Values& x, std::int64_t k) {
            return yule_walker_fit(x, size(k)).has_value();
        }, any_series(), small())
        .function("ljung_box", [](const Values& x, std::int64_t k, std::int64_t f) {
            return ljung_box(x, size(k), size(f)).has_value();
        }, any_series(), small(), small())
        .function("arima_log_likelihood",
                  [](const Values& y, std::int64_t p, std::int64_t d, std::int64_t s,
                     const Values& a, const Values& b, double mean, double v) {
                      ArimaCoefficients c{.ar = a, .ma = b, .seasonal_ar = {}, .seasonal_ma = {},
                                          .mean = mean, .variance = v};
                      auto o = order(p, d, std::int64_t(b.size()), s);
                      return arima_log_likelihood(y, o, c).has_value();
                  }, any_series(), small(), small(), small(), values(wild(), 0, 3),
                  values(wild(), 0, 2), wild(), wild())
        .function("arima_forecast",
                  [](const Values& y, std::int64_t p, std::int64_t d, std::int64_t s,
                     const Values& a, double mean, double v, std::int64_t h) {
                      ArimaCoefficients c{.ar = a, .ma = {}, .seasonal_ar = {}, .seasonal_ma = {},
                                          .mean = mean, .variance = v};
                      return arima_forecast(y, order(p, d, 0, s), c, size(h)).has_value();
                  }, any_series(), small(), small(), small(), values(wild(), 0, 3), wild(),
                  wild(), small())
        .function("fit_arima",
                  [](const Values& y, std::int64_t p, std::int64_t d, std::int64_t q,
                     std::int64_t s, std::int64_t gate) {
                      if (gate != 0) {
                          return false;
                      }
                      auto o = order(p % 2, d % 2, q % 2, s);
                      o.include_mean = d == 2;
                      return fit_arima(y, o).has_value();
                  }, any_series(), small(), small(), small(), small(), rarely)
        .function("garch_filter",
                  [](const Values& y, double mean, double omega, const Values& a,
                     const Values& b) {
                      return garch_filter(y, {mean, omega, a, b}).has_value();
                  }, any_series(), wild(), wild(), values(wild(), 0, 2), values(wild(), 0, 2))
        .function("fit_garch",
                  [](const Values& y, std::int64_t p, std::int64_t q, bool mean,
                     std::int64_t gate) {
                      return gate == 0 && fit_garch(y, size(p % 2), size(q % 2), mean).has_value();
                  }, any_series(), small(), small(), flags, rarely)
        .function("garch_forecast",
                  [](const Values& y, double omega, const Values& a, const Values& b,
                     std::int64_t h) {
                      return garch_forecast(y, {0.0, omega, a, b}, size(h)).has_value();
                  }, any_series(), wild(), values(wild(), 0, 2), values(wild(), 0, 2), small())
        .function("exponential_smoothing",
                  [](const Values& y, bool trend, std::int64_t s, std::int64_t m, double a,
                     std::int64_t gate) {
                      SmoothingSpec spec{.trend = trend,
                                         .seasonality = static_cast<Seasonality>(s % 3),
                                         .period = size(m), .alpha = a, .beta = 0.5,
                                         .gamma = 0.5};
                      if (gate == 0) {
                          spec.alpha.reset();
                          spec.beta.reset();
                          spec.gamma.reset();
                      }
                      return exponential_smoothing(y, spec).has_value();
                  }, any_series(), flags, small(), small(),
                  fuzz::mixed(fuzz::reals(0, 1), wild(), 0.2), rarely)
        .function("smoothing_forecast",
                  [](double level, double trend, const Values& s, std::int64_t kind,
                     std::int64_t h) {
                      SmoothingFit fit;
                      fit.level = level;
                      fit.trend = trend;
                      fit.seasonals = s;
                      fit.seasonality = static_cast<Seasonality>(kind % 3);
                      return smoothing_forecast(fit, size(h)).has_value();
                  }, wild(), wild(), values(wild(), 0, 3), small(), small())
        .function("adf_test", [](const Values& y, std::int64_t k, std::int64_t t) {
            return adf_test(y, size(k), terms(t % 3)).has_value();
        }, any_series(), small(), small())
        .function("kpss_test", [](const Values& y, std::int64_t k, std::int64_t t) {
            return kpss_test(y, terms(t % 3),
                             k == 0 ? std::nullopt : std::optional<std::size_t>{size(k)})
                .has_value();
        }, any_series(), small(), small())
        .function("fit_var", [](const Values& v, std::int64_t p) {
            return fit_var(two_columns(v), size(p)).has_value();
        }, any_series(), small())
        .function("var_forecast", [](const Values& v, const Values& w, std::int64_t p,
                                     std::int64_t h) {
            const auto f = fit_var(two_columns(v), size(p));
            return f && var_forecast(two_columns(w), *f, size(h)).has_value();
        }, any_series(), any_series(), small(), small())
        .function("granger_causality",
                  [](const Values& v, std::int64_t p, std::int64_t a, std::int64_t b) {
                      const std::vector<std::size_t> causing{size(b)};
                      return granger_causality(two_columns(v), size(p), size(a), causing)
                          .has_value();
                  }, any_series(), small(), small(), small())
        .function("stl_decompose",
                  [](const Values& y, std::int64_t m, std::int64_t s, std::int64_t t,
                     std::int64_t r) {
                      return stl_decompose(y, {size(m), size(s), size(t), size(r)}).has_value();
                  }, any_series(), small(), fuzz::integers(2, 9), fuzz::integers(0, 9), small())
        .function("structural_filter",
                  [](const Values& y, bool trend, double a, double b, double c) {
                      return structural_filter(y,
                                               trend ? StructuralModel::local_linear_trend
                                                     : StructuralModel::local_level,
                                               {a, b, c})
                          .has_value();
                  }, any_series(), flags, wild(), wild(), wild())
        .function("fit_structural", [](const Values& y, bool trend, std::int64_t gate) {
            return gate == 0 && fit_structural(y, trend ? StructuralModel::local_linear_trend
                                                        : StructuralModel::local_level)
                                    .has_value();
        }, any_series(), flags, rarely)
        .function("structural_forecast",
                  [](const Values& y, bool trend, double a, double b, std::int64_t h) {
                      return structural_forecast(y,
                                                 trend ? StructuralModel::local_linear_trend
                                                       : StructuralModel::local_level,
                                                 {a, b, b}, size(h))
                          .has_value();
                  }, any_series(), flags, wild(), wild(), small())
        .law("likelihood_is_dense_normal", likelihood_is_dense_normal, plain,
             fuzz::integers(0, 2), fuzz::integers(0, 2), fuzz::integers(0, 2), raw,
             fuzz::reals(-1, 1))
        .law("forecast_is_the_conditional", forecast_is_the_conditional, plain, small(),
             fuzz::integers(0, 2), small(), small(), raw)
        .law("levinson_solves_toeplitz", levinson_solves_toeplitz, plain, fuzz::integers(1, 5))
        .law("garch_forecast_is_the_next_variance", garch_forecast_is_the_next_variance, plain,
             fuzz::reals(0, 0.5), fuzz::reals(0, 0.5), variance)
        .law("smoothing_is_equivariant", smoothing_is_equivariant, plain, flags,
             fuzz::integers(0, 2), fuzz::reals(0, 1), fuzz::reals(0, 1), fuzz::reals(0, 1))
        .law("unit_root_statistics_are_invariant", unit_root_statistics_are_invariant, longer,
             small(), fuzz::integers(0, 2))
        .law("levels_do_not_matter", levels_do_not_matter,
             fuzz::vectors_of(fuzz::integers(-40, 40), 16, 40), fuzz::integers(10, 48))
        .law("var_residuals_are_orthogonal", var_residuals_are_orthogonal, longer,
             fuzz::integers(1, 2))
        .law("granger_is_scale_free", granger_is_scale_free, longer, fuzz::integers(1, 2))
        .law("stl_adds_up_and_shifts", stl_adds_up_and_shifts, longer, fuzz::integers(0, 1))
        .law("structural_is_dense_normal", structural_is_dense_normal, plain, flags, variance,
             variance, variance)
        .law("smoother_is_stationary", smoother_is_stationary, plain, flags, variance, variance,
             variance)
        .run();
}
