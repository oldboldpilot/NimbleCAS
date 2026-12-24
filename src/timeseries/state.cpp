// ARIMA, GARCH and structural models: state space likelihoods and their maximization.
// @author Olumuyiwa Oluwasanmi
module nimblecas.timeseries;

import std;
import nimblecas.core;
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

[[nodiscard]] auto transpose_product(const RealMatrix& a, const RealMatrix& b) -> RealMatrix {
    // a b'
    RealMatrix out(a.rows(), b.rows());
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < b.rows(); ++j) {
            const auto x = a.row(i);
            const auto y = b.row(j);
            out.set(i, j, std::inner_product(x.begin(), x.end(), y.begin(), 0.0));
        }
    }
    return out;
}

[[nodiscard]] auto product(const RealMatrix& a, const RealMatrix& b) -> RealMatrix {
    RealMatrix out(a.rows(), b.cols());
    for (std::size_t i = 0; i < a.rows(); ++i) {
        const auto row = out.row(i);
        for (std::size_t k = 0; k < a.cols(); ++k) {
            const double v = a.at(i, k);
            if (v == 0.0) {
                continue;
            }
            const auto other = b.row(k);
            for (std::size_t j = 0; j < row.size(); ++j) {
                row[j] += v * other[j];
            }
        }
    }
    return out;
}

// The product of the lag polynomials 1 - sum a_i B^i and 1 - sum b_j B^{sj}, as coefficients
// c with 1 - sum c_k B^k.
[[nodiscard]] auto combine(std::span<const double> a, std::span<const double> b, std::size_t s)
    -> Values {
    Values x(a.size() + 1, 0.0);
    x.front() = 1.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        x.at(i + 1) = -a[i];
    }
    Values y(b.size() * s + 1, 0.0);
    y.front() = 1.0;
    for (std::size_t j = 0; j < b.size(); ++j) {
        y.at((j + 1) * s) = -b[j];
    }
    Values out(x.size() + y.size() - 1, 0.0);
    for (std::size_t i = 0; i < x.size(); ++i) {
        for (std::size_t j = 0; j < y.size(); ++j) {
            out.at(i + j) += x[i] * y[j];
        }
    }
    Values c;
    for (std::size_t k = 1; k < out.size(); ++k) {
        c.push_back(-out[k]);
    }
    return c;
}

[[nodiscard]] auto negated(std::span<const double> v) -> Values {
    Values out(v.begin(), v.end());
    for (double& x : out) {
        x = -x;
    }
    return out;
}

// Harvey's representation: a' = T a + R e, w - mean = first element of a.
struct Arma {
    Values ar;      // of the product polynomial
    Values ma;      // theta with 1 + sum theta_k B^k
    std::size_t m{};
    RealMatrix transition;
    RealMatrix shock;       // R R'
    RealMatrix stationary;  // of a, per unit innovation variance
};

[[nodiscard]] auto orders_valid(const ArimaOrder& o) -> bool {
    const bool seasonal = o.seasonal_p + o.seasonal_d + o.seasonal_q > 0;
    if (seasonal && (o.period < 2 || o.period > 400)) {
        return false;
    }
    return o.p <= 20 && o.q <= 20 && o.seasonal_p <= 4 && o.seasonal_q <= 4 && o.d <= 3 &&
           o.seasonal_d <= 2;
}

[[nodiscard]] auto state_size(const ArimaOrder& o) -> std::size_t {
    return std::max({o.p + o.seasonal_p * o.period, o.q + o.seasonal_q * o.period + 1,
                     std::size_t{1}});
}

// P = T P T' + R R' by doubling; fails when T is not stable.
[[nodiscard]] auto lyapunov(const RealMatrix& transition, const RealMatrix& shock)
    -> std::optional<RealMatrix> {
    RealMatrix p = shock;
    RealMatrix a = transition;
    for (int step = 0; step < 60; ++step) {
        const RealMatrix add = transpose_product(product(a, p), a);
        double change = 0.0;
        double size = 0.0;
        for (std::size_t i = 0; i < p.rows(); ++i) {
            for (std::size_t j = 0; j < p.cols(); ++j) {
                p.set(i, j, p.at(i, j) + add.at(i, j));
                change = std::max(change, std::abs(add.at(i, j)));
                size = std::max(size, std::abs(p.at(i, j)));
            }
        }
        if (!std::isfinite(size) || size > 1e12) {
            return std::nullopt;
        }
        a = product(a, a);
        double power = 0.0;
        for (std::size_t i = 0; i < a.rows(); ++i) {
            for (const double v : a.row(i)) {
                power = std::max(power, std::abs(v));
            }
        }
        if (change <= 1e-17 * size && power < 1e-8) {
            return p;
        }
    }
    return std::nullopt;
}

[[nodiscard]] auto arma_of(const ArimaOrder& o, const ArimaCoefficients& c)
    -> std::optional<Arma> {
    if (c.ar.size() != o.p || c.ma.size() != o.q || c.seasonal_ar.size() != o.seasonal_p ||
        c.seasonal_ma.size() != o.seasonal_q || !finite_all(c.ar) || !finite_all(c.ma) ||
        !finite_all(c.seasonal_ar) || !finite_all(c.seasonal_ma) || !std::isfinite(c.mean)) {
        return std::nullopt;
    }
    const std::size_t s = std::max<std::size_t>(o.period, 1);
    Arma out;
    out.ar = combine(c.ar, c.seasonal_ar, s);
    out.ma = negated(combine(negated(c.ma), negated(c.seasonal_ma), s));
    out.m = state_size(o);
    if (out.m > 40) {
        return std::nullopt;
    }
    out.ar.resize(out.m, 0.0);
    out.ma.resize(out.m - 1, 0.0);
    out.transition = RealMatrix(out.m, out.m);
    Values r(out.m, 1.0);
    for (std::size_t i = 0; i < out.m; ++i) {
        out.transition.set(i, 0, out.ar[i]);
        if (i + 1 < out.m) {
            out.transition.set(i, i + 1, 1.0);
            r.at(i + 1) = out.ma[i];
        }
    }
    out.shock = RealMatrix(out.m, out.m);
    for (std::size_t i = 0; i < out.m; ++i) {
        for (std::size_t j = 0; j < out.m; ++j) {
            out.shock.set(i, j, r[i] * r[j]);
        }
    }
    auto p = lyapunov(out.transition, out.shock);
    if (!p) {
        return std::nullopt;
    }
    out.stationary = std::move(*p);
    return out;
}

[[nodiscard]] auto differenced(std::span<const double> y, const ArimaOrder& o) -> Values {
    Values w(y.begin(), y.end());
    const auto apply = [&w](std::size_t lag) {
        if (w.size() <= lag) {
            w.clear();
            return;
        }
        for (std::size_t t = w.size() - 1; t >= lag; --t) {
            w[t] -= w.at(t - lag);
        }
        w.erase(w.begin(), w.begin() + static_cast<std::ptrdiff_t>(lag));
    };
    for (std::size_t i = 0; i < o.d; ++i) {
        apply(1);
    }
    for (std::size_t i = 0; i < o.seasonal_d; ++i) {
        apply(o.period);
    }
    return w;
}

// The filter for unit innovation variance.
struct Filtered {
    double sum_log{};     // sum log F
    double sum_square{};  // sum v^2 / F
    Values innovations;   // v / sqrt(F)
    Values state;         // one step ahead after the last observation
    RealMatrix covariance;
};

[[nodiscard]] auto run_filter(const Arma& model, std::span<const double> w, double mean)
    -> std::optional<Filtered> {
    const std::size_t m = model.m;
    Filtered out;
    out.state.assign(m, 0.0);
    out.covariance = model.stationary;
    Values gain(m);
    Values next(m);
    bool steady = false;
    double f = 0.0;
    for (const double value : w) {
        auto& p = out.covariance;
        const double v = value - mean - out.state.front();
        if (!steady) {
            f = p.at(0, 0);
        }
        if (!(f > 0.0) || !std::isfinite(f)) {
            return std::nullopt;
        }
        out.sum_log += std::log(f);
        out.sum_square += v * v / f;
        out.innovations.push_back(v / std::sqrt(f));
        if (!steady) {
            for (std::size_t i = 0; i < m; ++i) {
                gain[i] = p.at(i, 0) / f;
            }
        }
        // a+ = T (a + K v)
        for (std::size_t i = 0; i < m; ++i) {
            const double head = out.state.front() + gain.front() * v;
            const double below = i + 1 < m ? out.state.at(i + 1) + gain.at(i + 1) * v : 0.0;
            next[i] = model.ar[i] * head + below;
        }
        out.state = next;
        if (!steady) {
            RealMatrix updated(m, m);
            for (std::size_t i = 0; i < m; ++i) {
                for (std::size_t j = 0; j < m; ++j) {
                    updated.set(i, j, p.at(i, j) - gain[i] * p.at(0, j));
                }
            }
            RealMatrix ahead =
                transpose_product(product(model.transition, updated), model.transition);
            double change = 0.0;
            for (std::size_t i = 0; i < m; ++i) {
                for (std::size_t j = 0; j < m; ++j) {
                    ahead.set(i, j, ahead.at(i, j) + model.shock.at(i, j));
                    change = std::max(change, std::abs(ahead.at(i, j) - p.at(i, j)));
                }
            }
            p = std::move(ahead);
            // Once the recursion has settled only the means need updating.
            if (change < 1e-15) {
                steady = true;
                f = p.at(0, 0);
                for (std::size_t i = 0; i < m; ++i) {
                    gain[i] = p.at(i, 0) / f;
                }
            }
        }
    }
    return out;
}

[[nodiscard]] auto gaussian_log_likelihood(const Filtered& f, double n, double variance)
    -> double {
    return -0.5 * (n * std::log(2.0 * std::numbers::pi * variance) + f.sum_log +
                   f.sum_square / variance);
}

// Partial autocorrelations tanh(u) to the coefficients of a stationary autoregression.
[[nodiscard]] auto stationary_from(std::span<const double> u) -> Values {
    Values a;
    for (const double v : u) {
        const double r = 0.999999 * std::tanh(v);
        const Values previous = a;
        for (std::size_t i = 0; i < a.size(); ++i) {
            a[i] -= r * previous.at(previous.size() - 1 - i);
        }
        a.push_back(r);
    }
    return a;
}

[[nodiscard]] auto unpack(const ArimaOrder& o, std::span<const double> u, double scale)
    -> ArimaCoefficients {
    ArimaCoefficients c;
    std::size_t at = 0;
    const auto take = [&](std::size_t n) {
        const auto part = stationary_from(u.subspan(at, n));
        at += n;
        return part;
    };
    c.ar = take(o.p);
    c.ma = negated(take(o.q));
    c.seasonal_ar = take(o.seasonal_p);
    c.seasonal_ma = negated(take(o.seasonal_q));
    c.mean = o.include_mean ? u[at] * scale : 0.0;
    return c;
}

// Minimizes from a start: Nelder-Mead to get close, then BFGS, repeated while it gains.
[[nodiscard]] auto minimize_from(const std::function<double(std::span<const double>)>& f,
                                 Values x) -> std::optional<std::pair<Values, double>> {
    double best = f(x);
    if (x.empty()) {
        return std::pair{x, best};
    }
    optimize::Options options;
    options.grad_tol = 1e-7;
    options.max_iterations = 60 + 40 * x.size();
    options.max_line_search = 25;
    for (int round = 0; round < 6; ++round) {
        const double before = best;
        optimize::Options simplex = options;
        simplex.grad_tol = 1e-10;
        const auto coarse = optimize::nelder_mead(f, x, simplex);
        if (coarse && coarse->fx <= best) {
            best = coarse->fx;
            x = coarse->x;
        }
        const auto fine = optimize::bfgs(f, x, {}, options);
        if (fine && fine->fx <= best) {
            best = fine->fx;
            x = fine->x;
        }
        if (!(before - best > 1e-9 * (std::abs(best) + 1.0))) {
            return std::pair{x, best};
        }
    }
    return std::nullopt;
}

constexpr double kBad = 1e100;

}  // namespace

auto arima_log_likelihood(std::span<const double> y, const ArimaOrder& order,
                          const ArimaCoefficients& coefficients) -> Result<double> {
    const auto bad = make_error<double>(MathError::domain_error);
    if (!orders_valid(order) || !finite_all(y) || !(coefficients.variance > 0.0) ||
        !std::isfinite(coefficients.variance)) {
        return bad;
    }
    const Values w = differenced(y, order);
    const auto model = arma_of(order, coefficients);
    if (w.empty() || !model) {
        return bad;
    }
    const auto f = run_filter(*model, w, coefficients.mean);
    if (!f) {
        return make_error<double>(MathError::undefined_value);
    }
    const double value = gaussian_log_likelihood(*f, static_cast<double>(w.size()),
                                                 coefficients.variance);
    if (!std::isfinite(value)) {
        return make_error<double>(MathError::overflow);
    }
    return value;
}

auto fit_arima(std::span<const double> y, const ArimaOrder& order) -> Result<ArimaFit> {
    const auto bad = make_error<ArimaFit>(MathError::domain_error);
    if (!orders_valid(order) || !finite_all(y) || state_size(order) > 40) {
        return bad;
    }
    const Values w = differenced(y, order);
    const std::size_t parameters = order.p + order.q + order.seasonal_p + order.seasonal_q +
                                   (order.include_mean ? 1 : 0);
    if (w.size() < parameters + 2 || w.size() < state_size(order) + 1 || !finite_all(w)) {
        return bad;
    }
    const double n = static_cast<double>(w.size());
    const double mean = std::accumulate(w.begin(), w.end(), 0.0) / n;
    double spread = 0.0;
    double raw = 0.0;
    for (const double v : w) {
        spread += (v - mean) * (v - mean) / n;
        raw += v * v / n;
    }
    if (!(spread > 1e-24 * raw)) {
        return make_error<ArimaFit>(MathError::undefined_value);
    }
    const double scale = std::sqrt(spread);
    // Minus the log likelihood per observation with the variance concentrated out.
    const auto objective = [&](std::span<const double> u) -> double {
        const ArimaCoefficients c = unpack(order, u, scale);
        const auto model = arma_of(order, c);
        if (!model) {
            return kBad;
        }
        const auto f = run_filter(*model, w, c.mean);
        if (!f || !(f->sum_square > 0.0)) {
            return kBad;
        }
        const double value = 0.5 * (std::log(f->sum_square / n) + f->sum_log / n);
        return std::isfinite(value) ? value : kBad;
    };
    std::vector<Values> starts{Values(parameters, 0.0)};
    if (order.include_mean) {
        starts.front().back() = mean / scale;
    }
    if (order.p > 0) {
        // The partial autocorrelations are the unconstrained coordinates themselves.
        Values start = starts.front();
        if (const auto yw = yule_walker_fit(w, order.p)) {
            for (std::size_t i = 0; i < order.p; ++i) {
                start[i] = std::atanh(std::clamp(yw->reflection[i], -0.95, 0.95));
            }
            starts.push_back(std::move(start));
        }
    }
    std::optional<std::pair<Values, double>> best;
    for (const auto& start : starts) {
        const auto run = minimize_from(objective, start);
        if (run && (!best || run->second < best->second)) {
            best = run;
        }
    }
    if (!best || !(best->second < kBad)) {
        return make_error<ArimaFit>(MathError::not_converged);
    }
    ArimaFit out;
    out.order = order;
    out.coefficients = unpack(order, best->first, scale);
    const auto model = arma_of(order, out.coefficients);
    const auto f = model ? run_filter(*model, w, out.coefficients.mean) : std::nullopt;
    if (!f) {
        return make_error<ArimaFit>(MathError::not_converged);
    }
    out.coefficients.variance = f->sum_square / n;
    out.log_likelihood = gaussian_log_likelihood(*f, n, out.coefficients.variance);
    const double k = static_cast<double>(parameters + 1);
    out.aic = -2.0 * out.log_likelihood + 2.0 * k;
    out.bic = -2.0 * out.log_likelihood + k * std::log(n);
    out.residuals = f->innovations;

    // Standard errors: the inverse of the Hessian in the natural parameters, with the variance
    // at its maximizing value.
    Values natural;
    const auto append = [&natural](const Values& v) {
        natural.insert(natural.end(), v.begin(), v.end());
    };
    append(out.coefficients.ar);
    append(out.coefficients.ma);
    append(out.coefficients.seasonal_ar);
    append(out.coefficients.seasonal_ma);
    if (order.include_mean) {
        natural.push_back(out.coefficients.mean);
    }
    const auto profile = [&](std::span<const double> v) -> std::optional<double> {
        ArimaCoefficients c = out.coefficients;
        std::size_t at = 0;
        const auto fill = [&](Values& target) {
            for (double& x : target) {
                x = v[at++];
            }
        };
        fill(c.ar);
        fill(c.ma);
        fill(c.seasonal_ar);
        fill(c.seasonal_ma);
        if (order.include_mean) {
            c.mean = v[at];
        }
        const auto m = arma_of(order, c);
        const auto g = m ? run_filter(*m, w, c.mean) : std::nullopt;
        if (!g || !(g->sum_square > 0.0)) {
            return std::nullopt;
        }
        return 0.5 * (n * std::log(g->sum_square / n) + g->sum_log);
    };
    const std::size_t size = natural.size();
    RealMatrix information(size, size);
    bool usable = size > 0;
    for (std::size_t i = 0; usable && i < size; ++i) {
        for (std::size_t j = 0; usable && j <= i; ++j) {
            const double hi = 1e-4 * (i + 1 == size && order.include_mean ? scale : 1.0);
            const double hj = 1e-4 * (j + 1 == size && order.include_mean ? scale : 1.0);
            double total = 0.0;
            for (const auto& [si, sj] : {std::pair{1.0, 1.0}, std::pair{1.0, -1.0},
                                         std::pair{-1.0, 1.0}, std::pair{-1.0, -1.0}}) {
                Values v = natural;
                v[i] += si * hi;
                v[j] += sj * hj;
                const auto value = profile(v);
                usable = usable && value.has_value();
                total += si * sj * value.value_or(0.0);
            }
            information.set(i, j, total / (4.0 * hi * hj));
            information.set(j, i, information.at(i, j));
        }
    }
    if (usable) {
        if (const auto inverse = spd_inverse(information)) {
            for (std::size_t i = 0; i < size; ++i) {
                out.standard_errors.push_back(std::sqrt(inverse->at(i, i)));
            }
        }
    }
    return out;
}

auto arima_forecast(std::span<const double> y, const ArimaOrder& order,
                    const ArimaCoefficients& coefficients, std::size_t horizon)
    -> Result<Forecast> {
    const auto bad = make_error<Forecast>(MathError::domain_error);
    if (!orders_valid(order) || !finite_all(y) || horizon == 0 || horizon > 10000 ||
        !(coefficients.variance > 0.0) || !std::isfinite(coefficients.variance)) {
        return bad;
    }
    const Values w = differenced(y, order);
    const auto model = arma_of(order, coefficients);
    if (w.empty() || !model) {
        return bad;
    }
    const auto f = run_filter(*model, w, coefficients.mean);
    if (!f) {
        return make_error<Forecast>(MathError::undefined_value);
    }
    // y_t = sum back_k y_{t-k} + w_t, from the differencing polynomial.
    Values polynomial{1.0};
    const auto multiply = [&polynomial](std::size_t lag) {
        Values next = polynomial;
        next.resize(polynomial.size() + lag, 0.0);
        for (std::size_t i = 0; i < polynomial.size(); ++i) {
            next.at(i + lag) -= polynomial[i];
        }
        polynomial = std::move(next);
    };
    for (std::size_t i = 0; i < order.d; ++i) {
        multiply(1);
    }
    for (std::size_t i = 0; i < order.seasonal_d; ++i) {
        multiply(order.period);
    }
    const Values back = negated(std::span<const double>(polynomial).subspan(1));
    const std::size_t m = model->m;
    const std::size_t lags = back.size();
    const std::size_t size = m + lags;
    // Augmented state (arma state, y_{t-1}, ..., y_{t-lags}); the past of y is known.
    Values state(size, 0.0);
    std::ranges::copy(f->state, state.begin());
    for (std::size_t i = 0; i < lags; ++i) {
        state.at(m + i) = item(y, y.size() - 1 - i);
    }
    RealMatrix transition(size, size);
    RealMatrix shock(size, size);
    RealMatrix covariance(size, size);
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < m; ++j) {
            transition.set(i, j, model->transition.at(i, j));
            shock.set(i, j, model->shock.at(i, j));
            covariance.set(i, j, f->covariance.at(i, j));
        }
    }
    // Observation row: y_t = first arma state + sum back_k y_{t-k} + mean.
    Values observe(size, 0.0);
    observe.front() = 1.0;
    for (std::size_t i = 0; i < lags; ++i) {
        observe.at(m + i) = back[i];
    }
    if (lags > 0) {
        for (std::size_t j = 0; j < size; ++j) {
            transition.set(m, j, observe[j]);
        }
        for (std::size_t i = 1; i < lags; ++i) {
            transition.set(m + i, m + i - 1, 1.0);
        }
    }
    Forecast out;
    for (std::size_t h = 0; h < horizon; ++h) {
        double mean = coefficients.mean;
        double variance = 0.0;
        for (std::size_t i = 0; i < size; ++i) {
            mean += observe[i] * state[i];
            for (std::size_t j = 0; j < size; ++j) {
                variance += observe[i] * covariance.at(i, j) * observe[j];
            }
        }
        out.mean.push_back(mean);
        out.variance.push_back(variance * coefficients.variance);
        if (!std::isfinite(mean) || !std::isfinite(out.variance.back())) {
            return make_error<Forecast>(MathError::overflow);
        }
        Values next(size, 0.0);
        for (std::size_t i = 0; i < size; ++i) {
            for (std::size_t j = 0; j < size; ++j) {
                next[i] += transition.at(i, j) * state[j];
            }
        }
        if (lags > 0) {
            next[m] += coefficients.mean;  // the new y carries the mean of w
        }
        state = std::move(next);
        covariance = transpose_product(product(transition, covariance), transition);
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = 0; j < m; ++j) {
                covariance.set(i, j, covariance.at(i, j) + shock.at(i, j));
            }
        }
    }
    return out;
}

// --- GARCH ------------------------------------------------------------------------

auto garch_filter(std::span<const double> y, const GarchCoefficients& c) -> Result<GarchFit> {
    const auto bad = make_error<GarchFit>(MathError::domain_error);
    const auto nonnegative = [](double v) { return v >= 0.0 && std::isfinite(v); };
    if (y.size() < 2 || !finite_all(y) || !std::isfinite(c.mean) || !(c.omega > 0.0) ||
        !std::isfinite(c.omega) || !std::ranges::all_of(c.alpha, nonnegative) ||
        !std::ranges::all_of(c.beta, nonnegative)) {
        return bad;
    }
    const double n = static_cast<double>(y.size());
    double presample = 0.0;
    for (const double v : y) {
        presample += (v - c.mean) * (v - c.mean) / n;
    }
    GarchFit out;
    out.coefficients = c;
    out.variances.reserve(y.size());
    for (std::size_t t = 0; t < y.size(); ++t) {
        double h = c.omega;
        for (std::size_t i = 0; i < c.alpha.size(); ++i) {
            const double e = t > i ? item(y, t - 1 - i) - c.mean : 0.0;
            h += c.alpha[i] * (t > i ? e * e : presample);
        }
        for (std::size_t j = 0; j < c.beta.size(); ++j) {
            h += c.beta[j] * (t > j ? out.variances.at(t - 1 - j) : presample);
        }
        const double e = y[t] - c.mean;
        out.variances.push_back(h);
        out.log_likelihood -= 0.5 * (std::log(2.0 * std::numbers::pi * h) + e * e / h);
    }
    if (!std::isfinite(out.log_likelihood) || !finite_all(out.variances)) {
        return make_error<GarchFit>(MathError::overflow);
    }
    return out;
}

auto fit_garch(std::span<const double> y, std::size_t p, std::size_t q, bool include_mean)
    -> Result<GarchFit> {
    const auto bad = make_error<GarchFit>(MathError::domain_error);
    if (q == 0 || q > 5 || p > 5 || y.size() < 5 * (p + q + 2) || !finite_all(y)) {
        return bad;
    }
    const double n = static_cast<double>(y.size());
    const double mean = std::accumulate(y.begin(), y.end(), 0.0) / n;
    double spread = 0.0;
    double raw = 0.0;
    for (const double v : y) {
        const double e = include_mean ? v - mean : v;
        spread += e * e / n;
        raw += v * v / n;
    }
    if (!(spread > 1e-24 * raw)) {
        return make_error<GarchFit>(MathError::undefined_value);
    }
    const double scale = std::sqrt(spread);
    // u: log(omega / spread), then q + p logits against the slack 1 - sum.
    const auto unpack_garch = [&](std::span<const double> u) {
        GarchCoefficients c;
        c.omega = spread * std::exp(std::clamp(u[0], -30.0, 10.0));
        double total = 1.0;
        for (std::size_t i = 0; i < q + p; ++i) {
            total += std::exp(std::clamp(item(u, 1 + i), -30.0, 30.0));
        }
        for (std::size_t i = 0; i < q + p; ++i) {
            const double share = std::exp(std::clamp(item(u, 1 + i), -30.0, 30.0)) / total;
            (i < q ? c.alpha : c.beta).push_back(share);
        }
        c.mean = include_mean ? mean + scale * item(u, 1 + q + p) : 0.0;
        return c;
    };
    const auto objective = [&](std::span<const double> u) -> double {
        const auto fit = garch_filter(y, unpack_garch(u));
        return fit ? -fit->log_likelihood / n : kBad;
    };
    std::optional<std::pair<Values, double>> best;
    for (const auto& [a, b] : {std::pair{0.1, 0.8}, std::pair{0.2, 0.2}, std::pair{0.05, 0.0}}) {
        Values start(1 + q + p + (include_mean ? 1 : 0), 0.0);
        const double alpha = a;
        const double beta = p > 0 ? b : 0.0;
        const double slack = 1.0 - alpha - beta;
        start[0] = std::log(slack);
        for (std::size_t i = 0; i < q; ++i) {
            start.at(1 + i) = std::log(alpha / static_cast<double>(q) / slack);
        }
        for (std::size_t j = 0; j < p; ++j) {
            start.at(1 + q + j) = std::log(std::max(beta, 0.01) / static_cast<double>(p) / slack);
        }
        const auto run = minimize_from(objective, start);
        if (run && (!best || run->second < best->second)) {
            best = run;
        }
    }
    if (!best || !(best->second < kBad)) {
        return make_error<GarchFit>(MathError::not_converged);
    }
    return garch_filter(y, unpack_garch(best->first));
}

auto garch_forecast(std::span<const double> y, const GarchCoefficients& c, std::size_t horizon)
    -> Result<std::vector<double>> {
    if (horizon == 0 || horizon > 100000) {
        return make_error<Values>(MathError::domain_error);
    }
    return garch_filter(y, c).and_then([&](const auto& fit) -> Result<std::vector<double>> {
        const double n = static_cast<double>(y.size());
        double presample = 0.0;
        for (const double v : y) {
            presample += (v - c.mean) * (v - c.mean) / n;
        }
        // Histories of squared errors and variances; a future squared error has the expectation of
        // its variance.
        Values squares;
        for (const double v : y) {
            squares.push_back((v - c.mean) * (v - c.mean));
        }
        Values variances = fit.variances;
        Values out;
        for (std::size_t h = 0; h < horizon; ++h) {
            double value = c.omega;
            for (std::size_t i = 0; i < c.alpha.size(); ++i) {
                value += c.alpha[i] * (squares.size() > i ? squares.at(squares.size() - 1 - i) : presample);
            }
            for (std::size_t j = 0; j < c.beta.size(); ++j) {
                value += c.beta[j] *
                         (variances.size() > j ? variances.at(variances.size() - 1 - j) : presample);
            }
            if (!std::isfinite(value)) {
                return make_error<Values>(MathError::overflow);
            }
            out.push_back(value);
            squares.push_back(value);
            variances.push_back(value);
        }
        return std::move(out);
    });
}

// --- Structural models ----------------------------------------------------------------

namespace {

struct Level {
    double log_likelihood{};
    std::vector<Values> predicted;  // a_t before y_t
    std::vector<RealMatrix> predicted_covariance;
    std::vector<Values> filtered;
    std::vector<RealMatrix> filtered_covariance;
    Values state;  // one step past the end
    RealMatrix covariance;
    RealMatrix transition;
    RealMatrix shock;
};

// The diffuse start is exact: the first observation (two for the trend) fixes the state.
[[nodiscard]] auto level_filter(std::span<const double> y, StructuralModel model,
                                const StructuralVariances& v) -> std::optional<Level> {
    const bool trend = model == StructuralModel::local_linear_trend;
    const std::size_t m = trend ? 2 : 1;
    Level out;
    out.transition = RealMatrix(m, m);
    out.shock = RealMatrix(m, m);
    out.transition.set(0, 0, 1.0);
    out.shock.set(0, 0, v.level);
    if (trend) {
        out.transition.set(0, 1, 1.0);
        out.transition.set(1, 1, 1.0);
        out.shock.set(1, 1, v.slope);
    }
    Values a(m, 0.0);
    RealMatrix p(m, m);
    std::size_t start = 0;
    // State at the last diffuse observation.
    if (trend) {
        a = {y[1], y[1] - y[0]};
        p.set(0, 0, v.observation);
        p.set(0, 1, v.observation);
        p.set(1, 0, v.observation);
        p.set(1, 1, 2.0 * v.observation + v.level + v.slope);
        start = 2;
    } else {
        a = {y[0]};
        p.set(0, 0, v.observation);
        start = 1;
    }
    const auto predict = [&] {
        Values next(m, 0.0);
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = 0; j < m; ++j) {
                next[i] += out.transition.at(i, j) * a[j];
            }
        }
        a = next;
        p = transpose_product(product(out.transition, p), out.transition);
        for (std::size_t i = 0; i < m; ++i) {
            p.set(i, i, p.at(i, i) + out.shock.at(i, i));
        }
    };
    out.filtered.push_back(a);
    out.filtered_covariance.push_back(p);
    for (std::size_t t = start; t < y.size(); ++t) {
        predict();
        out.predicted.push_back(a);
        out.predicted_covariance.push_back(p);
        const double f = p.at(0, 0) + v.observation;
        if (!(f > 0.0) || !std::isfinite(f)) {
            return std::nullopt;
        }
        const double e = y[t] - a.front();
        out.log_likelihood -= 0.5 * (std::log(2.0 * std::numbers::pi * f) + e * e / f);
        const RealMatrix before = p;
        for (std::size_t i = 0; i < m; ++i) {
            const double gain = before.at(i, 0) / f;
            a[i] += gain * e;
            for (std::size_t j = 0; j < m; ++j) {
                p.set(i, j, before.at(i, j) - gain * before.at(0, j));
            }
        }
        out.filtered.push_back(a);
        out.filtered_covariance.push_back(p);
    }
    predict();
    out.state = a;
    out.covariance = p;
    return out;
}

[[nodiscard]] auto structural_valid(std::span<const double> y, StructuralModel model,
                                    const StructuralVariances& v) -> bool {
    const auto ok = [](double x) { return x >= 0.0 && std::isfinite(x); };
    const std::size_t least = model == StructuralModel::local_linear_trend ? 3 : 2;
    return y.size() >= least && finite_all(y) && ok(v.observation) && ok(v.level) && ok(v.slope);
}

}  // namespace

auto structural_filter(std::span<const double> y, StructuralModel model,
                       const StructuralVariances& variances) -> Result<StructuralFit> {
    using Out = StructuralFit;
    if (!structural_valid(y, model, variances)) {
        return make_error<Out>(MathError::domain_error);
    }
    const auto run = level_filter(y, model, variances);
    if (!run || !std::isfinite(run->log_likelihood)) {
        return make_error<Out>(run ? MathError::overflow : MathError::undefined_value);
    }
    const bool trend = model == StructuralModel::local_linear_trend;
    const std::size_t m = trend ? 2 : 1;
    // Rauch-Tung-Striebel, from the end back to the last diffuse observation.
    std::vector<Values> smoothed = run->filtered;
    for (std::size_t t = smoothed.size() - 1; t-- > 0;) {
        const RealMatrix& p = run->filtered_covariance[t];
        const RealMatrix& ahead = run->predicted_covariance[t];
        Values difference = smoothed.at(t + 1);
        for (std::size_t i = 0; i < m; ++i) {
            difference[i] -= run->predicted[t][i];
        }
        // Solve ahead r = difference; a singular direction carries no information.
        Values r(m, 0.0);
        if (m == 1) {
            r[0] = ahead.at(0, 0) > 0.0 ? difference[0] / ahead.at(0, 0) : 0.0;
        } else {
            const double det =
                ahead.at(0, 0) * ahead.at(1, 1) - ahead.at(0, 1) * ahead.at(1, 0);
            if (det > 1e-12 * ahead.at(0, 0) * ahead.at(1, 1)) {
                r[0] = (ahead.at(1, 1) * difference[0] - ahead.at(0, 1) * difference[1]) / det;
                r[1] = (ahead.at(0, 0) * difference[1] - ahead.at(1, 0) * difference[0]) / det;
            } else if (ahead.at(0, 0) > 0.0) {
                r[0] = difference[0] / ahead.at(0, 0);
            }
        }
        Values back(m, 0.0);  // T' r
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = 0; j < m; ++j) {
                back[i] += run->transition.at(j, i) * r[j];
            }
        }
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = 0; j < m; ++j) {
                smoothed[t][i] += p.at(i, j) * back[j];
            }
        }
    }
    Out out;
    out.variances = variances;
    out.log_likelihood = run->log_likelihood;
    if (trend) {
        // The state at time 0 from that at time 1: y0 = level1 - slope + noise differences.
        const double slope = smoothed.front()[1];
        const double level = smoothed.front()[0];
        const double total = variances.observation + variances.level + variances.slope;
        // E[level0 | level1, slope1, y0] with y0 = level0 + noise, level1 = level0 + slope0 +
        // eta, slope1 = slope0 + zeta.
        const double residual = y[0] - (level - slope);
        const double weight =
            total > 0.0 ? (variances.level + variances.slope) / total : 0.0;
        out.level.push_back(level - slope + weight * residual);
        out.slope.push_back(total > 0.0 ? slope - variances.slope / total * residual : slope);
    }
    for (const auto& s : smoothed) {
        out.level.push_back(s[0]);
        if (trend) {
            out.slope.push_back(s[1]);
        }
    }
    return out;
}

auto fit_structural(std::span<const double> y, StructuralModel model) -> Result<StructuralFit> {
    using Out = StructuralFit;
    const bool trend = model == StructuralModel::local_linear_trend;
    if (y.size() < (trend ? 8U : 5U) || !structural_valid(y, model, {})) {
        return make_error<Out>(MathError::domain_error);
    }
    double spread = 0.0;
    double raw = 0.0;
    for (std::size_t t = 1; t < y.size(); ++t) {
        double d = y[t] - item(y, t - 1);
        if (trend) {
            if (t < 2) {
                continue;
            }
            d -= item(y, t - 1) - item(y, t - 2);
        }
        spread += d * d / static_cast<double>(y.size() - (trend ? 2 : 1));
        raw += y[t] * y[t] / static_cast<double>(y.size());
    }
    if (!(spread > 1e-24 * raw)) {
        return make_error<Out>(MathError::undefined_value);
    }
    // Standard deviations are the free coordinates, so a variance can reach zero.
    const auto variances = [&](std::span<const double> u) {
        return StructuralVariances{spread * u[0] * u[0], spread * u[1] * u[1],
                                   trend ? spread * u[2] * u[2] : 0.0};
    };
    const auto objective = [&](std::span<const double> u) -> double {
        const auto run = level_filter(y, model, variances(u));
        if (!run || !std::isfinite(run->log_likelihood)) {
            return kBad;
        }
        return -run->log_likelihood / static_cast<double>(y.size());
    };
    std::optional<std::pair<Values, double>> best;
    for (const auto& [a, b, c] : {std::tuple{0.7, 0.3, 0.1}, std::tuple{0.1, 0.9, 0.1},
                                  std::tuple{0.5, 0.05, 0.3}}) {
        Values start{a, b};
        if (trend) {
            start.push_back(c);
        }
        const auto run = minimize_from(objective, start);
        if (run && (!best || run->second < best->second)) {
            best = run;
        }
    }
    if (!best || !(best->second < kBad)) {
        return make_error<Out>(MathError::not_converged);
    }
    return structural_filter(y, model, variances(best->first));
}

auto structural_forecast(std::span<const double> y, StructuralModel model,
                         const StructuralVariances& variances, std::size_t horizon)
    -> Result<Forecast> {
    if (!structural_valid(y, model, variances) || horizon == 0 || horizon > 100000) {
        return make_error<Forecast>(MathError::domain_error);
    }
    auto run = level_filter(y, model, variances);
    if (!run) {
        return make_error<Forecast>(MathError::undefined_value);
    }
    Forecast out;
    Values a = run->state;
    RealMatrix p = run->covariance;
    for (std::size_t h = 0; h < horizon; ++h) {
        out.mean.push_back(a.front());
        out.variance.push_back(p.at(0, 0) + variances.observation);
        if (!std::isfinite(out.mean.back()) || !std::isfinite(out.variance.back())) {
            return make_error<Forecast>(MathError::overflow);
        }
        if (a.size() == 2) {
            a[0] += a[1];
        }
        p = transpose_product(product(run->transition, p), run->transition);
        for (std::size_t i = 0; i < a.size(); ++i) {
            p.set(i, i, p.at(i, i) + run->shock.at(i, i));
        }
    }
    return out;
}

}  // namespace nimblecas
