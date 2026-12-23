// Time responses, matrix equations, norms, discretization and model reduction for
// nimblecas.linear_systems.
// @author Olumuyiwa Oluwasanmi

module nimblecas.linear_systems;

import std;
import nimblecas.core;

namespace nimblecas::lti {

namespace {

using detail::block;
using detail::frobenius;
using detail::put;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> {
    return make_error<T>(e);
}

auto times(const RealMatrix& a, const RealMatrix& b) -> RealMatrix { return detail::mul(a, b); }
auto plus(const RealMatrix& a, const RealMatrix& b, double f = 1.0) -> RealMatrix {
    return detail::sum(a, b, f);
}

auto finite_system(StateSpace s) -> Result<StateSpace> {
    if (!validate(s)) {
        return make_error<StateSpace>(MathError::overflow);
    }
    return s;
}

auto finite_reduction(Reduction r) -> Result<Reduction> {
    if (!validate(r.system) || !std::isfinite(r.error_bound)) {
        return make_error<Reduction>(MathError::overflow);
    }
    return r;
}
auto t(const RealMatrix& a) -> RealMatrix { return detail::flipped(a); }

auto steps_of(double delay, double step) -> std::optional<std::size_t> {
    const double k = std::round(delay / step);
    if (!(k >= 0.0 && k < 1e7) || std::abs(k * step - delay) > 1e-9 * step) {
        return std::nullopt;
    }
    return static_cast<std::size_t>(k);
}

auto channel_delay(const StateSpace& s, std::size_t i, std::size_t j) -> double {
    return (s.input_delay.empty() ? 0.0 : s.input_delay[j]) +
           (s.output_delay.empty() ? 0.0 : s.output_delay[i]);
}

enum class Signal : std::uint8_t { step, impulse, ramp };

auto standard_response(const StateSpace& s, std::span<const double> at, Signal signal)
    -> Result<Response> {
    if (!validate(s) || at.empty() || !std::ranges::is_sorted(at) || !(at.front() >= 0.0) ||
        !std::isfinite(at.back())) {
        return fail<Response>();
    }
    if (signal == Signal::impulse && s.dt == 0.0 &&
        std::ranges::any_of(s.d.values, [](double v) { return v != 0.0; })) {
        return fail<Response>();  // the response has a Dirac term
    }
    const std::size_t n = s.a.rows;
    const std::size_t p = s.c.rows;
    const std::size_t m = s.b.cols;
    Response out{.times = {at.begin(), at.end()}, .outputs = zeros(at.size(), p * m)};
    for (std::size_t j = 0; j < m; ++j) {
        const auto bj = block(s.b, 0, j, n, 1);
        // x' = A x + b u with u and, for the ramp, u' = 1 carried as states.
        const std::size_t extra = signal == Signal::step ? 1 : signal == Signal::ramp ? 2 : 0;
        auto big = zeros(n + extra, n + extra);
        put(big, 0, 0, s.a);
        if (extra > 0) {
            put(big, 0, n, bj);
        }
        if (extra == 2) {
            big.ref(n, n + 1) = 1.0;
        }
        for (std::size_t i = 0; i < p; ++i) {
            const double delay = channel_delay(s, i, j);
            std::size_t known = 0;
            auto x = zeros(n, 1);
            for (std::size_t k = 0; k < at.size(); ++k) {
                const double now = at[k] - delay;
                double y = 0.0;
                double u = 0.0;
                if (s.dt == 0.0) {
                    if (now < 0.0) {
                        continue;
                    }
                    auto scaled = big;
                    for (double& v : scaled.values) {
                        v *= now;
                    }
                    const auto phi = expm(scaled);
                    if (!phi) {
                        return fail<Response>(phi.error());
                    }
                    if (signal == Signal::impulse) {
                        x = times(*phi, bj);
                    } else {
                        x = block(*phi, 0, signal == Signal::step ? n : n + 1, n, 1);
                        u = signal == Signal::step ? 1.0 : now;
                    }
                } else {
                    const auto whole = steps_of(at[k], s.dt);
                    const auto lag = steps_of(delay, s.dt);
                    if (!whole || !lag) {
                        return fail<Response>();
                    }
                    if (*whole < *lag) {
                        continue;
                    }
                    const std::size_t target = *whole - *lag;
                    const auto input = [&](std::size_t step) {
                        return signal == Signal::step      ? 1.0
                               : signal == Signal::impulse ? (step == 0 ? 1.0 : 0.0)
                                                           : static_cast<double>(step) * s.dt;
                    };
                    for (; known < target; ++known) {
                        const auto next = add(times(s.a, x), bj, input(known));
                        if (!next) {
                            return fail<Response>(next.error());
                        }
                        x = *next;
                    }
                    u = input(target);
                }
                y = s.d.at(i, j) * u;
                for (std::size_t c = 0; c < n; ++c) {
                    y += s.c.at(i, c) * x.at(c, 0);
                }
                if (!std::isfinite(y)) {
                    return fail<Response>(MathError::overflow);
                }
                out.outputs.ref(k, i * m + j) = y;
            }
        }
    }
    return out;
}

// Whether every eigenvalue is inside the stability region by more than rounding.
auto stable(const StateSpace& s) -> Result<bool> {
    const auto spectrum = eigenvalues(s.a);
    if (!spectrum) {
        return fail<bool>(spectrum.error());
    }
    const double size = 1e-12 * frobenius(s.a);
    return std::ranges::all_of(*spectrum, [&](Complex z) {
        return s.dt == 0.0 ? z.real() < -size : std::abs(z) < 1.0 - 1e-12;
    });
}

auto kronecker_solve(std::size_t rows, std::size_t cols,
                     const std::function<double(std::size_t, std::size_t, std::size_t, std::size_t)>& m,
                     const RealMatrix& right) -> Result<RealMatrix> {
    const std::size_t size = rows * cols;
    if (size > 1600) {
        return fail<RealMatrix>(MathError::not_implemented);
    }
    auto big = zeros(size, size);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            for (std::size_t k = 0; k < rows; ++k) {
                for (std::size_t l = 0; l < cols; ++l) {
                    big.ref(i * cols + j, k * cols + l) = m(i, j, k, l);
                }
            }
        }
    }
    auto x = solve(big, {.rows = size, .cols = 1, .values = right.values});
    if (!x) {
        return x;
    }
    return RealMatrix{.rows = rows, .cols = cols, .values = std::move(x->values)};
}

auto symmetrized(RealMatrix x) -> RealMatrix {
    for (std::size_t i = 0; i < x.rows; ++i) {
        for (std::size_t j = i + 1; j < x.cols; ++j) {
            const double v = 0.5 * (x.at(i, j) + x.at(j, i));
            x.ref(i, j) = v;
            x.ref(j, i) = v;
        }
    }
    return x;
}

using Svd = SingularValues;

auto decompose(const RealMatrix& a) -> Result<Svd> {
    if (!std::ranges::all_of(a.values, [](double v) { return std::isfinite(v); })) {
        return make_error<Svd>(MathError::overflow);
    }
    return thin_svd(a);
}

// l with l l' = w for a symmetric positive semidefinite w.
auto root_of(const RealMatrix& w) -> Result<RealMatrix> {
    auto d = decompose(w);
    if (!d) {
        return fail<RealMatrix>(d.error());
    }
    auto l = d->u;
    for (std::size_t i = 0; i < l.rows; ++i) {
        for (std::size_t j = 0; j < l.cols; ++j) {
            l.ref(i, j) *= std::sqrt(d->s[j]);
        }
    }
    return l;
}

struct Factored {
    Svd cross;  // of lo' lc: its singular values are the Hankel ones
    RealMatrix lc, lo;
};

auto factor_gramians(const StateSpace& s) -> Result<Factored> {
    const auto w = gramians(s);
    if (!w) {
        return fail<Factored>(w.error());
    }
    const auto lc = root_of(w->controllability);
    const auto lo = root_of(w->observability);
    if (!lc || !lo) {
        return fail<Factored>(lc ? lo.error() : lc.error());
    }
    auto cross = decompose(times(t(*lo), *lc));
    if (!cross) {
        return fail<Factored>(cross.error());
    }
    return Factored{.cross = std::move(*cross), .lc = *lc, .lo = *lo};
}

struct Balancing {
    StateSpace system;  // balanced, and minimal
    std::vector<double> sigma;  // of the original, padded with zeros to its order
};

auto balanced_form(const StateSpace& given) -> Result<Balancing> {
    if (!validate(given)) {
        return fail<Balancing>();
    }
    const auto is_stable = stable(given);
    if (!is_stable || !*is_stable) {
        return fail<Balancing>(is_stable ? MathError::domain_error : is_stable.error());
    }
    const auto minimal = minimal_realization(given);
    if (!minimal) {
        return fail<Balancing>(minimal.error());
    }
    const auto& s = minimal->system;
    const auto f = factor_gramians(s);
    if (!f) {
        return fail<Balancing>(f.error());
    }
    const auto& sigma = f->cross.s;
    std::size_t n = 0;
    while (n < sigma.size() && sigma[n] > 1e-7 * sigma.front() && sigma[n] > 0.0) {
        ++n;
    }
    auto tr = times(f->lc, block(f->cross.v, 0, 0, f->cross.v.rows, n));
    auto ti = times(t(block(f->cross.u, 0, 0, f->cross.u.rows, n)), t(f->lo));
    for (std::size_t j = 0; j < n; ++j) {
        const double k = 1.0 / std::sqrt(sigma[j]);
        for (std::size_t i = 0; i < tr.rows; ++i) {
            tr.ref(i, j) *= k;
        }
        for (std::size_t i = 0; i < ti.cols; ++i) {
            ti.ref(j, i) *= k;
        }
    }
    Balancing out{.system = s, .sigma = {sigma.begin(), sigma.begin() + static_cast<std::ptrdiff_t>(n)}};
    out.system.a = times(ti, times(s.a, tr));
    out.system.b = times(ti, s.b);
    out.system.c = times(s.c, tr);
    out.sigma.resize(given.a.rows, 0.0);
    return out;
}

auto check_order(const Balancing& b, std::size_t order) -> bool {
    const std::size_t n = b.system.a.rows;
    return order <= n && (order == 0 || order == n || b.sigma.at(order - 1) > b.sigma.at(order) * (1.0 + 1e-6));
}

auto tail_bound(const std::vector<double>& sigma, std::size_t from) -> double {
    double sum = 0.0;
    for (std::size_t k = from; k < sigma.size(); ++k) {
        sum += sigma[k];
    }
    return 2.0 * sum;
}

auto tustin_alpha(double dt, double prewarp) -> std::optional<double> {
    if (!(dt > 0.0) || !std::isfinite(dt) || !(prewarp >= 0.0) || !(prewarp * dt < std::numbers::pi)) {
        return std::nullopt;
    }
    const double alpha = prewarp == 0.0 ? 2.0 / dt : prewarp / std::tan(0.5 * prewarp * dt);
    if (!(alpha > 0.0) || !std::isfinite(alpha)) {
        return std::nullopt;
    }
    return alpha;
}

}  // namespace

auto step_response(const StateSpace& s, std::span<const double> at) -> Result<Response> {
    return standard_response(s, at, Signal::step);
}
auto impulse_response(const StateSpace& s, std::span<const double> at) -> Result<Response> {
    return standard_response(s, at, Signal::impulse);
}
auto ramp_response(const StateSpace& s, std::span<const double> at) -> Result<Response> {
    return standard_response(s, at, Signal::ramp);
}

auto simulate(const StateSpace& s, const RealMatrix& u, double step, std::span<const double> x0,
              Hold hold) -> Result<Response> {
    const std::size_t n = s.a.rows;
    const std::size_t m = s.b.cols;
    const std::size_t p = s.c.rows;
    if (!validate(s) || u.cols != m || u.values.size() != u.rows * u.cols || u.rows == 0 ||
        !(step > 0.0) || !std::isfinite(step) || (!x0.empty() && x0.size() != n) ||
        (s.dt > 0.0 && std::abs(step - s.dt) > 1e-9 * s.dt)) {
        return fail<Response>();
    }
    std::vector<std::size_t> in_lag(m, 0);
    std::vector<std::size_t> out_lag(p, 0);
    bool delayed = false;
    const auto lags = [&](const std::vector<double>& d, std::vector<std::size_t>& into) {
        for (std::size_t k = 0; k < d.size(); ++k) {
            const auto steps = steps_of(d[k], step);
            if (!steps) {
                return false;
            }
            into[k] = *steps;
            delayed = delayed || *steps > 0;
        }
        return true;
    };
    if (!lags(s.input_delay, in_lag) || !lags(s.output_delay, out_lag) || (delayed && !x0.empty())) {
        return fail<Response>(MathError::not_implemented);
    }
    auto phi = s.a;
    auto now = s.b;    // the factor of u_k
    auto next = zeros(n, m);  // of u_k+1
    if (s.dt == 0.0) {
        const bool first = hold == Hold::first_order;
        auto big = zeros(n + (first ? 2 * m : m), n + (first ? 2 * m : m));
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                big.ref(i, j) = s.a.at(i, j) * step;
            }
            for (std::size_t j = 0; j < m; ++j) {
                big.ref(i, n + j) = s.b.at(i, j) * step;
            }
        }
        if (first) {
            for (std::size_t j = 0; j < m; ++j) {
                big.ref(n + j, n + m + j) = 1.0;
            }
        }
        const auto e = expm(big);
        if (!e) {
            return fail<Response>(e.error());
        }
        phi = block(*e, 0, 0, n, n);
        now = block(*e, 0, n, n, m);
        if (first) {
            next = block(*e, 0, n + m, n, m);
            now = plus(now, next, -1.0);
        }
    }
    Response out{.times = {}, .outputs = zeros(u.rows, p)};
    auto x = zeros(n, 1);
    if (!x0.empty()) {
        x.values.assign(x0.begin(), x0.end());
    }
    const auto input = [&](std::size_t k) {
        auto v = zeros(m, 1);
        for (std::size_t j = 0; j < m; ++j) {
            if (k >= in_lag[j] && k - in_lag[j] < u.rows) {
                v.ref(j, 0) = u.at(k - in_lag[j], j);
            }
        }
        return v;
    };
    std::vector<std::vector<double>> raw;
    for (std::size_t k = 0; k < u.rows; ++k) {
        out.times.push_back(static_cast<double>(k) * step);
        const auto uk = input(k);
        const auto y = add(times(s.c, x), times(s.d, uk));
        if (!y) {
            return fail<Response>(y.error());
        }
        raw.push_back(y->values);
        const auto advanced = add(times(phi, x), plus(times(now, uk), times(next, input(k + 1))));
        if (!advanced) {
            return fail<Response>(advanced.error());
        }
        x = *advanced;
    }
    for (std::size_t k = 0; k < u.rows; ++k) {
        for (std::size_t i = 0; i < p; ++i) {
            out.outputs.ref(k, i) = k >= out_lag[i] ? raw[k - out_lag[i]][i] : 0.0;
        }
    }
    return out;
}

auto step_info(std::span<const double> at, std::span<const double> values, double final_value)
    -> Result<StepInfo> {
    const auto finite = [](double v) { return std::isfinite(v); };
    if (at.size() != values.size() || at.size() < 2 || final_value == 0.0 || !finite(final_value) ||
        !std::ranges::all_of(at, finite) || !std::ranges::all_of(values, finite) ||
        !std::ranges::is_sorted(at, std::less_equal<>{})) {
        return fail<StepInfo>();
    }
    StepInfo out;
    std::optional<double> low;
    std::optional<double> high;
    std::optional<double> settled;
    double previous = values.front() / final_value;
    double previous_t = at.front();
    double largest = previous;
    for (std::size_t k = 0; k < at.size(); ++k) {
        const double r = values[k] / final_value;
        if (!finite(r)) {
            return fail<StepInfo>(MathError::overflow);
        }
        const auto crossing = [&](double level) {
            return r == previous ? at[k]
                                 : previous_t + (level - previous) / (r - previous) * (at[k] - previous_t);
        };
        if (!low && r >= 0.1) {
            low = k == 0 ? at[0] : crossing(0.1);
        }
        if (!high && r >= 0.9) {
            high = k == 0 ? at[0] : crossing(0.9);
        }
        if (std::abs(r - 1.0) > 0.02) {
            settled.reset();
        } else if (!settled) {
            settled = k == 0 ? at[0] : crossing(previous > 1.0 ? 1.02 : 0.98);
        }
        largest = std::max(largest, r);
        if (std::abs(values[k]) > out.peak) {
            out.peak = std::abs(values[k]);
            out.peak_time = at[k];
        }
        previous = r;
        previous_t = at[k];
    }
    if (low && high) {
        out.rise_time = *high - *low;
    }
    out.settling_time = settled;
    out.overshoot_percent = 100.0 * std::max(0.0, largest - 1.0);
    return out;
}

auto dc_gain(const StateSpace& s) -> Result<RealMatrix> {
    if (const auto ok = validate(s); !ok) {
        return fail<RealMatrix>(ok.error());
    }
    const auto left = s.dt == 0.0 ? add(zeros(s.a.rows, s.a.rows), s.a, -1.0)
                                  : add(identity(s.a.rows), s.a, -1.0);
    const auto x = solve(*left, s.b);
    if (!x) {
        return fail<RealMatrix>(x.error());
    }
    return add(times(s.c, *x), s.d);
}

auto sylvester(const RealMatrix& a, const RealMatrix& b, const RealMatrix& c) -> Result<RealMatrix> {
    if (a.rows != a.cols || b.rows != b.cols || c.rows != a.rows || c.cols != b.rows ||
        c.values.size() != c.rows * c.cols) {
        return fail<RealMatrix>();
    }
    if (a.rows * b.rows > 1600) {
        return fail<RealMatrix>(MathError::not_implemented);
    }
    const auto ea = eigenvalues(a);
    const auto eb = eigenvalues(b);
    if (!ea || !eb) {
        return fail<RealMatrix>(ea ? eb.error() : ea.error());
    }
    const double size = frobenius(a) + frobenius(b);
    for (const Complex& x : *ea) {
        for (const Complex& y : *eb) {
            if (!(std::abs(x + y) > 1e-10 * size)) {
                return fail<RealMatrix>();
            }
        }
    }
    return kronecker_solve(
        a.rows, b.rows,
        [&](std::size_t i, std::size_t j, std::size_t k, std::size_t l) {
            return (j == l ? a.at(i, k) : 0.0) + (i == k ? b.at(l, j) : 0.0);
        },
        c);
}

auto lyapunov(const RealMatrix& a, const RealMatrix& q) -> Result<RealMatrix> {
    if (q.rows != q.cols || a.rows != q.rows) {
        return fail<RealMatrix>();
    }
    auto minus = q;
    for (double& v : minus.values) {
        v = -v;
    }
    return sylvester(a, detail::flipped(a), minus);
}

auto discrete_lyapunov(const RealMatrix& a, const RealMatrix& q) -> Result<RealMatrix> {
    const std::size_t n = a.rows;
    if (a.cols != n || q.rows != n || q.cols != n || q.values.size() != n * n) {
        return fail<RealMatrix>();
    }
    if (n * n > 1600) {
        return fail<RealMatrix>(MathError::not_implemented);
    }
    const auto spectrum = eigenvalues(a);
    if (!spectrum) {
        return fail<RealMatrix>(spectrum.error());
    }
    for (const Complex& x : *spectrum) {
        for (const Complex& y : *spectrum) {
            if (!(std::abs(x * y - 1.0) > 1e-10)) {
                return fail<RealMatrix>();
            }
        }
    }
    auto minus = q;
    for (double& v : minus.values) {
        v = -v;
    }
    return kronecker_solve(
        n, n,
        [&](std::size_t i, std::size_t j, std::size_t k, std::size_t l) {
            return a.at(i, k) * a.at(j, l) - (i == k && j == l ? 1.0 : 0.0);
        },
        minus);
}

auto gramians(const StateSpace& s) -> Result<Gramians> {
    if (const auto ok = validate(s); !ok) {
        return fail<Gramians>(ok.error());
    }
    const auto is_stable = stable(s);
    if (!is_stable || !*is_stable) {
        return fail<Gramians>(is_stable ? MathError::domain_error : is_stable.error());
    }
    const auto bb = times(s.b, t(s.b));
    const auto cc = times(t(s.c), s.c);
    const auto wc = s.dt == 0.0 ? lyapunov(s.a, bb) : discrete_lyapunov(s.a, bb);
    const auto wo = s.dt == 0.0 ? lyapunov(t(s.a), cc) : discrete_lyapunov(t(s.a), cc);
    if (!wc || !wo) {
        return fail<Gramians>(wc ? wo.error() : wc.error());
    }
    return Gramians{.controllability = symmetrized(*wc), .observability = symmetrized(*wo)};
}

auto hankel_singular_values(const StateSpace& s) -> Result<std::vector<double>> {
    const auto f = factor_gramians(s);
    if (!f) {
        return fail<std::vector<double>>(f.error());
    }
    return f->cross.s;
}

auto h2_norm(const StateSpace& s) -> Result<double> {
    if (const auto ok = validate(s); !ok) {
        return fail<double>(ok.error());
    }
    if (s.dt == 0.0 && std::ranges::any_of(s.d.values, [](double v) { return v != 0.0; })) {
        return fail<double>();
    }
    const auto w = gramians(s);
    if (!w) {
        return fail<double>(w.error());
    }
    auto y = times(s.c, times(w->controllability, t(s.c)));
    if (s.dt > 0.0) {
        y = plus(y, times(s.d, t(s.d)));
    }
    double trace = 0.0;
    for (std::size_t i = 0; i < y.rows; ++i) {
        trace += y.at(i, i);
    }
    if (!std::isfinite(trace)) {
        return fail<double>(MathError::overflow);
    }
    return std::sqrt(std::max(trace, 0.0));
}

auto hinf_norm(const StateSpace& given, double tolerance) -> Result<HinfNorm> {
    if (!validate(given) || !(tolerance > 0.0 && tolerance < 1.0)) {
        return fail<HinfNorm>();
    }
    const auto is_stable = stable(given);
    if (!is_stable || !*is_stable) {
        return fail<HinfNorm>(is_stable ? MathError::domain_error : is_stable.error());
    }
    auto s = given;
    s.input_delay.clear();  // delays on inputs and outputs do not change singular values
    s.output_delay.clear();
    if (s.dt > 0.0) {
        const auto continuous = d2c(s);
        if (!continuous) {
            return fail<HinfNorm>(continuous.error());
        }
        s = *continuous;
    }
    const std::size_t n = s.a.rows;
    const auto direct = decompose(s.d);
    if (!direct) {
        return fail<HinfNorm>(direct.error());
    }
    HinfNorm best{.norm = direct->s.empty() ? 0.0 : direct->s.front(),
                  .peak_frequency = std::numeric_limits<double>::infinity()};
    MathError error{};
    const auto probe = [&](double w) {
        const auto g = frequency_response(s, w);
        if (!g) {
            error = g.error();
            return false;
        }
        detail::ComplexRows rows(s.c.rows);
        for (std::size_t i = 0; i < s.c.rows; ++i) {
            rows[i].assign(g->begin() + static_cast<std::ptrdiff_t>(i * s.b.cols),
                           g->begin() + static_cast<std::ptrdiff_t>((i + 1) * s.b.cols));
        }
        const auto sigma = detail::largest_singular_value(rows);
        if (sigma > best.norm) {
            best = {.norm = sigma, .peak_frequency = w};
        }
        return true;
    };
    const auto spectrum = eigenvalues(s.a);
    if (!spectrum) {
        return fail<HinfNorm>(spectrum.error());
    }
    std::vector<double> start{0.0};
    for (const Complex& z : *spectrum) {
        start.push_back(std::abs(z.imag()));
        start.push_back(std::abs(z));
    }
    for (int i = -20; i <= 20; ++i) {
        start.push_back(std::pow(10.0, 0.2 * i));
    }
    for (const double w : start) {
        if (!probe(w)) {
            return fail<HinfNorm>(error);
        }
    }
    bool done = n == 0 || best.norm == 0.0;
    for (int round = 0; round < 60 && !done; ++round) {
        const double gamma = best.norm * (1.0 + 2.0 * tolerance);
        const auto r = plus(plus(zeros(s.b.cols, s.b.cols), identity(s.b.cols), gamma * gamma),
                            times(t(s.d), s.d), -1.0);
        const auto rdc = solve(r, times(t(s.d), s.c));
        const auto rbt = solve(r, t(s.b));
        const auto rdt = solve(r, t(s.d));
        if (!rdc || !rbt || !rdt) {
            return fail<HinfNorm>(MathError::not_converged);
        }
        const auto a = plus(s.a, times(s.b, *rdc));
        auto h = zeros(2 * n, 2 * n);
        put(h, 0, 0, a);
        put(h, 0, n, times(s.b, *rbt));
        const auto middle = plus(identity(s.c.rows), times(s.d, *rdt));
        put(h, n, 0, plus(zeros(n, n), times(t(s.c), times(middle, s.c)), -1.0));
        put(h, n, n, plus(zeros(n, n), t(a), -1.0));
        const auto found = eigenvalues(h);
        if (!found) {
            return fail<HinfNorm>(found.error());
        }
        // Generous about "imaginary": each candidate is then evaluated, so a wrong one costs nothing.
        std::vector<double> candidates;
        for (const Complex& z : *found) {
            if (std::abs(z.real()) <= 1e-5 * (1.0 + std::abs(z))) {
                candidates.push_back(std::abs(z.imag()));
            }
        }
        std::ranges::sort(candidates);
        const double before = best.norm;
        for (std::size_t k = 0; k < candidates.size(); ++k) {
            if (!probe(candidates[k]) ||
                (k > 0 && !probe(0.5 * (candidates.at(k - 1) + candidates[k])))) {
                return fail<HinfNorm>(error);
            }
        }
        done = !(best.norm > gamma) && !(best.norm > before * (1.0 + 2.0 * tolerance));
    }
    if (!done) {
        return fail<HinfNorm>(MathError::not_converged);
    }
    if (given.dt > 0.0) {
        best.peak_frequency = 2.0 * std::atan(0.5 * best.peak_frequency * given.dt) / given.dt;
    }
    return best;
}

auto c2d(const StateSpace& s, double dt, Discretization method, double prewarp)
    -> Result<StateSpace> {
    if (!validate(s) || s.dt != 0.0 || !(dt > 0.0) || !std::isfinite(dt) ||
        (prewarp != 0.0 && method != Discretization::tustin)) {
        return fail<StateSpace>();
    }
    const std::size_t n = s.a.rows;
    const std::size_t m = s.b.cols;
    auto out = s;
    out.dt = dt;
    switch (method) {
        case Discretization::zero_order_hold:
        case Discretization::first_order_hold: {
            const bool first = method == Discretization::first_order_hold;
            auto big = zeros(n + (first ? 2 * m : m), n + (first ? 2 * m : m));
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    big.ref(i, j) = s.a.at(i, j) * dt;
                }
                for (std::size_t j = 0; j < m; ++j) {
                    big.ref(i, n + j) = s.b.at(i, j) * dt;
                }
            }
            if (first) {
                for (std::size_t j = 0; j < m; ++j) {
                    big.ref(n + j, n + m + j) = 1.0;
                }
            }
            const auto e = expm(big);
            if (!e) {
                return fail<StateSpace>(e.error());
            }
            out.a = block(*e, 0, 0, n, n);
            out.b = block(*e, 0, n, n, m);
            if (first) {
                const auto ramp = block(*e, 0, n + m, n, m);
                out.b = plus(plus(out.b, ramp, -1.0), times(out.a, ramp));
                out.d = plus(s.d, times(s.c, ramp));
            }
            return finite_system(std::move(out));
        }
        case Discretization::tustin: {
            const auto alpha = tustin_alpha(dt, prewarp);
            if (!alpha) {
                return fail<StateSpace>();
            }
            const auto left = plus(identity(n), s.a, -1.0 / *alpha);
            const auto ad = solve(left, plus(identity(n), s.a, 1.0 / *alpha));
            const auto mb = solve(left, s.b);
            const auto cm = solve(detail::flipped(left), detail::flipped(s.c));
            if (!ad || !mb || !cm) {
                return fail<StateSpace>();
            }
            out.a = *ad;
            out.b = plus(zeros(n, m), *mb, 2.0 / *alpha);
            out.c = detail::flipped(*cm);
            out.d = plus(s.d, times(s.c, *mb), 1.0 / *alpha);
            return finite_system(std::move(out));
        }
        case Discretization::matched:
            break;
    }
    return fail<StateSpace>(MathError::not_implemented);
}

auto d2c(const StateSpace& s, double prewarp) -> Result<StateSpace> {
    if (!validate(s) || !(s.dt > 0.0)) {
        return fail<StateSpace>();
    }
    const auto alpha = tustin_alpha(s.dt, prewarp);
    if (!alpha) {
        return fail<StateSpace>();
    }
    const std::size_t n = s.a.rows;
    const auto sum = plus(identity(n), s.a);
    const auto ratio = solve(sum, plus(s.a, identity(n), -1.0));
    const auto ib = solve(sum, s.b);  // (I + Ad)^-1 Bd
    const auto ci = solve(detail::flipped(sum), detail::flipped(s.c));
    if (!ratio || !ib || !ci) {
        return fail<StateSpace>();
    }
    auto out = s;
    out.dt = 0.0;
    out.a = plus(zeros(n, n), *ratio, *alpha);
    out.b = plus(zeros(n, s.b.cols), *ib, *alpha);  // M^-1 Bd alpha / 2 with M = (Ad + I) / 2
    out.c = plus(zeros(s.c.rows, n), detail::flipped(*ci), 2.0);
    out.d = plus(s.d, times(s.c, *ib), -1.0);
    return finite_system(std::move(out));
}

auto c2d(const TransferFunction& given, double dt, Discretization method, double prewarp)
    -> Result<TransferFunction> {
    const auto g = make_transfer(given.num, given.den, given.dt, given.delay);
    if (!g || g->dt != 0.0 || !(dt > 0.0) || !std::isfinite(dt) || g->num.size() > g->den.size() ||
        (prewarp != 0.0 && method != Discretization::tustin)) {
        return fail<TransferFunction>();
    }
    const std::size_t n = g->den.size() - 1;
    if (method == Discretization::tustin) {
        const auto alpha = tustin_alpha(dt, prewarp);
        if (!alpha) {
            return fail<TransferFunction>();
        }
        // sum p_k alpha^k (z - 1)^k (z + 1)^(n - k)
        const auto substitute = [&](const Poly& p) {
            Poly out(n + 1, 0.0);
            for (std::size_t k = 0; k < p.size(); ++k) {
                Poly term{p[k] * std::pow(*alpha, static_cast<double>(k))};
                for (std::size_t f = 0; f < n; ++f) {
                    const double c = f < k ? -1.0 : 1.0;
                    term.push_back(0.0);
                    for (std::size_t i = term.size(); i-- > 0;) {
                        term[i] = c * term[i] + (i > 0 ? term.at(i - 1) : 0.0);
                    }
                }
                for (std::size_t i = 0; i <= n; ++i) {
                    out[i] += term[i];
                }
            }
            return out;
        };
        auto num = substitute(g->num);
        auto den = substitute(g->den);
        const double size = std::ranges::max(den, {}, [](double v) { return std::abs(v); });
        if (std::abs(den.back()) <= 1e-13 * std::abs(size)) {
            return fail<TransferFunction>();  // a pole at s = alpha goes to infinity
        }
        const double lead = den.back();
        for (double& v : num) {
            v /= lead;
        }
        for (double& v : den) {
            v /= lead;
        }
        return make_transfer(num, den, dt, g->delay);
    }
    if (method == Discretization::matched) {
        const auto zpk = to_zpk(*g);
        if (!zpk) {
            return fail<TransferFunction>(zpk.error());
        }
        if (zpk->gain == 0.0) {
            return make_transfer({0.0}, {1.0}, dt, g->delay);
        }
        ZeroPoleGain d{.zeros = {}, .poles = {}, .gain = 1.0, .dt = dt, .delay = g->delay};
        // The low-frequency behaviour K s^m of each side fixes the gain. The continuous one comes
        // from the lowest coefficients, which repeated roots do not blur.
        const auto lowest = [](const Poly& p) {
            return *std::ranges::find_if(p, [](double v) { return v != 0.0; });
        };
        const Complex continuous = lowest(g->num) / lowest(g->den);
        Complex discrete = 1.0;
        int order = 0;
        const auto map = [&](const std::vector<Complex>& from, std::vector<Complex>& to, int sign) {
            for (const Complex& r : from) {
                const bool origin = std::abs(r) < 1e-9;
                const Complex z = origin ? Complex{1.0} : std::exp(r * dt);
                to.push_back(z);
                if (origin) {
                    order += sign;
                } else if (sign > 0) {
                    discrete *= 1.0 - z;
                } else {
                    discrete /= 1.0 - z;
                }
            }
        };
        map(zpk->zeros, d.zeros, 1);
        map(zpk->poles, d.poles, -1);
        while (d.zeros.size() + 1 < d.poles.size()) {
            d.zeros.emplace_back(-1.0);
            discrete *= 2.0;
        }
        const Complex gain = continuous / (discrete * std::pow(dt, order));
        if (!std::isfinite(gain.real()) || std::abs(discrete) == 0.0) {
            return fail<TransferFunction>(MathError::overflow);
        }
        d.gain = gain.real();
        return to_transfer(d);
    }
    auto plain = *g;
    plain.delay = 0.0;
    const auto state = to_state_space(plain);
    if (!state) {
        return fail<TransferFunction>(state.error());
    }
    const auto discrete = c2d(*state, dt, method);
    if (!discrete) {
        return fail<TransferFunction>(discrete.error());
    }
    const auto matrix = to_transfer(*discrete);
    if (!matrix) {
        return fail<TransferFunction>(matrix.error());
    }
    auto out = matrix->entries.front();
    out.delay = g->delay;
    return out;
}

auto balanced_truncation(const StateSpace& s, std::size_t order) -> Result<Reduction> {
    const auto b = balanced_form(s);
    if (!b) {
        return fail<Reduction>(b.error());
    }
    if (!check_order(*b, order)) {
        return fail<Reduction>();
    }
    auto out = b->system;
    out.a = block(out.a, 0, 0, order, order);
    out.b = block(out.b, 0, 0, order, out.b.cols);
    out.c = block(out.c, 0, 0, out.c.rows, order);
    return finite_reduction({.system = std::move(out), .hankel = b->sigma,
                             .error_bound = tail_bound(b->sigma, order)});
}

auto singular_perturbation(const StateSpace& s, std::size_t order) -> Result<Reduction> {
    const auto b = balanced_form(s);
    if (!b) {
        return fail<Reduction>(b.error());
    }
    if (!check_order(*b, order)) {
        return fail<Reduction>();
    }
    const auto& f = b->system;
    const std::size_t n = f.a.rows;
    const std::size_t k = n - order;
    auto a22 = block(f.a, order, order, k, k);
    if (f.dt > 0.0) {
        a22 = plus(a22, identity(k), -1.0);
    }
    const auto a12 = block(f.a, 0, order, order, k);
    const auto c2 = block(f.c, 0, order, f.c.rows, k);
    const auto x = solve(a22, block(f.a, order, 0, k, order));
    const auto y = solve(a22, block(f.b, order, 0, k, f.b.cols));
    if (!x || !y) {
        return fail<Reduction>(MathError::not_converged);
    }
    auto out = f;
    out.a = plus(block(f.a, 0, 0, order, order), times(a12, *x), -1.0);
    out.b = plus(block(f.b, 0, 0, order, f.b.cols), times(a12, *y), -1.0);
    out.c = plus(block(f.c, 0, 0, f.c.rows, order), times(c2, *x), -1.0);
    out.d = plus(f.d, times(c2, *y), -1.0);
    return finite_reduction({.system = std::move(out), .hankel = b->sigma,
                             .error_bound = tail_bound(b->sigma, order)});
}

auto hankel_reduction(const StateSpace& s, std::size_t order) -> Result<Reduction> {
    if (!validate(s) || s.dt != 0.0 || s.b.cols != 1 || s.c.rows != 1) {
        return fail<Reduction>(validate(s) ? MathError::not_implemented : MathError::domain_error);
    }
    const auto bal = balanced_form(s);
    if (!bal) {
        return fail<Reduction>(bal.error());
    }
    const auto& f = bal->system;
    const std::size_t n = f.a.rows;
    const auto& sigma = bal->sigma;
    if (order >= n || (order > 0 && !(sigma.at(order - 1) > sigma.at(order) * (1.0 + 1e-6))) ||
        (order + 1 < n && !(sigma.at(order) > sigma.at(order + 1) * (1.0 + 1e-6)))) {
        return fail<Reduction>();
    }
    const double one = sigma[order];
    std::vector<std::size_t> keep;
    for (std::size_t i = 0; i < n; ++i) {
        if (i != order) {
            keep.push_back(i);
        }
    }
    const double b2 = f.b.at(order, 0);
    const double c2 = f.c.at(0, order);
    if (!(std::abs(c2) > 1e-10 * frobenius(f.c))) {
        return fail<Reduction>(MathError::not_converged);
    }
    const double u = b2 * c2 > 0.0 ? -1.0 : 1.0;
    const std::size_t r = keep.size();
    auto a = zeros(r, r);
    auto b = zeros(r, 1);
    auto c = zeros(1, r);
    for (std::size_t i = 0; i < r; ++i) {
        const double si = sigma[keep[i]];
        const double gamma = si * si - one * one;
        for (std::size_t j = 0; j < r; ++j) {
            const double sj = sigma[keep[j]];
            a.ref(i, j) = (one * one * f.a.at(keep[j], keep[i]) + si * f.a.at(keep[i], keep[j]) * sj -
                           one * f.c.at(0, keep[i]) * u * f.b.at(keep[j], 0)) /
                          gamma;
        }
        b.ref(i, 0) = (si * f.b.at(keep[i], 0) + one * f.c.at(0, keep[i]) * u) / gamma;
        c.ref(0, i) = f.c.at(0, keep[i]) * si + one * u * f.b.at(keep[i], 0);
    }
    double d = f.d.at(0, 0) - one * u;
    // Split off the antistable part with the matrix sign function.
    auto sign = a;
    for (int it = 0; it < 100 && r > 0; ++it) {
        const auto inverse = solve(sign, identity(r));
        if (!inverse) {
            return fail<Reduction>(MathError::not_converged);
        }
        const double k = std::sqrt(frobenius(*inverse) / frobenius(sign));
        auto next = plus(plus(zeros(r, r), sign, 0.5 * k), *inverse, 0.5 / k);
        const double moved = frobenius(plus(next, sign, -1.0));
        sign = std::move(next);
        if (moved <= 1e-12 * frobenius(sign)) {
            break;
        }
    }
    auto projector = plus(identity(r), sign, -1.0);
    for (double& v : projector.values) {
        v *= 0.5;
    }
    const auto left = detail::range_basis(projector, 1e-8);
    const auto right = detail::range_basis(plus(identity(r), projector, -1.0), 1e-8);
    if (left.decision.rank != order || right.decision.rank != r - order) {
        return fail<Reduction>(MathError::not_converged);
    }
    auto basis = zeros(r, r);
    put(basis, 0, 0, block(left.q, 0, 0, r, order));
    put(basis, 0, order, block(right.q, 0, 0, r, r - order));
    const auto at = solve(basis, times(a, basis));
    const auto bt = solve(basis, b);
    if (!at || !bt) {
        return fail<Reduction>(MathError::not_converged);
    }
    const auto ct = times(c, basis);
    // The antistable part is replaced by its value at 0.
    const std::size_t k = r - order;
    const auto held = solve(block(*at, order, order, k, k), block(*bt, order, 0, k, 1));
    if (!held) {
        return fail<Reduction>(MathError::not_converged);
    }
    d -= times(block(ct, 0, order, 1, k), *held).at(0, 0);
    auto out = f;
    out.a = block(*at, 0, 0, order, order);
    out.b = block(*bt, 0, 0, order, 1);
    out.c = block(ct, 0, 0, 1, order);
    out.d = {.rows = 1, .cols = 1, .values = {d}};
    double bound = one;
    for (std::size_t i = order + 1; i < sigma.size(); ++i) {
        bound += 2.0 * sigma[i];
    }
    return finite_reduction({.system = std::move(out), .hankel = sigma,
                             .error_bound = bound});
}

auto moments(const StateSpace& s, std::size_t count) -> Result<std::vector<double>> {
    using Values = std::vector<double>;
    if (!validate(s) || s.dt != 0.0 || s.b.cols != 1 || s.c.rows != 1 || count > 200) {
        return fail<Values>();
    }
    Values out;
    auto x = s.b;
    for (std::size_t k = 0; k < count; ++k) {
        const auto next = solve(s.a, x);
        if (!next) {
            return fail<Values>(next.error());
        }
        x = *next;
        const auto y = multiply(s.c, x);
        if (!y) {
            return fail<Values>(y.error());
        }
        out.push_back(y->at(0, 0));
    }
    return out;
}

auto moment_matching(const StateSpace& s, std::size_t order) -> Result<StateSpace> {
    const std::size_t n = s.a.rows;
    if (!validate(s) || s.dt != 0.0 || s.b.cols != 1 || s.c.rows != 1 || order > n) {
        return fail<StateSpace>();
    }
    auto basis = zeros(n, order);
    auto next = solve(s.a, s.b);
    if (!next) {
        return fail<StateSpace>(next.error());
    }
    auto v = *next;
    for (std::size_t k = 0; k < order; ++k) {
        const double before = frobenius(v);
        for (int twice = 0; twice < 2; ++twice) {
            for (std::size_t j = 0; j < k; ++j) {
                const auto q = block(basis, 0, j, n, 1);
                v = plus(v, q, -times(detail::flipped(q), v).at(0, 0));
            }
        }
        const double size = frobenius(v);
        if (!(size > 1e-10 * before)) {
            return fail<StateSpace>();  // fewer independent moments than asked for
        }
        for (std::size_t i = 0; i < n; ++i) {
            basis.ref(i, k) = v.at(i, 0) / size;
        }
        const auto w = solve(s.a, block(basis, 0, k, n, 1));
        if (!w) {
            return fail<StateSpace>(w.error());
        }
        v = *w;
    }
    const auto inverse_v = solve(s.a, basis);
    if (!inverse_v) {
        return fail<StateSpace>(inverse_v.error());
    }
    const auto e = times(detail::flipped(basis), *inverse_v);
    const auto a = solve(e, identity(order));
    const auto b = solve(e, times(detail::flipped(basis), *next));
    if (!a || !b) {
        return fail<StateSpace>();
    }
    auto out = s;
    out.a = *a;
    out.b = *b;
    out.c = times(s.c, basis);
    return finite_system(std::move(out));
}

}  // namespace nimblecas::lti
