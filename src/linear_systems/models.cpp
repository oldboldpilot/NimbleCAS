// Models, conversions, interconnections and structure for nimblecas.linear_systems.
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

auto finite_poly(const Poly& p) -> bool {
    return std::ranges::all_of(p, [](double v) { return std::isfinite(v); });
}

auto trimmed(Poly p) -> Poly {
    while (!p.empty() && p.back() == 0.0) {
        p.pop_back();
    }
    return p;
}

auto product(const Poly& a, const Poly& b) -> Poly {
    if (a.empty() || b.empty()) {
        return {};
    }
    Poly out(a.size() + b.size() - 1, 0.0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < b.size(); ++j) {
            out.at(i + j) += a[i] * b[j];
        }
    }
    return out;
}

auto sum(const Poly& a, const Poly& b, double factor = 1.0) -> Poly {
    Poly out(std::max(a.size(), b.size()), 0.0);
    for (std::size_t i = 0; i < out.size(); ++i) {
        out[i] = (i < a.size() ? a[i] : 0.0) + factor * (i < b.size() ? b[i] : 0.0);
    }
    return out;
}

auto check(const TransferFunction& g) -> Result<TransferFunction> {
    return make_transfer(g.num, g.den, g.dt, g.delay);
}

auto delays_of(const std::vector<double>& d, std::size_t n) -> std::vector<double> {
    return d.empty() ? std::vector<double>(n, 0.0) : d;
}

auto no_delay(const std::vector<double>& d) -> bool {
    return std::ranges::all_of(d, [](double v) { return v == 0.0; });
}

auto stacked(const RealMatrix& top, const RealMatrix& bottom) -> RealMatrix {
    auto out = zeros(top.rows() + bottom.rows(), top.cols());
    put(out, 0, 0, top);
    put(out, top.rows(), 0, bottom);
    return out;
}

auto beside(const RealMatrix& left, const RealMatrix& right) -> RealMatrix {
    auto out = zeros(left.rows(), left.cols() + right.cols());
    put(out, 0, 0, left);
    put(out, 0, left.cols(), right);
    return out;
}

auto diagonal(const RealMatrix& a, const RealMatrix& b) -> RealMatrix {
    auto out = zeros(a.rows() + b.rows(), a.cols() + b.cols());
    put(out, 0, 0, a);
    put(out, a.rows(), a.cols(), b);
    return out;
}

auto times(const RealMatrix& a, const RealMatrix& b) -> RealMatrix { return a.times(b); }
auto plus(const RealMatrix& a, const RealMatrix& b, double f = 1.0) -> RealMatrix {
    return a.plus(b, f);
}

auto finite_system(StateSpace s) -> Result<StateSpace> {
    if (!validate(s)) {
        return make_error<StateSpace>(MathError::overflow);
    }
    return s;
}

// An orthonormal basis of the smallest a-invariant subspace that holds the columns of b.
auto reachable(const RealMatrix& a, const RealMatrix& b, double tolerance, double b_scale,
               double a_scale)
    -> std::pair<RealMatrix, RankDecision> {
    const std::size_t n = a.rows();
    auto basis = zeros(n, 0);
    RankDecision decision;
    auto next = b;
    double threshold = tolerance * b_scale;
    while (basis.cols() < n && next.cols() > 0) {
        for (int twice = 0; twice < 2; ++twice) {
            next = plus(next, times(basis, times(basis.transposed(), next)), -1.0);
        }
        const auto found = detail::range_basis(next, threshold);
        const auto& d = found.decision;
        decision.threshold = threshold;
        decision.largest_dropped = std::max(decision.largest_dropped, d.largest_dropped);
        const std::size_t take = std::min(d.rank, n - basis.cols());
        if (take == 0) {
            break;
        }
        decision.smallest_kept = decision.rank == 0
                                     ? d.smallest_kept
                                     : std::min(decision.smallest_kept, d.smallest_kept);
        const auto fresh = block(found.q, 0, 0, n, take);
        basis = beside(basis, fresh);
        decision.rank = basis.cols();
        next = times(a, fresh);
        threshold = tolerance * a_scale;
    }
    return {std::move(basis), decision};
}

// The system restricted to the subspace spanned by the orthonormal columns of v.
auto project(const StateSpace& s, const RealMatrix& v) -> StateSpace {
    const auto t = v.transposed();
    auto out = s;
    out.a = times(t, times(s.a, v));
    out.b = times(t, s.b);
    out.c = times(s.c, v);
    return out;
}

auto dual(const StateSpace& s) -> StateSpace {
    return {.a = s.a.transposed(), .b = s.c.transposed(), .c = s.b.transposed(), .d = s.d.transposed(),
            .dt = s.dt};
}

}  // namespace

auto validate(const StateSpace& s) -> Result<void> {
    const auto delays = [](const std::vector<double>& d, std::size_t n) {
        return (d.empty() || d.size() == n) &&
               std::ranges::all_of(d, [](double v) { return v >= 0.0 && std::isfinite(v); });
    };
    const std::size_t n = s.a.rows();
    if (!s.a.finite() || !s.b.finite() || !s.c.finite() || !s.d.finite() || s.a.cols() != n ||
        s.b.rows() != n || s.c.cols() != n || s.d.rows() != s.c.rows() || s.d.cols() != s.b.cols() ||
        !(s.dt >= 0.0) || !std::isfinite(s.dt) || !delays(s.input_delay, s.b.cols()) ||
        !delays(s.output_delay, s.c.rows())) {
        return fail<void>();
    }
    return {};
}

auto make_state_space(RealMatrix a, RealMatrix b, RealMatrix c, RealMatrix d, double dt)
    -> Result<StateSpace> {
    StateSpace s{.a = std::move(a), .b = std::move(b), .c = std::move(c), .d = std::move(d), .dt = dt};
    if (const auto ok = validate(s); !ok) {
        return fail<StateSpace>(ok.error());
    }
    return s;
}

auto make_transfer(Poly num, Poly den, double dt, double delay) -> Result<TransferFunction> {
    num = trimmed(std::move(num));
    den = trimmed(std::move(den));
    if (den.empty() || !finite_poly(num) || !finite_poly(den) || !(dt >= 0.0) || !std::isfinite(dt) ||
        !(delay >= 0.0) || !std::isfinite(delay)) {
        return fail<TransferFunction>();
    }
    if (num.empty()) {
        num = {0.0};
    }
    return TransferFunction{.num = std::move(num), .den = std::move(den), .dt = dt, .delay = delay};
}

auto to_state_space(const TransferFunction& given) -> Result<StateSpace> {
    const auto g = check(given);
    if (!g || g->num.size() > g->den.size()) {
        return fail<StateSpace>();
    }
    const std::size_t n = g->den.size() - 1;
    const double lead = g->den.back();
    const double d = g->num.size() == g->den.size() ? g->num.back() / lead : 0.0;
    auto a = zeros(n, n);
    auto b = zeros(n, 1);
    auto c = zeros(1, n);
    for (std::size_t j = 0; j < n; ++j) {
        const std::size_t k = n - 1 - j;  // the power that column j belongs to
        a(0, j) = -g->den[k] / lead;
        c(0, j) = (k < g->num.size() ? g->num[k] : 0.0) / lead - d * g->den[k] / lead;
    }
    for (std::size_t i = 1; i < n; ++i) {
        a(i, i - 1) = 1.0;
    }
    if (n > 0) {
        b(0, 0) = 1.0;
    }
    auto s = make_state_space(std::move(a), std::move(b), std::move(c),
                              {1, 1, {d}}, g->dt);
    if (s && g->delay > 0.0) {
        s->input_delay = {g->delay};
    }
    return s;
}

auto to_state_space(const TransferMatrix& g) -> Result<StateSpace> {
    const std::size_t p = g.outputs;
    const std::size_t m = g.inputs;
    if (p == 0 || m == 0 || g.entries.size() != p * m) {
        return fail<StateSpace>();
    }
    const auto entry = [&](std::size_t i, std::size_t j) -> const TransferFunction& {
        return g.entries.at(i * m + j);
    };
    const double dt = entry(0, 0).dt;
    for (const auto& e : g.entries) {
        if (!check(e) || e.dt != dt || trimmed(e.num).size() > trimmed(e.den).size()) {
            return fail<StateSpace>();
        }
    }
    // Delay i j must be a delay of output i plus one of input j.
    double base = entry(0, 0).delay;
    for (std::size_t i = 0; i < p; ++i) {
        base = std::min(base, entry(i, 0).delay);
    }
    std::vector<double> out_delay(p);
    std::vector<double> in_delay(m);
    for (std::size_t i = 0; i < p; ++i) {
        out_delay[i] = entry(i, 0).delay - base;
    }
    for (std::size_t j = 0; j < m; ++j) {
        in_delay[j] = entry(0, j).delay - out_delay[0];
    }
    for (std::size_t i = 0; i < p; ++i) {
        for (std::size_t j = 0; j < m; ++j) {
            if (!(in_delay[j] >= 0.0) ||
                std::abs(out_delay[i] + in_delay[j] - entry(i, j).delay) > 1e-12) {
                return fail<StateSpace>(MathError::not_implemented);
            }
        }
    }
    StateSpace all{.a = zeros(0, 0), .b = zeros(0, 0), .c = zeros(p, 0), .d = zeros(p, 0), .dt = dt};
    for (std::size_t j = 0; j < m; ++j) {
        const auto monic = [](Poly q) {
            const double lead = q.back();
            for (double& v : q) {
                v /= lead;
            }
            return q;
        };
        std::vector<Poly> factors;
        for (std::size_t i = 0; i < p; ++i) {
            const auto d = monic(trimmed(entry(i, j).den));
            if (std::ranges::find(factors, d) == factors.end()) {
                factors.push_back(d);
            }
        }
        Poly common{1.0};
        for (const auto& f : factors) {
            common = product(common, f);
        }
        const std::size_t n = common.size() - 1;
        auto a = zeros(n, n);
        auto b = zeros(n, 1);
        auto c = zeros(p, n);
        auto d = zeros(p, 1);
        for (std::size_t k = 0; k < n; ++k) {
            a(0, k) = -common.at(n - 1 - k);
        }
        for (std::size_t k = 1; k < n; ++k) {
            a(k, k - 1) = 1.0;
        }
        if (n > 0) {
            b(0, 0) = 1.0;
        }
        for (std::size_t i = 0; i < p; ++i) {
            const auto den = trimmed(entry(i, j).den);
            Poly num = trimmed(entry(i, j).num);
            for (double& v : num) {
                v /= den.back();
            }
            const auto own = monic(den);
            bool skipped = false;
            for (const auto& f : factors) {
                if (!skipped && f == own) {
                    skipped = true;
                } else {
                    num = product(num, f);
                }
            }
            const double direct = num.size() == common.size() ? num.back() : 0.0;
            d(i, 0) = direct;
            for (std::size_t k = 0; k < n; ++k) {
                const std::size_t power = n - 1 - k;
                c(i, k) = (power < num.size() ? num[power] : 0.0) - direct * common[power];
            }
        }
        all.a = diagonal(all.a, a);
        all.b = diagonal(all.b, b);
        all.c = beside(all.c, c);
        all.d = beside(all.d, d);
    }
    auto reduced = minimal_realization(all);
    if (!reduced) {
        return fail<StateSpace>(reduced.error());
    }
    auto out = std::move(reduced->system);
    if (!no_delay(in_delay) || !no_delay(out_delay)) {
        out.input_delay = in_delay;
        out.output_delay = out_delay;
    }
    return out;
}

auto to_transfer(const StateSpace& s) -> Result<TransferMatrix> {
    if (const auto ok = validate(s); !ok) {
        return fail<TransferMatrix>(ok.error());
    }
    const auto spectrum = eigenvalues(s.a);
    if (!spectrum) {
        return fail<TransferMatrix>(spectrum.error());
    }
    const auto den = detail::from_roots(*spectrum);
    if (!den) {
        return fail<TransferMatrix>(MathError::not_converged);
    }
    const std::size_t n = s.a.rows();
    TransferMatrix g{.outputs = s.c.rows(), .inputs = s.b.cols(), .entries = {}};
    const auto in = delays_of(s.input_delay, s.b.cols());
    const auto out = delays_of(s.output_delay, s.c.rows());
    for (std::size_t i = 0; i < g.outputs; ++i) {
        for (std::size_t j = 0; j < g.inputs; ++j) {
            const auto bc = times(block(s.b, 0, j, n, 1), block(s.c, i, 0, 1, n));
            const double size = frobenius(bc);
            Poly num(den->size(), 0.0);
            if (size > 0.0) {
                // The update is scaled to the size of A, so that the difference keeps its digits.
                const double k = std::max(1.0, frobenius(s.a)) / size;
                const auto moved = eigenvalues(plus(s.a, bc, -k));
                if (!moved) {
                    return fail<TransferMatrix>(moved.error());
                }
                const auto other = detail::from_roots(*moved);
                if (!other) {
                    return fail<TransferMatrix>(MathError::not_converged);
                }
                // What is left of the cancellation is judged against the whole polynomials.
                double scale = 0.0;
                for (std::size_t c = 0; c < num.size(); ++c) {
                    scale = std::max(scale, std::abs((*other)[c]) + std::abs((*den)[c]));
                }
                for (std::size_t c = 0; c < num.size(); ++c) {
                    const double diff = (*other)[c] - (*den)[c];
                    num[c] = std::abs(diff) <= 2e-14 * scale ? 0.0 : diff / k;
                }
            }
            for (std::size_t c = 0; c < num.size(); ++c) {
                num[c] += s.d.at(i, j) * (*den)[c];
            }
            const auto entry = make_transfer(num, *den, s.dt, in[j] + out[i]);
            if (!entry) {
                return fail<TransferMatrix>(entry.error());
            }
            g.entries.push_back(*entry);
        }
    }
    return g;
}

auto to_transfer(const ZeroPoleGain& g) -> Result<TransferFunction> {
    const auto num = detail::from_roots(g.zeros);
    const auto den = detail::from_roots(g.poles);
    if (!num || !den || !std::isfinite(g.gain)) {
        return fail<TransferFunction>();
    }
    Poly scaled = *num;
    for (double& v : scaled) {
        v *= g.gain;
    }
    return make_transfer(std::move(scaled), *den, g.dt, g.delay);
}

auto to_zpk(const TransferFunction& given) -> Result<ZeroPoleGain> {
    const auto g = check(given);
    if (!g) {
        return fail<ZeroPoleGain>(g.error());
    }
    ZeroPoleGain out{.zeros = {}, .poles = {}, .gain = g->num.back() / g->den.back(), .dt = g->dt,
                     .delay = g->delay};
    const auto den = detail::roots(g->den);
    if (!den) {
        return fail<ZeroPoleGain>(den.error());
    }
    out.poles = *den;
    if (out.gain != 0.0) {
        const auto num = detail::roots(g->num);
        if (!num) {
            return fail<ZeroPoleGain>(num.error());
        }
        out.zeros = *num;
    }
    if (!std::isfinite(out.gain)) {
        return fail<ZeroPoleGain>(MathError::overflow);
    }
    return out;
}

auto series(const TransferFunction& first, const TransferFunction& second)
    -> Result<TransferFunction> {
    if (!check(first) || !check(second) || first.dt != second.dt) {
        return fail<TransferFunction>();
    }
    return make_transfer(product(first.num, second.num), product(first.den, second.den), first.dt,
                         first.delay + second.delay);
}

auto parallel(const TransferFunction& left, const TransferFunction& right)
    -> Result<TransferFunction> {
    if (!check(left) || !check(right) || left.dt != right.dt) {
        return fail<TransferFunction>();
    }
    if (left.delay != right.delay) {
        return fail<TransferFunction>(MathError::not_implemented);
    }
    return make_transfer(sum(product(left.num, right.den), product(right.num, left.den)),
                         product(left.den, right.den), left.dt, left.delay);
}

auto feedback(const TransferFunction& forward, const TransferFunction& back, int sign)
    -> Result<TransferFunction> {
    if (!check(forward) || !check(back) || forward.dt != back.dt || (sign != 1 && sign != -1)) {
        return fail<TransferFunction>();
    }
    if (forward.delay != 0.0 || back.delay != 0.0) {
        return fail<TransferFunction>(MathError::not_implemented);
    }
    return make_transfer(product(forward.num, back.den),
                         sum(product(forward.den, back.den), product(forward.num, back.num),
                             -static_cast<double>(sign)),
                         forward.dt);
}

auto series(const StateSpace& first, const StateSpace& second) -> Result<StateSpace> {
    if (!validate(first) || !validate(second) || first.dt != second.dt ||
        first.c.rows() != second.b.cols()) {
        return fail<StateSpace>();
    }
    if (!no_delay(first.output_delay) || !no_delay(second.input_delay)) {
        return fail<StateSpace>(MathError::not_implemented);
    }
    const std::size_t n1 = first.a.rows();
    const std::size_t n2 = second.a.rows();
    auto a = diagonal(first.a, second.a);
    put(a, n1, 0, times(second.b, first.c));
    auto out = make_state_space(std::move(a), stacked(first.b, times(second.b, first.d)),
                                beside(times(second.d, first.c), second.c),
                                times(second.d, first.d), first.dt);
    if (out && n1 + n2 == out->a.rows()) {
        out->input_delay = first.input_delay;
        out->output_delay = second.output_delay;
    }
    return out;
}

auto parallel(const StateSpace& left, const StateSpace& right) -> Result<StateSpace> {
    if (!validate(left) || !validate(right) || left.dt != right.dt || left.b.cols() != right.b.cols() ||
        left.c.rows() != right.c.rows()) {
        return fail<StateSpace>();
    }
    if (delays_of(left.input_delay, left.b.cols()) != delays_of(right.input_delay, right.b.cols()) ||
        delays_of(left.output_delay, left.c.rows()) != delays_of(right.output_delay, right.c.rows())) {
        return fail<StateSpace>(MathError::not_implemented);
    }
    auto out = make_state_space(diagonal(left.a, right.a), stacked(left.b, right.b),
                                beside(left.c, right.c), plus(left.d, right.d), left.dt);
    if (out) {
        out->input_delay = left.input_delay;
        out->output_delay = left.output_delay;
    }
    return out;
}

auto feedback(const StateSpace& forward, const StateSpace& back, int sign) -> Result<StateSpace> {
    if (!validate(forward) || !validate(back) || forward.dt != back.dt || (sign != 1 && sign != -1) ||
        forward.c.rows() != back.b.cols() || back.c.rows() != forward.b.cols()) {
        return fail<StateSpace>();
    }
    if (!no_delay(forward.input_delay) || !no_delay(forward.output_delay) ||
        !no_delay(back.input_delay) || !no_delay(back.output_delay)) {
        return fail<StateSpace>(MathError::not_implemented);
    }
    const double s = sign;
    const std::size_t n1 = forward.a.rows();
    const std::size_t n2 = back.a.rows();
    const std::size_t p = forward.c.rows();
    // y = Y x + Yr r, from y = C1 x1 + D1 (r + s (C2 x2 + D2 y)).
    const auto loop = plus(identity(p), times(forward.d, back.d), -s);
    const auto y = solve(loop, beside(forward.c, plus(zeros(p, n2), times(forward.d, back.c), s)));
    const auto yr = solve(loop, forward.d);
    if (!y || !yr) {
        return fail<StateSpace>();
    }
    const auto b1d2 = times(forward.b, back.d);
    auto a = diagonal(forward.a, back.a);
    put(a, 0, n1, plus(zeros(n1, n2), times(forward.b, back.c), s));
    a = plus(a, stacked(plus(zeros(n1, n1 + n2), times(b1d2, *y), s), times(back.b, *y)));
    auto b = stacked(plus(forward.b, times(b1d2, *yr), s), times(back.b, *yr));
    return make_state_space(std::move(a), std::move(b), *y, *yr, forward.dt);
}

auto pade(double delay, std::size_t order) -> Result<TransferFunction> {
    if (!(delay >= 0.0) || !std::isfinite(delay) || order == 0 || order > 10) {
        return fail<TransferFunction>();
    }
    if (delay == 0.0) {
        return make_transfer({1.0}, {1.0});
    }
    Poly num;
    Poly den;
    double c = 1.0;  // (2n-k)! n! / ((2n)! k! (n-k)!)
    double power = 1.0;
    for (std::size_t k = 0; k <= order; ++k) {
        if (k > 0) {
            c *= static_cast<double>(order - k + 1) /
                 (static_cast<double>(2 * order - k + 1) * static_cast<double>(k));
            power *= delay;
        }
        den.push_back(c * power);
        num.push_back(k % 2 == 0 ? c * power : -c * power);
    }
    if (!(den.back() > 0.0) || !std::isfinite(den.back())) {
        return fail<TransferFunction>(MathError::overflow);
    }
    return make_transfer(std::move(num), std::move(den));
}

auto absorb_delays(const StateSpace& system, std::size_t pade_order) -> Result<StateSpace> {
    if (const auto ok = validate(system); !ok) {
        return fail<StateSpace>(ok.error());
    }
    const auto channel = [&](double delay) -> Result<StateSpace> {
        if (system.dt == 0.0) {
            const auto g = pade(delay, pade_order);
            return g ? to_state_space(*g) : fail<StateSpace>(g.error());
        }
        const double steps = std::round(delay / system.dt);
        if (std::abs(steps * system.dt - delay) > 1e-9 * system.dt || steps > 1000.0) {
            return fail<StateSpace>();
        }
        const auto n = static_cast<std::size_t>(steps);
        auto a = zeros(n, n);
        auto b = zeros(n, 1);
        auto c = zeros(1, n);
        for (std::size_t i = 1; i < n; ++i) {
            a(i, i - 1) = 1.0;
        }
        if (n > 0) {
            b(0, 0) = 1.0;
            c(0, n - 1) = 1.0;
        }
        return make_state_space(a, b, c, {1, 1, {n == 0 ? 1.0 : 0.0}},
                                system.dt);
    };
    const auto bank = [&](const std::vector<double>& delays) -> Result<StateSpace> {
        StateSpace out{.a = zeros(0, 0), .b = zeros(0, 0), .c = zeros(0, 0), .d = zeros(0, 0),
                       .dt = system.dt};
        for (const double delay : delays) {
            const auto one = channel(delay);
            if (!one) {
                return one;
            }
            out.a = diagonal(out.a, one->a);
            out.b = diagonal(out.b, one->b);
            out.c = diagonal(out.c, one->c);
            out.d = diagonal(out.d, one->d);
        }
        return out;
    };
    auto plain = system;
    plain.input_delay.clear();
    plain.output_delay.clear();
    if (no_delay(system.input_delay) && no_delay(system.output_delay)) {
        return plain;
    }
    const auto in = bank(delays_of(system.input_delay, system.b.cols()));
    const auto out = bank(delays_of(system.output_delay, system.c.rows()));
    if (!in || !out) {
        return fail<StateSpace>(in ? out.error() : in.error());
    }
    const auto first = series(*in, plain);
    return first ? series(*first, *out) : first;
}

auto controllability_matrix(const StateSpace& s) -> Result<RealMatrix> {
    if (const auto ok = validate(s); !ok) {
        return fail<RealMatrix>(ok.error());
    }
    auto out = zeros(s.a.rows(), 0);
    auto power = s.b;
    for (std::size_t k = 0; k < s.a.rows(); ++k) {
        out = beside(out, power);
        const auto next = multiply(s.a, power);
        if (!next) {
            return next;
        }
        power = *next;
    }
    return out;
}

auto observability_matrix(const StateSpace& s) -> Result<RealMatrix> {
    if (const auto ok = validate(s); !ok) {
        return fail<RealMatrix>(ok.error());
    }
    const auto m = controllability_matrix(dual(s));
    return m ? Result<RealMatrix>{m->transposed()} : m;
}

auto controllability(const StateSpace& s, double tolerance) -> Result<RankDecision> {
    if (!validate(s) || !(tolerance >= 0.0)) {
        return fail<RankDecision>();
    }
    return reachable(s.a, s.b, tolerance, frobenius(s.b), frobenius(s.a)).second;
}

auto observability(const StateSpace& s, double tolerance) -> Result<RankDecision> {
    if (!validate(s) || !(tolerance >= 0.0)) {
        return fail<RankDecision>();
    }
    return reachable(s.a.transposed(), s.c.transposed(), tolerance, frobenius(s.c), frobenius(s.a)).second;
}

auto kalman_decomposition(const StateSpace& s, double tolerance) -> Result<KalmanDecomposition> {
    if (!validate(s) || !(tolerance >= 0.0)) {
        return fail<KalmanDecomposition>();
    }
    const std::size_t n = s.a.rows();
    const auto [rc, c_decision] = reachable(s.a, s.b, tolerance, frobenius(s.b), frobenius(s.a));
    const auto [ro, o_decision] =
        reachable(s.a.transposed(), s.c.transposed(), tolerance, frobenius(s.c),
                  frobenius(s.a));
    // Unit directions, so an absolute threshold. It is looser than the tolerance on the data.
    const double angle = std::max(std::sqrt(tolerance) * 1e-2, 1e-10);
    const auto full = [&](const RealMatrix& v) { return detail::range_basis(v, angle); };
    const auto not_observable = [&] {
        const auto q = full(ro);
        return block(q.q, 0, ro.cols(), n, n - ro.cols());
    }();
    // Controllable and unobservable: combinations of rc with no component in ro.
    const auto met = times(ro.transposed(), rc);
    const auto split = detail::range_basis(met.transposed(), angle);
    const std::size_t seen = split.decision.rank;
    const auto v2 = times(rc, block(split.q, 0, 0, rc.cols(), seen));
    const auto v1 = times(rc, block(split.q, 0, seen, rc.cols(), rc.cols() - seen));
    auto rest = not_observable;
    for (int twice = 0; twice < 2; ++twice) {
        rest = plus(rest, times(v1, times(v1.transposed(), rest)), -1.0);
    }
    if (not_observable.cols() < v1.cols()) {
        return fail<KalmanDecomposition>(MathError::not_converged);
    }
    const auto q3 = full(rest);
    const auto v3 = block(q3.q, 0, 0, n, not_observable.cols() - v1.cols());
    const auto taken = beside(beside(v2, v1), v3);
    const auto q4 = full(taken);
    if (q4.decision.rank != taken.cols()) {
        return fail<KalmanDecomposition>(MathError::not_converged);
    }
    const auto v4 = block(q4.q, 0, taken.cols(), n, n - taken.cols());
    KalmanDecomposition out{.system = s,
                            .t = beside(beside(v2, v1), beside(v4, v3)),
                            .controllable_observable = v2.cols(),
                            .controllable_unobservable = v1.cols(),
                            .uncontrollable_observable = v4.cols(),
                            .uncontrollable_unobservable = v3.cols(),
                            .threshold = std::max(c_decision.threshold, o_decision.threshold)};
    const auto at = solve(out.t, times(s.a, out.t));
    const auto bt = solve(out.t, s.b);
    if (!at || !bt) {
        return fail<KalmanDecomposition>(MathError::not_converged);
    }
    out.system.a = *at;
    out.system.b = *bt;
    out.system.c = times(s.c, out.t);
    if (!validate(out.system)) {
        return fail<KalmanDecomposition>(MathError::overflow);
    }
    return out;
}

auto minimal_realization(const StateSpace& s, double tolerance) -> Result<MinimalRealization> {
    if (!validate(s) || !(tolerance >= 0.0)) {
        return fail<MinimalRealization>();
    }
    const auto [v, first] = reachable(s.a, s.b, tolerance, frobenius(s.b), frobenius(s.a));
    const auto controllable = project(s, v);
    const auto [w, second] = reachable(controllable.a.transposed(),
                                       controllable.c.transposed(), tolerance, frobenius(s.c),
                                       frobenius(s.a));
    const auto reduced = finite_system(project(controllable, w));
    if (!reduced) {
        return fail<MinimalRealization>(reduced.error());
    }
    return MinimalRealization{.system = *reduced,
                              .removed = s.a.rows() - w.cols(),
                              .threshold = std::max(first.threshold, second.threshold)};
}

auto balance(const StateSpace& system) -> Result<Balanced> {
    if (const auto ok = validate(system); !ok) {
        return fail<Balanced>(ok.error());
    }
    Balanced out{.system = system, .scaling = std::vector<double>(system.a.rows(), 1.0)};
    auto& a = out.system.a;
    auto& b = out.system.b;
    auto& c = out.system.c;
    const std::size_t n = a.rows();
    for (int sweep = 0; sweep < 60; ++sweep) {
        bool changed = false;
        for (std::size_t i = 0; i < n; ++i) {
            double column = 0.0;
            double row = 0.0;
            for (std::size_t j = 0; j < n; ++j) {
                if (j != i) {
                    column += std::abs(a.at(j, i));
                    row += std::abs(a.at(i, j));
                }
            }
            for (std::size_t k = 0; k < c.rows(); ++k) {
                column += std::abs(c.at(k, i));
            }
            for (std::size_t k = 0; k < b.cols(); ++k) {
                row += std::abs(b.at(i, k));
            }
            if (!(column > 0.0 && row > 0.0) || !std::isfinite(row / column)) {
                continue;
            }
            const int e = static_cast<int>(std::lround(0.5 * std::log2(row / column)));
            const double f = std::ldexp(1.0, e);
            if (e == 0 || column * f + row / f >= 0.95 * (column + row)) {
                continue;
            }
            changed = true;
            out.scaling[i] *= f;
            for (std::size_t j = 0; j < n; ++j) {
                a(j, i) *= f;
            }
            for (std::size_t j = 0; j < n; ++j) {
                a(i, j) /= f;
            }
            for (std::size_t k = 0; k < c.rows(); ++k) {
                c(k, i) *= f;
            }
            for (std::size_t k = 0; k < b.cols(); ++k) {
                b(i, k) /= f;
            }
        }
        if (!changed) {
            break;
        }
    }
    if (!validate(out.system)) {
        return fail<Balanced>(MathError::overflow);
    }
    return out;
}

auto poles(const StateSpace& s) -> Result<std::vector<Complex>> {
    if (const auto ok = validate(s); !ok) {
        return fail<std::vector<Complex>>(ok.error());
    }
    return eigenvalues(s.a);
}

auto poles(const TransferFunction& g) -> Result<std::vector<Complex>> {
    if (!check(g)) {
        return fail<std::vector<Complex>>();
    }
    return detail::roots(g.den);
}

auto zeros(const TransferFunction& g) -> Result<std::vector<Complex>> {
    if (!check(g)) {
        return fail<std::vector<Complex>>();
    }
    return detail::roots(g.num);  // domain_error for the zero function
}

namespace {

// Newton's method on the determinant of (A - z I, B; C, D) of a square system: an eigenvalue of
// A - B D^-1 C is only as good as the largest of them, and the pencil has no D^-1. The step is
// 1 / trace of the states' block of the inverse. A step is taken while the steps shrink.
auto polished(const StateSpace& s, Complex z) -> Complex {
    const std::size_t n = s.a.rows();
    const std::size_t m = s.d.cols();
    if (s.d.rows() != m) {
        return z;
    }
    double last = 1e-3 * (std::abs(z) + 1.0);
    for (int it = 0; it < 8; ++it) {
        detail::ComplexRows pencil(n + m, std::vector<Complex>(n + m, 0.0));
        detail::ComplexRows unit(n + m, std::vector<Complex>(n, 0.0));
        for (std::size_t i = 0; i < n + m; ++i) {
            for (std::size_t j = 0; j < n + m; ++j) {
                pencil.at(i).at(j) = i < n ? (j < n ? s.a.at(i, j) : s.b.at(i, j - n))
                                           : (j < n ? s.c.at(i - n, j) : s.d.at(i - n, j - n));
            }
        }
        for (std::size_t i = 0; i < n; ++i) {
            pencil.at(i).at(i) -= z;
            unit.at(i).at(i) = 1.0;
        }
        const auto inverse = detail::solve_complex(std::move(pencil), std::move(unit));
        if (!inverse) {
            break;  // singular: z is a zero
        }
        Complex trace = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            trace += inverse->at(i).at(i);
        }
        const Complex step = 1.0 / trace;
        if (!(std::abs(step) < 0.5 * last)) {
            break;
        }
        last = std::abs(step);
        z += step;
    }
    return z;
}

}  // namespace

auto zeros(const StateSpace& system, double tolerance) -> Result<std::vector<Complex>> {
    if (!validate(system) || !(tolerance >= 0.0)) {
        return fail<std::vector<Complex>>();
    }
    // The states in units that even the rows and columns of A, B and C.
    const auto evened = balance(system);
    if (!evened) {
        return fail<std::vector<Complex>>(evened.error());
    }
    auto s = evened->system;
    // Below these sizes an entry of a matrix is taken for the rounding of what it came from:
    // each block for itself, since a small D beside a large A is no rounding.
    double a_noise = tolerance * frobenius(s.a);
    double b_noise = tolerance * frobenius(s.b);
    double c_noise = tolerance * frobenius(s.c);
    double d_noise = tolerance * frobenius(s.d);
    // Each round removes states until D has full row rank; the second works on the dual.
    for (int round = 0; round < 2; ++round) {
        while (true) {
            const std::size_t n = s.a.rows();
            const std::size_t p = s.d.rows();
            const std::size_t m = s.d.cols();
            const auto rows = detail::range_basis(s.d, d_noise);
            const std::size_t r = rows.decision.rank;
            if (r == p) {
                break;
            }
            const auto ut = rows.q.transposed();
            const auto c = times(ut, s.c);
            const auto d = times(ut, s.d);
            const auto c1 = block(c, 0, 0, r, n);
            const auto d1 = block(d, 0, 0, r, m);
            const auto cols = detail::range_basis(block(c, r, 0, p - r, n).transposed(), c_noise);
            const std::size_t tau = cols.decision.rank;
            if (tau == 0) {
                s.c = c1;
                s.d = d1;
                continue;
            }
            const std::size_t mu = n - tau;
            const auto v = beside(block(cols.q, 0, tau, n, mu), block(cols.q, 0, 0, n, tau));
            const auto a = times(v.transposed(), times(s.a, v));
            const auto b = times(v.transposed(), s.b);
            s.c = stacked(block(a, mu, 0, tau, mu), block(times(c1, v), 0, 0, r, mu));
            s.d = stacked(block(b, mu, 0, tau, m), d1);
            s.a = block(a, 0, 0, mu, mu);
            s.b = block(b, 0, 0, mu, m);
            // The new C and D hold blocks of the turned A and B.
            c_noise = std::max(c_noise, a_noise);
            d_noise = std::max(d_noise, b_noise);
        }
        s = dual(s);
        std::swap(b_noise, c_noise);
    }
    if (s.a.rows() == 0) {
        return std::vector<Complex>{};
    }
    if (s.d.rows() != s.d.cols()) {
        return fail<std::vector<Complex>>(MathError::not_converged);
    }
    const auto gain = solve(s.d, s.c);
    if (!gain) {
        return fail<std::vector<Complex>>(MathError::not_converged);
    }
    return eigenvalues(plus(s.a, times(s.b, *gain), -1.0))
        .transform([&](std::vector<Complex> found) {
            for (Complex& z : found) {
                z = polished(evened->system, z);
            }
            return found;
        });
}

auto mobius_coefficients(std::size_t n, std::size_t k) -> std::vector<std::int64_t> {
    if (k > n || n > 60) {
        return {};
    }
    std::vector<std::int64_t> term{1};
    for (std::size_t f = 0; f < n; ++f) {
        const std::int64_t c = f < k ? 1 : -1;
        term.push_back(0);
        for (std::size_t i = term.size() - 1; i > 0; --i) {
            term.at(i) += c * term.at(i - 1);
        }
    }
    return term;
}

}  // namespace nimblecas::lti
