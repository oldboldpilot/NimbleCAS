// PID tuning, compensators, describing functions, absolute stability, structured singular value
// bounds and gain scheduling.
// @author Olumuyiwa Oluwasanmi

module nimblecas.control_design;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.linear_systems;
import nimblecas.linear_systems.exact;

namespace nimblecas::design {

namespace {

using namespace detail;

constexpr double pi = std::numbers::pi;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> {
    return make_error<T>(e);
}

auto positive(double v) -> bool { return v > 0.0 && std::isfinite(v); }

auto trimmed(std::vector<double> p) -> std::vector<double> {
    while (p.size() > 1 && p.back() == 0.0) {
        p.pop_back();
    }
    return p;
}

auto from_times(double kp, double ti, double td, PidKind kind) -> Pid {
    Pid out{.kp = kp};
    if (kind != PidKind::p) {
        out.ki = kp / ti;
    }
    if (kind == PidKind::pid) {
        out.kd = kp * td;
        out.tf = td / 10.0;
    }
    return out;
}

}  // namespace

auto pid_transfer(const Pid& pid) -> Result<TransferFunction> {
    if (!std::isfinite(pid.kp) || !std::isfinite(pid.ki) || !std::isfinite(pid.kd) ||
        !(pid.tf >= 0.0) || !std::isfinite(pid.tf) || (pid.kd != 0.0 && pid.tf == 0.0)) {
        return fail<TransferFunction>();
    }
    if (pid.ki != 0.0) {
        return lti::make_transfer(
            trimmed({pid.ki, pid.kp + pid.ki * pid.tf, pid.kp * pid.tf + pid.kd}),
            trimmed({0.0, 1.0, pid.tf}));
    }
    return lti::make_transfer(trimmed({pid.kp, pid.kp * pid.tf + pid.kd}), trimmed({1.0, pid.tf}));
}

auto fit_fopdt(std::span<const double> times, std::span<const double> output, double input_step)
    -> Result<Fopdt> {
    const std::size_t n = times.size();
    if (n < 10 || output.size() != n || input_step == 0.0 || !std::isfinite(input_step) ||
        !std::ranges::all_of(times, [](double v) { return std::isfinite(v); }) ||
        !std::ranges::all_of(output, [](double v) { return std::isfinite(v); }) ||
        std::ranges::adjacent_find(times, std::greater_equal<>{}) != times.end()) {
        return fail<Fopdt>();
    }
    const std::size_t tail = std::max<std::size_t>(n / 20, 1);
    double last = 0.0;
    for (const double v : output.last(tail)) {
        last += v / static_cast<double>(tail);
    }
    const double first = output.front();
    const double change = last - first;
    if (change == 0.0) {
        return fail<Fopdt>();
    }
    for (const double v : output.last(std::max<std::size_t>(n / 10, 2))) {
        if (std::abs(v - last) > 0.01 * std::abs(change)) {
            return fail<Fopdt>();  // not settled
        }
    }
    const auto when = [&](double fraction) -> std::optional<double> {
        auto t = times.begin();
        double before = 0.0;
        for (const double v : output) {
            const double now = (v - first) / change;
            if (now >= fraction && t != times.begin()) {
                const double earlier = *std::prev(t);
                return earlier + (*t - earlier) * (fraction - before) / (now - before);
            }
            before = now;
            ++t;
        }
        return std::nullopt;
    };
    const auto low = when(0.283);
    const auto high = when(0.632);
    if (!low || !high || !(*high > *low)) {
        return fail<Fopdt>();
    }
    const double time = 1.5 * (*high - *low);
    return Fopdt{.gain = change / input_step,
                 .time = time,
                 .delay = std::max(0.0, *high - time - times.front())};
}

auto tune_step(const Fopdt& model, TuningRule rule, PidKind kind) -> Result<Pid> {
    const double k = model.gain;
    const double t = model.time;
    const double l = model.delay;
    if (k == 0.0 || !std::isfinite(k) || !positive(t) || !positive(l)) {
        return fail<Pid>();
    }
    const double a = k * l / t;
    const auto pick = [kind](double p, double i, double d) {
        return kind == PidKind::p ? p : kind == PidKind::pi ? i : d;
    };
    switch (rule) {
        case TuningRule::ziegler_nichols:
            return from_times(pick(1.0, 0.9, 1.2) / a, pick(1.0, l / 0.3, 2.0 * l), 0.5 * l, kind);
        case TuningRule::cohen_coon: {
            const double r = l / t;
            return from_times(pick(1.0 + r / 3.0, 0.9 + r / 12.0, 4.0 / 3.0 + r / 4.0) / a,
                              pick(1.0, l * (30.0 + 3.0 * r) / (9.0 + 20.0 * r),
                                   l * (32.0 + 6.0 * r) / (13.0 + 8.0 * r)),
                              4.0 * l / (11.0 + 2.0 * r), kind);
        }
        case TuningRule::amigo: {
            if (kind == PidKind::p) {
                return fail<Pid>();
            }
            if (kind == PidKind::pi) {
                const double kp = 0.15 / k + (0.35 - l * t / ((l + t) * (l + t))) * t / (k * l);
                const double ti =
                    0.35 * l + 13.0 * l * t * t / (t * t + 12.0 * l * t + 7.0 * l * l);
                return from_times(kp, ti, 0.0, kind);
            }
            return from_times((0.2 + 0.45 * t / l) / k, l * (0.4 * l + 0.8 * t) / (l + 0.1 * t),
                              0.5 * l * t / (0.3 * l + t), kind);
        }
        case TuningRule::simc:
            if (kind != PidKind::pi) {
                return fail<Pid>();
            }
            return from_times(t / (2.0 * k * l), std::min(t, 8.0 * l), 0.0, kind);
    }
    return fail<Pid>();
}

auto tune_ultimate(double ku, double tu, UltimateRule rule, PidKind kind) -> Result<Pid> {
    if (!positive(ku) || !positive(tu)) {
        return fail<Pid>();
    }
    if (rule == UltimateRule::ziegler_nichols) {
        switch (kind) {
            case PidKind::p: return from_times(0.5 * ku, 1.0, 0.0, kind);
            case PidKind::pi: return from_times(0.45 * ku, tu / 1.2, 0.0, kind);
            case PidKind::pid: return from_times(0.6 * ku, tu / 2.0, tu / 8.0, kind);
        }
    }
    switch (kind) {
        case PidKind::p: return fail<Pid>();
        case PidKind::pi: return from_times(ku / 3.2, 2.2 * tu, 0.0, kind);
        case PidKind::pid: return from_times(ku / 2.2, 2.2 * tu, tu / 6.3, kind);
    }
    return fail<Pid>();
}

auto design_pid(const TransferFunction& plant, double crossover, double phase_margin_deg,
                PidKind kind) -> Result<Pid> {
    if (!positive(crossover) || !(phase_margin_deg > 0.0) || !(phase_margin_deg < 180.0) ||
        plant.dt != 0.0) {
        return fail<Pid>();
    }
    const auto g = lti::evaluate(plant, {0.0, crossover});
    if (!g || !positive(std::abs(*g))) {
        return fail<Pid>();
    }
    const double theta = std::remainder(phase_margin_deg * pi / 180.0 - pi - std::arg(*g), 2.0 * pi);
    const double kp = std::cos(theta) / std::abs(*g);
    switch (kind) {
        case PidKind::p:
            if (std::abs(theta) > 1e-9) {
                return fail<Pid>();
            }
            return Pid{.kp = 1.0 / std::abs(*g)};
        case PidKind::pi:
            if (!(theta <= 0.0 && theta > -pi / 2.0)) {
                return fail<Pid>();
            }
            return Pid{.kp = kp, .ki = -crossover * std::sin(theta) / std::abs(*g)};
        case PidKind::pid: {
            if (!(std::abs(theta) < pi / 2.0)) {
                return fail<Pid>();
            }
            const double t = std::tan(theta);
            const double td = (t + std::hypot(1.0, t)) / (2.0 * crossover);
            return Pid{.kp = kp, .ki = kp / (4.0 * td), .kd = kp * td};
        }
    }
    return fail<Pid>();
}

auto lead_lag(double phase_deg, double frequency, double magnitude) -> Result<TransferFunction> {
    if (!(std::abs(phase_deg) < 90.0) || !positive(frequency) || !positive(magnitude)) {
        return fail<TransferFunction>();
    }
    const double s = std::sin(phase_deg * pi / 180.0);
    const double alpha = (1.0 + s) / (1.0 - s);
    const double zero = frequency / std::sqrt(alpha);
    const double pole = frequency * std::sqrt(alpha);
    const double gain = magnitude / std::sqrt(alpha);
    return lti::make_transfer({gain, gain / zero}, {1.0, 1.0 / pole});
}

auto smith_predictor(const TransferFunction& plant, const TransferFunction& c, std::size_t order)
    -> Result<SmithPredictor> {
    if (plant.dt != 0.0 || c.dt != 0.0 || c.delay != 0.0) {
        return fail<SmithPredictor>();
    }
    auto model = plant;
    model.delay = 0.0;
    const auto lag = lti::pade(plant.delay, order);
    const auto g = lti::to_state_space(model);
    const auto k = lti::to_state_space(c);
    if (!lag || !g || !k) {
        return fail<SmithPredictor>(!lag ? lag.error() : !g ? g.error() : k.error());
    }
    const auto p = lti::to_state_space(*lag);
    if (!p) {
        return fail<SmithPredictor>(p.error());
    }
    auto late = lti::series(*g, *p);
    if (!late) {
        return fail<SmithPredictor>(late.error());
    }
    late->c = scaled(late->c, -1.0);
    late->d = scaled(late->d, -1.0);
    const auto inner = lti::parallel(*g, *late);
    if (!inner) {
        return fail<SmithPredictor>(inner.error());
    }
    auto controller = lti::feedback(*k, *inner);
    const auto loop = lti::series(c, model);
    const auto unit = lti::make_transfer({1.0}, {1.0});
    if (!controller || !loop || !unit) {
        return fail<SmithPredictor>(!controller ? controller.error()
                                    : !loop     ? loop.error()
                                                : unit.error());
    }
    auto nominal = lti::feedback(*loop, *unit);
    if (!nominal) {
        return fail<SmithPredictor>(nominal.error());
    }
    nominal->delay = plant.delay;
    return SmithPredictor{.controller = std::move(*controller), .nominal = std::move(*nominal)};
}

// --- Describing functions ------------------------------------------------------------

auto describing_function(const std::function<double(double)>& f, double amplitude)
    -> Result<Complex> {
    if (!f || !positive(amplitude)) {
        return fail<Complex>();
    }
    bool finite = true;
    const auto at = [&](double theta) {
        const double v = f(amplitude * std::sin(theta));
        finite = finite && std::isfinite(v);
        return Complex{v * std::sin(theta), v * std::cos(theta)};
    };
    // Adaptive Simpson, so that jumps and corners are found.
    int budget = 200000;
    const auto refine = [&](this const auto& self, double a, double b, Complex fa, Complex fm,
                            Complex fb, int depth) -> Complex {
        const double m = 0.5 * (a + b);
        const Complex left = at(0.5 * (a + m));
        const Complex right = at(0.5 * (m + b));
        const Complex whole = (b - a) / 6.0 * (fa + 4.0 * fm + fb);
        const Complex halves = (b - a) / 12.0 * (fa + 4.0 * left + 2.0 * fm + 4.0 * right + fb);
        --budget;
        if (depth >= 40 || budget <= 0 || !finite ||
            std::abs(halves - whole) <= 1e-11 * (b - a) * (1.0 + std::abs(halves) / (b - a))) {
            return halves + (halves - whole) / 15.0;
        }
        return self(a, m, fa, left, fm, depth + 1) + self(m, b, fm, right, fb, depth + 1);
    };
    Complex sum{};
    constexpr int panels = 32;
    for (int k = 0; k < panels; ++k) {
        const double a = 2.0 * pi * k / panels;
        const double b = 2.0 * pi * (k + 1) / panels;
        sum += refine(a, b, at(a), at(0.5 * (a + b)), at(b), 0);
    }
    if (!finite) {
        return fail<Complex>(MathError::undefined_value);
    }
    if (budget <= 0) {
        return fail<Complex>(MathError::not_converged);
    }
    return sum / (pi * amplitude);
}

auto df_saturation(double slope, double limit, double amplitude) -> Result<double> {
    if (!std::isfinite(slope) || !positive(limit) || !positive(amplitude)) {
        return fail<double>();
    }
    if (amplitude <= limit) {
        return slope;
    }
    const double r = limit / amplitude;
    return 2.0 * slope / pi * (std::asin(r) + r * std::sqrt(1.0 - r * r));
}

auto df_dead_zone(double slope, double width, double amplitude) -> Result<double> {
    const auto s = df_saturation(slope, width, amplitude);
    if (!s) {
        return s;
    }
    return slope - *s;
}

auto df_relay(double height, double amplitude) -> Result<double> {
    if (!std::isfinite(height) || !positive(amplitude)) {
        return fail<double>();
    }
    return 4.0 * height / (pi * amplitude);
}

auto df_hysteresis_relay(double height, double width, double amplitude) -> Result<Complex> {
    if (!std::isfinite(height) || !(width >= 0.0) || !positive(amplitude) || !(amplitude >= width)) {
        return fail<Complex>();
    }
    const double r = width / amplitude;
    return 4.0 * height / (pi * amplitude) * Complex{std::sqrt(1.0 - r * r), -r};
}

auto limit_cycles(const TransferFunction& g, const std::function<Result<double>(double)>& n,
                  double low, double high) -> Result<std::vector<LimitCycle>> {
    if (!n || !positive(low) || !positive(high) || !(high > low)) {
        return fail<std::vector<LimitCycle>>();
    }
    const auto m = lti::margins(g);
    if (!m) {
        return fail<std::vector<LimitCycle>>(m.error());
    }
    std::vector<LimitCycle> out;
    for (const auto& crossing : m->phase_crossovers) {
        if (!std::isfinite(crossing.omega)) {
            continue;
        }
        // g = -1 / k there, so a cycle needs n(a) = k.
        const double k = crossing.gain_factor;
        constexpr int samples = 400;
        double before_a = low;
        auto before = n(low);
        if (!before) {
            return fail<std::vector<LimitCycle>>(before.error());
        }
        double before_v = *before - k;
        for (int i = 1; i <= samples; ++i) {
            const double a = low * std::pow(high / low, static_cast<double>(i) / samples);
            const auto value = n(a);
            if (!value) {
                return fail<std::vector<LimitCycle>>(value.error());
            }
            const double v = *value - k;
            if ((before_v < 0.0 && v >= 0.0) || (before_v > 0.0 && v <= 0.0)) {
                double lo = before_a;
                double hi = a;
                for (int it = 0; it < 100; ++it) {
                    const double mid = 0.5 * (lo + hi);
                    const auto w = n(mid);
                    if (!w) {
                        return fail<std::vector<LimitCycle>>(w.error());
                    }
                    if ((*w - k < 0.0) == (before_v < 0.0)) {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                out.push_back({.amplitude = hi, .frequency = crossing.omega});
            }
            before_a = a;
            before_v = v;
        }
    }
    return out;
}

// --- Absolute stability ----------------------------------------------------------------

namespace {

using Exact = std::vector<BigRational>;

// The double as the rational it is.
auto lift(double v) -> std::optional<BigRational> {
    const auto half = BigRational::from_int(2).reciprocal();
    if (!std::isfinite(v) || !half) {
        return std::nullopt;
    }
    int exponent = 0;
    const double fraction = std::frexp(v, &exponent);
    auto out = BigRational::from_int(static_cast<std::int64_t>(std::ldexp(fraction, 53)));
    const auto step = exponent > 53 ? BigRational::from_int(2) : *half;
    for (int k = 0; k < std::abs(exponent - 53); ++k) {
        out = out.multiply(step);
    }
    return out;
}

auto exact(const std::vector<double>& p) -> std::optional<Exact> {
    Exact out;
    for (const double v : p) {
        const auto q = lift(v);
        if (!q) {
            return std::nullopt;
        }
        out.push_back(*q);
    }
    return out;
}

// Re(u(iw) conj(v(iw))) as a polynomial in x = w^2.
auto real_part(const Exact& u, const Exact& v) -> Exact {
    Exact out(std::max(u.size(), v.size()), BigRational::from_int(0));
    for (std::size_t j = 0; j < u.size(); ++j) {
        for (std::size_t k = j % 2; k < v.size(); k += 2) {
            // i^j (-i)^k = i^(j - k), real since j and k have the same parity.
            const auto half = static_cast<std::ptrdiff_t>(j) - static_cast<std::ptrdiff_t>(k);
            const bool negative = half / 2 % 2 != 0;
            const auto term = u[j].multiply(v[k]);
            auto& into = out.at((j + k) / 2);
            into = negative ? into.subtract(term) : into.add(term);
        }
    }
    return out;
}

// e(x) > 0 for every x >= 0, and of degree n (positive at infinity against |d|^2).
auto positive_on_half_line(const Exact& e, std::size_t n) -> bool {
    const auto zero = BigRational::from_int(0);
    std::size_t degree = e.size();
    while (degree > 0 && e.at(degree - 1) == zero) {
        --degree;
    }
    if (degree == 0 || degree - 1 != n || e.front().sign() <= 0 || e.at(n).sign() <= 0) {
        return false;
    }
    // e(x) = 0 with x >= 0 is a root of e(-s^2) on the imaginary axis.
    Exact s(2 * n + 1, zero);
    for (std::size_t k = 0; k <= n; ++k) {
        s.at(2 * k) = k % 2 == 0 ? e[k] : e[k].negate();
    }
    const auto where = lti::root_distribution(BigRationalPoly::from_coeffs(std::move(s)));
    return where && where->marginal == 0;
}

auto hurwitz(const Exact& p) -> bool {
    const auto where = lti::root_distribution(BigRationalPoly::from_coeffs(p));
    return where && where->marginal == 0 && where->unstable == 0;
}

auto combine(const Exact& a, const Exact& b, const BigRational& f) -> Exact {
    Exact out = a;
    out.resize(std::max(a.size(), b.size()), BigRational::from_int(0));
    for (std::size_t k = 0; k < b.size(); ++k) {
        out[k] = out[k].add(b[k].multiply(f));
    }
    return out;
}

auto proper(const TransferFunction& g) -> bool {
    return g.dt == 0.0 && g.delay == 0.0 && !g.den.empty() && g.den.back() != 0.0 &&
           g.num.size() <= g.den.size() && g.den.size() <= 30;
}

}  // namespace

auto circle_criterion(const TransferFunction& g, double low, double high) -> Result<bool> {
    const auto num = exact(g.num);
    const auto den = exact(g.den);
    const auto l = lift(low);
    const auto h = lift(high);
    if (!proper(g) || !num || !den || !l || !h || !(low >= 0.0) || !(high > low)) {
        return fail<bool>();
    }
    // (1 + high g) / (1 + low g) is strictly positive real.
    const auto top = combine(*den, *num, *h);
    const auto bottom = combine(*den, *num, *l);
    return hurwitz(bottom) && positive_on_half_line(real_part(top, bottom), g.den.size() - 1);
}

auto popov_criterion(const TransferFunction& g, double high) -> Result<Popov> {
    const auto num = exact(g.num);
    const auto den = exact(g.den);
    const auto h = lift(high);
    if (!proper(g) || !num || !den || !h || !positive(high) || g.num.size() >= g.den.size() ||
        !hurwitz(*den)) {
        return fail<Popov>();
    }
    const std::size_t n = g.den.size() - 1;
    std::vector<double> multipliers{0.0};
    for (int k = -16; k <= 16; ++k) {
        multipliers.push_back(std::pow(10.0, k / 4.0));
    }
    for (const double q : multipliers) {
        const auto exact_q = lift(q);
        if (!exact_q) {
            continue;
        }
        Exact shifted(num->size() + 1, BigRational::from_int(0));
        for (std::size_t k = 0; k < num->size(); ++k) {
            shifted.at(k + 1) = (*num)[k];
        }
        // Re((1 + i w q) high n conj(d)) + |d|^2
        const auto top = combine(*num, shifted, *exact_q);
        const auto e = real_part(combine(*den, top, *h), *den);
        if (positive_on_half_line(e, n)) {
            return Popov{.satisfied = true, .multiplier = q};
        }
    }
    return Popov{};
}

// --- Structured singular value ---------------------------------------------------------

namespace {

using Square = std::vector<std::vector<Complex>>;

auto embed(const Square& m) -> RealMatrix {
    const std::size_t n = m.size();
    auto out = lti::zeros(2 * n, 2 * n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            out(i, j) = m[i][j].real();
            out(i + n, j + n) = m[i][j].real();
            out(i + n, j) = m[i][j].imag();
            out(i, j + n) = -m[i][j].imag();
        }
    }
    return out;
}

auto largest(const Square& m) -> double {
    const auto d = lti::thin_svd(embed(m));
    return d && !d->s.empty() ? d->s.front() : std::numeric_limits<double>::infinity();
}

auto apply(const Square& m, const std::vector<Complex>& v, bool hermitian) -> std::vector<Complex> {
    std::vector<Complex> out(m.size());
    for (std::size_t i = 0; i < m.size(); ++i) {
        for (std::size_t j = 0; j < m.size(); ++j) {
            out[i] += (hermitian ? std::conj(m[j][i]) : m[i][j]) * v[j];
        }
    }
    return out;
}

auto size_of(std::span<const Complex> v) -> double {
    double sum = 0.0;
    for (const Complex& z : v) {
        sum = std::hypot(sum, std::abs(z));
    }
    return sum;
}

// v with each block given the size of the same block of `like`.
auto resized(std::vector<Complex> v, const std::vector<Complex>& like,
             std::span<const std::size_t> blocks) -> std::vector<Complex> {
    std::size_t at = 0;
    for (const std::size_t k : blocks) {
        const auto part = std::span(v).subspan(at, k);
        const double have = size_of(part);
        const double want = size_of(std::span(like).subspan(at, k));
        for (auto& z : part) {
            z *= have > 0.0 ? want / have : 0.0;
        }
        at += k;
    }
    return v;
}

auto normalize(std::vector<Complex>& v) -> bool {
    const double l = size_of(v);
    if (!(l > 1e-300)) {
        return false;
    }
    for (auto& z : v) {
        z /= l;
    }
    return true;
}

// The spectral radius of m delta, delta the blocks b_i a_i^H / (|a_i| |b_i|) of norm 1.
auto radius_with(const Square& m, const std::vector<Complex>& a, const std::vector<Complex>& b,
                 std::span<const std::size_t> blocks) -> double {
    const std::size_t n = m.size();
    Square delta(n, std::vector<Complex>(n));
    std::size_t at = 0;
    for (const std::size_t k : blocks) {
        const double la = size_of(std::span(a).subspan(at, k));
        const double lb = size_of(std::span(b).subspan(at, k));
        for (std::size_t i = 0; i < k && la > 0.0 && lb > 0.0; ++i) {
            for (std::size_t j = 0; j < k; ++j) {
                delta.at(at + i).at(at + j) = b.at(at + i) * std::conj(a.at(at + j)) / (la * lb);
            }
        }
        at += k;
    }
    Square product(n, std::vector<Complex>(n));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t k = 0; k < n; ++k) {
                product[i][j] += m[i][k] * delta[k][j];
            }
        }
    }
    const auto e = lti::eigenvalues(embed(product));
    double out = 0.0;
    if (e) {
        for (const Complex& z : *e) {
            out = std::max(out, std::abs(z));
        }
    }
    return out;
}

}  // namespace

auto mu_bounds(const std::vector<std::vector<Complex>>& m, std::span<const std::size_t> blocks)
    -> Result<MuBounds> {
    const std::size_t n = m.size();
    std::size_t total = 0;
    for (const std::size_t k : blocks) {
        if (k == 0 || k > n) {
            return fail<MuBounds>();
        }
        total += k;
    }
    const bool shaped = std::ranges::all_of(m, [n](const auto& row) {
        return row.size() == n && std::ranges::all_of(row, [](Complex z) {
                   return std::isfinite(z.real()) && std::isfinite(z.imag());
               });
    });
    if (n == 0 || n > 20 || total != n || !shaped) {
        return fail<MuBounds>(n > 20 ? MathError::not_implemented : MathError::domain_error);
    }
    // Upper bound: the smallest norm of d m d^-1, one scale per block, by golden section.
    std::vector<double> scale(blocks.size(), 0.0);  // logarithms
    const auto value = [&] {
        std::vector<double> d;
        auto s = scale.begin();
        for (const std::size_t k : blocks) {
            d.insert(d.end(), k, std::exp(*s++));
        }
        auto scaled_m = m;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                scaled_m[i][j] *= d[i] / d[j];
            }
        }
        return largest(scaled_m);
    };
    double upper = value();
    constexpr double golden = 0.6180339887498949;
    for (int sweep = 0; sweep < 12 && blocks.size() > 1; ++sweep) {
        const double before = upper;
        for (std::size_t i = 0; i + 1 < scale.size(); ++i) {
            const double start = scale[i];
            const auto at = [&](double x) {
                scale[i] = x;
                return value();
            };
            double a = start - 8.0;
            double b = start + 8.0;
            double c = b - golden * (b - a);
            double d = a + golden * (b - a);
            double fc = at(c);
            double fd = at(d);
            for (int it = 0; it < 40; ++it) {
                if (fc < fd) {
                    b = d;
                    d = c;
                    fd = fc;
                    c = b - golden * (b - a);
                    fc = at(c);
                } else {
                    a = c;
                    c = d;
                    fc = fd;
                    d = a + golden * (b - a);
                    fd = at(d);
                }
            }
            const double best = std::min(fc, fd);
            if (best < upper) {
                upper = best;
                scale[i] = fc < fd ? c : d;
            } else {
                scale[i] = start;
            }
        }
        if (!(upper < before * (1.0 - 1e-10))) {
            break;
        }
    }
    // Lower bound: every perturbation tried gives a true bound. First the one built from the
    // top singular vectors of the scaled matrix, then a power iteration.
    double lower = 0.0;
    {
        std::vector<double> d;
        auto s = scale.begin();
        for (const std::size_t k : blocks) {
            d.insert(d.end(), k, std::exp(*s++));
        }
        auto scaled_m = m;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                scaled_m[i][j] *= d[i] / d[j];
            }
        }
        if (const auto top = lti::thin_svd(embed(scaled_m))) {
            std::vector<Complex> left(n);
            std::vector<Complex> right(n);
            for (std::size_t i = 0; i < n; ++i) {
                left[i] = {top->u.at(i, 0), top->u.at(n + i, 0)};
                right[i] = {top->v.at(i, 0), top->v.at(n + i, 0)};
            }
            lower = radius_with(m, left, right, blocks);
        }
    }
    for (std::size_t start = 0; start < std::min<std::size_t>(n + 1, 4); ++start) {
        std::vector<Complex> b(n, 1.0);
        if (start > 0) {
            std::ranges::fill(b, Complex{0.1, 0.0});
            b.at(start - 1) = 1.0;
        }
        normalize(b);
        auto w = b;
        for (int it = 0; it < 60; ++it) {
            auto a = apply(m, b, false);
            if (!normalize(a)) {
                break;
            }
            const auto z = resized(a, w, blocks);
            auto next_w = apply(m, z, true);
            if (!normalize(next_w)) {
                break;
            }
            w = std::move(next_w);
            b = resized(w, a, blocks);
            if (!normalize(b)) {
                break;
            }
            if (it % 10 == 9) {
                lower = std::max(lower, radius_with(m, apply(m, b, false), b, blocks));
                lower = std::max(lower, radius_with(m, a, b, blocks));
            }
        }
        lower = std::max(lower, radius_with(m, std::vector<Complex>(b), b, blocks));
    }
    return MuBounds{.lower = std::min(lower, upper), .upper = upper};
}

// --- Gain scheduling ---------------------------------------------------------------------

auto schedule_lqr(const std::function<Result<StateSpace>(double)>& plant,
                  std::span<const double> points, const RealMatrix& q, const RealMatrix& r)
    -> Result<GainSchedule> {
    if (!plant || points.empty() ||
        !std::ranges::all_of(points, [](double v) { return std::isfinite(v); }) ||
        std::ranges::adjacent_find(points, std::greater_equal<>{}) != points.end()) {
        return fail<GainSchedule>();
    }
    GainSchedule out;
    for (const double point : points) {
        const auto s = plant(point);
        if (!s) {
            return fail<GainSchedule>(s.error());
        }
        const auto design = lqr(*s, q, r);
        if (!design) {
            return fail<GainSchedule>(design.error());
        }
        out.points.push_back(point);
        out.gains.push_back(design->gain);
    }
    return out;
}

auto scheduled_gain(const GainSchedule& schedule, double at) -> Result<RealMatrix> {
    const auto& p = schedule.points;
    if (p.empty() || p.size() != schedule.gains.size() || !std::isfinite(at) ||
        std::ranges::adjacent_find(p, std::greater_equal<>{}) != p.end()) {
        return fail<RealMatrix>();
    }
    if (at <= p.front()) {
        return schedule.gains.front();
    }
    if (at >= p.back()) {
        return schedule.gains.back();
    }
    const auto k = static_cast<std::size_t>(std::ranges::upper_bound(p, at) - p.begin());
    const auto& low = schedule.gains.at(k - 1);
    const auto& high = schedule.gains.at(k);
    if (low.rows() != high.rows() || low.cols() != high.cols()) {
        return fail<RealMatrix>();
    }
    const double t = (at - p.at(k - 1)) / (p.at(k) - p.at(k - 1));
    return ms(scaled(low, 1.0 - t), high, t);
}

}  // namespace nimblecas::design
