// Frequency responses, Nyquist contour, margins and root locus for nimblecas.linear_systems.
// @author Olumuyiwa Oluwasanmi

module nimblecas.linear_systems;

import std;
import nimblecas.core;

namespace nimblecas::lti {

namespace {

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> {
    return make_error<T>(e);
}

constexpr double kPi = std::numbers::pi;
constexpr double kEps = std::numeric_limits<double>::epsilon();

// num(s) / den(s); nothing at a pole.
auto ratio(const TransferFunction& g, Complex s) -> std::optional<Complex> {
    Complex num{};
    Complex den{};
    double size = 0.0;
    for (std::size_t k = g.num.size(); k-- > 0;) {
        num = num * s + g.num[k];
    }
    for (std::size_t k = g.den.size(); k-- > 0;) {
        den = den * s + g.den[k];
        size = size * std::abs(s) + std::abs(g.den[k]);
    }
    if (!(std::abs(den) > 4.0 * kEps * size)) {
        return std::nullopt;
    }
    const Complex v = num / den;
    if (!std::isfinite(v.real()) || !std::isfinite(v.imag())) {
        return std::nullopt;
    }
    return v;
}

// The loop gain on the frequency axis: s = i w, or z = exp(i w dt), delay included.
auto on_axis(const TransferFunction& g, double w) -> std::optional<Complex> {
    const Complex s = g.dt == 0.0 ? Complex{0.0, w} : std::polar(1.0, w * g.dt);
    auto v = ratio(g, s);
    if (v && g.delay != 0.0) {
        *v *= std::polar(1.0, -w * g.delay);
    }
    return v;
}

struct Features {
    std::vector<Complex> poles;
    std::vector<Complex> zeros;
};

auto features(const TransferFunction& g) -> Result<Features> {
    const auto p = detail::roots(g.den);
    if (!p) {
        return fail<Features>(p.error());
    }
    Features out{.poles = *p, .zeros = {}};
    if (std::ranges::any_of(g.num, [](double v) { return v != 0.0; })) {
        const auto z = detail::roots(g.num);
        if (!z) {
            return fail<Features>(z.error());
        }
        out.zeros = *z;
    }
    return out;
}

// Positive frequencies (or angles) at which to look: a logarithmic sweep, and clusters about each
// pole and zero as wide as it is damped.
auto sweep(const Features& f, double dt, double low, double high) -> std::vector<double> {
    std::vector<double> w;
    const int count = 3000;
    for (int i = 0; i <= count; ++i) {
        w.push_back(low * std::pow(high / low, static_cast<double>(i) / count));
    }
    for (const auto& list : {std::cref(f.poles), std::cref(f.zeros)}) {
        for (const Complex& r : list.get()) {
            const Complex s = dt == 0.0 ? r
                              : std::abs(r) > 0.0 ? std::log(r) / dt
                                                  : Complex{};
            const double centre = std::abs(s.imag());
            const double width = std::max(std::abs(s.real()), 1e-6 * (1.0 + centre));
            for (const double k : {-30.0, -10.0, -3.0, -1.0, -0.3, -0.1, 0.0, 0.1, 0.3, 1.0, 3.0,
                                   10.0, 30.0}) {
                w.push_back(centre + k * width);
            }
            w.push_back(std::abs(s));
        }
    }
    std::erase_if(w, [&](double v) { return !(v >= low && v <= high); });
    w.push_back(low);
    w.push_back(high);
    std::ranges::sort(w);
    const auto tail = std::ranges::unique(w);
    w.erase(tail.begin(), tail.end());
    return w;
}

auto cauchy_bound(const Poly& p) -> double {
    double largest = 0.0;
    for (const double v : p) {
        largest = std::max(largest, std::abs(v / p.back()));
    }
    return 1.0 + largest;
}

struct Winding {
    const TransferFunction& g;
    NyquistData& out;
    double total = 0.0;
    bool failed = false;
    std::size_t budget = 2'000'000;

    auto value(Complex s) -> std::optional<Complex> {
        auto v = ratio(g, s);
        if (v && g.delay != 0.0) {
            *v *= std::exp(-s * g.delay);
        }
        if (!v || !(std::abs(1.0 + *v) > 1e-8 * (1.0 + std::abs(*v)))) {
            return std::nullopt;
        }
        return v;
    }

    // Adds the change of arg(1 + g) along path(t), a <= t <= b, halving until it turns slowly.
    template <class Path>
    auto walk(const Path& path, double a, Complex fa, double b, Complex fb, int depth) -> void {
        if (failed || budget == 0) {
            failed = true;
            return;
        }
        --budget;
        const double m = 0.5 * (a + b);
        const auto fm = value(path(m));
        if (!fm) {
            failed = true;
            return;
        }
        const double one = std::arg((1.0 + *fm) / (1.0 + fa));
        const double two = std::arg((1.0 + fb) / (1.0 + *fm));
        if (std::abs(one) < 0.15 && std::abs(two) < 0.15) {
            total += one + two;
            out.contour.push_back(path(b));
            out.values.push_back(fb);
            return;
        }
        if (depth > 60 || !(m > a && m < b)) {
            failed = true;
            return;
        }
        walk(path, a, fa, m, *fm, depth + 1);
        walk(path, m, *fm, b, fb, depth + 1);
    }

    template <class Path>
    auto along(const Path& path, std::span<const double> stops) -> void {
        std::optional<Complex> before;
        double a = 0.0;
        for (const double t : stops) {
            const auto here = value(path(t));
            if (!here) {
                failed = true;
                return;
            }
            if (before) {
                walk(path, a, *before, t, *here, 0);
            } else {
                out.contour.push_back(path(t));
                out.values.push_back(*here);
            }
            before = here;
            a = t;
        }
    }
};

// Discrete delays as poles at 0.
auto without_discrete_delay(TransferFunction g) -> Result<TransferFunction> {
    if (g.dt > 0.0 && g.delay > 0.0) {
        const double steps = std::round(g.delay / g.dt);
        if (std::abs(steps * g.dt - g.delay) > 1e-9 * g.dt || steps > 1000.0) {
            return fail<TransferFunction>();
        }
        g.den.insert(g.den.begin(), static_cast<std::size_t>(steps), 0.0);
        g.delay = 0.0;
    }
    return g;
}

}  // namespace

auto evaluate(const TransferFunction& given, Complex s) -> Result<Complex> {
    const auto g = make_transfer(given.num, given.den, given.dt, given.delay);
    if (!g || !std::isfinite(s.real()) || !std::isfinite(s.imag())) {
        return fail<Complex>();
    }
    auto v = ratio(*g, s);
    if (!v) {
        return fail<Complex>(MathError::undefined_value);
    }
    if (g->delay != 0.0) {
        if (g->dt == 0.0) {
            *v *= std::exp(-s * g->delay);
        } else {
            const double steps = std::round(g->delay / g->dt);
            if (std::abs(steps * g->dt - g->delay) > 1e-9 * g->dt) {
                return fail<Complex>();
            }
            *v /= std::pow(s, static_cast<int>(std::min(steps, 1e6)));
        }
    }
    if (!std::isfinite(v->real()) || !std::isfinite(v->imag())) {
        return fail<Complex>(MathError::undefined_value);
    }
    return *v;
}

auto frequency_response(const StateSpace& s, double omega) -> Result<std::vector<Complex>> {
    if (!validate(s) || !std::isfinite(omega)) {
        return fail<std::vector<Complex>>();
    }
    const Complex z = s.dt == 0.0 ? Complex{0.0, omega} : std::polar(1.0, omega * s.dt);
    const std::size_t n = s.a.rows();
    const std::size_t m = s.b.cols();
    detail::ComplexRows left(n, std::vector<Complex>(n));
    detail::ComplexRows right(n, std::vector<Complex>(m));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            left.at(i).at(j) = (i == j ? z : Complex{}) - s.a.at(i, j);
        }
        for (std::size_t j = 0; j < m; ++j) {
            right.at(i).at(j) = s.b.at(i, j);
        }
    }
    const auto x = detail::solve_complex(std::move(left), std::move(right));
    if (!x) {
        return fail<std::vector<Complex>>(MathError::undefined_value);
    }
    std::vector<Complex> out;
    for (std::size_t i = 0; i < s.c.rows(); ++i) {
        for (std::size_t j = 0; j < m; ++j) {
            Complex v = s.d.at(i, j);
            for (std::size_t k = 0; k < n; ++k) {
                v += s.c.at(i, k) * x->at(k).at(j);
            }
            const double delay = (s.input_delay.empty() ? 0.0 : s.input_delay[j]) +
                                 (s.output_delay.empty() ? 0.0 : s.output_delay[i]);
            v *= std::polar(1.0, -omega * delay);
            if (!std::isfinite(v.real()) || !std::isfinite(v.imag())) {
                return fail<std::vector<Complex>>(MathError::undefined_value);
            }
            out.push_back(v);
        }
    }
    return out;
}

auto bode(const TransferFunction& given, std::span<const double> omegas)
    -> Result<std::vector<BodePoint>> {
    using Points = std::vector<BodePoint>;
    const auto g = make_transfer(given.num, given.den, given.dt, given.delay);
    if (!g || !std::ranges::all_of(omegas, [](double w) { return std::isfinite(w) && w >= 0.0; }) ||
        !std::ranges::is_sorted(omegas)) {
        return fail<Points>();
    }
    auto rational = *g;
    rational.delay = 0.0;
    const auto f = features(rational);
    if (!f) {
        return fail<Points>(f.error());
    }
    Points out;
    double shift = 0.0;
    for (const double w : omegas) {
        const auto v = on_axis(rational, w);
        if (!v || *v == Complex{}) {
            return fail<Points>(MathError::undefined_value);
        }
        // The argument as a sum over the factors, each continuous in w, picks the branch; the value
        // itself gives the digits.
        const double theta = w * g->dt;
        const auto factor = [&](Complex r) {
            if (g->dt == 0.0) {
                const double a = std::atan2(w - r.imag(), std::abs(r.real()));
                return r.real() > 0.0 ? kPi - a : a;
            }
            const Complex z = std::polar(1.0, theta);
            return std::abs(r) > 1.0 ? std::arg(-r) + std::arg(1.0 - z / r)
                                     : theta + std::arg(1.0 - r / z);
        };
        double sum = g->num.back() / g->den.back() < 0.0 ? kPi : 0.0;
        for (const Complex& r : f->zeros) {
            sum += factor(r);
        }
        for (const Complex& r : f->poles) {
            sum -= factor(r);
        }
        const double principal = std::arg(*v);
        const double phase = principal + 2.0 * kPi * std::round((sum - principal) / (2.0 * kPi));
        if (out.empty()) {
            shift = phase - principal;
        }
        const double size = std::abs(*v);
        out.push_back({.omega = w,
                       .magnitude = size,
                       .magnitude_db = 20.0 * std::log10(size),
                       .phase_deg = (phase - shift - w * g->delay) * 180.0 / kPi});
    }
    return out;
}

auto nichols(const TransferFunction& g, std::span<const double> omegas)
    -> Result<std::vector<NicholsPoint>> {
    const auto points = bode(g, omegas);
    if (!points) {
        return fail<std::vector<NicholsPoint>>(points.error());
    }
    std::vector<NicholsPoint> out;
    for (const auto& p : *points) {
        out.push_back({.omega = p.omega, .phase_deg = p.phase_deg, .magnitude_db = p.magnitude_db});
    }
    return out;
}

auto nyquist(const TransferFunction& given) -> Result<NyquistData> {
    const auto checked = make_transfer(given.num, given.den, given.dt, given.delay);
    if (!checked || checked->num.size() > checked->den.size()) {
        return fail<NyquistData>();
    }
    const auto plain = without_discrete_delay(*checked);
    if (!plain) {
        return fail<NyquistData>(plain.error());
    }
    const auto& g = *plain;
    const bool discrete = g.dt > 0.0;
    const bool proper_only = g.num.size() == g.den.size();
    const double direct = proper_only ? g.num.back() / g.den.back() : 0.0;
    if ((g.delay > 0.0 && std::abs(direct) >= 1.0) || std::abs(1.0 + direct) < 1e-9) {
        return fail<NyquistData>();
    }
    const auto f = features(g);
    if (!f) {
        return fail<NyquistData>(f.error());
    }
    NyquistData out;
    std::vector<double> axis;  // frequencies, or angles in [-pi, pi], of the poles on the path
    for (const Complex& p : f->poles) {
        const double band = 1e-6 * (1.0 + std::abs(p));
        const double outside = discrete ? std::abs(p) - 1.0 : p.real();
        if (std::abs(outside) <= band) {
            axis.push_back(discrete ? std::arg(p) : p.imag());
        } else if (outside > 0.0) {
            ++out.open_loop_unstable;
        }
    }
    std::ranges::sort(axis);
    const auto tail = std::ranges::unique(axis, [](double a, double b) {
        return std::abs(a - b) <= 1e-5 * (1.0 + std::abs(a));
    });
    axis.erase(tail.begin(), tail.end());

    double radius = kPi;
    std::vector<double> marks;
    if (discrete) {
        for (const double w : sweep(*f, g.dt, 1e-7 / g.dt, kPi / g.dt)) {
            marks.push_back(w * g.dt);
            marks.push_back(-w * g.dt);
        }
        for (int i = -400; i <= 400; ++i) {
            marks.push_back(kPi * i / 400.0);
        }
    } else {
        Poly closed = g.den;
        closed.resize(std::max(g.den.size(), g.num.size()), 0.0);
        for (std::size_t k = 0; k < g.num.size(); ++k) {
            closed[k] = std::abs(closed[k]) + std::abs(g.num[k]);
        }
        radius = 10.0 * std::max(cauchy_bound(closed), cauchy_bound(g.den));
        if (!(radius < 1e150)) {
            return fail<NyquistData>(MathError::overflow);
        }
        for (const double w : sweep(*f, 0.0, 1e-7, radius)) {
            marks.push_back(w);
            marks.push_back(-w);
        }
        if (g.delay > 0.0) {
            // The delay turns the curve; sample it while the loop gain can carry it round -1.
            const double step = kPi / (8.0 * g.delay);
            double reach = radius;
            for (double w = radius; w > 1e-7; w /= 1.05) {
                const auto v = ratio(g, {0.0, w});
                if (v && std::abs(*v) >= 0.5) {
                    break;
                }
                reach = w;
            }
            if (reach / step > 200000.0) {
                return fail<NyquistData>(MathError::not_implemented);
            }
            for (double w = step; w <= reach; w += step) {
                marks.push_back(w);
                marks.push_back(-w);
            }
        }
    }
    marks.push_back(0.0);
    marks.push_back(radius);
    marks.push_back(-radius);
    std::erase_if(marks, [&](double v) { return !(v >= -radius && v <= radius); });
    std::ranges::sort(marks);
    const auto same = std::ranges::unique(marks);
    marks.erase(same.begin(), same.end());

    Winding winding{.g = g, .out = out};
    const auto main_path = [discrete](double t) {
        return discrete ? std::polar(1.0, t) : Complex{0.0, t};
    };
    const auto width = [](double w) { return 1e-6 * (1.0 + std::abs(w)); };
    double from = -radius;
    const auto straight = [&](double to) {
        std::vector<double> stops{from};
        for (const double v : marks) {
            if (v > from && v < to) {
                stops.push_back(v);
            }
        }
        stops.push_back(to);
        winding.along(main_path, stops);
    };
    for (const double w : axis) {
        if (discrete && std::abs(std::abs(w) - kPi) < 1e-5) {
            continue;  // the pole at z = -1 sits where the path starts and ends
        }
        const double r = width(w);
        straight(w - r);
        const auto bump = [&](double phi) {
            return discrete ? std::polar(1.0, w) + std::polar(r, w + phi)
                            : Complex{0.0, w} + std::polar(r, phi);
        };
        std::vector<double> turn;
        for (int i = -8; i <= 8; ++i) {
            turn.push_back(0.5 * kPi * i / 8.0);
        }
        // The arc's ends replace the ends of the straight pieces, which they meet to O(r^2).
        winding.along(bump, turn);
        from = w + r;
    }
    const bool pole_at_minus_one =
        discrete && std::ranges::any_of(axis, [](double w) { return std::abs(std::abs(w) - kPi) < 1e-5; });
    if (pole_at_minus_one) {
        const double r = width(kPi);
        std::erase_if(marks, [&](double v) { return std::abs(v) > kPi - r; });
        if (from == -radius) {
            from = -kPi + r;
        }
        straight(kPi - r);
        const auto bump = [&](double phi) { return Complex{-1.0, 0.0} + std::polar(r, kPi + phi); };
        std::vector<double> turn;
        for (int i = -8; i <= 8; ++i) {
            turn.push_back(0.5 * kPi * i / 8.0);
        }
        winding.along(bump, turn);
    } else {
        straight(radius);
    }
    if (winding.failed) {
        return fail<NyquistData>();
    }
    if (!discrete && !out.values.empty()) {
        // The arc at infinity, on which 1 + g stays near 1 + D, takes the end back to the start.
        const Complex first = out.values.front();
        const Complex last = out.values.back();
        winding.total += std::arg((1.0 + first) / (1.0 + last));
    }
    const double turns = -winding.total / (2.0 * kPi);
    if (std::abs(turns - std::round(turns)) > 0.05) {
        return fail<NyquistData>(MathError::not_converged);
    }
    out.encirclements = static_cast<int>(std::lround(turns));
    out.closed_loop_unstable = out.encirclements + out.open_loop_unstable;
    if (out.closed_loop_unstable < 0) {
        return fail<NyquistData>(MathError::not_converged);
    }
    return out;
}

auto margins(const TransferFunction& given) -> Result<Margins> {
    const auto checked = make_transfer(given.num, given.den, given.dt, given.delay);
    if (!checked) {
        return fail<Margins>(checked.error());
    }
    const auto& g = *checked;
    const auto f = features(g);
    if (!f) {
        return fail<Margins>(f.error());
    }
    Margins out;
    const auto loop = nyquist(g);
    if (!loop && loop.error() != MathError::domain_error) {
        return fail<Margins>(loop.error());
    }
    out.closed_loop_stable = loop && loop->closed_loop_unstable == 0;

    const double top = g.dt > 0.0 ? kPi / g.dt : 1e6;
    auto w = sweep(*f, g.dt, g.dt > 0.0 ? 1e-6 / g.dt * 1e-1 : 1e-6, top);
    if (g.delay > 0.0 && g.dt == 0.0) {
        const double step = kPi / (8.0 * g.delay);
        double reach = 1e6;
        for (double x = 1e6; x > 1e-6; x /= 1.05) {
            const auto v = ratio(g, {0.0, x});
            if (v && std::abs(*v) >= 1e-3) {
                break;
            }
            reach = x;
        }
        if (reach / step > 500000.0) {
            return fail<Margins>(MathError::not_implemented);
        }
        for (double x = step; x <= reach; x += step) {
            w.push_back(x);
        }
        std::ranges::sort(w);
    }
    const auto phase_side = [&](Complex v) { return v.imag() >= 0.0; };
    const auto gain_side = [&](Complex v) { return std::abs(v) >= 1.0; };
    // The frequency at which `side` changes between a and b, by bisection.
    const auto locate = [&](const auto& side, double a, bool at_a, double b) -> std::optional<double> {
        for (int i = 0; i < 200; ++i) {
            const double m = 0.5 * (a + b);
            if (!(m > a && m < b)) {
                break;
            }
            const auto v = on_axis(g, m);
            if (!v) {
                return std::nullopt;
            }
            (side(*v) == at_a ? a : b) = m;
        }
        return 0.5 * (a + b);
    };
    const auto real_point = [&](double x) {
        const auto v = on_axis(g, x);
        if (v && v->real() < 0.0 && std::abs(v->imag()) <= 1e-6 * std::abs(*v)) {
            out.phase_crossovers.push_back({.omega = x, .gain_factor = 1.0 / std::abs(*v)});
        }
    };
    real_point(0.0);
    std::optional<std::pair<double, Complex>> before;
    for (const double x : w) {
        const auto v = on_axis(g, x);
        if (!v) {
            before.reset();
            continue;
        }
        if (before && (g.dt == 0.0 || x < top)) {
            const auto& [a, va] = *before;
            if (phase_side(va) != phase_side(*v)) {
                if (const auto at = locate(phase_side, a, phase_side(va), x)) {
                    real_point(*at);
                }
            }
            if (gain_side(va) != gain_side(*v)) {
                if (const auto at = locate(gain_side, a, gain_side(va), x)) {
                    const auto there = on_axis(g, *at);
                    if (there && std::abs(std::abs(*there) - 1.0) < 1e-6) {
                        const double margin = std::arg(-*there) * 180.0 / kPi;
                        out.gain_crossovers.push_back({.omega = *at, .phase_margin_deg = margin});
                    }
                }
            }
        }
        before = {{x, *v}};
    }
    if (g.dt > 0.0) {
        real_point(top);
    } else if (g.delay == 0.0 && g.num.size() == g.den.size() && g.num.back() / g.den.back() < 0.0) {
        // The direct term can put a pole on the boundary at infinite frequency.
        out.phase_crossovers.push_back({.omega = std::numeric_limits<double>::infinity(),
                                        .gain_factor = -g.den.back() / g.num.back()});
    }
    for (const auto& c : out.phase_crossovers) {
        const double k = c.gain_factor;
        if (k > 1.0 && (!out.gain_margin || k < *out.gain_margin)) {
            out.gain_margin = k;
        }
        if (k < 1.0 && (!out.lower_gain_margin || k > *out.lower_gain_margin)) {
            out.lower_gain_margin = k;
        }
    }
    for (const auto& c : out.gain_crossovers) {
        if (!out.phase_margin_deg || std::abs(c.phase_margin_deg) < std::abs(*out.phase_margin_deg)) {
            out.phase_margin_deg = c.phase_margin_deg;
        }
        if (out.closed_loop_stable && c.omega > 0.0) {
            double radians = c.phase_margin_deg * kPi / 180.0;
            radians += radians < 0.0 ? 2.0 * kPi : 0.0;
            const double delay = radians / c.omega;
            if (!out.delay_margin || delay < *out.delay_margin) {
                out.delay_margin = delay;
            }
        }
    }
    return out;
}

auto root_locus(const TransferFunction& given, std::span<const double> gains) -> Result<RootLocus> {
    const auto g = make_transfer(given.num, given.den, given.dt, given.delay);
    if (!g || g->delay != 0.0 || g->num.size() > g->den.size() || gains.empty() ||
        !std::ranges::is_sorted(gains) || !(gains.front() >= 0.0) || !std::isfinite(gains.back()) ||
        std::ranges::all_of(g->num, [](double v) { return v == 0.0; })) {
        return fail<RootLocus>();
    }
    const std::size_t n = g->den.size() - 1;
    const auto at = [&](double k) -> Result<std::vector<Complex>> {
        Poly p = g->den;
        for (std::size_t i = 0; i < g->num.size(); ++i) {
            p[i] += k * g->num[i];
        }
        // A biproper loop loses a root to infinity where the leading coefficient vanishes.
        if (std::abs(p.back()) <= 1e-9 * std::abs(g->den.back())) {
            return fail<std::vector<Complex>>();
        }
        return detail::roots(p);
    };
    const auto first = at(gains.front());
    if (!first) {
        return fail<RootLocus>(first.error());
    }
    RootLocus out;
    out.gains = {gains.front()};
    out.branches.assign(n, {});
    for (std::size_t b = 0; b < n; ++b) {
        out.branches[b].push_back((*first)[b]);
    }
    std::size_t budget = 4000;
    MathError error{};
    const auto extend = [&](this const auto& self, double k, int depth) -> bool {
        auto found = at(k);
        if (!found) {
            error = found.error();
            return false;
        }
        // Nearest pairs first.
        std::vector<std::tuple<double, std::size_t, std::size_t>> pairs;
        for (std::size_t b = 0; b < n; ++b) {
            for (std::size_t r = 0; r < n; ++r) {
                pairs.emplace_back(std::abs((*found)[r] - out.branches[b].back()), b, r);
            }
        }
        std::ranges::sort(pairs);
        std::vector<std::optional<Complex>> next(n);
        std::vector<bool> used(n, false);
        double moved = 0.0;
        for (const auto& [distance, b, r] : pairs) {
            if (!next[b] && !used[r]) {
                next[b] = (*found)[r];
                used[r] = true;
                moved = std::max(moved, distance);
            }
        }
        double apart = std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = i + 1; j < n; ++j) {
                apart = std::min(apart, std::abs((*found)[i] - (*found)[j]));
            }
        }
        const double from = out.gains.back();
        const double middle = 0.5 * (from + k);
        if (moved > 0.25 * apart && depth < 10 && budget > 0 && middle > from && middle < k) {
            --budget;
            return self(middle, depth + 1) && self(k, depth + 1);
        }
        out.gains.push_back(k);
        for (std::size_t b = 0; b < n; ++b) {
            out.branches[b].push_back(*next[b]);
        }
        return true;
    };
    for (const double k : gains.subspan(1)) {
        if (k > out.gains.back() && !extend(k, 0)) {
            return fail<RootLocus>(error);
        }
    }
    // Breakaway points: real roots of num den' - num' den with a positive gain -den / num.
    Poly wronskian(g->num.size() + g->den.size(), 0.0);
    for (std::size_t i = 0; i < g->num.size(); ++i) {
        for (std::size_t j = 1; j < g->den.size(); ++j) {
            wronskian.at(i + j - 1) += static_cast<double>(j) * g->num[i] * g->den[j];
        }
    }
    for (std::size_t i = 1; i < g->num.size(); ++i) {
        for (std::size_t j = 0; j < g->den.size(); ++j) {
            wronskian.at(i + j - 1) -= static_cast<double>(i) * g->num[i] * g->den[j];
        }
    }
    double largest = 0.0;
    for (const double v : wronskian) {
        largest = std::max(largest, std::abs(v));
    }
    for (double& v : wronskian) {
        if (std::abs(v) <= 1e-12 * largest) {
            v = 0.0;
        }
    }
    if (largest > 0.0) {
        const auto critical = detail::roots(wronskian);
        if (!critical) {
            return fail<RootLocus>(critical.error());
        }
        for (const Complex& c : *critical) {
            if (std::abs(c.imag()) > 1e-6 * (1.0 + std::abs(c))) {
                continue;
            }
            const Complex x{c.real(), 0.0};
            const auto v = ratio(*g, x);
            if (v && std::abs(*v) > 0.0 && -1.0 / v->real() > 0.0) {
                out.breakaway.push_back({.point = x, .gain = -1.0 / v->real()});
            }
        }
        std::ranges::sort(out.breakaway, {}, [](const BreakawayPoint& b) { return b.point.real(); });
    }
    const std::size_t m = g->num.size() - 1;
    if (n > m) {
        const std::size_t r = n - m;
        const double offset = g->num.back() / g->den.back() > 0.0 ? 180.0 : 0.0;
        for (std::size_t q = 0; q < r; ++q) {
            out.asymptote_angles_deg.push_back(
                std::fmod((offset + 360.0 * static_cast<double>(q)) / static_cast<double>(r), 360.0));
        }
        std::ranges::sort(out.asymptote_angles_deg);
        // The sums of the roots, from the two highest coefficients.
        const double pole_sum = n > 0 ? -g->den.at(n - 1) / g->den[n] : 0.0;
        const double zero_sum = m > 0 ? -g->num.at(m - 1) / g->num[m] : 0.0;
        out.asymptote_centroid = (pole_sum - zero_sum) / static_cast<double>(r);
    }
    return out;
}

}  // namespace nimblecas::lti
