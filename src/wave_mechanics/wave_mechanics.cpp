// The implementation of nimblecas.wave_mechanics.
// @author Olumuyiwa Oluwasanmi

module nimblecas.wave_mechanics;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.quadrature;

namespace nimblecas {

namespace {

using cd = std::complex<double>;
constexpr double pi = std::numbers::pi;
constexpr std::int64_t max_steps = std::int64_t{1} << 18;

template <class T>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
auto square(double x) -> double { return x * x; }
auto positive(double x) -> bool { return std::isfinite(x) && x > 0; }

// The equation y'' = -(weight E - bias) y on a step of length h where both are constant.
struct Step {
    double h = 0.0;
    double weight = 0.0;
    double bias = 0.0;
};
using Steps = std::vector<Step>;
using Coefficients = std::function<std::pair<double, double>(double)>;  // weight and bias at a point

auto edges(double a, double b, const std::vector<double>& breakpoints) -> std::vector<double> {
    std::vector<double> out{a, b};
    std::ranges::copy_if(breakpoints, std::back_inserter(out), [&](double x) { return x > a && x < b; });
    std::ranges::sort(out);
    const auto rest = std::ranges::unique(out);
    out.erase(rest.begin(), rest.end());
    return out;
}
auto discretize(const Coefficients& f, const std::vector<double>& points, std::int64_t n) -> Result<Steps> {
    Steps out;
    for (const auto& [low, high] : points | std::views::adjacent<2>) {
        const double h = (high - low) / static_cast<double>(n);
        for (std::int64_t i = 0; i < n; ++i) {
            const auto [weight, bias] = f(low + (static_cast<double>(i) + 0.5) * h);
            if (!std::isfinite(weight) || !std::isfinite(bias)) {
                return domain<Steps>();
            }
            out.push_back({.h = h, .weight = weight, .bias = bias});
        }
    }
    return out;
}

// cos(kh), sin(kh)/k and -k sin(kh) for q = k^2 > 0, or their hyperbolic forms divided by exp(|k|h).
struct Turn {
    double c = 0.0;
    double s = 0.0;
    double d = 0.0;
    double log_scale = 0.0;
};
auto turn(double q, double h) -> Turn {
    if (q > 0) {
        const double k = std::sqrt(q);
        const double s = std::sin(k * h);
        return {.c = std::cos(k * h), .s = s / k, .d = -k * s};
    }
    const double k = std::sqrt(-q);
    if (k * h < 1e-8) {
        return {.c = 1, .s = h, .d = -q * h};
    }
    const double small = std::exp(-2 * k * h);
    return {.c = (1 + small) / 2, .s = (1 - small) / 2 / k, .d = k * (1 - small) / 2, .log_scale = k * h};
}

// The angle of (y, y') = r (sin, cos) at the end, counted over all turns. It passes the multiples of pi
// upwards only, so floor(angle / pi) is the number of zeros, and it grows with the energy.
auto total_angle(const Steps& steps, double energy, double start) -> double {
    double y = std::sin(start);
    double dy = std::cos(start);
    double zeros = 0.0;
    for (const Step& step : steps) {
        const double q = step.weight * energy - step.bias;
        if (q > 0) {
            const double k = std::sqrt(q);
            const double phase = std::atan2(k * y, dy) + k * step.h;  // y >= 0: in [0, pi] before the step
            const double turns = std::floor(phase / pi);
            zeros += turns;
            const double rest = phase - turns * pi;
            y = std::max(0.0, std::sin(rest));
            dy = k * std::cos(rest);
        } else {
            const Turn t = turn(q, step.h);
            const double next = t.c * y + t.s * dy;
            dy = t.d * y + t.c * dy;
            y = next;
            if (y < 0 || (y == 0 && dy < 0)) {
                zeros += 1;
                y = -y;
                dy = -dy;
            }
        }
        const double size = std::hypot(y, dy);
        y /= size;
        dy /= size;
    }
    return zeros * pi + std::atan2(y, dy);
}

// Level n: the energy where the angle at the end is (n + 1) pi.
auto level(const Steps& steps, double start, std::int64_t n, double low, double high) -> double {
    const double target = static_cast<double>(n + 1) * pi;
    const auto below = [&](double e) { return total_angle(steps, e, start) < target; };
    for (double width = std::max(high - low, 1e-12 * std::abs(low) + 1e-300); !below(low); width *= 4) {
        low -= width;
    }
    for (double width = std::max(high - low, 1e-12 * std::abs(low) + 1e-300); below(high); width *= 4) {
        high += width;
    }
    for (int i = 0; i < 200; ++i) {
        const double middle = std::midpoint(low, high);
        if (middle <= low || middle >= high) {
            break;
        }
        (below(middle) ? low : high) = middle;
    }
    return std::midpoint(low, high);
}

struct Limit {
    double value = 0.0;
    double error = 0.0;
};
// The limit of f(n) for n -> infinity, by extrapolation of the error series in 1/n^2.
template <class F>
auto extrapolate(F f, std::int64_t pieces, double accuracy, bool absolute_only = false) -> Result<Limit> {
    std::vector<double> row;
    double before = 0.0;  // the change that the previous refinement made
    std::int64_t n = 32;
    std::optional<Result<Limit>> decided;
    return try_repeat([&] { return !decided && n * pieces <= max_steps; }, [&]() -> Result<void> {
        return f(n).and_then([&](const auto& first) -> Result<void> {
            std::vector<double> next{first};
            double factor = 4.0;
            for (const double old : row) {
                if (next.size() > 4) {
                    break;
                }
                next.push_back(next.back() + (next.back() - old) / (factor - 1));
                factor *= 4;
            }
            if (!row.empty()) {
                // The error may cross 0 on the way, where two values agree by chance: one refinement gains less than this factor.
                constexpr double kMostGain = 100.0;
                const double change = std::max(std::abs(next.back() - next.at(next.size() - 2)), std::abs(next.back() - row.back()));
                const double error = std::max(change, before / kMostGain);
                before = change;
                if (row.size() >= 2 && !(error > accuracy * (absolute_only ? 1.0 : std::max(1.0, std::abs(next.back()))))) {
                    decided = std::isfinite(next.back()) ? Result<Limit>{Limit{.value = next.back(), .error = error}}
                                                      : make_error<Limit>(MathError::overflow);
                    return {};
                }
            }
            row = std::move(next);
            n *= 2;
            return {};
        });
    }).and_then([&]() -> Result<Limit> {
        if (decided) {
            return *std::move(decided);
        }
        return make_error<Limit>(MathError::not_converged);
    });
}

auto levels(const Coefficients& f, const std::vector<double>& points, double start, std::int64_t count, double accuracy)
    -> Result<std::vector<BoundState>> {
    using Out = std::vector<BoundState>;
    const auto pieces = static_cast<std::int64_t>(points.size()) - 1;
    // The steps for each refinement are shared by the levels.
    std::map<std::int64_t, Steps> grids;
    const auto grid = [&](std::int64_t n) -> Result<std::reference_wrapper<const Steps>> {
        if (const auto found = grids.find(n); found != grids.end()) {
            return std::cref(found->second);
        }
        return discretize(f, points, n).and_then([&](auto steps) -> Result<std::reference_wrapper<const Steps>> { return std::cref(grids.emplace(n, std::move(steps)).first->second); });
    };
    Out out;
    return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, count)), [&](std::int64_t i) -> Result<void> {
        std::optional<double> before;
        double width = 0.0;
        return extrapolate(
            [&](std::int64_t n) -> Result<double> {
                return grid(n).and_then([&](const auto& steps) -> Result<double> {
                    double low = 0.0;
                    double high = 0.0;
                    if (before) {
                        low = *before - width;
                        high = *before + width;
                    } else {
                        low = std::ranges::min(steps.get() | std::views::transform([](const Step& s) { return s.bias / s.weight; }));
                        high = low + 1;
                    }
                    const double e = level(steps, start, i, low, high);
                    width = before ? std::abs(e - *before) : 0.01 * (1 + std::abs(e));
                    before = e;
                    return e;
                });
            },
            pieces, accuracy).transform([&](const auto& value) { out.push_back({.energy = value.value, .error = value.error}); });
    }).and_then([&]() -> Result<Out> { return std::move(out); });
}

// The radial equation in x = ln r for u = sqrt(r) w: w'' = ((l + 1/2)^2 + 2 m r^2 (V - E)) w. Nothing is
// singular in it, and w = r^(l + 1/2) near 0.
auto radial(const Potential& v, std::int64_t l, double mass) -> Coefficients {
    return [&v, l, mass](double x) {
        const double r = std::exp(x);
        return std::pair{2 * mass * r * r, square(static_cast<double>(l) + 0.5) + 2 * mass * r * r * v(r)};
    };
}
auto logs(std::vector<double> points) -> std::vector<double> {
    for (double& p : points) {
        p = std::log(p);
    }
    return points;
}

auto good_options(const WaveOptions& o) -> bool {
    return positive(o.mass) && o.accuracy >= 1e-13 && o.accuracy < 1 && std::ranges::all_of(o.breakpoints, [](double x) { return std::isfinite(x); });
}
auto good_interval(double a, double b) -> bool { return std::isfinite(a) && std::isfinite(b) && a < b && std::isfinite(b - a); }

// The Legendre polynomials P_0 .. P_(n-1) at x.
auto legendre_values(std::size_t n, double x) -> std::vector<double> {
    std::vector<double> out{1.0, x};
    for (double l = 1; out.size() < n; ++l) {
        const double before = out.at(out.size() - 2);
        out.push_back(((2 * l + 1) * x * out.back() - l * before) / (l + 1));
    }
    out.resize(n);
    return out;
}

}  // namespace

// --- Bound states ------------------------------------------------------------

auto bound_states(const Potential& v, double a, double b, std::int64_t count, const WaveOptions& options)
    -> Result<std::vector<BoundState>> {
    if (!v || !good_interval(a, b) || count < 0 || !good_options(options)) {
        return domain<std::vector<BoundState>>();
    }
    const double w = 2 * options.mass;
    return levels([&](double x) { return std::pair{w, w * v(x)}; }, edges(a, b, options.breakpoints), 0.0, count, options.accuracy);
}
auto radial_bound_states(const Potential& v, std::int64_t l, double radius, std::int64_t count, const WaveOptions& options)
    -> Result<std::vector<BoundState>> {
    if (!v || l < 0 || l > 1000 || !positive(radius) || count < 0 || !good_options(options)) {
        return domain<std::vector<BoundState>>();
    }
    const double inner = radius * 1e-10;
    return levels(radial(v, l, options.mass), logs(edges(inner, radius, options.breakpoints)),
                  std::atan2(1.0, static_cast<double>(l) + 0.5), count, options.accuracy);
}
auto wave_function(const Potential& v, double a, double b, double energy, std::int64_t intervals, const WaveOptions& options)
    -> Result<WaveFunction> {
    if (!v || !good_interval(a, b) || !std::isfinite(energy) || intervals < 2 || intervals > max_steps / 8 || !good_options(options)) {
        return domain<WaveFunction>();
    }
    constexpr std::int64_t fine = 8;
    const double w = 2 * options.mass;
    return discretize([&](double x) { return std::pair{w, w * v(x)}; }, {a, b}, intervals * fine).and_then([&](const auto& steps) -> Result<WaveFunction> {
        // The solution that is 0 at one end, as sign and logarithm at the grid points.
        struct Point {
            double value = 0.0;  // of size at most 1
            double log = -std::numeric_limits<double>::infinity();
            auto size() const -> double { return value == 0.0 ? -std::numeric_limits<double>::infinity() : log + std::log(std::abs(value)); }
        };
        const auto shoot = [&](auto&& order) {
            std::vector<Point> out{Point{}};
            double y = 0.0;
            double dy = 1.0;
            double log = 0.0;
            std::int64_t i = 0;
            for (const Step& s : order) {
                const Turn t = turn(s.weight * energy - s.bias, s.h);
                const double next = t.c * y + t.s * dy;
                dy = t.d * y + t.c * dy;
                const double size = std::hypot(next, dy);
                y = next / size;
                dy /= size;
                log += t.log_scale + std::log(size);
                if (++i % fine == 0) {
                    out.push_back({.value = y, .log = log});
                }
            }
            return std::move(out);
        };
        const auto left = shoot(steps);
        auto right = shoot(steps | std::views::reverse);
        std::ranges::reverse(right);
        // Each is accurate until it has decayed again. They are joined where both are large.
        const auto joint = std::views::zip_transform([](const Point& p, const Point& q) { return p.size() + q.size(); }, left, right);
        const auto at = std::ranges::distance(joint.begin(), std::ranges::max_element(joint));
        const Point& pl = *std::next(left.begin(), at);
        const Point& pr = *std::next(right.begin(), at);
        const double sign = (pl.value < 0) == (pr.value < 0) ? 1.0 : -1.0;
        WaveFunction out;
        const double h = (b - a) / static_cast<double>(intervals);
        double sum = 0.0;
        std::int64_t i = 0;
        for (const auto& [p, q] : std::views::zip(left, right)) {
            const double value = i <= at ? p.value * std::exp(p.log - pl.size()) : sign * q.value * std::exp(q.log - pr.size());
            out.x.push_back(i == intervals ? b : a + static_cast<double>(i) * h);
            out.psi.push_back(value);
            sum += value * value;
            ++i;
        }
        const double scale = 1 / std::sqrt(sum * h);
        if (!positive(scale)) {
            return make_error<WaveFunction>(MathError::overflow);
        }
        for (double& p : out.psi) {
            p *= scale;
        }
        return std::move(out);
    });
}
auto expectation_value(const WaveFunction& wave, const std::function<double(double)>& f) -> Result<double> {
    if (!f || wave.x.size() != wave.psi.size() || wave.x.size() < 2) {
        return domain<double>();
    }
    double sum = 0.0;
    std::optional<std::pair<double, double>> before;
    for (const auto& [x, p] : std::views::zip(wave.x, wave.psi)) {
        const double value = p == 0.0 ? 0.0 : f(x) * p * p;
        if (before) {
            sum += (x - before->first) * (value + before->second) / 2;
        }
        before = std::pair{x, value};
    }
    return std::isfinite(sum) ? Result<double>{sum} : domain<double>();
}
auto finite_well_levels(double depth, double width, double mass) -> Result<std::vector<double>> {
    if (!positive(depth) || !positive(width) || !positive(mass)) {
        return domain<std::vector<double>>();
    }
    // z = k width / 2 and z0 its value at the top: level n has z in (n pi/2, (n + 1) pi/2) and
    // z + asin(z / z0) = (n + 1) pi/2 - .. in the form z = (n + 1) pi/2 - asin(z / z0).
    const double z0 = std::sqrt(2 * mass * depth) * width / 2;
    if (!(z0 < 1e5)) {
        return make_error<std::vector<double>>(MathError::overflow);
    }
    std::vector<double> out;
    for (double n = 0; n * pi / 2 < z0; ++n) {
        double low = n * pi / 2;
        double high = std::min(z0, (n + 1) * pi / 2);
        for (int i = 0; i < 100; ++i) {
            const double z = std::midpoint(low, high);
            (z + std::asin(std::min(1.0, z / z0)) < (n + 1) * pi / 2 ? low : high) = z;
        }
        const double ratio = std::midpoint(low, high) / z0;
        out.push_back(-depth * (1 - ratio) * (1 + ratio));
    }
    return out;
}
auto morse_levels(double depth, double a, double mass) -> Result<std::vector<double>> {
    if (!positive(depth) || !positive(a) || !positive(mass)) {
        return domain<std::vector<double>>();
    }
    const double s = std::sqrt(2 * mass * depth) / a;
    if (!(s < 1e6)) {
        return make_error<std::vector<double>>(MathError::overflow);
    }
    std::vector<double> out;
    for (double n = 0; n + 0.5 < s; ++n) {
        const double part = (n + 0.5) / s;
        out.push_back(depth * part * (2 - part));
    }
    return out;
}
auto poschl_teller_levels(double lambda, double mass) -> Result<std::vector<double>> {
    if (!positive(lambda) || !positive(mass)) {
        return domain<std::vector<double>>();
    }
    if (lambda > 1e6) {
        return make_error<std::vector<double>>(MathError::overflow);
    }
    std::vector<double> out;
    for (double n = 0; n < lambda; ++n) {
        out.push_back(-square(lambda - n) / 2 / mass);
    }
    return out;
}
auto hydrogen_level(double z, std::int64_t n, double mass) -> Result<double> {
    if (!positive(z) || n < 1 || !positive(mass)) {
        return domain<double>();
    }
    const double out = -mass * square(z / static_cast<double>(n)) / 2;
    return std::isfinite(out) ? Result<double>{out} : make_error<double>(MathError::overflow);
}
auto hydrogen_radial(double z, std::int64_t n, std::int64_t l, double r) -> Result<double> {
    if (!positive(z) || n < 1 || n > 150 || l < 0 || l >= n || !std::isfinite(r) || r < 0) {
        return domain<double>();
    }
    const auto nd = static_cast<double>(n);
    const auto ld = static_cast<double>(l);
    const double rho = 2 * z * r / nd;
    const double front = 1.5 * std::log(2 * z / nd) + (std::lgamma(nd - ld) - std::log(2 * nd) - std::lgamma(nd + ld + 1)) / 2;
    if (rho == 0.0) {
        return l == 0 ? std::exp(front) * nd : 0.0;  // the Laguerre polynomial of degree n - 1 with parameter 1 is n at 0
    }
    return gen_laguerre_poly(static_cast<int>(n - l - 1), 2 * ld + 1, rho).transform([&](double poly) {
        return poly == 0.0 ? 0.0 : std::copysign(std::exp(front - rho / 2 + ld * std::log(rho) + std::log(std::abs(poly))), poly);
    });
}
auto oscillator_function(std::int64_t n, double x) -> Result<double> {
    if (n < 0 || n > 100000 || !std::isfinite(x)) {
        return domain<double>();
    }
    if (std::abs(x) > 1e10) {  // exp(-x^2/2) x^n is far below the range of double for every n here
        return 0.0;
    }
    // psi_(k+1) = sqrt(2/(k+1)) x psi_k - sqrt(k/(k+1)) psi_(k-1), with the exponential held back.
    double before = 0.0;
    double now = 1.0;
    double log = -x * x / 2 - std::log(pi) / 4;
    for (double k = 0; k < static_cast<double>(n); ++k) {
        const double next = std::sqrt(2 / (k + 1)) * x * now - std::sqrt(k / (k + 1)) * before;
        before = now;
        now = next;
        if (const double size = std::max(std::abs(now), std::abs(before)); size > 1e100) {
            now /= size;
            before /= size;
            log += std::log(size);
        }
    }
    return now == 0.0 ? 0.0 : std::copysign(std::exp(log + std::log(std::abs(now))), now);
}

// --- Scattering --------------------------------------------------------------

namespace {

// The outgoing wave at b, where it is 1, carried back to a: there it is exp(log) (in exp(i k x) + back exp(-i k x)) with x from a.
struct Carried {
    double log = 0.0;
    cd in;
    cd back;
};
struct Barrier {
    double left = 0.0;  // the squares of the wave numbers at both sides
    double right = 0.0;
    std::int64_t pieces = 1;
    std::function<Result<Carried>(std::int64_t)> carried;  // with n steps in each piece
};
auto barrier_of(const Potential& v, double a, double b, double energy, const WaveOptions& options) -> Result<Barrier> {
    if (!v || !good_interval(a, b) || !std::isfinite(energy) || !good_options(options)) {
        return domain<Barrier>();
    }
    const double w = 2 * options.mass;
    const double left = w * (energy - v(a));
    const double right = w * (energy - v(b));
    if (!positive(left) || !positive(right)) {
        return domain<Barrier>();
    }
    const auto points = edges(a, b, options.breakpoints);
    // Several numbers are extrapolated from the same steps.
    const auto known = std::make_shared<std::map<std::int64_t, Carried>>();
    // Backwards the solution grows inside a barrier, so this is stable.
    const auto carried = [=](std::int64_t n) -> Result<Carried> {
        if (const auto found = known->find(n); found != known->end()) {
            return found->second;
        }
        return discretize([&](double x) { return std::pair{w, w * v(x)}; }, points, n).transform([&](const auto& steps) {
            cd y = 1.0;
            cd dy{0.0, std::sqrt(right)};
            double log = 0.0;
            for (const Step& s : steps | std::views::reverse) {
                const Turn t = turn(s.weight * energy - s.bias, s.h);
                const cd next = t.c * y - t.s * dy;
                dy = -t.d * y + t.c * dy;
                const double size = std::abs(next) + std::abs(dy);
                y = next / size;
                dy /= size;
                log += t.log_scale + std::log(size);
            }
            const double k = std::sqrt(left);
            const Carried c{.log = log, .in = (y + dy / cd{0.0, k}) / 2.0, .back = (y - dy / cd{0.0, k}) / 2.0};
            known->emplace(n, c);
            return c;
        });
    };
    return Barrier{.left = left, .right = right, .pieces = static_cast<std::int64_t>(points.size()) - 1, .carried = carried};
}

}  // namespace

auto scatter(const Potential& v, double a, double b, double energy, const WaveOptions& options) -> Result<Scattering> {
    return barrier_of(v, a, b, energy, options).and_then([&](const Barrier& wall) {
        const double flux = (std::log(wall.right) - std::log(wall.left)) / 2;
        const auto log_t = extrapolate([&](std::int64_t n) { return wall.carried(n).transform([&](const Carried& c) { return flux - 2 * (c.log + std::log(std::abs(c.in))); }); }, wall.pieces, options.accuracy, true);
        const auto reflected = extrapolate([&](std::int64_t n) { return wall.carried(n).transform([](const Carried& c) { return std::norm(c.back) / std::norm(c.in); }); }, wall.pieces, options.accuracy, true);
        return zip_results(log_t, reflected);
    }).transform(unpacked([](const Limit& log_t, const Limit& r) {
        return Scattering{.transmission = std::min(1.0, std::exp(log_t.value)), .reflection = std::clamp(r.value, 0.0, 1.0), .error = std::max(log_t.error, r.error)};
    }));
}
auto scatter_amplitudes(const Potential& v, double a, double b, double energy, const WaveOptions& options) -> Result<ScatteringAmplitudes> {
    return barrier_of(v, a, b, energy, options).and_then([&](const Barrier& wall) {
        const double left = std::sqrt(wall.left);
        const double right = std::sqrt(wall.right);
        const auto transmitted = [&](const Carried& c) { return std::polar(std::exp(-c.log), left * a - right * b) / c.in; };
        const auto reflected = [&](const Carried& c) { return c.back / c.in * std::polar(1.0, 2 * left * a); };
        const auto part = [&](const auto& amplitude, bool real) {
            return extrapolate([&](std::int64_t n) { return wall.carried(n).transform([&](const Carried& c) { return real ? amplitude(c).real() : amplitude(c).imag(); }); }, wall.pieces, options.accuracy, true);
        };
        return zip_results(part(transmitted, true), part(transmitted, false), part(reflected, true), part(reflected, false));
    }).transform(unpacked([](const Limit& t_re, const Limit& t_im, const Limit& r_re, const Limit& r_im) {
        const cd t{t_re.value, t_im.value};
        const cd r{r_re.value, r_im.value};
        // The wave that is turned in time is a solution too, since V is real.
        const cd other = t == 0.0 ? cd{} : -std::conj(r) * t / std::conj(t);
        return ScatteringAmplitudes{.transmitted = t, .reflected_left = r, .reflected_right = other, .error = std::max({t_re.error, t_im.error, r_re.error, r_im.error})};
    }));
}
auto phase_shift(const Potential& v, std::int64_t l, double k, double radius, double core, const WaveOptions& options) -> Result<double> {
    if (!v || l < 0 || l > 500 || !positive(k) || !positive(radius) || !std::isfinite(core) || core < 0 || core > radius || !good_options(options)) {
        return domain<double>();
    }
    const double energy = k * k / 2 / options.mass;
    const double angular = static_cast<double>(l) + 0.5;
    const double x = k * radius;
    const int order = static_cast<int>(l);
    return zip_results(sph_bessel_j(order, x), sph_bessel_y(order, x), sph_bessel_j(order + 1, x), sph_bessel_y(order + 1, x)).and_then(unpacked([&](const auto& j, const auto& y, const auto& j1, const auto& y1) -> Result<double> {
        // w = sqrt(r) R, so r w' / w = 1/2 + r R'/R. For the free solutions r f' = l f_l - x f_(l+1).
        // With (sin, cos) of the angle of (w, r w') no division by a zero of w is needed.
        const auto from = [&](double angle) {
            const double s = std::sin(angle);
            const double c = std::cos(angle) - s / 2;
            const double ld = static_cast<double>(l);
            // tan(shift) = (s (x j)' - c j) / (s (x y)' - c y), and the pair is defined up to its sign.
            double top = s * (ld * j - x * j1) - c * j;
            double bottom = s * (ld * y - x * y1) - c * y;
            if (bottom < 0 || (bottom == 0 && top < 0)) {
                top = -top;
                bottom = -bottom;
            }
            return std::atan2(top, bottom);
        };
        if (core == radius) {
            return from(0.0);
        }
        const double inner = core > 0 ? core : radius * 1e-10 / std::max(1.0, x);
        const double start = core > 0 ? 0.0 : std::atan2(1.0, angular);
        const auto points = logs(edges(inner, radius, options.breakpoints));
        const Coefficients f = radial(v, l, options.mass);
        const auto angle = extrapolate(
            [&](std::int64_t n) { return discretize(f, points, n).transform([&](const Steps& s) { return total_angle(s, energy, start); }); },
            static_cast<std::int64_t>(points.size()) - 1, options.accuracy);
        return angle ? Result<double>{from(angle->value)} : make_error<double>(angle.error());
    }));
}
auto total_cross_section(std::span<const double> phase_shifts, double k) -> Result<double> {
    if (!positive(k) || !std::ranges::all_of(phase_shifts, [](double d) { return std::isfinite(d); })) {
        return domain<double>();
    }
    double sum = 0.0;
    double weight = 1.0;
    for (const double d : phase_shifts) {
        sum += weight * square(std::sin(d));
        weight += 2;
    }
    const double out = 4 * pi * sum / k / k;
    return std::isfinite(out) ? Result<double>{out} : make_error<double>(MathError::overflow);
}
auto differential_cross_section(std::span<const double> phase_shifts, double k, double theta) -> Result<double> {
    if (!positive(k) || !std::isfinite(theta) || !std::ranges::all_of(phase_shifts, [](double d) { return std::isfinite(d); })) {
        return domain<double>();
    }
    cd sum = 0.0;
    double weight = 1.0;
    for (const auto& [d, p] : std::views::zip(phase_shifts, legendre_values(phase_shifts.size(), std::cos(theta)))) {
        sum += weight * std::sin(d) * p * std::polar(1.0, d);
        weight += 2;
    }
    const double out = std::norm(sum / k);
    return std::isfinite(out) ? Result<double>{out} : make_error<double>(MathError::overflow);
}
auto bloch_cosine(const Potential& v, double a, double b, double energy, const WaveOptions& options) -> Result<double> {
    if (!v || !good_interval(a, b) || !std::isfinite(energy) || !good_options(options)) {
        return domain<double>();
    }
    const double w = 2 * options.mass;
    const auto points = edges(a, b, options.breakpoints);
    return extrapolate(
               [&](std::int64_t n) {
                   return discretize([&](double x) { return std::pair{w, w * v(x)}; }, points, n).transform([&](const Steps& steps) {
                       // The columns of the propagator over a period.
                       double y1 = 1.0;
                       double d1 = 0.0;
                       double y2 = 0.0;
                       double d2 = 1.0;
                       double log = 0.0;
                       for (const Step& s : steps) {
                           const Turn t = turn(s.weight * energy - s.bias, s.h);
                           const double n1 = t.c * y1 + t.s * d1;
                           const double n2 = t.c * y2 + t.s * d2;
                           d1 = t.d * y1 + t.c * d1;
                           d2 = t.d * y2 + t.c * d2;
                           y1 = n1;
                           y2 = n2;
                           log += t.log_scale;
                       }
                       return (y1 + d2) / 2 * std::exp(log);
                   });
               },
               static_cast<std::int64_t>(points.size()) - 1, options.accuracy)
        .transform([](const Limit& l) { return l.value; });
}

// --- Approximations ----------------------------------------------------------

auto wkb_action(const Potential& v, double a, double b, double energy, bool allowed, const WaveOptions& options) -> Result<double> {
    if (!v || !good_interval(a, b) || !std::isfinite(energy) || !good_options(options)) {
        return domain<double>();
    }
    QuadratureOptions quadrature;
    quadrature.breakpoints = edges(a, b, options.breakpoints);
    std::erase_if(quadrature.breakpoints, [&](double x) { return x == a || x == b; });
    quadrature.absolute = options.accuracy;
    quadrature.relative = options.accuracy;
    return integrate_adaptive(
               [&](double x) {
                   const double q = 2 * options.mass * (energy - v(x));
                   return std::isnan(q) ? q : std::sqrt(std::max(0.0, allowed ? q : -q));
               },
               a, b, quadrature)
        .transform([](const QuadratureResult& r) { return r.value; });
}
auto wkb_level(const Potential& v, double a, double b, std::int64_t n, const WaveOptions& options) -> Result<double> {
    if (!v || !good_interval(a, b) || n < 0 || !good_options(options)) {
        return domain<double>();
    }
    const double target = (static_cast<double>(n) + 0.5) * pi;
    return discretize([&](double x) { return std::pair{1.0, v(x)}; }, {a, b}, 1024).and_then([&](const auto& steps) -> Result<double> {
        double low = std::ranges::min(steps, {}, &Step::bias).bias;
        double width = 1.0;
        double high = low;
        for (;; width *= 2) {
            high = low + width;
            const auto action = wkb_action(v, a, b, high, true, options);
            if (!action) {
                return action;
            }
            if (*action > target) {
                break;
            }
            if (!(width < 1e150)) {
                return make_error<double>(MathError::overflow);
            }
        }
        while (high - low > options.accuracy * std::max(1.0, std::abs(high))) {
            const double middle = std::midpoint(low, high);
            if (middle <= low || middle >= high) {
                break;
            }
            const auto action = wkb_action(v, a, b, middle, true, options);
            if (!action) {
                return action;
            }
            (*action < target ? low : high) = middle;
        }
        return std::midpoint(low, high);
    });
}
auto perturbation_series(std::span<const double> levels, const std::vector<std::vector<double>>& w, std::int64_t n, std::int64_t order)
    -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    const std::size_t size = levels.size();
    if (n < 0 || static_cast<std::size_t>(n) >= size || order < 0 || order > 200 || w.size() != size ||
        !std::ranges::all_of(levels, [](double e) { return std::isfinite(e); })) {
        return domain<Out>();
    }
    for (std::size_t i = 0; i < size; ++i) {
        if (w.at(i).size() != size) {
            return domain<Out>();
        }
        for (std::size_t j = 0; j < i; ++j) {
            if (w.at(i).at(j) != w.at(j).at(i)) {
                return domain<Out>();
            }
        }
    }
    const auto level = static_cast<std::size_t>(n);
    const double e0 = *std::next(levels.begin(), n);
    if (std::ranges::count(levels, e0) != 1) {
        return domain<Out>();
    }
    // Rayleigh and Schroedinger with <n|psi_k> = 0 for k > 0: E_k = <n|W|psi_(k-1)> and
    // (H0 - E_0) psi_k = -W psi_(k-1) + sum_j E_j psi_(k-j) on the other states.
    std::vector<Out> psi{Out(size, 0.0)};
    psi.front().at(level) = 1.0;
    Out out;
    for (std::int64_t k = 1; k <= order; ++k) {
        Out image;
        for (const Out& row : w) {
            image.push_back(std::transform_reduce(row.begin(), row.end(), psi.back().begin(), 0.0));
        }
        out.push_back(image.at(level));
        Out next(size, 0.0);
        for (std::size_t i = 0; i < size; ++i) {
            if (i == level) {
                continue;
            }
            double value = -image.at(i);
            for (const auto& [e, p] : std::views::zip(out, psi | std::views::reverse)) {
                value += e * p.at(i);
            }
            next.at(i) = value / (*std::next(levels.begin(), static_cast<std::ptrdiff_t>(i)) - e0);
        }
        psi.push_back(std::move(next));
    }
    return std::ranges::all_of(out, [](double e) { return std::isfinite(e); }) ? Result<Out>{out} : make_error<Out>(MathError::overflow);
}

// --- Time --------------------------------------------------------------------

auto evolve_wave(const Potential& v, double a, double b, std::vector<cd> psi, double time_step, std::int64_t steps, double mass)
    -> Result<std::vector<cd>> {
    using Out = std::vector<cd>;
    if (!v || !good_interval(a, b) || psi.empty() || !std::isfinite(time_step) || steps < 0 || !positive(mass)) {
        return domain<Out>();
    }
    const double h = (b - a) / static_cast<double>(psi.size() + 1);
    const double hop = -1 / (2 * mass * h * h);
    // (1 + i dt/2 H) psi' = (1 - i dt/2 H) psi, or psi' = 2 (1 + i dt/2 H)^-1 psi - psi.
    const cd side = cd{0.0, time_step / 2} * hop;
    std::vector<cd> diagonal;
    for (std::size_t i = 0; i < psi.size(); ++i) {
        const double value = v(a + static_cast<double>(i + 1) * h);
        if (!std::isfinite(value)) {
            return domain<Out>();
        }
        diagonal.push_back(1.0 + cd{0.0, time_step / 2} * (value - 2 * hop));
    }
    // Elimination without exchange of rows: |1 + i s| >= 1 for every pivot, because the matrix has the
    // positive definite Hermitian part 1.
    std::vector<cd> ratio;
    std::vector<cd> pivot;
    cd carry = 0.0;
    for (const cd d : diagonal) {
        pivot.push_back(d - side * carry);
        carry = side / pivot.back();
        ratio.push_back(carry);
    }
    for (std::int64_t s = 0; s < steps; ++s) {
        std::vector<cd> x;
        cd last = 0.0;
        for (const auto& [value, p] : std::views::zip(psi, pivot)) {
            last = (value - side * last) / p;
            x.push_back(last);
        }
        last = 0.0;
        for (const auto& [value, r, old] : std::views::zip(x, ratio, psi) | std::views::reverse) {
            last = value - r * last;
            old = 2.0 * last - old;
        }
    }
    return std::ranges::all_of(psi, [](cd z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); }) ? Result<Out>{std::move(psi)}
                                                                                                          : make_error<Out>(MathError::overflow);
}

}  // namespace nimblecas
