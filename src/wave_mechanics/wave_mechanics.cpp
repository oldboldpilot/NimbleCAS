// The implementation of nimblecas.wave_mechanics.
// @author Olumuyiwa Oluwasanmi

module nimblecas.wave_mechanics;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.quadrature;
import nimblecas.scalar_root;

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

auto scatter(const Potential& v, double a, double b, double energy, const WaveOptions& options) -> Result<Scattering> {
    if (!v || !good_interval(a, b) || !std::isfinite(energy) || !good_options(options)) {
        return domain<Scattering>();
    }
    const double w = 2 * options.mass;
    const double left = w * (energy - v(a));
    const double right = w * (energy - v(b));
    if (!positive(left) || !positive(right)) {
        return domain<Scattering>();
    }
    const auto points = edges(a, b, options.breakpoints);
    // From the outgoing wave at b back to a, where the incoming part is A and the reflected one B.
    // Backwards the solution grows inside a barrier, so this is stable.
    const auto amplitudes = [&](std::int64_t n) -> Result<std::pair<double, double>> {  // ln T and R
        return discretize([&](double x) { return std::pair{w, w * v(x)}; }, points, n).and_then([&](const auto& steps) -> Result<std::pair<double, double>> {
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
            const cd in = (y + dy / cd{0.0, k}) / 2.0;
            const cd back = (y - dy / cd{0.0, k}) / 2.0;
            return std::pair{(std::log(right) - std::log(left)) / 2 - 2 * (log + std::log(std::abs(in))), std::norm(back) / std::norm(in)};
        });
    };
    const auto pieces = static_cast<std::int64_t>(points.size()) - 1;
    return zip_results(extrapolate([&](std::int64_t n) { return amplitudes(n).transform([](const auto& p) { return p.first; }); }, pieces, options.accuracy, true), extrapolate([&](std::int64_t n) { return amplitudes(n).transform([](const auto& p) { return p.second; }); }, pieces, options.accuracy, true)).and_then(unpacked([&](const auto& log_t, const auto& r) -> Result<Scattering> {
        return Scattering{.transmission = std::min(1.0, std::exp(log_t.value)), .reflection = std::clamp(r.value, 0.0, 1.0),
                          .error = std::max(log_t.error, r.error)};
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

namespace {

// Points strictly inside (low, high): evenly spaced ones, and towards each end the distances 1/2, 1/4, .. of the length, so
// that a part at a breakpoint is seen on every scale.
auto probes(double low, double high) -> std::vector<double> {
    std::vector<double> out;
    const double length = high - low;
    for (int i = 1; i < 256; ++i) {
        out.push_back(low + length * i / 256);
    }
    for (int k = 9; k <= 50; ++k) {
        out.push_back(low + std::ldexp(length, -k));
        out.push_back(high - std::ldexp(length, -k));
    }
    std::ranges::sort(out);
    const auto repeated = std::ranges::unique(out);
    out.erase(repeated.begin(), repeated.end());
    std::erase_if(out, [&](double x) { return !(x > low && x < high); });
    return out;
}

struct Sample {
    double x = 0.0;
    double value = 0.0;
};
using Parts = std::vector<std::pair<double, double>>;

// The highest point of g between left and right by the golden section, or the first point met where g > 0.
auto summit(const Potential& g, double left, double right) -> double {
    constexpr double share = std::numbers::phi - 1;
    double x = right - share * (right - left);
    double y = left + share * (right - left);
    double gx = g(x);
    double gy = g(y);
    for (int i = 0; i < 80 && !(gx > 0) && !(gy > 0) && x < y; ++i) {
        if (gx < gy) {
            left = std::exchange(x, y);
            gx = gy;
            y = left + share * (right - left);
            gy = g(y);
        } else {
            right = std::exchange(y, x);
            gy = gx;
            x = right - share * (right - left);
            gx = g(x);
        }
    }
    return gx > gy ? x : y;
}

// The intervals inside (low, high) where g > 0. Their ends are turning points, found by bisection down to neighbouring numbers.
auto parts_above(const Potential& g, double low, double high) -> Result<Parts> {
    std::vector<Sample> samples;
    for (const double x : probes(low, high)) {
        samples.push_back({.x = x, .value = g(x)});
    }
    // A part that lies between two samples has a summit of g there, and a gap one of -g.
    std::vector<Sample> hidden;
    for (std::span<const Sample> rest{samples}; rest.size() >= 3; rest = rest.subspan(1)) {
        const double before = rest.front().value;
        const double here = rest.subspan(1).front().value;
        const Sample& after = rest.subspan(2).front();
        const double sign = here > 0 ? -1.0 : 1.0;
        if (sign * here >= sign * before && sign * here >= sign * after.value) {
            const double x = summit([&](double at) { return sign * g(at); }, rest.front().x, after.x);
            hidden.push_back({.x = x, .value = g(x)});
        }
    }
    samples.append_range(hidden);
    if (samples.empty() || std::ranges::any_of(samples, [](const Sample& s) { return std::isnan(s.value); })) {
        return samples.empty() ? Result<Parts>{Parts{}} : domain<Parts>();
    }
    std::ranges::sort(samples, {}, &Sample::x);
    Parts out;
    double start = low;
    Sample last = samples.front();
    for (const Sample& next : samples | std::views::drop(1)) {
        const bool inside = last.value > 0;
        if ((next.value > 0) != inside) {
            double x = last.x;
            double y = next.x;
            for (double middle = std::midpoint(x, y); middle > x && middle < y; middle = std::midpoint(x, y)) {
                ((g(middle) > 0) == inside ? x : y) = middle;
            }
            if (inside) {
                out.emplace_back(start, x);
            }
            start = y;
        }
        last = next;
    }
    if (last.value > 0) {
        out.emplace_back(start, high);
    }
    std::erase_if(out, [](const auto& part) { return !(part.first < part.second); });
    return out;
}

}  // namespace

auto wkb_action(const Potential& v, double a, double b, double energy, bool allowed, const WaveOptions& options) -> Result<double> {
    if (!v || !good_interval(a, b) || !std::isfinite(energy) || !good_options(options)) {
        return domain<double>();
    }
    const auto above = [&](double x) { return allowed ? energy - v(x) : v(x) - energy; };
    const auto momentum = [&](double x) {
        const double q = 2 * options.mass * above(x);
        return std::isnan(q) ? q : std::sqrt(std::max(0.0, q));
    };
    const QuadratureOptions quadrature{.absolute = options.accuracy / 8, .relative = options.accuracy / 2};
    double sum = 0.0;
    return try_for_each(edges(a, b, options.breakpoints) | std::views::adjacent<2>, [&](const auto& piece) {
        const auto& [low, high] = piece;
        return parts_above(above, low, high).and_then([&](const Parts& parts) {
            return try_for_each(parts, [&](const auto& part) {
                // The double exponential rule is made for the root at a turning point, and the other one is for a kink that is not listed.
                return integrate_endpoint_singular(momentum, part.first, part.second, quadrature)
                    .or_else([&](MathError e) {
                        return e == MathError::not_converged ? integrate_adaptive(momentum, part.first, part.second, quadrature) : make_error<QuadratureResult>(e);
                    })
                    .transform([&](const QuadratureResult& r) { sum += r.value; });
            });
        });
    }).transform([&] { return sum; });
}
auto wkb_level(const Potential& v, double a, double b, std::int64_t n, const WaveOptions& options) -> Result<double> {
    if (!v || !good_interval(a, b) || n < 0 || !good_options(options)) {
        return domain<double>();
    }
    const double target = (static_cast<double>(n) + 0.5) * pi;
    WaveOptions finer = options;
    finer.accuracy = std::max(options.accuracy / 4, 1e-15);
    const auto missing = [&](double energy) { return wkb_action(v, a, b, energy, true, finer).transform([&](double action) { return action - target; }); };
    double bottom = std::numeric_limits<double>::infinity();
    for (const auto& [low, high] : edges(a, b, options.breakpoints) | std::views::adjacent<2>) {
        for (const double x : probes(low, high)) {
            bottom = std::min(bottom, v(x));
        }
    }
    if (!std::isfinite(bottom)) {
        return domain<double>();
    }
    // From the lowest value that was seen, by steps that double, towards the level.
    return missing(bottom).and_then([&](double first) {
        const double way = first < 0 ? 1.0 : -1.0;
        double before = bottom;
        double beyond = bottom;
        double value = first;
        double width = 1.0;
        return try_repeat([&] { return (value < 0) == (first < 0); }, [&]() -> Result<void> {
            if (!(width < 1e150)) {
                return make_error<void>(MathError::overflow);
            }
            before = std::exchange(beyond, bottom + way * width);
            width *= 2;
            return missing(beyond).transform(assign_to(value));
        }).and_then([&] {
            const double least = (before < 0) == (beyond < 0) ? std::min(std::abs(before), std::abs(beyond)) : 0.0;
            return bracketed_zero(missing, std::min(before, beyond), std::max(before, beyond), options.accuracy / 2 * std::max(1.0, least));
        });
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
