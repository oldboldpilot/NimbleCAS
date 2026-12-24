// Fuzz tests for nimblecas.sde (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The Brownian steps are read from a run without drift and with constant noise. With them every
// scheme is checked step by step for a nonlinear equation, against the exact solution of the
// geometric Brownian motion, and against the laws of the normal and the Poisson distribution.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.sde;
import nimblecas.fuzz;

using namespace nimblecas;
using fuzz::Verdict;

namespace {

using Doubles = std::vector<double>;
using Function = std::function<double(double)>;

[[nodiscard]] auto near(double a, double b, double tol) -> bool { return std::abs(a - b) <= tol * (1.0 + std::abs(a) + std::abs(b)); }
[[nodiscard]] auto broken(std::string_view what, double got, double want) -> Verdict {
    return std::format("{}: {:.17g} instead of {:.17g}", what, got, want);
}
[[nodiscard]] auto holds(bool right, std::string_view what) -> Verdict { return right ? fuzz::pass() : Verdict{std::string(what)}; }
[[nodiscard]] auto constant(double c) -> Function { return [c](double) { return c; }; }
[[nodiscard]] auto word(std::int64_t v) -> std::uint64_t { return static_cast<std::uint64_t>(v); }

// The steps of the driving Brownian motion of a seed.
[[nodiscard]] auto brownian(double T, std::uint64_t steps, std::uint64_t seed) -> Result<Doubles> {
    return euler_maruyama(constant(0.0), constant(1.0), 0.0, T, steps, seed).transform([](const SdePath& p) {
        Doubles out;
        for (std::size_t i = 1; i < p.values.size(); ++i) {
            out.push_back(p.values.at(i) - p.values.at(i - 1));
        }
        return out;
    });
}

// dX = (p - q X^3) dt + (r + s sin X) dW.
struct Model {
    double p, q, r, s;
    [[nodiscard]] auto a() const -> Function { return [*this](double x) { return p - q * x * x * x; }; }
    [[nodiscard]] auto slope() const -> Function { return [*this](double x) { return -3.0 * q * x * x; }; }
    [[nodiscard]] auto b() const -> Function { return [*this](double x) { return r + s * std::sin(x); }; }
    [[nodiscard]] auto b_slope() const -> Function { return [*this](double x) { return s * std::cos(x); }; }
};
[[nodiscard]] auto models() -> fuzz::Domain<Model> {
    return {.draw = [](fuzz::Source& s) { return Model{2.0 * s.unit() - 1.0, s.unit(), s.unit(), s.unit()}; }};
}

// Each value from the one before it, by the formula of the scheme in the books.
auto steps_law(const Model& m, double x0, double T, std::int64_t n, std::int64_t seed) -> Verdict {
    const std::uint64_t steps = word(n);
    const double h = T / static_cast<double>(n);
    const double root = std::sqrt(h);
    const Function a = m.a();
    const Function b = m.b();
    const auto check = [&](std::string_view what, const Result<SdePath>& path, const Doubles& dw, const auto& next) -> Verdict {
        return path.transform([&](const SdePath& p) -> Verdict {
            if (p.values.size() != steps + 1 || p.times.size() != steps + 1 || p.times.back() != T || p.times.front() != 0.0 || p.values.front() != x0) {
                return std::format("{}: the ends of the path", what);
            }
            for (std::size_t i = 0; i < dw.size(); ++i) {
                const double want = next(p.values.at(i), dw.at(i));
                if (!near(p.values.at(i + 1), want, 1e-12) || !near(p.times.at(i + 1), h * static_cast<double>(i + 1), 1e-14)) {
                    return broken(std::format("{}, step {}", what, i), p.values.at(i + 1), want);
                }
            }
            return fuzz::pass();
        }).value_or(std::format("{}: refused", what));
    };
    return brownian(T, steps, word(seed)).transform([&](const Doubles& dw) -> Verdict {
        const auto euler = [&](double x, double w) { return x + a(x) * h + b(x) * w; };
        for (const Verdict& v : {
                 check("Euler", euler_maruyama(a, b, x0, T, steps, word(seed)), dw, euler),
                 check("Milstein", milstein(a, b, m.b_slope(), x0, T, steps, word(seed)), dw,
                       [&](double x, double w) { return euler(x, w) + 0.5 * b(x) * m.b_slope()(x) * (w * w - h); }),
                 check("Heun", stochastic_heun(a, b, x0, T, steps, word(seed)), dw,
                       [&](double x, double w) { const double y = euler(x, w); return x + (a(x) + a(y)) * h / 2.0 + (b(x) + b(y)) * w / 2.0; }),
                 check("Runge-Kutta", srk(a, b, x0, T, steps, word(seed)), dw,
                       [&](double x, double w) { return euler(x, w) + (b(x + a(x) * h + b(x) * root) - b(x)) * (w * w - h) / (2.0 * root); }),
                 check("tamed", tamed_euler(a, b, x0, T, steps, word(seed)), dw,
                       [&](double x, double w) { return x + a(x) / (1.0 / h + std::abs(a(x))) + b(x) * w; }),
                 check("weak order 2", weak_platen_rk2(a, b, x0, T, steps, word(seed)), dw,
                       [&](double x, double w) {
                           const double centre = x + a(x) * h;
                           const double up = b(centre + b(x) * root);
                           const double down = b(centre - b(x) * root);
                           return x + (a(centre + b(x) * w) + a(x)) * h / 2.0 + (up + down + 2.0 * b(x)) * w / 4.0 + (up - down) * (w * w - h) / (4.0 * root);
                       })}) {
            if (v) {
                return v;
            }
        }
        return fuzz::pass();
    }).value_or("no Brownian motion");
}
// The implicit step solves its equation, with the slope given or not.
auto implicit_law(const Model& m, double x0, double T, std::int64_t n, std::int64_t seed, double theta) -> Verdict {
    const std::uint64_t steps = word(n);
    const double h = T / static_cast<double>(n);
    const Function a = m.a();
    const Function b = m.b();
    return zip_results(brownian(T, steps, word(seed)), theta_euler(a, m.slope(), b, x0, T, steps, word(seed), theta), theta_euler(a, {}, b, x0, T, steps, word(seed), theta),
                       jump_theta_euler(a, m.slope(), b, JumpSpec{}, x0, T, steps, word(seed), theta))
        .transform(unpacked([&](const Doubles& dw, const SdePath& p, const SdePath& without, const SdePath& no_jumps) -> Verdict {
            for (std::size_t i = 0; i < dw.size(); ++i) {
                const double x = p.values.at(i);
                const double y = p.values.at(i + 1);
                const double want = x + (theta * a(y) + (1.0 - theta) * a(x)) * h + b(x) * dw.at(i);
                if (!near(y, want, 1e-8)) {
                    return broken(std::format("step {}", i), y, want);
                }
                if (!near(without.values.at(i + 1), y, 1e-6)) {
                    return broken("without the slope", without.values.at(i + 1), y);
                }
            }
            return holds(no_jumps.values == p.values, "no jumps, another path");
        }))
        .value_or("refused");
}
// Paths of dX = mu X dt + sigma X dW against x0 exp((mu - sigma^2/2) T + sigma W): the schemes of
// strong order 1 come much closer than the size of a step, and Heun solves the other calculus.
auto geometric_law(double mu, double sigma, std::int64_t seed) -> Verdict {
    constexpr std::uint64_t steps = 512;
    constexpr double T = 1.0;
    const Function a = [mu](double x) { return mu * x; };
    const Function b = [sigma](double x) { return sigma * x; };
    double first = 0.0;
    double half = 0.0;
    double other = 0.0;
    double tamed = 0.0;
    for (std::int64_t p = 0; p < 16; ++p) {
        const std::uint64_t s = word(seed) * 64 + word(p);
        const auto end = [](const Result<SdePath>& path) { return path.transform([](const SdePath& q) { return q.values.back(); }).value_or(1e9); };
        const double w = end(euler_maruyama(constant(0.0), constant(1.0), 0.0, T, steps, s));
        const double ito = std::exp((mu - 0.5 * sigma * sigma) * T + sigma * w);
        const double stratonovich = std::exp(mu * T + sigma * w);
        const auto squared = [](double e) { return e * e / 16.0; };
        first += squared(end(milstein(a, b, constant(sigma), 1.0, T, steps, s)) / ito - 1.0) + squared(end(srk(a, b, 1.0, T, steps, s)) / ito - 1.0);
        half += squared(end(euler_maruyama(a, b, 1.0, T, steps, s)) / ito - 1.0);
        other += squared(end(stochastic_heun(a, b, 1.0, T, steps, s)) / stratonovich - 1.0);
        tamed += squared(end(tamed_euler(a, b, 1.0, T, steps, s)) / ito - 1.0);
    }
    const double h = T / static_cast<double>(steps);
    const double size = 1.0 + std::abs(mu) + sigma;
    const double strong = 8.0 * size * size * size * h;
    const double weak = 6.0 * size * size * std::sqrt(h);
    return holds(std::sqrt(first) <= strong, std::format("order 1: {}", std::sqrt(first))).or_else([&] { return holds(std::sqrt(other) <= strong, std::format("Heun: {}", std::sqrt(other))); }).or_else([&] {
        return holds(std::sqrt(half) <= weak && std::sqrt(tamed) <= weak, std::format("order 1/2: {}", std::sqrt(half)));
    });
}
// The steps are normal and independent: their squares, and the products of neighbours.
auto normal_law(double T, std::int64_t seed) -> Verdict {
    constexpr std::uint64_t steps = 4000;
    return brownian(T, steps, word(seed)).transform([&](const Doubles& dw) -> Verdict {
        const double unit = std::sqrt(static_cast<double>(steps) / T);
        double sum = 0.0;
        double squares = 0.0;
        double fourth = 0.0;
        double products = 0.0;
        for (std::size_t i = 0; i < dw.size(); ++i) {
            const double z = dw.at(i) * unit;
            sum += z;
            squares += z * z;
            fourth += z * z * z * z;
            products += i > 0 ? z * dw.at(i - 1) * unit : 0.0;
        }
        const double n = static_cast<double>(steps);
        return holds(std::abs(sum) < 6.0 * std::sqrt(n) && std::abs(squares - n) < 6.5 * std::sqrt(2.0 * n) && std::abs(products) < 6.5 * std::sqrt(n) && std::abs(fourth - 3.0 * n) < 9.0 * std::sqrt(96.0 * n), "not normal");
    }).value_or("refused");
}

// --- Many paths --------------------------------------------------------------

[[nodiscard]] auto moments_of(const Doubles& x) -> std::pair<double, double> {
    const double mean = std::ranges::fold_left(x, 0.0, std::plus{}) / static_cast<double>(x.size());
    const double squares = std::ranges::fold_left(x, 0.0, [mean](double s, double v) { return s + (v - mean) * (v - mean); });
    return {mean, x.size() < 2 ? 0.0 : squares / static_cast<double>(x.size() - 1)};
}
auto ensemble_law(const Model& m, double x0, double T, std::int64_t n, std::int64_t seed, std::int64_t which) -> Verdict {
    const auto scheme = static_cast<Scheme>(which);
    const std::uint64_t steps = word(n);
    const bool second = scheme == Scheme::milstein;
    const Function slope = second ? m.b_slope() : Function{};
    const auto run = [&](std::uint64_t paths) { return simulate_terminal_scheme(m.a(), m.b(), slope, x0, T, steps, paths, word(seed), scheme); };
    const auto old = simulate_terminal(m.a(), m.b(), m.b_slope(), x0, T, steps, 9, word(seed), second);
    if (simulate_terminal_scheme(m.a(), m.b(), {}, x0, T, steps, 3, word(seed), Scheme::milstein) != std::unexpected(MathError::domain_error)) {
        return "Milstein without a slope";
    }
    return zip_results(run(9), run(4), terminal_moments_scheme(m.a(), m.b(), slope, x0, T, steps, 9, word(seed), scheme), old, terminal_moments(m.a(), m.b(), m.b_slope(), x0, T, steps, 9, word(seed), second))
        .transform(unpacked([&](const Doubles& nine, const Doubles& four, const std::pair<double, double>& moments, const Doubles& older, const std::pair<double, double>& old_moments) -> Verdict {
            const auto want = moments_of(nine);
            const bool first = std::ranges::equal(four, nine | std::views::take(4)) && nine.size() == 9 && std::ranges::adjacent_find(nine) == nine.end();
            const bool same = scheme != Scheme::euler_maruyama && scheme != Scheme::milstein ? true : older == nine && old_moments == moments;
            return holds(first, "a path depends on the number of paths").or_else([&] {
                return holds(near(moments.first, want.first, 1e-13) && near(moments.second, want.second, 1e-12) && same, "the moments, or the two drivers differ");
            });
        }))
        .value_or("refused");
}
// Without drift and noise and with jumps of 1 the end is the number of jumps, a Poisson number.
auto count_law(double lambda, double T, std::int64_t n, std::int64_t seed) -> Verdict {
    const JumpSpec ones{.lambda = lambda, .size_quantile = [](double) { return 1.0; }, .impulse = [](double, double jump) { return jump; }};
    constexpr std::uint64_t paths = 2000;
    const double mean = lambda * T;
    return simulate_terminal_jump(constant(0.0), {}, constant(0.0), ones, 0.0, T, word(n), paths, word(seed), 0.0)
        .transform([&](const Doubles& counts) -> Verdict {
            const auto [m, v] = moments_of(counts);
            const double zeros = static_cast<double>(std::ranges::count(counts, 0.0)) / static_cast<double>(paths);
            const double none = std::exp(-mean);
            const double root = std::sqrt(static_cast<double>(paths));
            if (!std::ranges::all_of(counts, [](double c) { return c >= 0.0 && c == std::floor(c); })) {
                return "a part of a jump";
            }
            if (std::abs(m - mean) > 6.5 * std::sqrt(mean) / root + 1e-3 || std::abs(v - mean) > 7.5 * std::sqrt(mean + 2.0 * mean * mean) / root + 1e-3 || std::abs(zeros - none) > 6.5 * std::sqrt(none * (1.0 - none)) / root + 1e-3) {
                return broken("jumps on average", m, mean);
            }
            return fuzz::pass();
        })
        .value_or("refused");
}
// A price with lognormal jumps: the mean grows by a known factor in every step.
auto merton_law(double mu, double sigma, double lambda, double size, double spread, std::int64_t seed) -> Verdict {
    constexpr std::uint64_t steps = 8;
    constexpr std::uint64_t paths = 3000;
    const Function a = [mu](double x) { return mu * x; };
    const Function b = [sigma](double x) { return sigma * x; };
    const double h = 1.0 / static_cast<double>(steps);
    const double want = std::pow(1.0 + (mu + lambda * std::expm1(size + 0.5 * spread * spread)) * h, static_cast<double>(steps));
    return merton_jumps(lambda, size, spread)
        .and_then([&](const JumpSpec& jumps) {
            return zip_results(terminal_estimate_jump(a, {}, b, jumps, 1.0, 1.0, steps, paths, word(seed), 0.0), simulate_terminal_jump(a, {}, b, jumps, 1.0, 1.0, steps, paths, word(seed), 0.0),
                               simulate_terminal_jump(a, {}, b, jumps, 1.0, 1.0, steps, 5, word(seed), 0.0), jump_euler_maruyama(a, b, jumps, 1.0, 1.0, steps, word(seed)),
                               jump_theta_euler(a, {}, b, jumps, 1.0, 1.0, steps, word(seed), 0.0));
        })
        .transform(unpacked([&](const EnsembleEstimate& e, const Doubles& ends, const Doubles& five, const SdePath& path, const SdePath& twin) -> Verdict {
            const auto [m, v] = moments_of(ends);
            if (e.mean != m || !near(e.variance, v, 1e-12) || !near(e.std_error, std::sqrt(v / static_cast<double>(paths)), 1e-12) || e.paths != paths || !std::ranges::equal(five, ends | std::views::take(5)) ||
                path.values != twin.values) {
                return "the estimate is not that of its paths";
            }
            return std::abs(m - want) <= 7.0 * e.std_error + 1e-3 * want ? fuzz::pass() : broken("mean", m, want);
        }))
        .value_or("refused");
}
// The quantile of the marks: the distribution function of a normal law gives u again.
auto quantile_law(double u, double mean, double spread) -> Verdict {
    return merton_jumps(1.0, mean, spread)
        .transform([&](const JumpSpec& j) {
            const double z = (j.size_quantile(u) - mean) / spread;
            const double back = 0.5 * std::erfc(-z / std::numbers::sqrt2);
            return std::abs(back - u) <= 1e-13 + 1e-12 * u && near(j.impulse(3.0, 0.25), 3.0 * std::exp(0.25) - 3.0, 1e-15) ? fuzz::pass() : broken("quantile", back, u);
        })
        .value_or("refused");
}
// Whatever the arguments: a path of finite numbers or an error.
auto any_path_law(double x0, double T, std::int64_t steps, double growth) -> Verdict {
    const Function a = [growth](double x) { return growth * x * x * x; };
    const Function b = [](double x) { return x; };
    const std::uint64_t n = word(steps);
    const auto sound = [](const Result<SdePath>& p) {
        return p.transform([](const SdePath& q) { return std::ranges::all_of(q.values, [](double v) { return std::isfinite(v); }); }).value_or(true);
    };
    return holds(sound(euler_maruyama(a, b, x0, T, n, 1)) && sound(milstein(a, b, constant(1.0), x0, T, n, 1)) && sound(stochastic_heun(a, b, x0, T, n, 1)) && sound(srk(a, b, x0, T, n, 1)) &&
                     sound(weak_platen_rk2(a, b, x0, T, n, 1)) && sound(tamed_euler(a, b, x0, T, n, 1)) && sound(theta_euler(a, {}, b, x0, T, n, 1, 0.5)) &&
                     terminal_moments(a, b, {}, x0, T, n, 3, 1, false).transform([](const auto& m) { return std::isfinite(m.first) && std::isfinite(m.second); }).value_or(true),
                 "a value that is not finite");
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(1, 1'000'000'000);
    const auto start = fuzz::reals(-1.5, 1.5);
    const auto time = fuzz::reals(0.05, 2.0);
    const auto steps = fuzz::integers(1, 40);
    const auto rate = fuzz::reals(-0.5, 0.5);
    const auto noise = fuzz::reals(0.0, 0.6);
    const auto intensity = fuzz::mixed(fuzz::reals(0.0, 8.0), fuzz::reals(8.0, 200.0), 0.2);
    const auto theta = fuzz::reals(0.0, 1.0);
    return fuzz::Suite("fuzz: nimblecas.sde", 100)
        .function("euler_maruyama", steps_law, models(), start, time, steps, seed)
        .function("milstein", steps_law, models(), start, time, steps, seed)
        .function("stochastic_heun", steps_law, models(), start, time, steps, seed)
        .function("srk", geometric_law, rate, noise, seed)
        .function("tamed_euler", geometric_law, rate, noise, seed)
        .function("weak_platen_rk2", steps_law, models(), start, time, steps, seed)
        .function("euler_maruyama, normal steps", normal_law, time, seed)
        .function("euler_maruyama, any argument", any_path_law, fuzz::any_real(), fuzz::any_real(), fuzz::one_of(std::vector<std::int64_t>{0, 1, 5, 60, -1, 4'000'000'000'000}), fuzz::reals(-3.0, 3.0))
        .function("theta_euler", implicit_law, models(), start, fuzz::reals(0.05, 1.0), fuzz::integers(4, 40), seed, theta)
        .function("jump_theta_euler", implicit_law, models(), start, fuzz::reals(0.05, 1.0), fuzz::integers(4, 40), seed, theta)
        .function("simulate_terminal", ensemble_law, models(), start, time, steps, seed, fuzz::integers(0, 1))
        .function("terminal_moments", ensemble_law, models(), start, time, steps, seed, fuzz::integers(0, 1))
        .function("simulate_terminal_scheme", ensemble_law, models(), start, time, steps, seed, fuzz::integers(0, 4))
        .function("terminal_moments_scheme", ensemble_law, models(), start, time, steps, seed, fuzz::integers(0, 4))
        .function("simulate_terminal_jump", count_law, intensity, time, fuzz::integers(1, 6), seed)
        .function("terminal_estimate_jump", merton_law, rate, noise, fuzz::reals(0.0, 3.0), fuzz::reals(-0.4, 0.3), fuzz::reals(0.0, 0.4), seed)
        .function("jump_euler_maruyama", merton_law, rate, noise, fuzz::reals(0.0, 3.0), fuzz::reals(-0.4, 0.3), fuzz::reals(0.0, 0.4), seed)
        .function("merton_jumps", quantile_law, fuzz::mixed(fuzz::reals(0.001, 0.999), fuzz::magnitudes(-15.0, -2.0), 0.3), fuzz::reals(-1.0, 1.0), fuzz::reals(0.1, 2.0))
        .run();
}
