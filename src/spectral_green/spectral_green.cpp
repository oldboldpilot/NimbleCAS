// NimbleCAS Green functions of many particles in equilibrium.
// @author Olumuyiwa Oluwasanmi

module nimblecas.spectral_green;

import std;
import nimblecas.core;
import nimblecas.quadrature;
import nimblecas.railway;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;
constexpr double kPi = std::numbers::pi;
constexpr Z kI{0.0, 1.0};

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto is_finite(Z z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto finite(Z z) -> Result<Z> { return require(is_finite(z), MathError::overflow).transform([&] { return z; }); }
auto finite(double v) -> Result<double> { return require(std::isfinite(v), MathError::overflow).transform([&] { return v; }); }
auto good_poles(std::span<const GreenPole> poles) -> bool {
    return std::ranges::all_of(poles, [](const GreenPole& p) { return is_finite(p.energy) && is_finite(p.weight) && p.order >= 1 && p.order <= 20; });
}

// The coefficient of h^k of exp(-(p + h) tau) / (1 + sign exp(-(p + h) / T)), for 0 <= tau <= 1 / T.
auto kernel_coefficient(Z p, int k, double sign, double temperature, double tau) -> Result<Z> {
    // For Re p < 0 both parts are multiplied by exp((p + h) / T), so that nothing overflows.
    const bool right = p.real() >= 0.0;
    const double rate = right ? -tau : 1.0 / temperature - tau;
    const double inner = (right ? -1.0 : 1.0) / temperature;
    const Z power = std::exp(p * inner);
    const Z bottom = right ? 1.0 + sign * power : power + sign;
    return require(std::abs(bottom) > 4e-16 * (1.0 + std::abs(p / temperature))).transform([&] {
        // The series of the quotient, term by term: q_j = (top_j - sum over i >= 1 of bottom_i q_(j - i)) / bottom_0.
        const Z front = std::exp(p * rate);
        std::vector<Z> quotient;
        double top = 1.0;
        for (const int j : std::views::iota(0, k + 1)) {
            Z sum = top;
            double factor = 1.0;
            for (const auto& [i, q] : std::views::enumerate(quotient | std::views::reverse)) {
                factor *= inner / static_cast<double>(i + 1);
                sum -= (right ? sign : 1.0) * power * factor * q;
            }
            quotient.push_back(sum / bottom);
            top *= rate / (j + 1);
        }
        return front * quotient.back();
    });
}
// T sum exp(-i w_n tau) R(i w_n) is minus that kernel, differentiated in the pole.
auto summed(std::span<const GreenPole> poles, Statistics kind, double temperature, double tau) -> Result<Z> {
    return try_fold(poles, Z{}, [&](Z sum, const GreenPole& p) { return kernel_coefficient(p.energy, p.order - 1, kind == Statistics::fermi ? 1.0 : -1.0, temperature, tau).transform([&](Z c) { return sum - p.weight * c; }); }).and_then([](Z v) { return finite(v); });
}

// Panels between the ends and the breakpoints.
auto good_spectrum(const Spectrum& a) -> bool {
    return a.density && a.from < a.to && std::ranges::all_of(a.breakpoints, [&](double b) { return b > a.from && b < a.to; });
}
auto corners(const Spectrum& a, std::initializer_list<double> more) -> std::vector<double> {
    std::vector<double> all = a.breakpoints;
    all.push_back(a.from);
    all.push_back(a.to);
    std::ranges::copy_if(more, std::back_inserter(all), [&](double v) { return v > a.from && v < a.to; });
    std::ranges::sort(all);
    const auto extra = std::ranges::unique(all);
    all.erase(extra.begin(), extra.end());
    return all;
}
auto integral(const Integrand& f, double from, double to) -> Result<double> {
    const auto within = [&](double relative) {
        const QuadratureOptions options{.absolute = relative * 1e-3, .relative = relative};
        return std::isfinite(from) && std::isfinite(to) ? integrate_endpoint_singular(f, from, to, options) : integrate_adaptive(f, from, to, options);
    };
    // Next to an end other than 0 where the density is infinite, the rounding of the energy itself leaves half of the digits.
    return within(1e-10).or_else([&](MathError e) { return e == MathError::not_converged ? within(1e-7) : Result<QuadratureResult>{std::unexpected(e)}; }).transform([](const QuadratureResult& r) { return r.value; });
}
auto over(const std::vector<double>& points, const Integrand& f, const std::function<bool(double, double)>& skipped) -> Result<double> {
    return try_fold(std::views::zip(points, points | std::views::drop(1)), 0.0, [&](double sum, const auto& panel) -> Result<double> {
        const auto [from, to] = panel;
        return skipped(from, to) ? Result<double>{sum} : integral(f, from, to).transform([&](double v) { return sum + v; });
    });
}

}  // namespace

auto occupation(Statistics kind, double energy, double temperature) -> Result<double> {
    const bool fermi = kind == Statistics::fermi;
    return require(std::isfinite(energy) && temperature >= 0.0 && std::isfinite(temperature) && (fermi || energy != 0.0)).and_then([&] {
        if (temperature == 0.0) {
            return Result<double>{energy > 0.0 ? 0.0 : energy == 0.0 ? 0.5 : fermi ? 1.0 : -1.0};
        }
        const double x = energy / temperature;
        return finite(fermi ? 1.0 / (std::exp(x) + 1.0) : 1.0 / std::expm1(x));
    });
}
auto matsubara_frequency(Statistics kind, std::int64_t n, double temperature) -> Result<double> {
    return require(temperature > 0.0 && std::isfinite(temperature)).and_then([&] { return finite((2.0 * static_cast<double>(n) + (kind == Statistics::fermi ? 1.0 : 0.0)) * kPi * temperature); });
}

auto pole_green(std::span<const GreenPole> poles, Z z) -> Result<Z> {
    return require(good_poles(poles) && is_finite(z) && std::ranges::none_of(poles, [&](const GreenPole& p) { return p.energy == z; })).and_then([&] {
        return finite(std::ranges::fold_left(poles, Z{}, [&](Z sum, const GreenPole& p) {
            const Z inverse = 1.0 / (z - p.energy);
            return sum + std::ranges::fold_left(std::views::iota(0, p.order), p.weight, [&](Z v, int) { return v * inverse; });
        }));
    });
}
auto matsubara_sum(std::span<const GreenPole> poles, Statistics kind, double temperature) -> Result<Z> {
    // G(-0) is -G(1/T - 0) for fermions and G(1/T - 0) for bosons.
    return require(good_poles(poles) && temperature > 0.0 && std::isfinite(temperature)).and_then([&] { return summed(poles, kind, temperature, 1.0 / temperature); }).transform([&](Z v) { return kind == Statistics::fermi ? -v : v; });
}
auto matsubara_time(std::span<const GreenPole> poles, Statistics kind, double temperature, double tau) -> Result<Z> {
    return require(good_poles(poles) && temperature > 0.0 && std::isfinite(temperature) && tau > 0.0 && tau < 1.0 / temperature).and_then([&] { return summed(poles, kind, temperature, tau); });
}

auto green_of_spectrum(const Spectrum& a, Z z) -> Result<Z> {
    if (z.imag() < 0.0) {
        return green_of_spectrum(a, std::conj(z)).transform([](Z g) { return std::conj(g); });
    }
    const double x = z.real();
    const double y = z.imag();
    const std::vector<double> known = good_spectrum(a) ? corners(a, {}) : std::vector<double>{};
    return require(good_spectrum(a) && is_finite(z) && (y > 0.0 || !std::ranges::contains(known, x))).and_then([&] {
        // Around x the density at x is taken out, up to half of the way to the next corner; its part has a closed form, with -i pi for y = 0.
        const double room = std::ranges::fold_left(known, 1.0, [&](double least, double c) { return std::min(least, std::abs(c - x) / 2.0); });
        const bool inside = x > a.from && x < a.to && y < room && room > 0.0;
        const double low = x - room;
        const double high = x + room;
        const std::vector<double> points = inside ? corners(a, {low, high}) : corners(a, {x});
        const auto near_x = [&](double from, double to) { return inside && from >= low && to <= high; };
        const auto part = [&](const std::function<double(Z)>& take) { return over(points, [&](double e) { return a.density(e) * take(1.0 / (z - e)); }, near_x); };
        const auto around = [&]() -> Result<Z> {
            if (!inside) {
                return Z{};
            }
            const double at = a.density(x);
            const auto rest = [&](const std::function<double(Z)>& take) {
                const auto f = [&](double u) { return ((a.density(x + u) - at) * take(1.0 / Z{-u, y})) + ((a.density(x - u) - at) * take(1.0 / Z{u, y})); };
                return integral(f, 0.0, room);
            };
            // log((y i + room) / (y i - room)) = -i (pi - 2 atan(y / room))
            return zip_results(rest([](Z v) { return v.real(); }), rest([](Z v) { return v.imag(); })).transform(unpacked([&](double re, double im) { return Z{re, im - at * (kPi - 2.0 * std::atan(y / room))}; }));
        };
        return zip_results(part([](Z v) { return v.real(); }), y == 0.0 ? Result<double>{0.0} : part([](Z v) { return v.imag(); }), around()).and_then(unpacked([](double re, double im, Z middle) { return finite(Z{re, im} + middle); }));
    });
}

auto time_of_spectrum(const Spectrum& a, Statistics kind, double temperature, double tau) -> Result<double> {
    return require(good_spectrum(a) && temperature > 0.0 && std::isfinite(temperature) && tau > 0.0 && tau < 1.0 / temperature).and_then([&] {
        const double beta = 1.0 / temperature;
        const double sign = kind == Statistics::fermi ? 1.0 : -1.0;
        const auto kernel = [&](double e) {
            const double bottom = kind == Statistics::fermi ? 1.0 + std::exp(-beta * std::abs(e)) : -std::expm1(-beta * std::abs(e));
            return e >= 0.0 ? std::exp(-e * tau) / bottom : sign * std::exp(e * (beta - tau)) / bottom;
        };
        return over(corners(a, {0.0}), [&](double e) { return -a.density(e) * kernel(e); }, [](double, double) { return false; });
    }).and_then([](double v) { return finite(v); });
}

auto free_density_of_states(int dimension, double mass, double energy) -> Result<double> {
    return require(dimension >= 1 && dimension <= 100 && mass > 0.0 && std::isfinite(mass) && std::isfinite(energy) && (energy != 0.0 || dimension > 2)).and_then([&] {
        const double half = dimension / 2.0;
        return energy <= 0.0 ? Result<double>{0.0} : finite(std::exp(half * std::log(mass / (2.0 * kPi)) + (half - 1.0) * std::log(energy) - std::lgamma(half)));
    });
}

auto equilibrium_components(Statistics kind, Z retarded, double w, double temperature) -> Result<EquilibriumComponents> {
    return require(is_finite(retarded)).and_then([&] { return occupation(kind, w, temperature); }).and_then([&](double n) {
        // -2 pi i A
        const Z line{0.0, 2.0 * retarded.imag()};
        const double sign = kind == Statistics::fermi ? 1.0 : -1.0;
        // 1 - f and 1 + b are the numbers for -w, up to the sign: no difference is taken.
        return occupation(kind, -w, temperature).and_then([&](double opposite) {
            EquilibriumComponents c{.retarded = retarded, .advanced = std::conj(retarded), .greater = sign * opposite * line, .lesser = -sign * n * line, .keldysh = {}, .feynman = {}, .dyson = {}};
            c.keldysh = c.greater + c.lesser;
            c.feynman = c.retarded + c.lesser;
            c.dyson = c.lesser - c.advanced;
            return require(is_finite(c.greater) && is_finite(c.lesser) && is_finite(c.keldysh), MathError::overflow).transform([&] { return c; });
        });
    });
}

}  // namespace nimblecas::green
