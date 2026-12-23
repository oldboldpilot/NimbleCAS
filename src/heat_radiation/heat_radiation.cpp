// @author Olumuyiwa Oluwasanmi

module nimblecas.heat_radiation;

import std;
import nimblecas.core;
import nimblecas.special;
import nimblecas.eigensolve;

namespace nimblecas {
namespace {

constexpr double kPi = std::numbers::pi;
constexpr double kPlanck = 6.62607015e-34;
constexpr double kLight = 299792458.0;
constexpr double kBoltzmann = 1.380649e-23;
constexpr double kSecond = kPlanck * kLight / kBoltzmann;  // Planck's second radiation constant, m K

auto domain() -> Result<double> { return make_error<double>(MathError::domain_error); }
auto positive(std::initializer_list<double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return x > 0 && std::isfinite(x); });
}
auto checked(bool good, double v) -> Result<double> { return good && std::isfinite(v) ? Result<double>{v} : domain(); }
auto emissive(double e) -> bool { return e > 0 && e <= 1; }
auto fourth(double t) -> double { return t * t * t * t; }
auto moderate(double v) -> bool { return v >= 1e-3 && v <= 1e3; }

// The part of the power at wavelengths up to that with x = c2 / (wavelength T):
// 15 / pi^4 times the integral of t^3 / (e^t - 1) from x to infinity.
auto part_below(double x) -> Result<double> {
    const double norm = 15 / fourth(kPi);
    if (x > 1) {
        double sum = 0;
        for (int n = 1; n * x < 745 && n <= 60; ++n) {
            sum += std::exp(-n * x) / n * (x * x * x + 3 * x * x / n + 6 * x / (n * n) + 6.0 / (n * n * n));
        }
        return norm * sum;
    }
    return debye(3, x).transform([&](double d) { return 1 - norm * x * x * x / 3 * d; });
}

auto span_of(const PlanePoint& a, const PlanePoint& b) -> double { return std::hypot(a.front() - b.front(), a.back() - b.back()); }
// Twice the signed area of the triangle, or 0 where that is only rounding, as for a common end.
auto turn(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> double {
    const double area = (b.front() - a.front()) * (c.back() - a.back()) - (b.back() - a.back()) * (c.front() - a.front());
    return std::abs(area) <= 1e-12 * span_of(a, b) * span_of(a, c) ? 0 : area;
}

auto good_enclosure(std::span<const RadiatingSurface> surfaces, const std::vector<std::vector<double>>& view) -> bool {
    const std::size_t n = surfaces.size();
    if (n == 0 || n > 200 || view.size() != n || !std::ranges::all_of(view, [&](const auto& row) { return row.size() == n; })) {
        return false;
    }
    for (std::size_t i = 0; const auto& [s, row] : std::views::zip(surfaces, view)) {
        const bool known = s.temperature ? *s.temperature >= 0 && std::isfinite(fourth(*s.temperature)) : std::isfinite(s.heat);
        if (!positive({s.area}) || !emissive(s.emissivity) || !known || !(std::abs(std::ranges::fold_left(row, 0.0, std::plus<>{}) - 1) <= 1e-6)) {
            return false;
        }
        for (const auto& [other, back, f] : std::views::zip(surfaces, view, row)) {
            if (!(f >= 0) || !(std::abs(s.area * f - other.area * back.at(i)) <= 1e-6 * std::max(s.area, other.area))) {
                return false;
            }
        }
        ++i;
    }
    return true;
}
auto good_pair(const RadiatingSurface& a, const RadiatingSurface& b) -> bool {
    return a.temperature && b.temperature && *a.temperature >= 0 && *b.temperature >= 0 && emissive(a.emissivity) && emissive(b.emissivity);
}

}  // namespace

auto blackbody_power(double temperature) -> Result<double> { return checked(temperature >= 0, kStefanBoltzmann * fourth(temperature)); }
auto spectral_power(double wavelength, double temperature) -> Result<double> {
    if (!positive({wavelength, temperature})) {
        return domain();
    }
    // By logarithms, since the fifth power of a short wavelength underflows where the exponential overflows.
    const double x = kSecond / wavelength / temperature;
    const double tail = x > 40 ? -x : -std::log(std::expm1(x));
    return checked(true, std::exp(std::log(2 * kPi * kPlanck) + 2 * std::log(kLight) - 5 * std::log(wavelength) + tail));
}
auto peak_wavelength(double temperature) -> Result<double> {
    // The zero of 5 (1 - exp(-x)) - x.
    return checked(positive({temperature}), kSecond / 4.965114231744276 / temperature);
}
auto band_fraction(double shortest, double longest, double temperature) -> Result<double> {
    if (!positive({temperature}) || !(shortest >= 0) || !(longest >= shortest)) {
        return domain();
    }
    const auto part = [&](double wavelength) {
        const double x = kSecond / wavelength / temperature;
        return wavelength == 0 || x > 800 ? Result<double>{0.0} : x < 1e-6 ? Result<double>{1.0} : part_below(x);
    };
    return part(longest).and_then([&](double all) { return part(shortest).and_then([&](double less) { return checked(true, std::max(0.0, all - less)); }); });
}

auto parallel_rectangles_view(double a, double b, double distance) -> Result<double> {
    const double x = a / distance;
    const double y = b / distance;
    if (!positive({a, b, distance}) || !moderate(x) || !moderate(y)) {
        return domain();
    }
    const double u = std::hypot(1, x);
    const double v = std::hypot(1, y);
    const double sum = std::log1p(x * x * y * y / (1 + x * x + y * y)) / 2 + x * v * std::atan(x / v) + y * u * std::atan(y / u) - x * std::atan(x) - y * std::atan(y);
    return checked(true, 2 / (kPi * x * y) * sum);
}
auto perpendicular_rectangles_view(double edge, double first, double second) -> Result<double> {
    const double w = first / edge;
    const double h = second / edge;
    if (!positive({edge, first, second}) || !moderate(w) || !moderate(h)) {
        return domain();
    }
    const double w2 = w * w;
    const double h2 = h * h;
    const double both = w2 + h2;
    const double r = std::sqrt(both);
    // a log(a (1 + both) / ((1 + a) both)) for a = w^2 and h^2.
    const auto share = [&](double a, double other) { return a * std::log1p(-other / ((1 + a) * both)); };
    const double logs = std::log1p(w2 * h2 / (1 + both)) + share(w2, h2) + share(h2, w2);
    return checked(true, (w * std::atan(1 / w) + h * std::atan(1 / h) - r * std::atan(1 / r) + logs / 4) / (kPi * w));
}
auto coaxial_disks_view(double radius1, double radius2, double distance) -> Result<double> {
    const double q = radius2 / radius1;
    const double z = distance / radius1;
    // F = (s - sqrt(s^2 - 4 q^2)) / 2, without the difference; s^2 - 4 q^2 = ((1 - q)^2 + z^2) ((1 + q)^2 + z^2).
    const double s = 1 + q * q + z * z;
    const double root = std::hypot(1 - q, z) * std::hypot(1 + q, z);
    return checked(positive({radius1, radius2, distance, q, z, s}), 2 * (q / (s + root)) * q);
}
auto segment_view(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c, const PlanePoint& d) -> Result<double> {
    const double size = span_of(a, b);
    if (!positive({size, span_of(c, d)}) || turn(a, b, c) * turn(a, b, d) < 0 || turn(c, d, a) * turn(c, d, b) < 0) {
        return domain();
    }
    // The strings that cross are the longer pair.
    const double one = span_of(a, c) + span_of(b, d);
    const double other = span_of(a, d) + span_of(b, c);
    const double view = std::abs(one - other) / (2 * size);
    return checked(std::isfinite(view), std::min(1.0, view));
}

auto solve_enclosure(std::span<const RadiatingSurface> surfaces, const std::vector<std::vector<double>>& view) -> Result<std::vector<SurfaceRadiation>> {
    using Out = std::vector<SurfaceRadiation>;
    if (!good_enclosure(surfaces, view)) {
        return make_error<Out>(MathError::domain_error);
    }
    // Heats alone fix the temperatures only up to a constant.
    if (std::ranges::none_of(surfaces, [](const RadiatingSurface& s) { return s.temperature.has_value(); })) {
        return make_error<Out>(MathError::division_by_zero);
    }
    const std::size_t n = surfaces.size();
    DenseMatrix a(n, n);
    ComplexVector b;
    for (std::size_t i = 0; const auto& [s, row] : std::views::zip(surfaces, view)) {
        const double reflected = s.temperature ? 1 - s.emissivity : 1;
        for (std::size_t j = 0; const double f : row) {
            a(i, j) = (i == j ? 1 : 0) - reflected * f;
            ++j;
        }
        b.emplace_back(s.temperature ? s.emissivity * kStefanBoltzmann * fourth(*s.temperature) : s.heat / s.area);
        ++i;
    }
    // A group of surfaces that sees no given temperature leaves the matrix singular.
    const auto solution = solve_conditioned(a, b);
    if (!solution || !(solution->amplification < 1e12)) {
        return make_error<Out>(MathError::division_by_zero);
    }
    Out out;
    for (const auto& [s, row, j] : std::views::zip(surfaces, view, solution->x)) {
        double incoming = 0;
        for (const auto& [f, other] : std::views::zip(row, solution->x)) {
            incoming += f * other.real();
        }
        const double heat = s.temperature ? s.area * (j.real() - incoming) : s.heat;
        const double power = j.real() + (1 - s.emissivity) / s.emissivity * heat / s.area;
        const double temperature = s.temperature.value_or(std::sqrt(std::sqrt(power / kStefanBoltzmann)));
        if (!std::isfinite(temperature) || !std::isfinite(heat)) {
            return make_error<Out>(MathError::domain_error);
        }
        out.push_back({.temperature = temperature, .radiosity = j.real(), .heat = heat});
    }
    return out;
}

auto two_surface_exchange(const RadiatingSurface& first, const RadiatingSurface& second, double view) -> Result<double> {
    if (!good_pair(first, second) || !positive({first.area, second.area, view}) || view > 1 || first.area * view > second.area * (1 + 1e-9)) {
        return domain();
    }
    const auto inner = [](const RadiatingSurface& s) { return (1 - s.emissivity) / s.emissivity / s.area; };
    return checked(true, kStefanBoltzmann * (fourth(*first.temperature) - fourth(*second.temperature)) / (inner(first) + 1 / first.area / view + inner(second)));
}
auto shielded_plates(const RadiatingSurface& first, const RadiatingSurface& second, std::span<const double> shields) -> Result<double> {
    if (!good_pair(first, second) || !std::ranges::all_of(shields, emissive)) {
        return domain();
    }
    const double resistance = std::ranges::fold_left(shields, 1 / first.emissivity + 1 / second.emissivity - 1, [](double sum, double e) { return sum + 2 / e - 1; });
    return checked(true, kStefanBoltzmann * (fourth(*first.temperature) - fourth(*second.temperature)) / resistance);
}
auto radiation_coefficient(double emissivity, double temperature1, double temperature2) -> Result<double> {
    return checked(emissive(emissivity) && temperature1 >= 0 && temperature2 >= 0, emissivity * kStefanBoltzmann * (temperature1 + temperature2) * (temperature1 * temperature1 + temperature2 * temperature2));
}

}  // namespace nimblecas
