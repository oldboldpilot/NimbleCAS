// @author Olumuyiwa Oluwasanmi

module nimblecas.heat_conduction;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.scalar_root;
import nimblecas.special;
import nimblecas.pde_separation;

namespace nimblecas {
namespace {

constexpr double kPi = std::numbers::pi;

auto domain() -> Result<double> { return make_error<double>(MathError::domain_error); }
auto positive(std::initializer_list<double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return x > 0 && std::isfinite(x); });
}
// The value when it is finite and the arguments were good.
auto checked(bool good, double v) -> Result<double> { return good && std::isfinite(v) ? Result<double>{v} : domain(); }
auto good_shape(BodyShape s) -> bool { return s <= BodyShape::sphere; }

// exp(a) erfc(b) for a <= b^2, b >= 0, without overflow.
auto scaled_erfc(double a, double b) -> double {
    if (b < 20) {
        return std::exp(a) * std::erfc(b);
    }
    // The asymptotic series of erfc, whose terms fall for b >= 20 to below 1e-16.
    double term = 1;
    double sum = 1;
    for (int k = 1; k < 10; ++k) {
        term *= -(2 * k - 1) / (2 * b * b);
        sum += term;
    }
    return std::exp(a - b * b) * sum / (b * std::sqrt(kPi));
}

struct FinConstants {
    double m = 0.0;
    double base = 0.0;  // the section at the base
    double biot = 0.0;
};
auto fin_constants(const Fin& f) -> Result<FinConstants> {
    const double rim = f.shape == FinShape::annular ? f.base_radius : 1;
    if (f.shape > FinShape::annular || !positive({f.length, f.thickness, f.conductivity, f.coefficient, rim})) {
        return make_error<FinConstants>(MathError::domain_error);
    }
    const bool pin = f.shape == FinShape::pin;
    const double biot = f.coefficient * f.thickness / f.conductivity / (pin ? 4 : 2);
    const double base = pin ? kPi * f.thickness * f.thickness / 4 : f.shape == FinShape::annular ? 2 * kPi * rim * f.thickness : f.thickness;
    const double m = std::sqrt((pin ? 4 : 2) * f.coefficient / f.conductivity / f.thickness);
    return biot <= 0.1 && positive({m, base}) ? Result<FinConstants>{{.m = m, .base = base, .biot = biot}} : make_error<FinConstants>(MathError::domain_error);
}
// The efficiency of a ring from r1 to r2 with an insulated rim, by Bessel functions. For large m r1 it is a straight fin.
auto ring_efficiency(double m, double r1, double r2) -> Result<double> {
    const double a = m * r1;
    const double b = m * r2;
    if (b > 600) {
        return a > 600 ? checked(true, std::tanh(b - a) * 2 * a / (b - a) / (b + a)) : make_error<double>(MathError::not_implemented);
    }
    std::array<double, 6> v{};
    return try_for_each(std::initializer_list<std::pair<std::reference_wrapper<double>, Result<double>>>{
             {v.at(0), bessel_k(1, a)}, {v.at(1), bessel_i(1, b)}, {v.at(2), bessel_i(1, a)}, {v.at(3), bessel_k(1, b)}, {v.at(4), bessel_i(0, a)}, {v.at(5), bessel_k(0, a)}}, [&](const auto& entry) -> Result<void> {
        const auto& [slot, value] = entry;
        return value.transform([&](const auto& value) { slot.get() = value; });
    }).and_then([&]() -> Result<double> {
        const auto& [k1a, i1b, i1a, k1b, i0a, k0a] = v;
        return checked(true, 2 * a / (b - a) / (b + a) * (k1a * i1b - i1a * k1b) / (i0a * k1b + k0a * i1b));
    });
}

// The function whose zeros are the roots, without poles.
auto characteristic(BodyShape shape, double biot, double z) -> Result<double> {
    if (shape == BodyShape::plate) {
        return z * std::sin(z) - biot * std::cos(z);
    }
    if (shape == BodyShape::sphere) {
        return z * std::cos(z) + (biot - 1) * std::sin(z);
    }
    return bessel_j(1, z).and_then([&](double j1) { return bessel_j(0, z).transform([&](double j0) { return z * j1 - biot * j0; }); });
}
// The interval with exactly the k-th root, k >= 1. At its end is the root for an infinite Biot number.
auto root_interval(BodyShape shape, double biot, std::size_t k) -> Result<std::array<double, 2>> {
    const double n = static_cast<double>(k);
    if (shape == BodyShape::plate) {
        return std::array{(n - 1) * kPi, (n - 0.5) * kPi};
    }
    if (shape == BodyShape::sphere) {
        // The first root is near sqrt(3 Bi) for small numbers, above sqrt(Bi), and 0 is no root.
        return std::array{k > 1 ? (n - 1) * kPi : std::min(1.0, std::sqrt(biot)), n * kPi};
    }
    const auto hi = bessel_j_zero(0, k);
    const auto lo = k > 1 ? bessel_j_zero(1, k - 1) : Result<double>{0.0};
    return hi && lo ? Result<std::array<double, 2>>{{*lo, *hi}} : make_error<std::array<double, 2>>(MathError::domain_error);
}

auto series(BodyShape shape, double biot, double fourier, double position, std::size_t terms) -> Result<TransientResponse> {
    return transient_roots(shape, biot, terms).and_then([&](const auto& roots) -> Result<TransientResponse> {
        TransientResponse out{.heat = 1};
        for (const double z : roots) {
            double weight = 0;  // of the term in the temperature at the middle
            double mean = 0;    // of its shape over the body
            double here = 0;
            const double s = std::sin(z);
            const double c = std::cos(z);
            const double x = z * position;
            if (shape == BodyShape::plate) {
                weight = 2 * s / (z + s * c);
                mean = s / z;
                here = std::cos(x);
            } else if (shape == BodyShape::sphere) {
                // sin z - z cos z = Bi sin z at a root, which keeps the digits for small ones.
                const double rest = std::isinf(biot) ? s - z * c : biot * s;
                weight = 2 * rest / (z - s * c);
                mean = 3 * rest / (z * z * z);
                here = x < 1e-4 ? 1 - x * x / 6 : std::sin(x) / x;
            } else {
                const auto j0 = bessel_j(0, z);
                const auto j1 = bessel_j(1, z);
                const auto jx = bessel_j(0, x);
                if (!j0 || !j1 || !jx) {
                    return make_error<TransientResponse>(MathError::domain_error);
                }
                weight = 2 / z * *j1 / (*j0 * *j0 + *j1 * *j1);
                mean = 2 * *j1 / z;
                here = *jx;
            }
            const double decay = weight * std::exp(-z * z * fourier);
            out.temperature += decay * here;
            out.heat -= decay * mean;
        }
        return std::isfinite(out.temperature) && std::isfinite(out.heat) ? Result<TransientResponse>{out} : make_error<TransientResponse>(MathError::domain_error);
    });
}
auto good_transient(BodyShape shape, double biot, double fourier, double position) -> bool {
    return good_shape(shape) && ((biot >= 1e-4 && biot <= 1e6) || biot == std::numeric_limits<double>::infinity()) && fourier >= 0 && std::isfinite(fourier) && position >= 0 && position <= 1;
}

}  // namespace

auto layer_resistance(BodyShape shape, double inner, double outer, double conductivity, double extent) -> Result<double> {
    const bool good = good_shape(shape) && positive({conductivity, extent, outer - inner}) && std::isfinite(inner) && (shape == BodyShape::plate || inner > 0);
    if (!good) {
        return domain();
    }
    const double thickness = outer - inner;
    return checked(true, shape == BodyShape::plate      ? thickness / conductivity / extent
                         : shape == BodyShape::cylinder ? std::log1p(thickness / inner) / (2 * kPi * conductivity * extent)
                                                        : thickness / inner / outer / (4 * kPi * conductivity));
}
auto film_resistance(double coefficient, double area) -> Result<double> { return checked(positive({coefficient, area}), 1 / coefficient / area); }
auto series_resistance(std::span<const double> resistances) -> Result<double> {
    const bool good = !resistances.empty() && std::ranges::all_of(resistances, [](double r) { return r >= 0; });
    return checked(good, std::ranges::fold_left(resistances, 0.0, std::plus<>{}));
}
auto parallel_resistance(std::span<const double> resistances) -> Result<double> {
    const bool good = !resistances.empty() && std::ranges::all_of(resistances, [](double r) { return r >= 0 && std::isfinite(r); });
    return checked(good, 1 / std::ranges::fold_left(resistances, 0.0, [](double sum, double r) { return sum + 1 / r; }));
}
auto critical_insulation_radius(BodyShape shape, double conductivity, double coefficient) -> Result<double> {
    return checked(positive({conductivity, coefficient}) && (shape == BodyShape::cylinder || shape == BodyShape::sphere), (shape == BodyShape::sphere ? 2 : 1) * conductivity / coefficient);
}
auto source_temperature(BodyShape shape, double size, double source, double conductivity, double surface, double position) -> Result<double> {
    const double dimensions = 1 + static_cast<double>(shape);
    return checked(good_shape(shape) && positive({size, conductivity}) && std::abs(position) <= size, surface + source * (size - position) * (size + position) / (2 * dimensions * conductivity));
}

auto shape_factor(ShapeFactor kind, double a, double b, double c) -> Result<double> {
    switch (kind) {
        case ShapeFactor::buried_sphere:
            return checked(positive({a, b}) && b > a / 2, 2 * kPi * a / (1 - a / (4 * b)));
        case ShapeFactor::buried_cylinder:
            return checked(positive({a, b, c}) && b > a / 2 && c >= 10 * a, 2 * kPi * c / std::acosh(2 * b / a));
        case ShapeFactor::two_cylinders:
            return checked(positive({a, b, c}) && c > (a + b) / 2, 2 * kPi / std::acosh((4 * c * c - a * a - b * b) / (2 * a * b)));
        case ShapeFactor::eccentric:
            return checked(positive({a, b}) && c >= 0 && c < (b - a) / 2, 2 * kPi / std::acosh((a * a + b * b - 4 * c * c) / (2 * a * b)));
        case ShapeFactor::disk_on_medium:
            return checked(positive({a}), 2 * a);
        case ShapeFactor::cube_edge:
            return checked(positive({a}), 0.54 * a);
        case ShapeFactor::cube_corner:
            return checked(positive({a}), 0.15 * a);
    }
    return domain();
}

auto fin_performance(const Fin& fin) -> Result<FinPerformance> {
    return fin_constants(fin).and_then([&](const FinConstants& c) -> Result<FinPerformance> {
        double area = 0;
        Result<double> efficiency = 0.0;
        // The tip exchanges heat as the sides of a small further length would.
        const double longer = fin.length + (fin.shape == FinShape::pin ? fin.thickness / 4 : fin.thickness / 2);
        const double ml = c.m * longer;
        if (fin.shape == FinShape::triangular) {
            const double x = 2 * c.m * fin.length;
            area = 2 * std::hypot(fin.length, fin.thickness / 2);
            // I1(x) / I0(x) = 1 - 1/(2x) - 1/(8x^2) - 1/(8x^3) - .. for large x.
            efficiency = x > 600 ? checked(true, (1 - (0.5 + (0.125 + 0.125 / x) / x) / x) * 2 / x)
                                 : bessel_i(1, x).and_then([&](double i1) { return bessel_i(0, x).transform([&](double i0) { return 2 / x * i1 / i0; }); });
        } else if (fin.shape == FinShape::annular) {
            const double r1 = fin.base_radius;
            area = 2 * kPi * longer * (2 * r1 + longer);
            efficiency = ring_efficiency(c.m, r1, r1 + longer);
        } else {
            area = (fin.shape == FinShape::pin ? kPi * fin.thickness : 2) * longer;
            efficiency = std::tanh(ml) / ml;
        }
        return efficiency.and_then([&](const auto& efficiency) -> Result<FinPerformance> {
            const double heat = efficiency * fin.coefficient * area;
            const FinPerformance out{.area = area, .efficiency = efficiency, .heat = heat, .effectiveness = heat / (fin.coefficient * c.base), .biot = c.biot};
            return positive({out.efficiency, out.heat, out.effectiveness}) ? Result<FinPerformance>{out} : make_error<FinPerformance>(MathError::domain_error);
        });
    });
}
auto finned_surface_efficiency(double fin_area, double total_area, double fin_efficiency) -> Result<double> {
    return checked(fin_area >= 0 && total_area >= fin_area && positive({total_area}) && fin_efficiency >= 0 && fin_efficiency <= 1, 1 - fin_area / total_area * (1 - fin_efficiency));
}

auto fin_temperature(FinTip tip, double m, double length, double x, double value) -> Result<double> {
    if (tip > FinTip::fixed || !positive({m, length}) || !(x >= 0) || !std::isfinite(x) || !(x <= length || tip == FinTip::infinite) || !std::isfinite(value) || (tip == FinTip::convective && value < 0)) {
        return domain();
    }
    if (tip == FinTip::infinite) {
        return std::exp(-m * x);
    }
    // cosh and sinh of m (L - x) over the same of m L, with the factor exp(-m x) taken out of both.
    const double back = std::exp(-2 * m * (length - x));
    const double whole = std::exp(-2 * m * length);
    const double fall = std::exp(-m * x);
    if (tip == FinTip::fixed) {
        // The part of the tip: sinh(m x) / sinh(m L).
        const double rise = std::exp(-m * (length - x)) * std::expm1(-2 * m * x) / std::expm1(-2 * m * length);
        return checked(true, fall * std::expm1(-2 * m * (length - x)) / std::expm1(-2 * m * length) + value * rise);
    }
    const double ratio = tip == FinTip::convective ? value : 0;
    return checked(true, fall * ((1 + back) + ratio * (1 - back)) / ((1 + whole) + ratio * (1 - whole)));
}
auto fin_heat(FinTip tip, double m, double length, double value) -> Result<double> {
    if (tip > FinTip::fixed || !positive({m, length}) || !std::isfinite(value) || (tip == FinTip::convective && value < 0)) {
        return domain();
    }
    const double t = std::tanh(m * length);
    switch (tip) {
        case FinTip::infinite:
            return 1.0;
        case FinTip::insulated:
            return checked(true, t);
        case FinTip::convective:
            return checked(true, (t + value) / (1 + value * t));
        default:
            return checked(t > 0, 1 / t - value / std::sinh(m * length));
    }
}

auto biot_number(double coefficient, double size, double conductivity) -> Result<double> { return checked(positive({coefficient, size, conductivity}), coefficient * size / conductivity); }
auto fourier_number(double diffusivity, double time, double size) -> Result<double> {
    return checked(positive({diffusivity, size}) && time >= 0, diffusivity * time / size / size);
}
auto lumped_response(double biot, double fourier) -> Result<double> { return checked(biot >= 0 && biot <= 0.1 && fourier >= 0, std::exp(-biot * fourier)); }

auto half_space_jump(const HalfSpace& body, double x, double time) -> Result<double> {
    return checked(positive({body.conductivity, body.diffusivity, time}) && x >= 0, std::erfc(x / (2 * std::sqrt(body.diffusivity * time))));
}
auto half_space_flux(const HalfSpace& body, double flux, double x, double time) -> Result<double> {
    const double depth = std::sqrt(body.diffusivity * time);
    if (!positive({body.conductivity, body.diffusivity, time, depth}) || !(x >= 0) || !std::isfinite(x)) {
        return domain();
    }
    // The difference is positive, though its terms cancel for large z.
    const double z = std::min(x / (2 * depth), 1e3);
    const double shape = std::exp(-z * z) / std::sqrt(kPi) - z * std::erfc(z);
    return checked(true, 2 * flux * depth / body.conductivity * std::max(0.0, shape));
}
auto half_space_film(const HalfSpace& body, double coefficient, double x, double time) -> Result<double> {
    const double depth = std::sqrt(body.diffusivity * time);
    if (!positive({body.conductivity, body.diffusivity, time, depth, coefficient}) || !(x >= 0) || !std::isfinite(x)) {
        return domain();
    }
    const double z = std::min(x / (2 * depth), 1e3);
    const double b = coefficient * depth / body.conductivity;
    // Beyond 1e8 the surface has the temperature of the fluid to all digits.
    return checked(std::isfinite(b), b > 1e8 ? std::erfc(z) : std::max(0.0, std::erfc(z) - scaled_erfc(b * (2 * z + b), z + b)));
}
auto contact_temperature(const HalfSpace& first, double temperature1, const HalfSpace& second, double temperature2) -> Result<double> {
    const double e1 = first.conductivity / std::sqrt(first.diffusivity);
    const double e2 = second.conductivity / std::sqrt(second.diffusivity);
    return checked(positive({first.conductivity, first.diffusivity, second.conductivity, second.diffusivity, e1, e2, e1 + e2}), temperature1 + e2 / (e1 + e2) * (temperature2 - temperature1));
}

auto transient_roots(BodyShape shape, double biot, std::size_t count) -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    if (!good_transient(shape, biot, 0, 0) || count == 0 || count > 1000) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out;
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, count + 1)), [&](std::size_t k) -> Result<void> {
        return root_interval(shape, biot, k).and_then([&](const std::array<double, 2>& ends) -> Result<double> {
            const auto& [lo, hi] = ends;
            return std::isinf(biot) ? Result<double>{hi} : bracketed_zero([&](double z) { return characteristic(shape, biot, z); }, lo, hi);
        }).transform([&](const auto& root) { out.push_back(root); });
    }).and_then([&]() -> Result<Out> { return std::move(out); });
}

auto transient_response(BodyShape shape, double biot, double fourier, double position) -> Result<TransientResponse> {
    if (!good_transient(shape, biot, fourier, position)) {
        return make_error<TransientResponse>(MathError::domain_error);
    }
    if (fourier < 1e-4) {
        return make_error<TransientResponse>(MathError::not_implemented);
    }
    // exp(-z^2 Fo) < 1e-15 after the last term, where z grows by pi.
    const auto terms = static_cast<std::size_t>(std::sqrt(35 / fourier) / kPi) + 2;
    return series(shape, biot, fourier, position, terms);
}
auto heisler_response(BodyShape shape, double biot, double fourier, double position) -> Result<TransientResponse> {
    return good_transient(shape, biot, fourier, position) && fourier >= 0.2 ? series(shape, biot, fourier, position, 1) : make_error<TransientResponse>(MathError::domain_error);
}

}  // namespace nimblecas
