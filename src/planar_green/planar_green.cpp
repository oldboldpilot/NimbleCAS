// NimbleCAS Green functions in the plane by conformal maps.
// @author Olumuyiwa Oluwasanmi

module nimblecas.planar_green;

import std;
import nimblecas.core;
import nimblecas.conformal_maps;
import nimblecas.quadrature;
import nimblecas.railway;

namespace nimblecas::green {
namespace {

using Z = PlanePoint;
constexpr double kPi = std::numbers::pi;
constexpr Z kI{0.0, 1.0};

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto finite(Z z) -> Result<Z> { return require(std::isfinite(z.real()) && std::isfinite(z.imag())).transform([&] { return z; }); }
auto positive(double v) -> bool { return v > 0.0 && std::isfinite(v); }

// A map onto the upper half plane by h, and from there to the disc by (h - i) / (h + i). Large h are divided out first.
struct HalfPlaneMap {
    std::function<Z(Z)> h;        // or 1 / h where that is `inverse`
    std::function<Z(Z)> h_slope;  // of the same function
    std::function<bool(Z)> inverted;
    std::function<Z(Z)> back;     // from the half plane
};
auto by_half_plane(HalfPlaneMap m) -> DiscMap {
    return {.to_disc = [m](Z z) {
                const Z h = m.h(z);
                return finite(m.inverted(z) ? (1.0 - kI * h) / (1.0 + kI * h) : (h - kI) / (h + kI));
            },
            .slope = [m](Z z) {
                // The derivative of (1 - i h) / (1 + i h) is -2 i / (1 + i h)^2, and of (h - i) / (h + i) it is 2 i / (h + i)^2.
                const Z h = m.h(z);
                const Z below = m.inverted(z) ? 1.0 + kI * h : h + kI;
                return finite((m.inverted(z) ? -2.0 : 2.0) * kI * m.h_slope(z) / (below * below));
            },
            .from_disc = [m](Z w) {
                // On the circle the image is real, and rounding must not bring it to the other side. Infinity is taken as a point far away.
                const Z to_one = 1.0 - w;
                const Z h = kI * (1.0 + w) / (std::abs(to_one) < 1e-15 ? Z{1e-15} : to_one);
                return finite(m.back({h.real(), h.imag() > 0.0 ? h.imag() : 0.0}));
            }};
}
auto never(Z) -> bool { return false; }
// z^p with the angle of z from 0 up to 2 pi, for points above the positive axis or on it.
auto power_from_zero(Z z, double p) -> Z {
    const double angle = std::arg(z);
    return std::polar(std::pow(std::abs(z), p), p * (angle < -1e-13 ? angle + 2.0 * kPi : std::max(angle, 0.0)));
}

// The u in the upper half of the unit disc with h = -(u + 1 / u) / 2, for h above the real axis or on it.
auto joukowski_root(Z h) -> Z {
    const Z root = std::sqrt(h - 1.0) * std::sqrt(h + 1.0);
    const Z large = std::abs(root - h) > std::abs(root + h) ? root - h : -root - h;
    return std::polar(1.0 / std::abs(large), std::abs(std::arg(large)));
}

// The points of the disc, those outside of it by rounding brought to the circle.
auto in_disc(const DiscMap& map, Z z) -> Result<Z> {
    return require(map.to_disc && map.slope && map.from_disc).and_then([&] { return finite(z); }).and_then(map.to_disc).and_then([](Z w) {
        return require(std::abs(w) <= 1.0 + 1e-12).transform([&] { return std::abs(w) > 1.0 ? w / std::abs(w) : w; });
    });
}
auto on_circle(const DiscMap& map, Z z) -> Result<Z> {
    return in_disc(map, z).and_then([](Z w) { return require(std::abs(w) > 1.0 - 1e-6).transform([&] { return w / std::abs(w); }); });
}

}  // namespace

auto disc_map(Z centre, double radius) -> Result<DiscMap> {
    return require(positive(radius)).and_then([&] { return finite(centre); }).transform([&](Z c) {
        return DiscMap{.to_disc = [=](Z z) { return finite((z - c) / radius); }, .slope = [=](Z) -> Result<Z> { return Z{1.0 / radius}; }, .from_disc = [=](Z w) { return finite(c + radius * w); }};
    });
}
auto half_plane_map() -> DiscMap {
    return by_half_plane({.h = [](Z z) { return z; }, .h_slope = [](Z) { return Z{1.0}; }, .inverted = never, .back = [](Z h) { return h; }});
}
auto strip_map(double width) -> Result<DiscMap> {
    return require(positive(width)).transform([&] {
        const double k = kPi / width;
        // exp(k z), and its inverse to the right, where it would be large.
        return by_half_plane({.h = [=](Z z) { return z.real() > 0.0 ? std::exp(-k * z) : std::exp(k * z); }, .h_slope = [=](Z z) { return z.real() > 0.0 ? -k * std::exp(-k * z) : k * std::exp(k * z); }, .inverted = [](Z z) { return z.real() > 0.0; }, .back = [=](Z h) { return std::log(h) / k; }});
    });
}
auto half_strip_map(double width) -> Result<DiscMap> {
    return require(positive(width)).transform([&] {
        const double k = kPi / width;
        const auto high = [=](Z z) { return k * z.imag() > 20.0; };
        // -cos(k z), which is -exp(-i k z) / 2 high above.
        return by_half_plane({.h = [=](Z z) { return high(z) ? -2.0 * std::exp(kI * k * z) : -std::cos(k * z); }, .h_slope = [=](Z z) { return high(z) ? -2.0 * kI * k * std::exp(kI * k * z) : k * std::sin(k * z); }, .inverted = high, .back = [=](Z h) { return -kI * std::log(joukowski_root(h)) / k; }});
    });
}
auto wedge_map(double opening) -> Result<DiscMap> {
    return require(opening > 0.0 && opening <= 2.0 * kPi).transform([&] {
        const double p = kPi / opening;
        return by_half_plane({.h = [=](Z z) { return power_from_zero(z, p); }, .h_slope = [=](Z z) { return p * power_from_zero(z, p) / z; }, .inverted = never, .back = [=](Z h) { return power_from_zero(h, 1.0 / p); }});
    });
}
auto sector_map(double opening, double radius) -> Result<DiscMap> {
    return require(opening > 0.0 && opening <= 2.0 * kPi && positive(radius)).transform([&] {
        const double p = kPi / opening;
        // To a half disc by the power, and from there by -(u + 1 / u) / 2.
        const auto half_disc = [=](Z z) { return power_from_zero(z / radius, p); };
        return by_half_plane({.h = [=](Z z) { const Z u = half_disc(z); return -2.0 * u / (1.0 + u * u); },
                              .h_slope = [=](Z z) { const Z u = half_disc(z); return -2.0 * (1.0 - u * u) / ((1.0 + u * u) * (1.0 + u * u)) * p * u / z; },
                              .inverted = [](Z) { return true; },
                              .back = [=](Z h) { return radius * power_from_zero(joukowski_root(h), 1.0 / p); }});
    });
}
auto disc_outside_map(Z centre, double radius) -> Result<DiscMap> {
    return require(positive(radius)).and_then([&] { return finite(centre); }).transform([&](Z c) {
        return DiscMap{.to_disc = [=](Z z) { return finite(radius / (z - c)); }, .slope = [=](Z z) { return finite(-radius / ((z - c) * (z - c))); }, .from_disc = [=](Z w) { return finite(c + radius / w); }};
    });
}
auto ellipse_outside_map(double a, double b) -> Result<DiscMap> {
    return require(positive(a) && b >= 0.0 && b <= a).and_then([&]() -> Result<DiscMap> {
        if (a == b) {
            return disc_outside_map(0.0, a);
        }
        // z = q + c^2 / q takes the outside of the circle with the radius (a + b) / 2 there.
        const double c = std::sqrt((a - b) * (a + b)) / 2.0;
        const double radius = (a + b) / 2.0;
        return DiscMap{.to_disc = [=](Z z) { return joukowski_inverse(z, c).and_then([&](Z q) { return finite(radius / q); }); },
                       .slope = [=](Z z) { return joukowski_inverse(z, c).and_then([&](Z q) { return finite(-radius / (q * q - c * c)); }); },
                       .from_disc = [=](Z w) { return joukowski(radius / w, c); }};
    });
}
auto polygon_map(std::span<const Z> vertices) -> Result<DiscMap> {
    return SchwarzChristoffel::make(vertices).transform([](const SchwarzChristoffel& made) {
        const auto map = std::make_shared<const SchwarzChristoffel>(made);
        return DiscMap{.to_disc = [map](Z z) { return map->inverse(z); }, .slope = [map](Z z) { return map->inverse(z).and_then([&](Z w) { return map->derivative(w); }).and_then([](Z d) { return finite(1.0 / d); }); }, .from_disc = [map](Z w) { return map->map(w); }};
    });
}

auto conformal_green(const DiscMap& map, Z x, Z s) -> Result<double> {
    return require(x != s).and_then([&] { return zip_results(in_disc(map, x), in_disc(map, s)); }).and_then(unpacked([](Z w, Z v) {
        // 1 - |(w - v) / (1 - conj(v) w)|^2 = (1 - |w|^2)(1 - |v|^2) / |1 - conj(v) w|^2 keeps the digits of small values.
        const double inside = (1.0 - std::norm(w)) * (1.0 - std::norm(v)) / std::norm(1.0 - std::conj(v) * w);
        const double g = -(inside < 0.5 ? std::log1p(-inside) / 2.0 : std::log(std::abs((w - v) / (1.0 - std::conj(v) * w)))) / (2.0 * kPi);
        return require(std::isfinite(g)).transform([&] { return std::max(0.0, g); });
    }));
}
auto conformal_neumann_green(const DiscMap& map, Z x, Z s) -> Result<double> {
    return require(x != s).and_then([&] { return zip_results(in_disc(map, x), in_disc(map, s)); }).and_then(unpacked([](Z w, Z v) {
        const double g = -(std::log(std::abs(w - v)) + std::log(std::abs(1.0 - std::conj(v) * w))) / (2.0 * kPi);
        return require(std::isfinite(g)).transform([&] { return g; });
    }));
}
auto conformal_radius(const DiscMap& map, Z s) -> Result<double> {
    return in_disc(map, s).and_then([&](Z w) { return map.slope(s).and_then([&](Z d) {
        const double r = (1.0 - std::norm(w)) / std::abs(d);
        return require(positive(r)).transform([&] { return r; });
    }); });
}
auto conformal_poisson_kernel(const DiscMap& map, Z x, Z y) -> Result<double> {
    return zip_results(in_disc(map, x), on_circle(map, y)).and_then(unpacked([&](Z w, Z v) {
        return map.slope(y).and_then([&](Z d) {
            const double p = (1.0 - std::norm(w)) / std::norm(v - w) * std::abs(d) / (2.0 * kPi);
            return require(std::isfinite(p)).transform([&] { return p; });
        });
    }));
}

auto conformal_harmonic(const DiscMap& map, const std::function<double(Z)>& g, Z x, std::span<const Z> breaks, double tolerance) -> Result<double> {
    return require(g && breaks.size() <= 50 && tolerance > 0.0).and_then([&] { return zip_results(in_disc(map, x), try_transform(breaks, [&](Z b) { return on_circle(map, b); })); }).and_then(unpacked([&](Z w, const std::vector<Z>& jumps) {
        // v = (t + w) / (1 + conj(w) t) takes the middle to w and the circle to itself, with a constant weight.
        return require(std::abs(w) < 1.0).and_then([&] {
            std::vector<double> angles;
            for (const Z b : jumps) {
                const double a = std::arg((b - w) / (1.0 - std::conj(w) * b));
                if (a > -kPi + 1e-12 && a < kPi - 1e-12) {
                    angles.push_back(a);
                }
            }
            std::ranges::sort(angles);
            angles.erase(std::unique(angles.begin(), angles.end()), angles.end());
            std::optional<MathError> failed;
            const auto integrand = [&](double a) {
                const Z t = std::polar(1.0, a);
                const Z v = (t + w) / (1.0 + std::conj(w) * t);
                const auto y = map.from_disc(v);
                std::ignore = y.or_else([&](MathError e) -> Result<Z> {
                    failed = e;
                    return std::unexpected(e);
                });
                return y.transform(g).value_or(0.0) / (2.0 * kPi);
            };
            const auto mean = integrate_adaptive(integrand, -kPi, kPi, {.absolute = tolerance, .relative = tolerance, .breakpoints = angles});
            return failed ? Result<double>{std::unexpected(*failed)} : mean.transform([](const QuadratureResult& v) { return v.value; });
        });
    }));
}
auto harmonic_measure(const DiscMap& map, Z x, Z a, Z b) -> Result<double> {
    return zip_results(in_disc(map, x), on_circle(map, a), on_circle(map, b)).and_then(unpacked([](Z w, Z from, Z to) {
        return require(std::abs(w) < 1.0).transform([&] {
            const auto turned = [&](Z v) { return (v - w) / (1.0 - std::conj(w) * v); };
            const double angle = std::arg(turned(to) / turned(from)) / (2.0 * kPi);
            return angle < 0.0 ? angle + 1.0 : angle;
        });
    }));
}

}  // namespace nimblecas::green
