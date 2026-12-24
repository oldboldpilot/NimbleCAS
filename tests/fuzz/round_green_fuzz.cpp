// Fuzz tests for nimblecas.round_green (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Kernels are symmetric and solve their equation by finite differences. A field whose source lies outside of the domain is given back by its own boundary
// data. Wedges without a wave number agree with the conformal map of the wedge, and those with one obey their conditions.

import std;
import nimblecas.core;
import nimblecas.free_green;
import nimblecas.fuzz;
import nimblecas.product_green;
import nimblecas.quadrature;
import nimblecas.railway;
import nimblecas.round_green;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Z = std::complex<double>;
using Point = std::vector<double>;
constexpr double kPi = std::numbers::pi;

auto verdict(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
template <class F, class... Ts>
auto checked(F law, const Result<Ts>&... results) -> fuzz::Verdict {
    return zip_results(results...).transform(unpacked(std::move(law))).or_else([](MathError e) { return Result<fuzz::Verdict>{std::format("where a value was due: {}", to_string_view(e))}; }).value_or(std::nullopt);
}
auto indices(std::size_t n) { return std::views::iota(std::size_t{0}, n); }
auto unit(fuzz::Source& s) -> double { return (static_cast<double>(s.below(1'000'000)) + 0.5) / 1'000'000.0; }
auto end_from(fuzz::Source& s) -> DomainEnd {
    const auto kind = static_cast<EndCondition>(s.below(3));
    return {.kind = kind, .film = kind == EndCondition::film ? 0.2 + 3 * unit(s) : 0.0};
}
auto direction(fuzz::Source& s, int n) -> Point {
    Point d;
    for ([[maybe_unused]] const std::size_t i : indices(static_cast<std::size_t>(n))) {
        d.push_back(2 * unit(s) - 1 + 1e-3);
    }
    const double size = std::sqrt(std::inner_product(d.begin(), d.end(), d.begin(), 0.0));
    std::ranges::for_each(d, [&](double& v) { v /= size; });
    return d;
}
auto scaled(Point d, double r) -> Point {
    std::ranges::for_each(d, [&](double& v) { v *= r; });
    return d;
}
auto distance(const Point& a, const Point& b) -> double { return std::sqrt(std::inner_product(a.begin(), a.end(), b.begin(), 0.0, std::plus{}, [](double p, double q) { return (p - q) * (p - q); })); }
auto sigma_from(fuzz::Source& s) -> Z {
    const std::uint64_t kind = s.below(4);
    const double size = 0.3 + 12 * unit(s);
    const double angle = kPi * (2 * unit(s) - 1);
    return kind == 0 ? Z{} : kind == 1 ? Z{size} : kind == 2 ? Z{-size} : std::polar(size, angle);
}
struct Case {
    RoundDomain domain;
    double low = 0.0;  // between these distances from the middle the points are not close to the boundary
    double high = 1.0;
};
auto case_from(fuzz::Source& s, int n) -> Case {
    const std::uint64_t kind = s.below(3);
    Case c{.domain = {.dimension = n, .at_inner = end_from(s), .at_outer = end_from(s)}, .low = 0.05, .high = 0.8};
    if (kind != 1) {
        c.domain.outer = 1.0;
    }
    if (kind != 0) {
        c.domain.inner = 0.3;
        c.low = 0.42;
        c.high = kind == 1 ? 1.5 : 0.8;
    }
    return c;
}

// -Laplacian(G) + sigma G from differences of the eighth order.
auto residual(const std::function<Result<Z>(const Point&)>& g, Z sigma, const Point& x, double h) -> Result<Z> {
    constexpr std::array kSecond{8.0 / 5, -1.0 / 5, 8.0 / 315, -1.0 / 560};
    return g(x).and_then([&](Z middle) {
        return try_fold(indices(x.size()), sigma * middle, [&](Z sum, std::size_t axis) {
            return try_fold(indices(4), sum + 205.0 / 72 * middle / (h * h), [&](Z all, std::size_t k) {
                Point low = x;
                Point high = x;
                low[axis] -= h * static_cast<double>(k + 1);
                high[axis] += h * static_cast<double>(k + 1);
                return zip_results(g(low), g(high)).transform(unpacked([&](Z a, Z b) { return all - kSecond.at(k) * (a + b) / (h * h); }));
            });
        });
    });
}

auto kernels(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const int n = 2 + static_cast<int>(s.below(3));
    const Case c = case_from(s, n);
    const Z sigma = sigma_from(s);
    const Point x = scaled(direction(s, n), c.low + (c.high - c.low) * unit(s));
    const Point y = scaled(direction(s, n), c.low + (c.high - c.low) * unit(s));
    const double r = distance(x, y);
    if (r < 0.1) {
        return fuzz::skip();
    }
    const auto here = round_green(c.domain, sigma, x, y);
    // Outside of a disc without flux there is none; and an eigenvalue may be close.
    if (here == std::unexpected(MathError::domain_error) || here.transform([](Z v) { return std::abs(v) > 100; }) == true) {
        return fuzz::skip();
    }
    const bool balanced = sigma == 0.0 && std::isfinite(c.domain.outer) && c.domain.at_outer.kind == EndCondition::slope && (c.domain.inner == 0.0 || c.domain.at_inner.kind == EndCondition::slope);
    const double volume = 2 * std::pow(kPi, n / 2.0) / std::tgamma(n / 2.0) / n * (1 - std::pow(c.domain.inner, n));
    const double h = std::min(0.01, r / 14);
    return checked([&](Z a, Z b, Z rest) {
        const double size = std::abs(a) + 0.1;
        const Z left = rest + (balanced ? 1 / volume : 0.0);
        return verdict(std::abs(a - b) < 1e-10 * size && std::abs(left) < 1e-9 * size / (h * h) + 1e-5 * size / (r * r), std::format("n {} from {} to {} sigma {} {}: {} and {}, the equation leaves {}", n, c.domain.inner, c.domain.outer, sigma.real(), sigma.imag(), a.real(), b.real(), std::abs(left)));
    }, here, round_green(c.domain, sigma, y, x), residual([&](const Point& p) { return round_green(c.domain, sigma, p, y); }, sigma, x, h));
}

// In the plane: the field of a source beyond the boundary by the integrals of its data over the circles.
auto boundary_data(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Case c = case_from(s, 2);
    const RoundDomain& d = c.domain;
    // Decaying fields only outside.
    const Z sigma = std::isinf(d.outer) ? Z{0.5 + 4 * unit(s)} : sigma_from(s);
    const Point x = scaled(direction(s, 2), c.low + (0.8 * std::min(1.0, c.high) - c.low) * unit(s));
    const Point beyond = scaled(direction(s, 2), std::isinf(d.outer) || (d.inner > 0 && s.chance(0.5)) ? 0.1 : 1.6);
    const auto field = [&](const Point& p) { return helmholtz_free(2, sigma, distance(p, beyond)); };
    // The slope along r by the kernel of two more dimensions.
    const auto slope = [&](const Point& p, double radius) {
        const double r = distance(p, beyond);
        const double along = ((p[0] - beyond[0]) * p[0] + (p[1] - beyond[1]) * p[1]) / radius;
        return helmholtz_free(4, sigma, r).transform([&](Z g) { return -2 * kPi * along * g; });
    };
    constexpr int kPoints = 256;
    const auto circle = [&](double radius, const DomainEnd& e, double outward) {
        return try_fold(std::views::iota(0, kPoints), Z{}, [&](Z sum, int k) {
            const Point y = scaled({std::cos(2 * kPi * k / kPoints), std::sin(2 * kPi * k / kPoints)}, radius);
            const auto data = zip_results(field(y), slope(y, radius)).transform(unpacked([&](Z u, Z v) { return e.kind == EndCondition::value ? u : outward * v + e.film * u; }));
            return zip_results(round_poisson_kernel(d, sigma, x, y), data).transform(unpacked([&](Z p, Z g) { return sum + p * g * 2.0 * kPi * radius / static_cast<double>(kPoints); }));
        });
    };
    const auto from_inner = d.inner > 0 ? circle(d.inner, d.at_inner, -1) : Result<Z>{Z{}};
    const auto from_outer = std::isfinite(d.outer) ? circle(d.outer, d.at_outer, 1) : Result<Z>{Z{}};
    const auto large = [](const Result<Z>& v) { return v == std::unexpected(MathError::domain_error) || v.transform([](Z z) { return std::abs(z) > 100; }) == true; };
    const bool balanced = sigma == 0.0 && std::isfinite(d.outer) && d.at_outer.kind == EndCondition::slope && (d.inner == 0.0 || d.at_inner.kind == EndCondition::slope);
    if (large(from_inner) || large(from_outer) || balanced) {
        return fuzz::skip();
    }
    return checked([&](Z a, Z b, Z u) { return verdict(std::abs(a + b - u) < 1e-9 * (1 + std::abs(a) + std::abs(b)), std::format("from {} to {} kinds {} {} sigma {} {}: {} for {}", d.inner, d.outer, static_cast<int>(d.at_inner.kind), static_cast<int>(d.at_outer.kind), sigma.real(), sigma.imag(), (a + b).real(), u.real())); }, from_inner, from_outer, field(x));
}

auto heat(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const int n = 2 + static_cast<int>(s.below(2));
    const RoundDomain d{.dimension = n, .outer = 1.0};
    const double a = 0.9 * unit(s);
    const double b = 0.9 * unit(s);
    const Point x = scaled(direction(s, n), a);
    const Point y = scaled(direction(s, n), b);
    const double t = std::pow(10.0, -3 + 3 * unit(s));
    const double most = std::pow(4 * kPi * t, -n / 2.0);
    return checked([&](double k, double back, const KernelBounds& bounds) { return verdict(std::abs(k - back) < 1e-9 * most && k >= bounds.lower - 1e-9 * most && k <= bounds.upper + 1e-9 * most, std::format("{} between {} and {}", k, bounds.lower, bounds.upper)); }, round_heat_kernel(d, t, x, y), round_heat_kernel(d, t, y, x), dirichlet_heat_bounds(n, t, distance(x, y), 1 - std::min(a, b)));
}

auto wedges(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const double opening = 0.3 + 5.9 * unit(s);
    const WedgePoint x{.r = 0.5 + unit(s), .angle = opening * (0.1 + 0.8 * unit(s))};
    const WedgePoint y{.r = 0.5 + unit(s), .angle = opening * (0.1 + 0.8 * unit(s))};
    const auto place = [](const WedgePoint& p) { return Point{p.r * std::cos(p.angle), p.r * std::sin(p.angle)}; };
    const double r = distance(place(x), place(y));
    if (r < 0.1) {
        return fuzz::skip();
    }
    // With u = 0 at the angle 0, and u = 0 or du/dn = 0 at the other side.
    const bool mixed = s.chance(0.5);
    const Wedge w{opening, EndCondition::value, mixed ? EndCondition::slope : EndCondition::value};
    const double m = kPi / opening / (mixed ? 2 : 1);
    const Z a = std::polar(std::pow(x.r, m), m * x.angle);
    const Z b = std::polar(std::pow(y.r, m), m * y.angle);
    const double plain = std::log(std::abs((a - std::conj(b)) / (a - b)));
    const double want = (mixed ? plain + std::log(std::abs((a + b) / (a + std::conj(b)))) : plain) / (2 * kPi);
    const auto still = checked([&](Z g) { return verdict(std::abs(g - want) < 1e-10, std::format("opening {}: {} for {}", opening, g.real(), want)); }, wedge_green(w, 0.0, x, y));
    if (still) {
        return still;
    }
    const Z sigma = sigma_from(s);
    const double h = std::min(0.01, r / 14);
    // Cartesian steps, with the angle in the wedge.
    const auto polar = [&](const Point& p) {
        const double angle = std::atan2(p[1], p[0]);
        return WedgePoint{.r = std::hypot(p[0], p[1]), .angle = angle < 0 ? angle + 2 * kPi : angle};
    };
    if (x.r * std::sin(std::min({x.angle, opening - x.angle, kPi / 2})) < 5 * h) {
        return fuzz::skip();
    }
    const auto g = [&](const Point& p) { return wedge_green(w, sigma, polar(p), y); };
    return checked([&](Z v, Z back, Z rest, Z wall) { const double size = std::abs(v) + 0.1; return verdict(std::abs(v - back) < 1e-10 * size && std::abs(rest) < 1e-9 * size / (h * h) + 1e-5 * size / (r * r) && std::abs(wall) < 1e-10 * size, std::format("opening {} sigma {} {}: the equation leaves {}, the wall {}", opening, sigma.real(), sigma.imag(), std::abs(rest), std::abs(wall))); }, g(place(x)), wedge_green(w, sigma, y, x), residual(g, sigma, place(x), h), wedge_green(w, sigma, {.r = x.r, .angle = 0.0}, y));
}

// Clamped plates: at rest on the boundary with its slope, symmetric, and positive.
auto plates(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const int n = 2 + static_cast<int>(s.below(4));
    const double a = 0.9 * unit(s);
    const double b = 0.9 * unit(s);
    const Point out = direction(s, n);
    const Point x = scaled(out, a);
    const Point y = scaled(direction(s, n), b);
    if (distance(x, y) < 0.05) {
        return fuzz::skip();
    }
    // Next to the boundary it falls like the square of the depth.
    const auto first = clamped_ball_green(1.0, scaled(out, 1 - 1e-4), y);
    const auto second = clamped_ball_green(1.0, scaled(out, 1 - 2e-4), y);
    const auto ball = checked([](double v, double back, double p, double q) { return verdict(v > 0 && std::abs(v - back) < 1e-12 * v && std::abs(q / p - 4) < 0.02, std::format("{} and {}, {} times", v, back, q / p)); }, clamped_ball_green(1.0, x, y), clamped_ball_green(1.0, y, x), first, second);
    if (ball) {
        return ball;
    }
    // -Laplacian of the kernel is one without a boundary condition, but harmonic but for its source: by differences of differences.
    const double h = std::min(0.02, distance(x, y) / 20);
    Point up = x;
    Point source = y;
    up.back() = std::abs(up.back()) + 0.3;
    source.back() = std::abs(source.back()) + 0.3;
    if (distance(up, source) < 0.4) {
        return fuzz::skip();
    }
    const auto kernel = [&](const Point& p) { return clamped_half_space_green(p, source).transform([](double v) { return Z{v}; }); };
    return checked([&](Z v, Z twice) { return verdict(std::abs(twice) < 1e-3 * std::max(v.real(), 0.01) + 1e-14 / std::pow(h, 4), std::format("two Laplacians leave {} of {}", std::abs(twice), v.real())); }, kernel(up), residual([&](const Point& p) { return residual(kernel, 0.0, p, h); }, 0.0, up, h));
}

auto cylinders(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const RoundDomain section{.dimension = 2, .outer = 1.0};
    const Interval height{.length = 0.7 + unit(s), .left = {}, .right = {.kind = s.chance(0.5) ? EndCondition::slope : EndCondition::value}};
    const auto place = [&] {
        Point p = scaled(direction(s, 2), 0.7 * unit(s));
        p.push_back(height.length * (0.1 + 0.8 * unit(s)));
        return p;
    };
    const Point x = place();
    const Point y = place();
    if (distance(x, y) < 0.15) {
        return fuzz::skip();
    }
    const Z sigma = s.chance(0.5) ? Z{} : Z{-5 * unit(s), 1.0};
    const auto wall = scaled({x[0], x[1]}, 1 / std::hypot(x[0], x[1]));
    const double h = std::min(0.01, x.back() / 5);
    return checked([&](Z v, Z back, Z rest, Z rim, Z floor) {
        const double size = std::abs(v) + 0.05;
        return verdict(std::abs(v - back) < 1e-9 * size && std::abs(rest) < 1e-8 * size / (h * h) + 1e-3 * size && std::abs(rim) < 1e-7 && std::abs(floor) < 1e-9, std::format("{} and {}, the equation leaves {}, the rim {}, the floor {}", v.real(), back.real(), std::abs(rest), std::abs(rim), std::abs(floor)));
    }, cylinder_green(section, height, sigma, x, y), cylinder_green(section, height, sigma, y, x), residual([&](const Point& p) { return cylinder_green(section, height, sigma, p, y); }, sigma, x, h), cylinder_green(section, height, sigma, Point{wall[0], wall[1], x.back()}, y), cylinder_green(section, height, sigma, Point{x[0], x[1], 0.0}, y));
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto number = fuzz::mixed(fuzz::magnitudes(-2, 1, true), fuzz::any_real(), 0.2);
    const auto inside = fuzz::magnitudes(-3, -0.1, true);
    const auto kinds = fuzz::integers(0, 3);
    const auto made = [](std::int64_t kind, double hole) { return RoundDomain{.dimension = 2, .inner = hole, .outer = 1.0, .at_inner = {static_cast<EndCondition>(kind), 1.0}, .at_outer = {static_cast<EndCondition>(kind), 1.0}}; };
    return fuzz::Suite("nimblecas.round_green", 40)
        .function("round_green", [=](std::int64_t k, double hole, double re, double a) { return round_green(made(k, hole), re, Point{a, 0.1}, Point{0.3, 0.4}); }, kinds, fuzz::magnitudes(-2, 0.1, false), number, inside)
        .function("round_poisson_kernel", [=](std::int64_t k, double re, double a, double angle) { return round_poisson_kernel(made(k, 0.0), re, Point{a, 0.1}, Point{std::cos(angle), std::sin(angle)}); }, kinds, number, inside, fuzz::reals(-3.0, 3.0))
        .function("round_heat_kernel", [=](std::int64_t k, double t, double a) { return round_heat_kernel(made(k, 0.0), t, Point{a, 0.1}, Point{0.3, 0.4}); }, kinds, number, inside)
        .function("clamped_ball_green", [](double radius, double a) { return clamped_ball_green(radius, Point{a, 0.1}, Point{0.3, 0.4}); }, number, inside)
        .function("clamped_half_space_green", [](double a, double b) { return clamped_half_space_green(Point{a, b}, Point{0.3, 0.4}); }, number, number)
        .function("wedge_green", [](double opening, std::int64_t k, double re, double a) { return wedge_green({opening, static_cast<EndCondition>(k), EndCondition::value}, re, {1.0, a}, {2.0, 0.1}); }, fuzz::reals(-0.5, 7.0), kinds, number, fuzz::reals(-0.5, 5.0))
        .function("wedge_heat_kernel", [](double opening, double t, double a) { return wedge_heat_kernel({opening}, t, {1.0, a}, {2.0, 0.1}); }, fuzz::reals(-0.5, 7.0), number, fuzz::reals(-0.5, 5.0))
        .function("cylinder_green", [=](std::int64_t k, double length, double re, double a) { return cylinder_green(made(k, 0.0), PeriodicLine{length}, re, Point{a, 0.1, 0.2}, Point{0.3, 0.4, 0.5}); }, kinds, fuzz::magnitudes(-0.5, 0.5, false), number, inside)
        .function("sphere_surface_green", [](double radius, double re, double angle) { return sphere_surface_green(radius, re, angle); }, number, number, fuzz::reals(-0.5, 4.0))
        .law("kernels", kernels, seeds)
        .law("boundary_data", boundary_data, seeds)
        .law("heat", heat, seeds)
        .law("wedges", wedges, seeds)
        .law("plates", plates, seeds)
        .law("cylinders", cylinders, seeds)
        .run();
}
