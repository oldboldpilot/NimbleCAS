// Fuzz tests for nimblecas.planar_green (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Maps go to the disc and back, their slopes are those of differences, kernels are symmetric, positive and harmonic, and harmonic functions are found from
// their boundary values.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.planar_green;
import nimblecas.railway;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Z = PlanePoint;
constexpr double kPi = std::numbers::pi;

auto verdict(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
template <class F, class... Ts>
auto checked(const std::string& name, F law, const Result<Ts>&... results) -> fuzz::Verdict {
    return zip_results(results...).transform(unpacked(std::move(law))).or_else([&](MathError e) { return Result<fuzz::Verdict>{std::format("{}: where a value was due: {}", name, to_string_view(e))}; }).value_or(std::nullopt);
}
auto unit(fuzz::Source& s) -> double { return (static_cast<double>(s.below(1'000'000)) + 0.5) / 1'000'000.0; }

struct Case {
    std::string name;
    Result<DiscMap> map;
    std::function<Z(fuzz::Source&)> point;  // inside, not close to the boundary
    Z outside;                               // a point beyond the boundary, for a field without a source inside
    std::vector<Z> corners = {};
};
auto case_from(fuzz::Source& s) -> Case {
    const double size = 0.5 + unit(s);
    const auto polar = [](fuzz::Source& r, double from, double to, double first, double last) { return std::polar(from + (to - from) * unit(r), first + (last - first) * unit(r)); };
    switch (s.below(9)) {
        case 0: return {"disc", disc_map({size, 1}, size), [=](fuzz::Source& r) { return Z{size, 1} + polar(r, 0, 0.9 * size, 0, 6); }, {size, 1 + 2 * size}};
        case 1: return {"half plane", half_plane_map(), [](fuzz::Source& r) { return Z{4 * unit(r) - 2, 0.1 + 2 * unit(r)}; }, {0.2, -1}};
        case 2: return {"strip", strip_map(size), [=](fuzz::Source& r) { return Z{2 * unit(r) - 1, size * (0.1 + 0.8 * unit(r))}; }, {0.2, -0.5}};
        case 3: return {"half strip", half_strip_map(size), [=](fuzz::Source& r) { return Z{size * (0.1 + 0.8 * unit(r)), 0.1 + unit(r)}; }, {0.2, -0.5}, {Z{0}, Z{size}}};
        case 4: {
            const double opening = 0.6 + 5 * unit(s);
            return {std::format("wedge {}", opening), wedge_map(opening), [=](fuzz::Source& r) { return polar(r, 0.4, 2, 0.1 * opening, 0.9 * opening); }, std::polar(1.0, (opening + 2 * kPi) / 2)};
        }
        case 5: {
            const double opening = 0.6 + 5 * unit(s);
            return {std::format("sector {}", opening), sector_map(opening, 1.5), [=](fuzz::Source& r) { return polar(r, 0.4, 1.3, 0.1 * opening, 0.9 * opening); }, {0, 2.2}};
        }
        case 6: return {"outside of a disc", disc_outside_map({1, 0}, size), [=](fuzz::Source& r) { return 1.0 + polar(r, 1.1 * size, 3 * size, 0, 6); }, {1, 0}};
        case 7: return {"outside of an ellipse", ellipse_outside_map(2 * size, size), [=](fuzz::Source& r) { return polar(r, 2.2 * size, 4 * size, 0, 6); }, {0.2, 0}};
        default: {
            const std::array<Z, 5> corners{Z{0, 0}, Z{1 + size, 0}, Z{1 + size, 1}, Z{0.5, 1 + size}, Z{0, 1}};
            return {"house", polygon_map(corners), [](fuzz::Source& r) { return Z{0.1 + 0.8 * unit(r), 0.1 + 0.8 * unit(r)}; }, {-0.5, 0.5}, {corners.begin(), corners.end()}};
        }
    }
}

auto maps(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Case c = case_from(s);
    const Z x = c.point(s);
    const Z y = c.point(s);
    if (std::abs(x - y) < 0.02) {
        return fuzz::skip();
    }
    const bool polygon = c.name == "house";
    const double error = polygon ? 1e-7 : 1e-10;
    const double h = 1e-3;
    const auto to = [&](Z z) { return c.map.and_then([&](const DiscMap& m) { return m.to_disc(z); }); };
    const auto g = [&](Z p, Z q) { return c.map.and_then([&](const DiscMap& m) { return conformal_green(m, p, q); }); };
    // Differences of the fourth order in the direction of a small complex step.
    const auto slope = zip_results(to(x + h), to(x - h), to(x + 2 * h), to(x - 2 * h)).transform(unpacked([&](Z a, Z b, Z d, Z e) { return (8.0 * (a - b) - (d - e)) / (12 * h); }));
    const auto back = to(x).and_then([&](Z w) { return c.map.and_then([&](const DiscMap& m) { return m.from_disc(w); }); });
    const auto told = c.map.and_then([&](const DiscMap& m) { return m.slope(x); });
    const auto way = checked(c.name, [&](Z w, Z z, Z a, Z b) { return verdict(std::abs(w) < 1 && std::abs(z - x) < error * (1 + std::abs(x)) && std::abs(a - b) < (polygon ? 1e-4 : 1e-7) * std::abs(a), std::format("{} at {} {}: back {} {}, slopes {} {}", c.name, x.real(), x.imag(), z.real(), z.imag(), std::abs(a), std::abs(b))); }, to(x), back, told, slope);
    if (way) {
        return way;
    }
    // Harmonic but for the source: the mean over four points around, with an error of h^4.
    const double step = 0.01 * std::min(1.0, std::abs(x - y));
    const auto around = zip_results(g(x + step, y), g(x - step, y), g(x + Z{0, step}, y), g(x - Z{0, step}, y)).transform(unpacked([](double a, double b, double d, double e) { return (a + b + d + e) / 4; }));
    const auto kernel = checked(c.name, [&](double a, double b, double mean, double radius, double close) {
        return verdict(a > 0 && std::abs(a - b) < error && std::abs(mean - a) < 1e-7 + (polygon ? 1e-6 : 0.0) && std::abs(close + std::log(1e-4) / (2 * kPi) - std::log(radius) / (2 * kPi)) < 1e-3, std::format("{}: {} {} {}, at the source {} for {}", c.name, a, b, mean, close + std::log(1e-4) / (2 * kPi), std::log(radius) / (2 * kPi)));
    }, g(x, y), g(y, x), around, c.map.and_then([&](const DiscMap& m) { return conformal_radius(m, y); }), g(y + 1e-4, y));
    if (kernel) {
        return kernel;
    }
    // The real part of 1 / (z - p) for a point p outside of the domain, which falls at infinity.
    const auto field = [&](Z z) { return (1.0 / (z - c.outside)).real(); };
    const auto found = c.map.and_then([&](const DiscMap& m) { return conformal_harmonic(m, field, x, c.corners, polygon ? 1e-7 : 1e-10); });
    return checked(c.name, [&](double u) { return verdict(std::abs(u - field(x)) < (polygon ? 1e-6 : 1e-8), std::format("{}: harmonic {} for {}", c.name, u, field(x))); }, found);
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto number = fuzz::mixed(fuzz::magnitudes(-2, 1, true), fuzz::any_real(), 0.2);
    const auto at = [](const Result<DiscMap>& m, double a, double b) { return m.and_then([&](const DiscMap& k) { return k.to_disc({a, b}); }); };
    const DiscMap half = half_plane_map();
    return fuzz::Suite("nimblecas.planar_green", 60)
        .function("disc_map", [=](double r, double a, double b) { return at(disc_map({a, 0}, r), a, b); }, number, number, number)
        .function("half_plane_map", [=](double a, double b) { return at(half_plane_map(), a, b); }, number, number)
        .function("strip_map", [=](double w, double a, double b) { return at(strip_map(w), a, b); }, number, number, number)
        .function("half_strip_map", [=](double w, double a, double b) { return at(half_strip_map(w), a, b); }, number, number, number)
        .function("wedge_map", [=](double w, double a, double b) { return at(wedge_map(w), a, b); }, fuzz::reals(-0.5, 7.0), number, number)
        .function("sector_map", [=](double w, double a, double b) { return at(sector_map(w, 2.0), a, b); }, fuzz::reals(-0.5, 7.0), number, number)
        .function("disc_outside_map", [=](double r, double a, double b) { return at(disc_outside_map({a, 0}, r), a, b); }, number, number, number)
        .function("ellipse_outside_map", [=](double p, double q, double a, double b) { return at(ellipse_outside_map(p, q), a, b); }, number, number, number, number)
        .function("polygon_map", [=](double a, double b) { return at(polygon_map(std::array{Z{0}, Z{1}, Z{a, b}}), 0.4, 0.1); }, fuzz::magnitudes(-1, 0.5, true), fuzz::magnitudes(-1, 0.5, true))
        .function("conformal_green", [=](double a, double b, double c) { return conformal_green(half, {a, b}, {c, 1}); }, number, number, number)
        .function("conformal_neumann_green", [=](double a, double b, double c) { return conformal_neumann_green(half, {a, b}, {c, 1}); }, number, number, number)
        .function("conformal_radius", [=](double a, double b) { return conformal_radius(half, {a, b}); }, number, number)
        .function("conformal_poisson_kernel", [=](double a, double b, double c) { return conformal_poisson_kernel(half, {a, b}, {c, 0}); }, number, number, number)
        .function("conformal_harmonic", [=](double a, double b) { return conformal_harmonic(half, [](Z y) { return 1 / (1 + y.real() * y.real()); }, {a, b}); }, number, number)
        .function("harmonic_measure", [=](double a, double b, double c, double d) { return harmonic_measure(half, {a, b}, c, d); }, number, number, number, number)
        .law("maps", maps, seeds)
        .run();
}
