// Fuzz tests for nimblecas.tensor_green (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Each tensor is put into its equation by finite differences, stresses are those of the displacement, forces over closed surfaces are -1,
// walls are at rest and free surfaces free, and close to the force every flow is that of Stokes.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.linear_systems;
import nimblecas.matrix_functions;
import nimblecas.railway;
import nimblecas.tensor_green;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Z = std::complex<double>;
using Point = std::vector<double>;
using Field = std::vector<Z>;                                  // one column of a tensor
using Flow = std::function<Result<Field>(const Point&)>;
constexpr double kPi = std::numbers::pi;

auto verdict(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto indices(std::size_t n) { return std::views::iota(std::size_t{0}, n); }
auto length(const Point& x) -> double { return std::sqrt(std::inner_product(x.begin(), x.end(), x.begin(), 0.0)); }
auto column(const RealMatrix& m, std::size_t j) -> Field { return indices(m.rows()) | std::views::transform([&](std::size_t i) { return Z{m.at(i, j)}; }) | std::ranges::to<Field>(); }
auto column(const ZMatrix& m, std::size_t j) -> Field { return indices(m.rows()) | std::views::transform([&](std::size_t i) { return m(i, j); }) | std::ranges::to<Field>(); }
template <class F>
auto flow(const F& tensor, std::size_t j) -> Flow {
    return [=](const Point& x) { return tensor(x).transform([&](const auto& m) { return column(m, j); }); };
}
auto combined(const Field& a, Z w, const Field& b) -> Field { return std::views::zip_transform([&](Z x, Z y) { return x + w * y; }, a, b) | std::ranges::to<Field>(); }
auto size_of(const Field& a) -> double { return std::ranges::fold_left(a, 0.0, [](double s, Z v) { return std::max(s, std::abs(v)); }); }
auto unit(fuzz::Source& s) -> double { return (static_cast<double>(s.below(1'000'000)) + 0.5) / 1'000'000.0; }
auto point(fuzz::Source& s, std::size_t n) -> Point {
    Point x;
    for ([[maybe_unused]] const std::size_t i : indices(n)) {
        x.push_back((0.4 + unit(s)) * (s.chance(0.5) ? 1.0 : -1.0));
    }
    return x;
}

// Derivatives of the eighth order along one axis: of the first or the second order.
auto derivative(const Flow& f, std::size_t axis, double h, bool second) -> Flow {
    return [=](const Point& x) {
        constexpr std::array kFirst{4.0 / 5, -1.0 / 5, 4.0 / 105, -1.0 / 280};
        constexpr std::array kSecond{8.0 / 5, -1.0 / 5, 8.0 / 315, -1.0 / 560};
        const auto start = f(x).transform([&](Field v) {
            std::ranges::for_each(v, [&](Z& z) { z *= second ? -205.0 / 72 / (h * h) : 0.0; });
            return v;
        });
        return start.and_then([&](const Field& first) {
            return try_fold(indices(4), first, [&](const Field& sum, std::size_t k) {
                Point low = x;
                Point high = x;
                low[axis] -= h * static_cast<double>(k + 1);
                high[axis] += h * static_cast<double>(k + 1);
                const double w = second ? kSecond.at(k) / (h * h) : kFirst.at(k) / h;
                return zip_results(f(low), f(high)).transform(unpacked([&](const Field& a, const Field& b) { return combined(combined(sum, w, b), second ? w : -w, a); }));
            });
        });
    };
}
auto laplacian(const Flow& f, const Point& x, double h) -> Result<Field> {
    return try_fold(indices(x.size()), Field(x.size()), [&](const Field& sum, std::size_t axis) { return derivative(f, axis, h, true)(x).transform([&](const Field& d) { return combined(sum, 1.0, d); }); });
}
auto divergence(const Flow& f, double h) -> Flow {
    return [=](const Point& x) {
        return try_fold(indices(x.size()), Z{}, [&](Z sum, std::size_t axis) { return derivative(f, axis, h, false)(x).transform([&](const Field& d) { return sum + d[axis]; }); }).transform([](Z v) { return Field{v}; });
    };
}
auto gradient(const Flow& scalar, const Point& x, double h) -> Result<Field> {
    return try_transform(indices(x.size()), [&](std::size_t axis) { return derivative(scalar, axis, h, false)(x).transform([](const Field& d) { return d.front(); }); });
}

struct Balance {
    double shear = 1.0;
    double bulk = 0.0;  // of grad div, for a solid
    Z drag;
    Point stream;       // times the density
    bool pressure = true;
};
// -shear Laplacian(u) - bulk grad div u + drag u + stream . grad u + grad p = 0, and div u = 0 for a fluid.
auto balanced(const Flow& u, const Balance& b, const Point& x, std::size_t j, std::string_view what) -> fuzz::Verdict {
    const double h = 0.01 * length(x);
    const auto moved = [&]() -> Result<Field> {
        return try_fold(indices(b.stream.size()), Field(x.size()), [&](const Field& sum, std::size_t axis) { return derivative(u, axis, h, false)(x).transform([&](const Field& d) { return combined(sum, b.stream[axis], d); }); });
    };
    const Flow p = [&](const Point& y) { return stokes_pressure(y).transform([&](const std::vector<double>& v) { return Field{v[j]}; }); };
    const auto push = b.pressure ? gradient(p, x, h) : gradient(divergence(u, h), x, h).transform([&](const Field& g) { return combined(Field(x.size()), -b.bulk, g); });
    return zip_results(u(x), laplacian(u, x, h), moved(), push, divergence(u, h)(x)).transform(unpacked([&](const Field& v, const Field& l, const Field& m, const Field& g, const Field& d) {
        const Field rest = combined(combined(combined(g, -b.shear, l), 1.0, m), b.drag, v);
        const double r = length(x);
        const double size = size_of(v) * (b.shear + b.bulk) / (r * r) + size_of(g) + std::abs(b.drag) * size_of(v);
        return verdict(size_of(rest) < 1e-7 * size && (!b.pressure || std::abs(d.front()) < 1e-8 * size_of(v) / r), std::format("{}: {} of {}", what, size_of(rest), size));
    })).value_or(fuzz::Verdict{"an error where a value was due"});
}

auto equations(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 2 + s.below(2);
    const Point x = point(s, n);
    const std::size_t j = s.below(n);
    const double shear = 0.5 + unit(s);
    const double poisson = 0.9 * unit(s) - 0.45;
    const double k = 0.3 + 2 * unit(s);
    const ElasticSolid solid{.shear = shear, .poisson = poisson};
    const double bulk = shear / (1 - 2 * poisson);
    const double re = unit(s);
    const double im = 2 * unit(s) - 1;
    const Z drag{re, im};
    const Point stream = point(s, n);
    // One tensor for each case, since each takes many functions of Bessel.
    switch (s.below(5)) {
        case 0: return balanced(flow([&](const Point& y) { return kelvin_tensor(solid, y); }, j), {.shear = shear, .bulk = bulk, .pressure = false}, x, j, "Kelvin");
        case 1: return balanced(flow([&](const Point& y) { return stokes_tensor(shear, y); }, j), {.shear = shear}, x, j, "Stokes");
        case 2: return balanced(flow([&](const Point& y) { return brinkman_tensor(shear, drag, y); }, j), {.shear = shear, .drag = drag}, x, j, "Brinkman");
        case 3: return balanced(flow([&](const Point& y) { return elastic_wave_tensor(solid, 0.7, k, y); }, j), {.shear = shear, .bulk = bulk, .drag = -0.7 * k * k, .pressure = false}, x, j, "elastic waves");
        default: return balanced(flow([&](const Point& y) { return oseen_tensor(shear, 1.0, stream, y); }, j), {.shear = shear, .stream = stream}, x, j, "Oseen");
    }
}

// Very close to the force the drag, the inertia and the stream do not count.
auto near_the_force(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const double poisson = 0.9 * unit(s) - 0.45;
    Point x = point(s, 3);
    std::ranges::for_each(x, [](double& v) { v *= 1e-4; });
    const auto close = [&](const auto& a, const auto& b, std::string_view what) -> fuzz::Verdict {
        return zip_results(a, b).transform(unpacked([&](const auto& p, const auto& q) {
            double worst = 0.0;
            for (const std::size_t j : indices(3)) {
                worst = std::max(worst, size_of(combined(column(p, j), -1.0, column(q, j))) / size_of(column(q, j)));
            }
            return verdict(worst < 2e-3, std::format("{} near the force: {}", what, worst));
        })).value_or(fuzz::Verdict{"an error where a value was due"});
    };
    const auto stokes = stokes_tensor(1.5, x);
    // In the plane only up to a constant tensor: the difference is the same at two points.
    const Point flat{x[0], x[1]};
    const Point turned{-1.5 * x[1], 0.7 * x[0]};
    const auto alike = [&](const auto& tensor, std::string_view what) -> fuzz::Verdict {
        return zip_results(tensor(flat), stokes_tensor(1.5, flat), tensor(turned), stokes_tensor(1.5, turned)).transform(unpacked([&](const auto& p, const auto& q, const auto& a, const auto& b) {
            double worst = 0.0;
            for (const std::size_t j : indices(2)) {
                worst = std::max(worst, size_of(combined(combined(column(p, j), -1.0, column(q, j)), -1.0, combined(column(a, j), -1.0, column(b, j)))));
            }
            return verdict(worst < 1e-3, std::format("{} near the force in the plane: {}", what, worst));
        })).value_or(fuzz::Verdict{"an error where a value was due"});
    };
    for (const auto& v : {alike([](const Point& y) { return brinkman_tensor(1.5, {0.5, -1.0}, y); }, "Brinkman"), alike([](const Point& y) { return oseen_tensor(1.5, 1.0, std::array{1.0, 0.5}, y); }, "Oseen")}) {
        if (v) {
            return v;
        }
    }
    for (const auto& v : {close(brinkman_tensor(1.5, {0.5, -1.0}, x), stokes, "Brinkman"), close(oseen_tensor(1.5, 1.0, std::array{1.0, 0.5, -0.3}, x), stokes, "Oseen"), close(elastic_wave_tensor({1.5, poisson}, 1.0, 2.0, x), kelvin_tensor({1.5, poisson}, x), "waves"),
                          close(kelvin_tensor({1.5, 0.5}, x), stokes, "the incompressible solid")}) {
        if (v) {
            return v;
        }
    }
    return fuzz::pass();
}

// The traction lambda div(u) n + shear (grad u + grad u^T) n.
auto stress_of(const Flow& u, const ElasticSolid& solid, const Point& x, const Point& normal, double h) -> Result<Field> {
    const double lambda = 2 * solid.shear * solid.poisson / (1 - 2 * solid.poisson);
    return try_transform(indices(x.size()), [&](std::size_t axis) { return derivative(u, axis, h, false)(x); }).transform([&](const std::vector<Field>& d) {
        Z spread;
        for (const std::size_t i : indices(x.size())) {
            spread += d[i][i];
        }
        Field t;
        for (const std::size_t i : indices(x.size())) {
            Z sum = lambda * spread * normal[i];
            for (const std::size_t k : indices(x.size())) {
                sum += solid.shear * (d[k][i] + d[i][k]) * normal[k];
            }
            t.push_back(sum);
        }
        return t;
    });
}
auto stresses(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 2 + s.below(2);
    const ElasticSolid solid{.shear = 0.5 + unit(s), .poisson = 0.9 * unit(s) - 0.45};
    const Point x = point(s, n);
    Point normal = point(s, n);
    const double size = length(normal);
    std::ranges::for_each(normal, [&](double& v) { v /= size; });
    const std::size_t j = s.below(n);
    const auto told = traction_tensor(solid.poisson, x, normal).transform([&](const RealMatrix& m) { return column(m, j); });
    const auto found = stress_of(flow([&](const Point& y) { return kelvin_tensor(solid, y); }, j), solid, x, normal, 0.01 * length(x));
    const auto same = zip_results(told, found).transform(unpacked([](const Field& a, const Field& b) { return verdict(size_of(combined(a, -1.0, b)) < 1e-9 * size_of(a), std::format("stresses {} {}", a.front().real(), b.front().real())); })).value_or(fuzz::Verdict{"no stress"});
    if (same || n == 3) {
        return same;
    }
    // The force over a circle around a point that is not the origin.
    RealMatrix total(2, 2);
    for (const int k : std::views::iota(0, 64)) {
        const double angle = 2 * kPi * k / 64;
        const Point out{std::cos(angle), std::sin(angle)};
        const auto t = traction_tensor(solid.poisson, Point{0.2 + out.front(), 0.1 + out.back()}, out).value_or(total);
        for (const auto& [a, b] : std::views::zip(total.entries(), t.entries())) {
            a += b * 2 * kPi / 64;
        }
    }
    return verdict(std::abs(total.at(0, 0) + 1) < 1e-12 && std::abs(total.at(1, 1) + 1) < 1e-12 && std::abs(total.at(0, 1)) < 1e-12 && std::abs(total.at(1, 0)) < 1e-12, "the force over a circle");
}

auto half_spaces(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    Point x = point(s, 3);
    Point source = point(s, 3);
    x.back() = std::abs(x.back());
    source.back() = std::abs(source.back()) + 0.3;
    if (length({x[0] - source[0], x[1] - source[1], x[2] - source[2]}) < 0.4) {
        return fuzz::skip();
    }
    const std::size_t j = s.below(3);
    const Flow over_wall = flow([&](const Point& y) { return wall_stokes_tensor(1.3, y, source); }, j);
    // div u = 0, and the curl of its Laplacian, whose integral is the pressure, is 0.
    const double h = 0.02 * std::min(1.0, x.back());
    const Flow curved = [&](const Point& y) { return laplacian(over_wall, y, h); };
    const auto rest = zip_results(divergence(over_wall, h)(x), over_wall(x), over_wall({x[0], x[1], 0.0}), derivative(curved, 0, h, false)(x), derivative(curved, 1, h, false)(x), derivative(curved, 2, h, false)(x)).transform(unpacked([&](const Field& d, const Field& v, const Field& wall, const Field& a, const Field& b, const Field& c) {
        const double size = size_of(a) + size_of(b) + size_of(c);
        const double curl = std::abs(a[1] - b[0]) + std::abs(b[2] - c[1]) + std::abs(c[0] - a[2]);
        return verdict(std::abs(d.front()) < 1e-6 * (size_of(v) + 1e-3) / h && size_of(wall) < 1e-15 && curl < 1e-3 * (size + size_of(v)), std::format("over the wall: {} {} {} {}", std::abs(d.front()), size_of(wall), curl, size));
    })).value_or(fuzz::Verdict{"an error over the wall"});
    if (rest) {
        return rest;
    }
    const auto reciprocal = zip_results(wall_stokes_tensor(1.3, x, source), wall_stokes_tensor(1.3, source, x)).transform(unpacked([](const RealMatrix& a, const RealMatrix& b) {
        return verdict(std::ranges::all_of(indices(3), [&](std::size_t i) { return std::ranges::all_of(indices(3), [&](std::size_t k) { return std::abs(a.at(i, k) - b.at(k, i)) < 1e-13; }); }), "Lorentz' relation");
    })).value_or(fuzz::Verdict{"an error over the wall"});
    if (reciprocal) {
        return reciprocal;
    }
    // The loaded solid: its equation, and no stress on the surface.
    const ElasticSolid solid{.shear = 1.3, .poisson = 0.9 * unit(s) - 0.45};
    const Flow loaded = flow([&](const Point& y) { return surface_load_tensor(solid, y); }, j);
    if (const auto v = balanced(loaded, {.shear = solid.shear, .bulk = solid.shear / (1 - 2 * solid.poisson), .pressure = false}, {x[0], x[1], x[2] + 0.3}, j, "a loaded solid")) {
        return v;
    }
    const Point low{x[0], x[1], 0.05};
    return zip_results(stress_of(loaded, solid, low, {0, 0, 1}, 0.01), stress_of(loaded, solid, low, {1, 0, 0}, 0.01)).transform(unpacked([&](const Field& surface, const Field& across) {
        // Close under the surface the stress on it falls with the depth, but not that across it.
        return verdict(size_of(surface) < 0.3 * (size_of(across) + size_of(surface)) + 0.05, "a free surface");
    })).value_or(fuzz::Verdict{"an error in the solid"});
}

// The force inside of a solid with a free surface: its equation, the relation of Betti, and no stress on the surface, by the cubic through four depths.
auto inside_load(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 2 + s.below(2);
    Point x = point(s, n);
    Point source = point(s, n);
    x.back() = std::abs(x.back()) + 0.3;
    source.back() = std::abs(source.back()) + 0.5;
    if (std::sqrt(std::transform_reduce(x.begin(), x.end(), source.begin(), 0.0, std::plus{}, [](double a, double b) { return (a - b) * (a - b); })) < 0.4) {
        return fuzz::skip();
    }
    const std::size_t j = s.below(n);
    const ElasticSolid solid{.shear = 1.3, .poisson = 0.9 * unit(s) - 0.45};
    const Flow pushed = flow([&](const Point& y) { return half_space_tensor(solid, y, source); }, j);
    if (const auto v = balanced(pushed, {.shear = solid.shear, .bulk = solid.shear / (1 - 2 * solid.poisson), .pressure = false}, x, j, "a force inside")) {
        return v;
    }
    Point normal(n);
    normal.back() = 1.0;
    const auto at = [&](double depth) {
        Point low = x;
        low.back() = depth;
        return stress_of(pushed, solid, low, normal, 0.009);
    };
    return zip_results(half_space_tensor(solid, x, source), half_space_tensor(solid, source, x), at(0.04), at(0.08), at(0.12), at(0.16)).transform(unpacked([&](const RealMatrix& a, const RealMatrix& b, const Field& one, const Field& two, const Field& three, const Field& four) {
        double stress = 0.0;
        for (const auto& [p, q, r, t] : std::views::zip(one, two, three, four)) {
            stress = std::max(stress, std::abs(4.0 * p - 6.0 * q + 4.0 * r - t));
        }
        return verdict(a.minus(b.transposed()).norm1() < 1e-13 && stress < 0.02, std::format("on the surface {}", stress));
    })).value_or(fuzz::Verdict{"an error inside"});
}

// The stress over a half sphere under the load is the load.
auto load_is_carried(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const ElasticSolid solid{.shear = 1.0, .poisson = 0.9 * unit(s) - 0.45};
    const std::size_t j = s.below(3);
    const Flow loaded = flow([&](const Point& y) { return surface_load_tensor(solid, y); }, j);
    constexpr std::array kNodes{0.0694318442029737, 0.3300094782075719, 0.6699905217924281, 0.9305681557970263};
    constexpr std::array kWeights{0.1739274225687269, 0.3260725774312731, 0.3260725774312731, 0.1739274225687269};
    Field total(3);
    for (const int ring : std::views::iota(0, 8)) {
        for (const auto& [node, weight] : std::views::zip(kNodes, kWeights)) {
            const double z = (ring + node) / 8;
            const double flat = std::sqrt(1 - z * z);
            for (const int k : std::views::iota(0, 12)) {
                const double angle = 2 * kPi * (k + 0.5) / 12;
                const Point out{flat * std::cos(angle), flat * std::sin(angle), z};
                // Close to the surface the differences stay inside.
                const auto t = stress_of(loaded, solid, out, out, std::min(0.01, z / 5));
                total = combined(total, weight / 8 * 2 * kPi / 12, t.value_or(Field(3)));
            }
        }
    }
    Field want(3);
    want[j] = -1.0;
    return verdict(size_of(combined(total, -1.0, want)) < 1e-6, std::format("the load: {} {} {}", total[0].real(), total[1].real(), total[2].real()));
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto number = fuzz::mixed(fuzz::magnitudes(-3, 1, true), fuzz::any_real(), 0.2);
    const auto positive = fuzz::mixed(fuzz::magnitudes(-3, 1, false), fuzz::any_real(), 0.2);
    const auto values = [](const auto& r) { return r.transform([](const auto&) { return true; }); };
    return fuzz::Suite("nimblecas.tensor_green", 60)
        .function("kelvin_tensor", [=](double m, double v, double a, double b) { return values(kelvin_tensor({m, v}, std::array{a, b})); }, positive, fuzz::reals(-1.5, 1.0), number, number)
        .function("traction_tensor", [=](double v, double a, double b, double angle) { return values(traction_tensor(v, std::array{a, b}, std::array{std::cos(angle), std::sin(angle)})); }, fuzz::reals(-1.5, 1.0), number, number, fuzz::reals(-3.0, 3.0))
        .function("elastic_wave_tensor", [=](double v, double w, double a, double b) { return values(elastic_wave_tensor({1.0, v}, 1.0, w, std::array{a, b, 1.0})); }, fuzz::reals(-1.5, 1.0), positive, number, number)
        .function("stokes_tensor", [=](double m, double a, double b) { return values(stokes_tensor(m, std::array{a, b, 0.0, 0.0, 0.0})); }, positive, number, number)
        .function("stokes_pressure", [=](double a, double b) { return values(stokes_pressure(std::array{a, b})); }, number, number)
        .function("brinkman_tensor", [=](double re, double im, double a, double b) { return values(brinkman_tensor(1.0, {re, im}, std::array{a, b})); }, number, number, number, number)
        .function("oseen_tensor", [=](double m, double u, double a, double b) { return values(oseen_tensor(m, 1.0, std::array{u, 0.0}, std::array{a, b})); }, positive, number, number, number)
        .function("wall_stokes_tensor", [=](double a, double b, double h) { return values(wall_stokes_tensor(1.0, std::array{a, 0.0, b}, std::array{0.0, 0.0, h})); }, number, positive, positive)
        .function("surface_load_tensor", [=](double v, double a, double b) { return values(surface_load_tensor({1.0, v}, std::array{a, 0.0, b})); }, fuzz::reals(-1.5, 1.0), number, positive)
        .function("half_space_tensor", [=](double v, double a, double b, double c) { return values(half_space_tensor({1.0, v}, std::array{a, b}, std::array{0.0, c})); }, fuzz::reals(-1.5, 1.0), number, positive, positive)
        .law("equations", equations, seeds)
        .law("inside_load", inside_load, seeds)
        .law("near_the_force", near_the_force, seeds)
        .law("stresses", stresses, seeds)
        .law("half_spaces", half_spaces, seeds)
        .law("load_is_carried", load_is_carried, seeds)
        .run();
}
