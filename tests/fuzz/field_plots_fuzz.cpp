// Fuzz tests for nimblecas.field_plots (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Plots of arbitrary fields and functions are refused or sound. Lines and nets are read back from the scene and
// compared with the function they stand for.

import std;
import nimblecas.core;
import nimblecas.field_plots;
import nimblecas.fuzz;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.scene_fuzz;

using namespace nimblecas;
using namespace nimblecas::field_plots;
using namespace nimblecas::scene_fuzz;
using nimblecas::graphics::Point;
using Complex = std::complex<double>;

namespace {

auto any_field(fuzz::Source& s) -> Field {
    const double a = (s.unit() - 0.5) * 4.0;
    const double b = (s.unit() - 0.5) * 4.0;
    switch (s.below(7)) {
        case 0: return [a, b](double x, double y) { return a * x + b * y; };
        case 1: return [a, b](double x, double y) { return 1.0 / (x - a + y * b); };
        case 2: return [a](double x, double y) { return std::sin(3.0 * x * a) - y; };
        case 3: return [](double, double) { return std::numeric_limits<double>::quiet_NaN(); };
        case 4: return [a](double x, double y) { return std::log(x + a) * y; };
        case 5: return [](double, double) { return 0.0; };
        default: return [a](double x, double) { return std::exp(x * a * 300.0); };
    }
}
auto any_complex(fuzz::Source& s) -> ComplexFunction {
    const Complex c{(s.unit() - 0.5) * 3.0, (s.unit() - 0.5) * 3.0};
    switch (s.below(6)) {
        case 0: return [c](Complex z) { return z * z + c; };
        case 1: return [c](Complex z) { return (z - c) / (z + c); };
        case 2: return [](Complex z) { return std::exp(z); };
        case 3: return [c](Complex) { return c; };
        case 4: return [c](Complex z) { return std::exp(200.0 * z * c); };
        default: return [](Complex) { return Complex{std::numeric_limits<double>::quiet_NaN(), 0.0}; };
    }
}
auto any_area(fuzz::Source& s) -> Area {
    if (s.chance(0.1)) {
        const double a = any_number(s, any_spread(s));
        const double b = any_number(s, any_spread(s));
        return {a, b, -1.0, any_number(s, 5.0)};
    }
    const double x = (s.unit() - 0.5) * 4.0;
    const double y = (s.unit() - 0.5) * 4.0;
    const double w = 0.1 + 3.0 * s.unit();
    return {x, x + w, y, y + 0.1 + 3.0 * s.unit()};
}

auto draw(fuzz::Source& s, std::uint64_t kind) -> Result<Scene> {
    const Options o = any_options(s);
    const Area area = any_area(s);
    const auto field = [&] {
        Field u = any_field(s);
        return PlaneField{std::move(u), any_field(s)};
    };
    switch (kind) {
        case 0:
        case 1: {
            const PlaneField f = field();
            const bool streams = s.chance(0.5);
            const bool density = s.chance(0.5);
            const bool coloured = s.chance(0.5);
            return field_plot(f, area, {streams, density, coloured, s.chance(0.3) ? any_field(s) : Field{}}, o);
        }
        case 2: {
            const PlaneField f = field();
            const double length = s.unit() * 12.0;
            const std::size_t columns = 10 + s.below(40);
            return convolution_plot(f, area, {length, columns, 7, s.chance(0.5), {}}, o);
        }
        case 3: {
            const PlaneField f = field();
            const double scale = any_number(s, 2.0);
            return displacement_plot(f, area, scale, s.below(12), o);
        }
        case 4: {
            PlaneMesh mesh;
            const std::size_t n = s.below(8);
            for (std::size_t i = 0; i < n; ++i) {
                const double x = any_number(s, 5.0);
                mesh.points.push_back({x, any_number(s, 5.0)});
            }
            for (std::size_t i = 0; i < 6 && n > 0; ++i) {
                const std::size_t a = s.below(n);
                const std::size_t b = s.below(n);
                mesh.triangles.push_back({a, b, s.below(n + (s.chance(0.02) ? 1 : 0))});
            }
            mesh.values = s.chance(0.5) ? any_series(s, n) : std::vector<double>{};
            mesh.displacements = std::vector<Point>(s.chance(0.5) ? n : 0, Point{0.1, 0.2});
            return plane_mesh_plot(mesh, any_number(s, 2.0), o);
        }
        case 5: {
            std::vector<ComplexSeries> all(s.below(4));
            for (ComplexSeries& one : all) {
                one.label = any_words(s);
                const auto re = any_series(s, s.below(9));
                const auto im = any_series(s, re.size());
                std::ranges::transform(re, im, std::back_inserter(one.values), [](double a, double b) { return Complex{a, b}; });
                one.joined = s.chance(0.5);
            }
            return complex_list_plot(all, s.chance(0.5), o);
        }
        case 6: {
            std::vector<std::vector<Complex>> rows(s.below(5));
            const std::size_t width = s.below(5);
            for (auto& row : rows) {
                const auto re = any_series(s, width);
                std::ranges::transform(re, std::back_inserter(row), [](double a) { return Complex{a, 1.0 - a}; });
            }
            return complex_array_plot(rows, o);
        }
        case 7: {
            const auto f = any_complex(s);
            const auto part = static_cast<ComplexPart>(s.below(5));
            auto levels = s.chance(0.5) ? any_series(s, s.below(4)) : std::vector<double>{};
            return complex_contour_plot(f, area, part, std::move(levels), s.chance(0.5), o);
        }
        case 8: {
            const auto f = any_complex(s);
            return conformal_net_plot(f, area, s.below(20), o);
        }
        case 9: {
            const auto f = any_complex(s);
            return conformal_map_plot(f, area, s.below(10), o);
        }
        case 10: {
            const auto f = any_complex(s);
            return complex_region_plot([f](Complex z) { return std::abs(f(z)) < 1.0; }, area, o);
        }
        case 11: {
            const auto f = any_complex(s);
            const ComplexCurve curve = [f](double x) { return f({x, 0.5}); };
            return s.chance(0.5) ? re_im_plot(curve, area.x0, area.x1, o) : abs_arg_plot(curve, area.x0, area.x1, o);
        }
        case 12: {
            const std::size_t iterations = s.below(30);
            return mandelbrot_plot(area, {iterations, 10 + s.below(30)}, o);
        }
        default: {
            const double re = any_number(s, 2.0);
            const std::size_t iterations = s.below(30);
            return julia_plot({re, 0.2}, area, {iterations, 16 + s.below(20)}, o);
        }
    }
}

auto any_scene(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source first(static_cast<std::uint64_t>(seed));
    fuzz::Source second(static_cast<std::uint64_t>(seed));
    const std::uint64_t kind = first.below(14);
    std::ignore = second.below(14);
    const auto made = draw(first, kind);
    if (made != draw(second, kind)) {
        return "the same input gave two scenes";
    }
    return sound_scene(made);
}

// A table of a bilinear function gives the function back, everywhere inside and nowhere outside.
auto tables_give_the_function(double a, double b, double c, double d, double s, double t) -> fuzz::Verdict {
    const auto f = [=](double x, double y) { return a + b * x + c * y + d * x * y; };
    const auto grid = plot::sample_grid(f, -1.0, 2.0, 0.0, 5.0, 4, 6);
    const double x = -1.0 + 3.0 * s;
    const double y = 5.0 * t;
    return holds(grid.and_then(sampled_field2)
                     .transform([&](const Field& g) {
                         return std::abs(g(x, y) - f(x, y)) < 1e-12 * (std::abs(a) + 2 * std::abs(b) + 5 * std::abs(c) + 10 * std::abs(d) + 1e-300) + 1e-14 * std::abs(f(x, y)) &&
                                std::isnan(g(2.1, y)) && std::isnan(g(x, -0.1));
                     })
                     .value_or(false),
                 "another value");
}

// On the lines of an argument the function has it; f is a product of a few factors z - r, so arg f is smooth
// off the roots.
auto lines_have_the_argument(double re, double im, double level) -> fuzz::Verdict {
    const Complex root{re, im};
    const ComplexFunction f = [root](Complex z) { return (z - root) * (z + 1.7); };
    Options o;
    o.x_min = -1;
    o.x_max = 1;
    o.y_min = -1;
    o.y_max = 1;
    const auto data = complex_contour_plot(f, {}, ComplexPart::argument, {level}, false, o).transform(data_of).value_or(std::nullopt);
    if (!data) {
        return "no plot";
    }
    const Reader read{data->area, -1, 1, -1, 1};
    for (const auto& p : polygons_of(data->elements)) {
        if (!p.style.stroke) {
            continue;
        }
        for (const Point& corner : p.points) {
            const Point at = read(corner);
            const Complex z{at.x, at.y};
            const double off = std::remainder(std::arg(f(z)) - level, 2.0 * std::numbers::pi);
            // Within a cell of 1/60 of the plane the argument turns by at most that over the distance to the root.
            if (std::abs(off) > 0.1 * std::min(1.0, 0.02 / std::max(std::abs(z - root), 1e-3)) + 1e-6 && std::abs(z - root) > 0.05) {
                return std::format("the argument is {} off at ({}, {})", off, at.x, at.y);
            }
        }
    }
    return fuzz::pass();
}

// The corners of a moved net are the places of the net moved by the field.
auto nets_move_with_the_field(double a, double b, double scale) -> fuzz::Verdict {
    const PlaneField f{[a](double, double y) { return a * y; }, [b](double x, double) { return b * x * x; }};
    Options o;
    o.x_min = -4;
    o.x_max = 4;
    o.y_min = -4;
    o.y_max = 4;
    const auto data = displacement_plot(f, {}, scale, 5, o).transform(data_of).value_or(std::nullopt);
    if (!data) {
        return "no plot";
    }
    const Reader read{data->area, -4, 4, -4, 4};
    const auto cells = polygons_of(data->elements);
    if (cells.size() != 17) {
        return "not sixteen cells and a border";
    }
    for (std::size_t k = 0; k < 16; ++k) {
        const double x = -1.0 + 0.5 * static_cast<double>(k % 4);
        const double y = -1.0 + 0.5 * static_cast<double>(k / 4);
        const Point at = read(cells.at(k).points.at(0));
        if (std::hypot(at.x - x - scale * a * y, at.y - y - scale * b * x * x) > 1e-6) {
            return "a corner at another place";
        }
    }
    return fuzz::pass();
}

// The images of a net under z -> c z + d are straight and as long as |c| times the sides.
auto linear_maps_keep_shapes(double re, double im) -> fuzz::Verdict {
    const Complex c{re, im};
    if (std::abs(c) < 0.05) {
        return fuzz::skip();
    }
    Options o;
    o.x_min = -8;
    o.x_max = 8;
    o.y_min = -8;
    o.y_max = 8;
    const auto data = conformal_map_plot([c](Complex z) { return c * z; }, {}, 3, o).transform(data_of).value_or(std::nullopt);
    if (!data) {
        return "no plot";
    }
    const Reader read{data->area, -8, 8, -8, 8};
    const auto lines = polygons_of(data->elements);
    const bool good = lines.size() == 6 && std::ranges::all_of(lines, [&](const graphics::Polygon& p) {
        const Point a = read(p.points.front());
        const Point b = read(p.points.back());
        double length = 0.0;
        for (const auto& [u, v] : p.points | std::views::adjacent<2>) {
            const Point s = read(u);
            const Point t = read(v);
            length += std::hypot(t.x - s.x, t.y - s.y);
        }
        return std::abs(std::hypot(b.x - a.x, b.y - a.y) - 2.0 * std::abs(c)) < 1e-6 && std::abs(length - 2.0 * std::abs(c)) < 1e-6;
    });
    return holds(good, "a line that is bent or of another length");
}

// Streaks along a constant field to the right: neighbours in a row are far more alike than neighbours in a column.
auto streaks_run_with_the_field(std::int64_t seed) -> fuzz::Verdict {
    const PlaneField f{[](double, double) { return 1.0; }, [](double, double) { return 0.0; }};
    const auto data = convolution_plot(f, {}, {12.0, 60, static_cast<std::uint64_t>(seed), false, {}}, {.width = 200, .height = 160})
                          .transform(data_of)
                          .value_or(std::nullopt);
    if (!data || data->elements.empty()) {
        return "no plot";
    }
    const auto image = get_ref<graphics::Image>(data->elements.front().shape);
    if (!image) {
        return "no picture";
    }
    const auto& picture = image->get();
    double along = 0.0;
    double across = 0.0;
    const std::span pixels{picture.pixels};
    for (const auto& [low, high] : std::views::iota(std::size_t{0}, picture.rows) | std::views::adjacent<2>) {
        const auto row = pixels.subspan(low * picture.columns, picture.columns);
        const auto next = pixels.subspan(high * picture.columns, picture.columns);
        for (const auto& [a, b] : row | std::views::adjacent<2>) {
            along += std::abs(int{a.r} - int{b.r});
        }
        for (const auto& [a, b] : std::views::zip(row, next)) {
            across += std::abs(int{a.r} - int{b.r});
        }
    }
    return holds(across > 2.0 * along, "no streaks along the field");
}

// One kind of plot from random data: the number of its shapes.
auto of_kind(std::uint64_t kind) -> std::function<Result<std::size_t>(std::int64_t)> {
    return [kind](std::int64_t seed) {
        fuzz::Source s(static_cast<std::uint64_t>(seed));
        return draw(s, kind).transform([](const Scene& scene) { return scene.elements.size(); });
    };
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::integers(0, std::numeric_limits<std::int64_t>::max());
    const auto small = fuzz::reals(-3.0, 3.0);
    const auto unit = fuzz::reals(0.0, 1.0);
    return fuzz::Suite("nimblecas.field_plots")
        .law("plots_are_sound", any_scene, seeds)
        .law("tables_give_the_function", tables_give_the_function, small, small, small, small, unit, unit)
        .law("lines_have_the_argument", lines_have_the_argument, fuzz::reals(-0.9, 0.9), fuzz::reals(-0.9, 0.9), fuzz::reals(-3.1, 3.1))
        .law("nets_move_with_the_field", nets_move_with_the_field, fuzz::reals(-1, 1), fuzz::reals(-1, 1), fuzz::reals(-2, 2))
        .law("linear_maps_keep_shapes", linear_maps_keep_shapes, small, small)
        .law("streaks_run_with_the_field", streaks_run_with_the_field, seeds)
        .function("sampled_plane_field",
                  [](std::int64_t n, double x) {
                      const plot::Grid g{0, 1, 0, 1, 2, 2, std::vector<double>(static_cast<std::size_t>(n), 1.5)};
                      return sampled_plane_field(g, g).transform([x](const PlaneField& f) { return f.u(x, x); });
                  },
                  fuzz::integers(2, 6), unit)
        .function("plane_field_of",
                  [](double x, double y) {
                      return plane_field_of([](Complex z) { return z * z; }).transform([=](const PlaneField& f) { return f.v(x, y); });
                  },
                  small, small)
        .function("field_plot", of_kind(0), seeds)
        .function("convolution_plot", of_kind(2), seeds)
        .function("displacement_plot", of_kind(3), seeds)
        .function("plane_mesh_plot", of_kind(4), seeds)
        .function("complex_list_plot", of_kind(5), seeds)
        .function("complex_array_plot", of_kind(6), seeds)
        .function("complex_contour_plot", of_kind(7), seeds)
        .function("conformal_net_plot", of_kind(8), seeds)
        .function("conformal_map_plot", of_kind(9), seeds)
        .function("complex_region_plot", of_kind(10), seeds)
        .function("re_im_plot", of_kind(11), seeds)
        .function("mandelbrot_plot", of_kind(12), seeds)
        .function("julia_plot", of_kind(13), seeds)
        .function("abs_arg_plot",
                  [](double a, double b) {
                      return abs_arg_plot([](double x) { return Complex{x, 1.0 / x}; }, a, b).transform([](const Scene& c) { return c.elements.size(); });
                  },
                  small, small)
        .function("sampled_field2",
                  [](std::int64_t n, double x) {
                      return sampled_field2({0, 1, 0, 1, 2, static_cast<std::size_t>(n), std::vector<double>(6, 1.5)}).transform([x](const Field& f) { return f(x, x); });
                  },
                  fuzz::integers(0, 5), unit)
        .run();
}
