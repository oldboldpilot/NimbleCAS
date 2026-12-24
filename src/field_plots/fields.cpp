// Vector fields: arrows, stream lines, streaks and moved nets.
// @author Olumuyiwa Oluwasanmi

module nimblecas.field_plots;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.rng;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::field_plots {

using graphics::Color;
using graphics::Point;
using graphics::Style;

namespace {

constexpr double kHole = std::numeric_limits<double>::quiet_NaN();

auto usable(double v) -> bool { return std::abs(v) <= 1e300; }

// The length by a square root alone, which every platform rounds in the same way.
auto size_of(double u, double v) -> double {
    const double most = std::max(std::abs(u), std::abs(v));
    if (!(most > 0.0) || !std::isfinite(most)) {
        return std::isfinite(u) && std::isfinite(v) ? 0.0 : kHole;
    }
    const double a = u / most;
    const double b = v / most;
    return most * std::sqrt(a * a + b * b);
}

auto scalar_of(const PlaneField& f, const Field& scalar) -> Field {
    return scalar ? scalar : Field{[f](double x, double y) { return size_of(f.u(x, y), f.v(x, y)); }};
}

auto sound_field(const PlaneField& f) -> Result<void> { return require_that(f.u && f.v); }

auto axis_place(double v, double lo, double hi, std::size_t count) -> std::optional<std::pair<std::size_t, double>> {
    const double t = (0.5 * v - 0.5 * lo) / (0.5 * hi - 0.5 * lo) * static_cast<double>(count - 1);
    if (!(t >= -1e-9 && t <= static_cast<double>(count - 1) + 1e-9)) {
        return std::nullopt;
    }
    const double cell = std::clamp(std::floor(t), 0.0, static_cast<double>(count - 2));
    return std::pair{static_cast<std::size_t>(cell), std::clamp(t - cell, 0.0, 1.0)};
}

}  // namespace

auto usual_range(std::span<const double> values) -> std::optional<std::array<double, 2>> {
    std::vector<double> v;
    std::ranges::copy_if(values, std::back_inserter(v), [](double x) { return usable(x); });
    if (v.empty()) {
        return std::nullopt;
    }
    std::ranges::sort(v);
    const auto cut = static_cast<std::ptrdiff_t>(v.size() / 25);
    const double low = *std::next(v.begin(), cut);
    const double high = *std::next(v.rbegin(), cut);
    const double spread = high - low;
    return spread > 0.0 && v.back() - v.front() > 8.0 * spread
               ? std::array{std::max(v.front(), low - spread), std::min(v.back(), high + spread)}
               : std::array{v.front(), v.back()};
}

auto require_that(bool right, MathError error) -> Result<void> { return right ? Result<void>{} : make_error<void>(error); }

auto sound_area(const Area& a) -> Result<void> {
    return require_that(usable(a.x0) && usable(a.x1) && usable(a.y0) && usable(a.y1) && a.x0 < a.x1 && a.y0 < a.y1);
}

auto rows_for(const Area& area, const Options& options, std::size_t columns) -> std::size_t {
    // About as many as make the cells square on the page.
    const double shape = options.true_shape ? (0.5 * area.y1 - 0.5 * area.y0) / (0.5 * area.x1 - 0.5 * area.x0)
                                            : std::max(options.height - 40.0, 20.0) / std::max(options.width - 50.0, 20.0);
    return static_cast<std::size_t>(std::clamp(std::floor(static_cast<double>(columns) * shape + 0.5003), 8.0, 1000.0));
}

auto sampled_field2(const plot::Grid& grid) -> Result<Field> {
    // The checks of a grid that contour_lines makes.
    return plot::contour_lines(grid, 0.0).transform([&](const auto&) {
        return Field{[grid](double x, double y) {
            const auto across = axis_place(x, grid.x0, grid.x1, grid.columns);
            const auto along = axis_place(y, grid.y0, grid.y1, grid.rows);
            if (!across || !along) {
                return kHole;
            }
            const auto& [i, s] = *across;
            const auto& [j, t] = *along;
            const auto row = [&](std::size_t k) { return std::lerp(grid.at(i, k), grid.at(i + 1, k), s); };
            return std::lerp(row(j), row(j + 1), t);
        }};
    });
}

auto sampled_plane_field(const plot::Grid& u, const plot::Grid& v) -> Result<PlaneField> {
    return zip_results(sampled_field2(u), sampled_field2(v)).transform(unpacked([](const Field& a, const Field& b) {
        return PlaneField{a, b};
    }));
}

auto plane_field_of(const ComplexFunction& f) -> Result<PlaneField> {
    return require_that(static_cast<bool>(f)).transform([&] {
        return PlaneField{[f](double x, double y) { return f({x, y}).real(); }, [f](double x, double y) { return f({x, y}).imag(); }};
    });
}

auto field_plot(const PlaneField& f, const Area& area, const FieldLook& look, const Options& options) -> Result<Scene> {
    return sound_field(f)
        .and_then([&] { return sound_area(area); })
        .and_then([&] { return plot::sample_grid(scalar_of(f, look.scalar), area.x0, area.x1, area.y0, area.y1, 160, 120); })
        .and_then([&](plot::Grid grid) {
            const auto [low, high] = usual_range(grid.values).value_or(std::array{0.0, 1.0});
            const auto held = [low, high](double v) { return usable(v) ? std::clamp(v, low, high) : v; };
            plot::FieldLayer layer{f.u, f.v, area.x0, area.x1, area.y0, area.y1, look.streams, {}, {}};
            if (look.coloured) {
                layer.color_by = [held, scalar = scalar_of(f, look.scalar)](double x, double y) { return held(scalar(x, y)); };
            }
            plot::Plot out(options);
            if (look.density) {
                std::ranges::transform(grid.values, grid.values.begin(), held);
                out.heat_map(std::move(grid));
                layer.color = look.coloured ? std::nullopt : std::optional{Color{255, 255, 255, 220}};
            }
            return out.field(std::move(layer)).render();
        });
}

// --- Line integral convolution ------------------------------------------------------------------------------

namespace {

struct Streaks {
    std::size_t columns{0};
    std::size_t rows{0};
    std::vector<std::uint8_t> noise;  // row by row from the bottom

    // The noise at a place in cells. The small shift keeps a place that lies on a border by symmetry off it, so
    // that the last bit of a coordinate does not choose the cell.
    [[nodiscard]] auto at(double x, double y) const -> std::optional<int> {
        const double i = std::floor(x + 1.37e-5);
        const double j = std::floor(y + 1.71e-5);
        if (!(i >= 0.0 && j >= 0.0 && i < static_cast<double>(columns) && j < static_cast<double>(rows))) {
            return std::nullopt;
        }
        const auto row = std::span{noise}.subspan(static_cast<std::size_t>(j) * columns, columns);
        return int{row[static_cast<std::size_t>(i)]};
    }
};

}  // namespace

auto convolution_plot(const PlaneField& f, const Area& area, const ConvolutionOptions& how, const Options& options) -> Result<Scene> {
    return sound_field(f)
        .and_then([&] { return sound_area(area); })
        .and_then([&] { return require_that(how.length >= 1.0 && how.columns >= 16); })
        .and_then([&] { return require_that(how.length <= 100.0 && how.columns <= 720, MathError::not_implemented); })
        .and_then([&] {
            Streaks field{how.columns, rows_for(area, options, how.columns), {}};
            Rng rng = Rng::seeded(how.seed);
            for (std::size_t k = 0; k < field.columns * field.rows; ++k) {
                field.noise.push_back(static_cast<std::uint8_t>(rng.next_u64() >> 56));
            }
            const double wide = (area.x1 - area.x0) / static_cast<double>(field.columns);
            const double tall = (area.y1 - area.y0) / static_cast<double>(field.rows);
            const auto heading = [&](double x, double y) -> std::optional<Point> {
                const double px = area.x0 + wide * x;
                const double py = area.y0 + tall * y;
                const double u = f.u(px, py) / wide;
                const double v = f.v(px, py) / tall;
                const double size = size_of(u, v);
                return size > 0.0 && usable(size) ? std::optional{Point{u / size, v / size}} : std::nullopt;
            };
            const Field scalar = scalar_of(f, how.scalar);
            const auto steps = static_cast<int>(how.length);
            std::vector<double> levels;
            std::vector<double> values;
            for (std::size_t j = field.rows; j-- > 0;) {
                for (std::size_t i = 0; i < field.columns; ++i) {
                    const double x0 = static_cast<double>(i) + 0.5;
                    const double y0 = static_cast<double>(j) + 0.5;
                    int sum = field.at(x0, y0).value_or(0);
                    int count = 1;
                    for (const double way : {1.0, -1.0}) {
                        double x = x0;
                        double y = y0;
                        for (int k = 0; k < steps; ++k) {
                            // Steps of one cell by the midpoint rule.
                            const auto next = heading(x, y).and_then([&](Point d) { return heading(x + 0.5 * way * d.x, y + 0.5 * way * d.y); });
                            if (!next) {
                                break;
                            }
                            x += way * next->x;
                            y += way * next->y;
                            const auto here = field.at(x, y);
                            if (!here) {
                                break;
                            }
                            sum += *here;
                            ++count;
                        }
                    }
                    // The mean of n values has a deviation of about 74 / sqrt n about 127.5.
                    const double mean = static_cast<double>(sum) / count;
                    const double level = 0.5 + (mean - 127.5) * std::sqrt(static_cast<double>(count)) / 74.0 * 0.22;
                    const double px = area.x0 + wide * x0;
                    const double py = area.y0 + tall * y0;
                    const double value = scalar(px, py);
                    levels.push_back(count > 1 || size_of(f.u(px, py), f.v(px, py)) == 0.0 ? std::clamp(level, 0.0, 1.0) : kHole);
                    values.push_back(usable(value) ? value : kHole);
                }
            }
            const auto usual = usual_range(values);
            const auto [lo, hi] = usual.value_or(std::array{0.0, 0.0});
            const bool coloured = how.coloured && usual.has_value();
            plot::DataImage image{area.x0, area.x1, area.y0, area.y1, field.columns, field.rows, {}};
            for (const auto& [level, value] : std::views::zip(levels, values)) {
                if (std::isnan(level)) {
                    image.pixels.push_back({0, 0, 0, 0});
                    continue;
                }
                const double t = lo < hi && usable(value) ? (0.5 * value - 0.5 * lo) / (0.5 * hi - 0.5 * lo) : 0.5;
                const Color base = coloured ? plot::colormap(options.colormap, t).value_or(Color{}) : Color{200, 200, 200, 255};
                const auto part = [&](std::uint8_t c) {
                    const double shaded = level < 0.5 ? c * (0.35 + 1.3 * level) : c + (255.0 - c) * (level - 0.5) * 0.9;
                    return static_cast<std::uint8_t>(std::clamp(shaded + 0.50003, 0.0, 255.0));
                };
                image.pixels.push_back({part(base.r), part(base.g), part(base.b), 255});
            }
            plot::ShapeLayer layer;
            layer.shapes.emplace_back(std::move(image));
            layer.tight = true;
            if (coloured) {
                layer.values = {lo, hi};
            }
            return plot::Plot(options).shapes(std::move(layer)).render();
        });
}

// --- Moved nets ----------------------------------------------------------------------------------------------

auto displacement_plot(const PlaneField& f, const Area& area, double scale, std::size_t n, const Options& options) -> Result<Scene> {
    return sound_field(f)
        .and_then([&] { return sound_area(area); })
        .and_then([&] { return require_that(usable(scale) && n >= 2); })
        .and_then([&] { return require_that(n <= 100, MathError::not_implemented); })
        .and_then([&]() -> Result<Scene> {
            struct Knot {
                Point at;
                double size;
            };
            std::vector<std::vector<Knot>> net;
            double most = 0.0;
            for (std::size_t j = 0; j < n; ++j) {
                std::vector<Knot> row;
                const double y = std::lerp(area.y0, area.y1, static_cast<double>(j) / static_cast<double>(n - 1));
                for (std::size_t i = 0; i < n; ++i) {
                    const double x = std::lerp(area.x0, area.x1, static_cast<double>(i) / static_cast<double>(n - 1));
                    const double u = f.u(x, y);
                    const double v = f.v(x, y);
                    row.push_back({{x + scale * u, y + scale * v}, size_of(u, v)});
                    most = std::max(most, row.back().size);
                }
                net.push_back(std::move(row));
            }
            plot::ShapeLayer layer;
            const Color ink = plot::theme(options.dark).ink;
            for (const auto& [low, high] : net | std::views::adjacent<2>) {
                for (const auto& [below, above] : std::views::zip(low | std::views::adjacent<2>, high | std::views::adjacent<2>)) {
                    const auto& [a, b] = below;
                    const auto& [d, c] = above;
                    const std::array corners{a, b, c, d};
                    if (!std::ranges::all_of(corners, [](const Knot& k) { return usable(k.at.x) && usable(k.at.y) && usable(k.size); })) {
                        continue;
                    }
                    const double mean = 0.25 * a.size + 0.25 * b.size + 0.25 * c.size + 0.25 * d.size;
                    const Color fill = plot::colormap(options.colormap, most > 0.0 ? mean / most : 0.0).value_or(Color{});
                    layer.shapes.emplace_back(plot::DataPolygon{{a.at, b.at, c.at, d.at}, {.fill = fill, .stroke = Color{ink.r, ink.g, ink.b, 110}, .width = 0.5, .dash = {}}});
                }
            }
            layer.shapes.emplace_back(plot::DataPolygon{{{area.x0, area.y0}, {area.x1, area.y0}, {area.x1, area.y1}, {area.x0, area.y1}},
                                                        {.fill = {}, .stroke = ink, .width = 1.2, .dash = {4.0, 3.0}}});
            layer.values = {0.0, most};
            return plot::Plot(options).shapes(std::move(layer)).render();
        });
}

auto plane_mesh_plot(const PlaneMesh& mesh, double scale, const Options& options) -> Result<Scene> {
    const std::size_t n = mesh.points.size();
    const auto known = [](std::span<const Point> points) {
        return std::ranges::all_of(points, [](Point p) { return usable(p.x) && usable(p.y); });
    };
    const bool good = !mesh.triangles.empty() && known(mesh.points) && known(mesh.displacements) && usable(scale) &&
                      (mesh.values.empty() || mesh.values.size() == n) && std::ranges::all_of(mesh.values, usable) &&
                      (mesh.displacements.empty() || mesh.displacements.size() == n) &&
                      std::ranges::all_of(mesh.triangles, [n](const auto& t) { return std::ranges::all_of(t, [n](std::size_t k) { return k < n; }); });
    return require_that(good)
        .and_then([&] { return require_that(mesh.triangles.size() <= 100'000, MathError::not_implemented); })
        .and_then([&] {
            std::vector<Point> at = mesh.points;
            for (const auto& [p, d] : std::views::zip(at, mesh.displacements)) {
                p = {p.x + scale * d.x, p.y + scale * d.y};
            }
            double lo = 0.0;
            double hi = 0.0;
            if (!mesh.values.empty()) {
                const auto [a, b] = std::ranges::minmax(mesh.values);
                lo = a;
                hi = b;
            }
            const Color ink = plot::theme(options.dark).ink;
            plot::ShapeLayer layer;
            for (const auto& [a, b, c] : mesh.triangles) {
                Style style{.fill = Color{150, 180, 205, 255}, .stroke = Color{ink.r, ink.g, ink.b, 140}, .width = 0.5, .dash = {}};
                if (!mesh.values.empty()) {
                    const double mean = mesh.values[a] / 3.0 + mesh.values[b] / 3.0 + mesh.values[c] / 3.0;
                    style.fill = plot::colormap(options.colormap, lo < hi ? (0.5 * mean - 0.5 * lo) / (0.5 * hi - 0.5 * lo) : 0.5).value_or(Color{});
                }
                if (mesh.triangles.size() > 3000) {
                    style.stroke = style.fill;  // which closes the seams
                }
                layer.shapes.emplace_back(plot::DataPolygon{{at[a], at[b], at[c]}, std::move(style)});
            }
            if (!mesh.values.empty()) {
                layer.values = {lo, hi};
            }
            return plot::Plot(options).shapes(std::move(layer)).render();
        });
}

}  // namespace nimblecas::field_plots
