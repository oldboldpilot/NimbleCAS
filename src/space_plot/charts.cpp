// Charts in space, and the outputs of a Plot3.
// @author Olumuyiwa Oluwasanmi

module nimblecas.space_plot;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graphics;
import nimblecas.plot;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::space_plot {

namespace {

using graphics::Color;

constexpr std::size_t kMaxBars = 9'000;

// Blocks, each with its own value for the colour map or its own colour.
struct Blocks {
    Body body;

    auto add(Vec3 lo, Vec3 hi, std::optional<double> value, std::optional<Color> color) -> void {
        const Vec3 a{std::min(lo.x, hi.x), std::min(lo.y, hi.y), std::min(lo.z, hi.z)};
        const Vec3 b{std::max(lo.x, hi.x), std::max(lo.y, hi.y), std::max(lo.z, hi.z)};
        const Mesh mesh = cuboid_mesh(a, b).value_or(Mesh{});  // a block without a height is not seen
        const std::size_t first = body.vertices.size();
        body.vertices.insert(body.vertices.end(), mesh.vertices.begin(), mesh.vertices.end());
        for (std::vector<std::size_t> face : mesh.faces) {
            std::ranges::for_each(face, [first](std::size_t& v) { v += first; });
            body.facets.push_back({.corners = std::move(face), .sides = {}, .value = value, .color = color});
        }
    }
};

auto silverman(const std::vector<double>& v) -> double {
    const auto n = static_cast<double>(v.size());
    double mean = 0.0;
    for (const double x : v) {
        mean += x / n;
    }
    double squares = 0.0;
    for (const double x : v) {
        squares += (x - mean) * (x - mean) / n;
    }
    const double width = std::sqrt(squares) * std::pow(n, -1.0 / 6.0);  // for two dimensions
    return width > 0.0 ? width : std::max(1e-6 * std::abs(mean), 0.5);
}

auto pairs_problem(const std::vector<double>& xs, const std::vector<double>& ys) -> std::optional<MathError> {
    if (xs.size() > plot::kMaxData) {
        return MathError::not_implemented;
    }
    const auto good = [](const std::vector<double>& v) { return std::ranges::all_of(v, [](double x) { return usable(x); }); };
    return xs.size() == ys.size() && !xs.empty() && good(xs) && good(ys) ? std::nullopt
                                                                         : std::optional{MathError::domain_error};
}

auto name_at(const std::vector<std::string>& names, std::size_t i) -> std::string {
    return names.empty() ? std::format("{}", i + 1) : names.at(i);
}

}  // namespace

auto Plot3::ribbons(const std::vector<double>& xs, const std::vector<std::vector<double>>& lines,
                    std::vector<std::string> names) -> Plot3& {
    const bool good = !lines.empty() && xs.size() >= 2 &&
                      std::ranges::all_of(lines, [&](const auto& l) { return l.size() == xs.size(); }) &&
                      (names.empty() || names.size() == lines.size());
    if (!good || xs.size() > 20'000 || lines.size() > 200) {
        fail(stage_, good ? MathError::not_implemented : MathError::domain_error);
        return *this;
    }
    double base = std::numeric_limits<double>::infinity();
    for (const double v : lines | std::views::join) {
        base = usable(v) ? std::min(base, v) : base;
    }
    base = std::min(base, 0.0);
    double y = 1.0;
    for (const auto& line : lines) {
        const Color color = next_color(stage_, {.label = {}, .color_by = {}});
        Body body{.vertices = {}, .facets = {}, .values = {}, .look = {.label = {}, .color_by = {}}, .color = color};
        for (const auto& [x, z] : std::views::zip(xs, line)) {
            body.vertices.push_back({x, y, base});
            body.vertices.push_back({x, y, z});
        }
        for (std::size_t i = 0; i + 1 < xs.size(); ++i) {
            const std::size_t k = 2 * i;
            body.facets.push_back({.corners = {k, k + 2, k + 3, k + 1},
                                   .sides = {false, i + 2 == xs.size(), true, i == 0},
                                   .value = {},
                                   .color = {}});
        }
        stage_.layers.emplace_back(std::move(body));
        y += 1.0;
    }
    stage_.y_names = std::move(names);
    return *this;
}

auto Plot3::bars(const std::vector<std::vector<double>>& heights, std::vector<std::string> x_names,
                 std::vector<std::string> y_names, const Look& look) -> Plot3& {
    const std::size_t columns = heights.empty() ? 0 : heights.front().size();
    const bool good = columns > 0 && std::ranges::all_of(heights, [&](const auto& row) { return row.size() == columns; }) &&
                      (x_names.empty() || x_names.size() == columns) &&
                      (y_names.empty() || y_names.size() == heights.size());
    if (!good || heights.size() > kMaxBars / columns) {
        fail(stage_, good ? MathError::not_implemented : MathError::domain_error);
        return *this;
    }
    Blocks blocks{{.vertices = {}, .facets = {}, .values = {}, .look = look, .color = look.color}};
    double y = 1.0;
    for (const auto& row : heights) {
        double x = 1.0;
        for (const double h : row) {
            if (usable(h)) {
                blocks.add({x - 0.38, y - 0.38, 0.0}, {x + 0.38, y + 0.38, h}, h, {});
            }
            x += 1.0;
        }
        y += 1.0;
    }
    if (look.color) {
        std::ranges::for_each(blocks.body.facets, [](Facet& f) { f.value.reset(); });
    }
    // Two corners of the plan, so that the ranges do not hang on the heights.
    blocks.body.vertices.push_back({0.4, 0.4, 0.0});
    blocks.body.vertices.push_back({static_cast<double>(columns) + 0.6, y - 0.4, 0.0});
    name_layer(stage_, look, look.color);
    stage_.layers.emplace_back(std::move(blocks.body));
    stage_.x_names = std::move(x_names);
    stage_.y_names = std::move(y_names);
    if (stage_.x_names.empty() && columns <= 12) {
        for (std::size_t i = 0; i < columns; ++i) {
            stage_.x_names.push_back(name_at({}, i));
        }
    }
    if (stage_.y_names.empty() && heights.size() <= 12) {
        for (std::size_t j = 0; j < heights.size(); ++j) {
            stage_.y_names.push_back(name_at({}, j));
        }
    }
    return *this;
}

auto Plot3::histogram(const std::vector<double>& xs, const std::vector<double>& ys, std::size_t x_bins,
                      std::size_t y_bins, const Look& look) -> Plot3& {
    const auto bad = pairs_problem(xs, ys);
    if (bad || x_bins < 1 || y_bins < 1 || x_bins > 95 || y_bins > 95) {
        fail(stage_, bad.value_or(x_bins < 1 || y_bins < 1 ? MathError::domain_error : MathError::not_implemented));
        return *this;
    }
    // Each bin holds its lower edge, the last one both.
    const auto bin = [](const std::vector<double>& edges, double v) {
        const auto after = std::ranges::upper_bound(edges, v);
        const auto n = std::clamp<std::ptrdiff_t>(after - edges.begin() - 1, 0, std::ssize(edges) - 2);
        return static_cast<std::size_t>(n);
    };
    const auto count = [&](const plot::Bins& across, const plot::Bins& along) {
        std::map<std::pair<std::size_t, std::size_t>, std::size_t> counts;
        for (const auto& [x, y] : std::views::zip(xs, ys)) {
            ++counts[{bin(across.edges, x), bin(along.edges, y)}];
        }
        Blocks blocks{{.vertices = {}, .facets = {}, .values = {}, .look = look, .color = look.color}};
        for (const auto& [place, number] : counts) {
            const auto& [i, j] = place;
            const auto h = static_cast<double>(number);
            blocks.add({across.edges.at(i), along.edges.at(j), 0.0}, {across.edges.at(i + 1), along.edges.at(j + 1), h},
                       look.color ? std::nullopt : std::optional{h}, {});
        }
        name_layer(stage_, look, look.color);
        stage_.layers.emplace_back(std::move(blocks.body));
    };
    settle(stage_, zip_results(plot::histogram_bins(xs, plot::BinRule::count, x_bins),
                               plot::histogram_bins(ys, plot::BinRule::count, y_bins))
                       .transform(unpacked(count)));
    return *this;
}

auto Plot3::smooth_histogram(const std::vector<double>& xs, const std::vector<double>& ys, const Look& look,
                             std::size_t points) -> Plot3& {
    const auto bad = pairs_problem(xs, ys);
    if (bad || xs.size() > 20'000) {
        fail(stage_, bad.value_or(MathError::not_implemented));
        return *this;
    }
    if (points < 2 || points > 101) {
        fail(stage_, points < 2 ? MathError::domain_error : MathError::not_implemented);
        return *this;
    }
    const double wx = silverman(xs);
    const double wy = silverman(ys);
    if (!usable(wx) || !usable(wy)) {
        fail(stage_, MathError::overflow);
        return *this;
    }
    const auto [x0, x1] = std::ranges::minmax(xs);
    const auto [y0, y1] = std::ranges::minmax(ys);
    // The kernels at the columns and at the rows; the density is a sum of their products.
    const auto kernels = [points](const std::vector<double>& data, double lo, double hi, double width) {
        std::vector<std::vector<double>> out;
        for (std::size_t i = 0; i < points; ++i) {
            const double at = std::lerp(lo, hi, static_cast<double>(i) / static_cast<double>(points - 1));
            std::vector<double> row;
            for (const double v : data) {
                const double z = (at - v) / width;
                row.push_back(std::abs(z) < 9.0 ? std::exp(-0.5 * z * z) : 0.0);
            }
            out.push_back(std::move(row));
        }
        return out;
    };
    plot::Grid grid{x0 - 2.5 * wx, x1 + 2.5 * wx, y0 - 2.5 * wy, y1 + 2.5 * wy, points, points, {}};
    const auto columns = kernels(xs, grid.x0, grid.x1, wx);
    const auto rows = kernels(ys, grid.y0, grid.y1, wy);
    const double weight = 1.0 / (2.0 * std::numbers::pi * wx * wy * static_cast<double>(xs.size()));
    for (const auto& row : rows) {
        for (const auto& column : columns) {
            grid.values.push_back(weight * std::inner_product(row.begin(), row.end(), column.begin(), 0.0));
        }
    }
    return surface(grid, look);
}

auto Plot3::rectangles(const std::vector<Vec3>& sizes, const std::vector<std::string>& names) -> Plot3& {
    const bool good = !sizes.empty() && (names.empty() || names.size() == sizes.size()) &&
                      std::ranges::all_of(sizes, [](const Vec3& s) { return usable(s) && s.x > 0.0 && s.y > 0.0; });
    if (!good || sizes.size() > 1000) {
        fail(stage_, good ? MathError::not_implemented : MathError::domain_error);
        return *this;
    }
    double total = 0.0;
    for (const Vec3& s : sizes) {
        total += s.x / static_cast<double>(sizes.size());
    }
    const double gap = 0.1 * total;
    double x = 0.0;
    std::size_t i = 0;
    for (const Vec3& s : sizes) {
        const Color color = next_color(stage_, {.label = {}, .color_by = {}});
        Blocks blocks{{.vertices = {}, .facets = {}, .values = {}, .look = {.label = {}, .color_by = {}}, .color = color}};
        blocks.add({x, 0.0, 0.0}, {x + s.x, s.y, s.z}, {}, {});
        if (!names.empty()) {
            stage_.legend.push_back({names.at(i), color});
        }
        stage_.layers.emplace_back(std::move(blocks.body));
        x += s.x + gap;
        ++i;
    }
    return *this;
}

auto Plot3::pie(const std::vector<double>& values, const std::vector<std::string>& names, double inner) -> Plot3& {
    if (!(inner >= 0.0 && inner < 1.0)) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    std::vector<Vec3> slices;
    for (const double v : values) {
        slices.push_back({v, 1.0, 0.5});
    }
    return ring(slices, names, inner);
}

auto Plot3::sectors(const std::vector<Vec3>& slices, const std::vector<std::string>& names) -> Plot3& {
    return ring(slices, names, 0.0);
}

auto Plot3::ring(const std::vector<Vec3>& slices, const std::vector<std::string>& names, double inner) -> Plot3& {
    const bool good = !slices.empty() && (names.empty() || names.size() == slices.size()) &&
                      std::ranges::all_of(slices, [](const Vec3& s) {
                          return usable(s) && s.x >= 0.0 && s.y > 0.0 && s.z > 0.0;
                      });
    if (!good || slices.size() > 200) {
        fail(stage_, good ? MathError::not_implemented : MathError::domain_error);
        return *this;
    }
    const double largest = std::ranges::max(slices, {}, &Vec3::x).x;
    double total = 0.0;
    for (const Vec3& s : slices) {
        total += largest > 0.0 ? s.x / largest : 0.0;
    }
    if (!(total > 0.0)) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    double from = 0.0;
    double sum = 0.0;
    std::size_t i = 0;
    for (const Vec3& s : slices) {
        const Color color = next_color(stage_, {.label = {}, .color_by = {}});
        sum += s.x / largest;
        const double to = 2.0 * std::numbers::pi * std::min(sum / total, 1.0);
        if (to - from > 1e-6) {
            settle(stage_, sector_mesh({}, inner * s.y, s.y, from, to, s.z).transform([&](const Mesh& slice) {
                       add_mesh(stage_, slice, {.label = {}, .color_by = {}}, color, 1);
                   }));
        }
        from = to;
        stage_.legend.push_back({std::format("{} ({}%)", name_at(names, i), plot::short_number(100.0 * (s.x / largest) / total, 3)),
                                 color});
        ++i;
    }
    return *this;
}

// --- Output ----------------------------------------------------------------------------------------------

namespace {

// Lays one picture over another of the same size.
auto lay_over(graphics::Bitmap& below, const graphics::Bitmap& above) -> void {
    for (const auto& [b, a] : std::views::zip(below.pixels, above.pixels)) {
        const double alpha = a.a / 255.0;
        const double rest = b.a / 255.0 * (1.0 - alpha);
        const double total = alpha + rest;
        if (total <= 0.0) {
            continue;
        }
        const auto part = [&](std::uint8_t over, std::uint8_t under) {
            return static_cast<std::uint8_t>((over * alpha + under * rest) / total + 0.50003);
        };
        b = {part(a.r, b.r), part(a.g, b.g), part(a.b, b.b), static_cast<std::uint8_t>(total * 255.0 + 0.50003)};
    }
}

}  // namespace

auto Plot3::render() const -> Result<graphics::Scene> {
    if (stage_.options.hidden == HiddenSurfaces::sorted) {
        return make_picture(stage_, false).and_then([](Picture p) { return paint_sorted(std::move(p)); });
    }
    return make_picture(stage_, true).and_then([this](Picture picture) {
        return paint_buffered(picture, stage_.options.resolution).transform([&](graphics::Bitmap pixels) {
            graphics::Scene out = std::move(picture.under);
            out.add(graphics::Image{{0.0, 0.0, out.width, out.height}, pixels.width, pixels.height, std::move(pixels.pixels)});
            out.elements.insert(out.elements.end(), picture.over.elements.begin(), picture.over.elements.end());
            return out;
        });
    });
}

auto Plot3::to_bitmap(double scale) const -> Result<graphics::Bitmap> {
    if (!(scale >= 0.1 && scale <= 8.0)) {
        return make_error<graphics::Bitmap>(MathError::domain_error);
    }
    const auto above = [](graphics::Bitmap below, const graphics::Bitmap& b) -> Result<graphics::Bitmap> {
        if (below.pixels.size() != b.pixels.size()) {
            return make_error<graphics::Bitmap>(MathError::not_implemented);
        }
        lay_over(below, b);
        return below;
    };
    return make_picture(stage_, true).and_then([&](const Picture& picture) {
        return zip_results(graphics::rasterize(picture.under, scale), paint_buffered(picture, scale))
            .and_then(unpacked(above))
            .and_then([&](graphics::Bitmap below) {
                return zip_results(Result<graphics::Bitmap>{std::move(below)}, graphics::rasterize(picture.over, scale))
                    .and_then(unpacked(above));
            });
    });
}

auto Plot3::project(Vec3 p) const -> Result<Projected> { return locate(stage_, p); }

}  // namespace nimblecas::space_plot
