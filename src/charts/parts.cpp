// What the charts share.
// @author Olumuyiwa Oluwasanmi

module nimblecas.charts;

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.plot;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::charts {

using graphics::Color;
using graphics::Point;
using graphics::Style;

auto finite(double v) -> bool { return std::abs(v) <= 1e300; }
auto finite(std::span<const double> values) -> bool {
    return std::ranges::all_of(values, [](double v) { return finite(v); });
}

auto demand(bool right, MathError error) -> Result<void> {
    return right ? Result<void>{} : make_error<void>(error);
}

auto name_of(std::span<const std::string> names, std::size_t i) -> std::string {
    return i < names.size() ? names[i] : std::format("{}", i + 1);
}

auto faded(Color c, std::uint8_t alpha) -> Color { return {c.r, c.g, c.b, alpha}; }

auto ink_on(Color c) -> Color {
    return 299 * int{c.r} + 587 * int{c.g} + 114 * int{c.b} > 140'000 ? graphics::kBlack : graphics::kWhite;
}

auto range_of(std::span<const double> values) -> std::array<double, 2> {
    const auto [lo, hi] = std::ranges::minmax(values);
    return {lo, hi};
}

auto mapped(const Options& options, double t) -> Color {
    return plot::colormap(options.colormap, std::isnan(t) ? 0.0 : t).value_or(Color{});
}

auto preset(std::optional<double>& limit, double value) -> void { limit = limit.value_or(value); }
auto preset(std::vector<plot::Tick>& ticks, std::vector<plot::Tick> chosen) -> void {
    if (ticks.empty()) {
        ticks = std::move(chosen);
    }
}

auto Board::polygon(plot::Points points, Style style, bool closed) -> void {
    layer.shapes.emplace_back(plot::DataPolygon{std::move(points), std::move(style), closed});
}
auto Board::line(Point a, Point b, const Style& style) -> void { polygon({a, b}, style, false); }
auto Board::box(double x0, double x1, double y0, double y1, Color fill) -> void {
    polygon({{x0, y0}, {x0, y1}, {x1, y1}, {x1, y0}},
            {.fill = fill, .stroke = page().background, .width = 0.8, .dash = {}});
}
auto Board::disc(Point at, double radius, Style style) -> void {
    layer.shapes.emplace_back(plot::DataDisc{at, radius, std::move(style)});
}
auto Board::words(plot::DataText text) -> void { layer.shapes.emplace_back(std::move(text)); }
auto Board::name(std::string label, Color color) -> void {
    if (!label.empty()) {
        layer.legend.push_back({std::move(label), color});
    }
}
auto Board::render() -> Result<Scene> {
    return plot::Plot(std::move(options)).shapes(std::move(layer)).render();
}

auto sheet(const Options& options, const std::vector<plot::LegendEntry>& legend) -> Result<Sheet> {
    return plot::blank_page(options).and_then([&](Scene scene) -> Result<Sheet> {
        const double pad = 8.0;
        const double side = plot::legend_width(legend, options.width);
        const double top = pad + (options.title.empty() ? 0.0 : 22.0);
        const graphics::Rect room{pad, top, options.width - side - 2.0 * pad, options.height - top - pad};
        if (room.width < 40.0 || room.height < 40.0) {
            return make_error<Sheet>(MathError::domain_error);
        }
        Sheet out{std::move(scene), plot::theme(options.dark), room};
        plot::draw_legend(out.scene, legend, {options.width - pad - side, top, side, room.height}, out.theme.ink);
        return out;
    });
}

}  // namespace nimblecas::charts
