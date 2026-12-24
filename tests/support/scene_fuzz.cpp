// @author Olumuyiwa Oluwasanmi

module nimblecas.scene_fuzz;

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.render_checks;

namespace nimblecas::scene_fuzz {

using graphics::Scene;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto any_number(fuzz::Source& s, double spread) -> double {
    switch (s.below(40)) {
        case 0: return std::numeric_limits<double>::quiet_NaN();
        case 1: return s.chance(0.5) ? std::numeric_limits<double>::infinity() : -1e300;
        case 2: return std::array{0.0, -0.0, 1e300, 1e-300, 1.0, -1.0}.at(s.below(6));
        case 3: return 1e15 + static_cast<double>(s.below(3));
        default: return (s.unit() - 0.4) * spread;
    }
}

auto any_spread(fuzz::Source& s) -> double {
    return std::array{1.0, 10.0, 10.0, 1000.0, 1e-9, 1e12, 1e-200, 1e250}.at(s.below(8));
}

auto any_series(fuzz::Source& s, std::size_t count) -> std::vector<double> {
    const double spread = any_spread(s);
    std::vector<double> out(count);
    std::ranges::generate(out, [&] { return any_number(s, spread); });
    return out;
}

auto any_words(fuzz::Source& s) -> std::string {
    constexpr std::array<std::string_view, 8> pieces{"word ", "<", "&", "\"", "\xce\xb1", "\x02", "\xff", "WWWWWWWWWW"};
    std::string out;
    const std::size_t count = s.chance(0.1) ? 60 : s.below(4);
    for (std::size_t i = 0; i < count; ++i) {
        out += pieces.at(s.below(8));
    }
    return out;
}

auto any_names(fuzz::Source& s, std::size_t count) -> std::vector<std::string> {
    std::vector<std::string> out(count);
    std::ranges::generate(out, [&] { return any_words(s); });
    return out;
}

auto any_options(fuzz::Source& s) -> plot::Options {
    const auto limit = [&] { return s.chance(0.05) ? std::optional{any_number(s, 10.0)} : std::nullopt; };
    plot::Options o;
    o.width = 80.0 + std::floor(s.unit() * 320.0);
    o.height = 60.0 + std::floor(s.unit() * 240.0);
    o.title = any_words(s);
    o.x_label = any_words(s);
    o.y_label = any_words(s);
    const auto scale = [&] {
        return s.chance(0.9) ? plot::ScaleKind::linear : s.chance(0.5) ? plot::ScaleKind::logarithmic : plot::ScaleKind::date;
    };
    o.x_scale = scale();
    o.y_scale = scale();
    o.x_min = limit();
    o.x_max = limit();
    o.y_min = limit();
    o.y_max = limit();
    o.dark = s.chance(0.5);
    o.grid = s.chance(0.7);
    o.axes = s.chance(0.95);
    o.true_shape = s.chance(0.1);
    if (s.chance(0.05)) {
        o.x_ticks = {{any_number(s, 5.0), any_words(s)}, {any_number(s, 5.0), any_words(s)}};
        o.y_ticks = {{any_number(s, 5.0), any_words(s)}};
    }
    o.colormap = s.chance(0.97) ? "plasma" : "unknown";
    return o;
}

auto sound_scene(const Result<Scene>& made) -> fuzz::Verdict {
    if (!made) {
        return made == std::unexpected(MathError::domain_error) || made == std::unexpected(MathError::not_implemented)
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("refused with {}", to_string_view(made.error()))};
    }
    const Scene& scene = *made;
    for (const graphics::Element& e : scene.elements) {
        if (const auto label = get_ref<graphics::Text>(e.shape)) {
            const graphics::Rect box = graphics::text_bounds(label->get());
            if (box.x < 0.0 || box.y < 0.0 || box.x + box.width > scene.width || box.y + box.height > scene.height) {
                return "the label '" + label->get().text + "' leaves the page";
            }
        }
    }
    const auto svg = graphics::to_svg(scene);
    if (!svg) {
        return std::format("the scene cannot be drawn: {}", to_string_view(svg.error()));
    }
    if (const auto bad = checks::xml_problem(*svg)) {
        return "SVG: " + *bad;
    }
    if (scene.width * scene.height <= 1e6) {
        const auto png = graphics::to_png(scene);
        if (!png || checks::png_problem(*png)) {
            return "no sound PNG";
        }
    }
    return holds(graphics::to_svg(scene) == svg, "a second run gave other bytes");
}

auto Reader::operator()(graphics::Point p) const -> graphics::Point {
    return {std::lerp(x0, x1, (p.x - area.x) / area.width), std::lerp(y1, y0, (p.y - area.y) / area.height)};
}

auto data_of(const Scene& scene) -> std::optional<DataOfPlot> {
    for (const graphics::Element& e : scene.elements) {
        if (const auto group = get_ref<graphics::Group>(e.shape); group && group->get().clip) {
            return DataOfPlot{*group->get().clip, group->get().elements};
        }
    }
    return std::nullopt;
}

auto polygons_of(const std::vector<graphics::Element>& elements) -> std::vector<graphics::Polygon> {
    std::vector<graphics::Polygon> out;
    for (const graphics::Element& e : elements) {
        if (const auto polygon = get_ref<graphics::Polygon>(e.shape)) {
            out.push_back(polygon->get());
        }
    }
    return out;
}

}  // namespace nimblecas::scene_fuzz
