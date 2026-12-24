// Fuzz tests for nimblecas.graphics (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A scene is drawn at random, with numbers that cannot be drawn, labels of arbitrary bytes and
// clips and transforms of any kind. Either a backend refuses it, or what it writes is read back by
// the independent checkers of nimblecas.render_checks.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.graphics;
import nimblecas.render_checks;

using namespace nimblecas;
using namespace nimblecas::graphics;

namespace {

// Mostly on a small page, sometimes far off it, rarely not a number.
auto number(fuzz::Source& s) -> double {
    switch (s.below(20)) {
        case 0: return s.unit() * 2e6 - 1e6;
        case 1: return std::array{0.0, -0.0, 0.005, 200.0, 1e-300, 1e9}.at(s.below(6));
        case 2:
            return s.chance(0.2) ? std::array{std::numeric_limits<double>::quiet_NaN(),
                                              std::numeric_limits<double>::infinity(), -1e300, 1e12}
                                       .at(s.below(4))
                                 : 50.0;
        default: return std::floor(s.unit() * 2400.0 - 600.0) / 4.0;
    }
}
auto point(fuzz::Source& s) -> Point {
    const double x = number(s);
    return {x, number(s)};
}
auto color(fuzz::Source& s) -> Color {
    const auto v = s.bits();
    return {static_cast<std::uint8_t>(v), static_cast<std::uint8_t>(v >> 8U), static_cast<std::uint8_t>(v >> 16U),
            static_cast<std::uint8_t>(s.chance(0.7) ? 255 : v >> 24U)};
}
auto text(fuzz::Source& s) -> std::string {
    constexpr std::array<std::string_view, 12> pieces{"a", " ", "<", "&", "\"", "]]>", "\\", "{", "}", "\xce\xb1",
                                                      "\x01", "\xff"};
    std::string out;
    const std::size_t count = s.below(12);
    for (std::size_t i = 0; i < count; ++i) {
        out += s.chance(0.2) ? std::string(1, static_cast<char>(s.below(256))) : std::string{pieces.at(s.below(12))};
    }
    return out;
}
auto style(fuzz::Source& s) -> Style {
    if (s.chance(0.1)) {
        return s.chance(0.5) ? Style::filled(color(s)) : Style::stroked(color(s), s.unit() * 4.0);
    }
    Style out;
    if (s.chance(0.6)) {
        out.fill = color(s);
    }
    if (s.chance(0.7)) {
        out.stroke = color(s);
    }
    out.width = s.chance(0.95) ? s.unit() * 8.0 : number(s);
    if (s.chance(0.2)) {
        const std::size_t count = 1 + s.below(3);
        for (std::size_t i = 0; i < count; ++i) {
            out.dash.push_back(s.chance(0.9) ? 0.01 + s.unit() * 10.0 : number(s));
        }
    }
    out.even_odd = s.chance(0.2);
    return out;
}

auto element(fuzz::Source& s, int depth) -> Element {
    switch (s.below(depth > 1 ? 6 : 7)) {
        case 0: {
            const Point a = point(s);
            const Point b = point(s);
            return {Line{a, b, style(s)}};
        }
        case 1: {
            Polygon p{.points = {}, .style = style(s), .closed = s.chance(0.7)};
            const std::size_t count = s.below(7);
            for (std::size_t i = 0; i < count; ++i) {
                p.points.push_back(point(s));
            }
            return {p};
        }
        case 2: {
            const Point c = point(s);
            return {Circle{c, s.chance(0.95) ? s.unit() * 150.0 : number(s), style(s)}};
        }
        case 3: {
            Path path;
            path.style = style(s);
            const std::size_t count = s.below(6);
            for (std::size_t i = 0; i < count; ++i) {
                switch (s.below(6)) {
                    case 0: path.move_to(point(s)); break;
                    case 1: path.line_to(point(s)); break;
                    case 2: path.cubic_to(point(s), point(s), point(s)); break;
                    case 3: path.quad_to(point(s), point(s)); break;
                    case 4: path.close(); break;
                    default: path.arc(point(s), s.unit() * 80.0, s.unit() * 7.0, number(s)); break;
                }
            }
            return {path};
        }
        case 4: {
            Text label{.at = point(s), .text = text(s), .size = s.chance(0.95) ? s.unit() * 30.0 : number(s),
                       .color = color(s), .anchor = static_cast<Anchor>(s.below(3)),
                       .angle = s.chance(0.6) ? 0.0 : number(s)};
            return {label};
        }
        case 5: {
            const Point corner = point(s);
            Image image{{corner.x, corner.y, s.unit() * 120.0, s.unit() * 120.0}, s.below(4), s.below(4), {}};
            const std::size_t count = image.columns * image.rows + (s.chance(0.05) ? 1 : 0);
            for (std::size_t i = 0; i < count; ++i) {
                image.pixels.push_back(color(s));
            }
            return {image};
        }
        default: {
            Group group;
            if (s.chance(0.4)) {
                group.transform = Affine::translate(number(s), number(s)).after(Affine::scale(s.unit() * 3.0 - 1.0, s.unit() * 2.0));
            } else if (s.chance(0.2)) {
                group.transform = Affine::rotate(s.unit() * 7.0);
            }
            if (s.chance(0.5)) {
                const Point at = point(s);
                group.clip = Rect{at.x, at.y, s.unit() * 200.0, s.unit() * 200.0};
            }
            const std::size_t count = s.below(4);
            for (std::size_t i = 0; i < count; ++i) {
                group.elements.push_back(element(s, depth + 1));
            }
            return {group};
        }
    }
}

auto scenes() -> fuzz::Domain<Scene> {
    return {.draw =
                [](fuzz::Source& s) {
                    Scene scene{.width = s.chance(0.95) ? 1.0 + s.unit() * 200.0 : number(s),
                                .height = 1.0 + s.unit() * 150.0, .background = {}, .title = text(s), .elements = {}};
                    if (s.chance(0.5)) {
                        scene.background = color(s);
                    }
                    const std::size_t count = s.below(9);
                    for (std::size_t i = 0; i < count; ++i) {
                        scene.elements.push_back(element(s, 0));
                    }
                    return scene;
                },
            .simpler =
                [](const Scene& scene) {
                    std::vector<Scene> out;
                    for (std::size_t drop = 0; drop < scene.elements.size(); ++drop) {
                        Scene fewer = scene;
                        fewer.elements.erase(fewer.elements.begin() + static_cast<std::ptrdiff_t>(drop));
                        out.push_back(std::move(fewer));
                    }
                    return out;
                }};
}

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto inside_page(const Scene& scene) -> fuzz::Verdict {
    const auto list = flatten(scene);
    if (!list) {
        return fuzz::skip();
    }
    const auto inside = [&](Spot p) { return p.x >= 0 && p.y >= 0 && p.x <= list->width && p.y <= list->height; };
    for (const Item& item : list->items) {
        if (const auto path = get_ref<PathItem>(item)) {
            for (const FlatStep& step : path->get().steps) {
                if (step.kind != Step::close && !inside(step.to)) {
                    return "a point of a path is off the page";
                }
                if (step.kind == Step::cubic && !(inside(step.first) && inside(step.second))) {
                    return "a control point is off the page";
                }
            }
        } else if (const auto label = get_ref<TextItem>(item)) {
            if (!inside(label->get().at)) {
                return "a label is anchored off the page";
            }
        } else {
            const ImageItem& image = std::get<ImageItem>(item);
            if (!inside(image.corner) || !inside({image.corner.x + image.extent.x, image.corner.y + image.extent.y})) {
                return "an image leaves the page";
            }
        }
    }
    return fuzz::pass();
}

// The same refusal from every backend, or four sound files, the same on a second run.
auto backends(const Scene& scene) -> fuzz::Verdict {
    const auto list = flatten(scene);
    const auto svg = to_svg(scene);
    const auto pdf = to_pdf(scene);
    const auto tikz = to_tikz(scene);
    const auto png = to_png(scene, 1.0);
    if (!list) {
        return holds(!svg && !pdf && !tikz && !png && svg.error() == list.error() && png.error() == list.error(),
                     "a backend drew what flatten refused");
    }
    if (!svg || !pdf || !tikz || !png) {
        return "a backend refused a scene that flattens";
    }
    for (const auto& [name, problem] : {std::pair{"SVG", checks::xml_problem(*svg)},
                                        std::pair{"PDF", checks::pdf_problem(*pdf)},
                                        std::pair{"TikZ", checks::tikz_problem(*tikz)},
                                        std::pair{"PNG", checks::png_problem(*png)}}) {
        if (problem) {
            return std::format("{}: {}", name, *problem);
        }
    }
    return holds(*to_svg(scene) == *svg && *to_png(scene, 1.0) == *png && *to_pdf(scene) == *pdf,
                 "a second run gave other bytes");
}

auto compression(const std::vector<std::int64_t>& runs) -> fuzz::Verdict {
    std::string bytes;
    for (const std::int64_t r : runs) {
        const auto v = static_cast<std::uint64_t>(r);
        bytes.append(v % 700, static_cast<char>(v >> 10U));
        bytes += std::format("{}", v);
    }
    return holds(checks::inflate(zlib_compress(bytes)) == std::optional{bytes}, "zlib does not round trip");
}

auto labels(const std::string& raw, double size, double room) -> fuzz::Verdict {
    const std::u32string once = decode_text(raw);
    if (decode_text(encode_utf8(once)) != once) {
        return "decoding is not stable";
    }
    double widths = 0.0;
    for (const char32_t c : once) {
        widths += advance_width(c);
    }
    if (std::abs(text_width(raw, size) - widths * size / 1000.0) > 1e-9 * (1.0 + widths * size)) {
        return "the width is not the sum of the advances";
    }
    const std::string cut = fit_text(raw, size, room);
    if (!cut.empty() && text_width(cut, size) > room * (1.0 + 1e-12)) {
        return "the fitted label is too wide";
    }
    const Rect box = text_bounds(Text{.at = {0, 0}, .text = raw, .size = size});
    return holds(box.width >= 0.0 && box.height >= 0.0 && box.x <= 1e-9 && box.x + box.width >= -1e-9,
                 "the bounds do not hold the anchor");
}

auto composition(double a, double b, double c, double d) -> fuzz::Verdict {
    const Affine outer = Affine::translate(a, b).after(Affine::rotate(c));
    const Affine inner = Affine::scale(c, d).after(Affine::translate(d, a));
    const Point once = outer.after(inner).apply({b, c});
    const Point twice = outer.apply(inner.apply({b, c}));
    const double scale = 1.0 + std::abs(a) + std::abs(b) + std::abs(c * d * (c + d + a + b));
    return holds(std::abs(once.x - twice.x) <= 1e-9 * scale && std::abs(once.y - twice.y) <= 1e-9 * scale,
                 "composition is not application twice");
}

auto pngs(std::int64_t width, std::int64_t height, std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source source(static_cast<std::uint64_t>(seed));
    Bitmap bitmap{static_cast<std::size_t>(width), static_cast<std::size_t>(height), {}};
    bitmap.pixels.resize(bitmap.width * bitmap.height);
    for (Color& c : bitmap.pixels) {
        c = source.chance(0.5) ? color(source) : kWhite;
    }
    const auto png = encode_png(bitmap);
    if (bitmap.pixels.empty()) {
        return holds(!png, "encoded an empty bitmap");
    }
    return holds(png && !checks::png_problem(*png), "not a sound PNG");
}

}  // namespace

auto main() -> int {
    const auto scene = scenes();
    const auto raw = fuzz::any_string(60);
    const auto sizes = fuzz::reals(0.0, 100.0);
    return fuzz::Suite("fuzz: nimblecas.graphics", 300)
        .law("flatten_stays_on_the_page", inside_page, scene)
        .law("backends_are_sound", backends, scene)
        .law("zlib_round_trip", compression,
             fuzz::vectors_of(fuzz::integers(0, std::numeric_limits<std::int64_t>::max()), 0, 60))
        .law("labels", labels, raw, sizes, fuzz::reals(0.0, 500.0))
        .law("composition", composition, fuzz::reals(-50, 50), fuzz::reals(-50, 50), fuzz::reals(-9, 9),
             fuzz::reals(-9, 9))
        .law("png_of_any_bitmap", pngs, fuzz::integers(0, 40), fuzz::integers(0, 30), fuzz::integers(0, 1'000'000))
        .function("flatten", [](const Scene& s) { return flatten(s); }, scene)
        .function("to_svg", [](const Scene& s) { return to_svg(s); }, scene)
        .function("to_tikz", [](const Scene& s) { return to_tikz(s); }, scene)
        .function("to_pdf", [](const Scene& s) { return to_pdf(s); }, scene)
        .function("rasterize", [](const Scene& s) { return rasterize(s); }, scene)
        .function("to_png", [](const Scene& s, double scale) { return to_png(s, scale); }, scene, fuzz::reals(-1.0, 3.0))
        .law("png_rows",
             [](std::int64_t width, std::int64_t height, std::int64_t seed) -> fuzz::Verdict {
                 fuzz::Source s(static_cast<std::uint64_t>(seed));
                 Bitmap bitmap{static_cast<std::size_t>(width), static_cast<std::size_t>(height), std::vector<Color>(static_cast<std::size_t>(width * height))};
                 std::ranges::generate(bitmap.pixels, [&] { return Color{static_cast<std::uint8_t>(s.below(256)), 7, 9, 200}; });
                 // Uncompressed there are a byte for the filter and 3 or 4 for each pixel in a row.
                 const auto size = [&](bool alpha) { return png_rows(bitmap, alpha).transform([](const std::string& z) { return checks::inflate(z).value_or("").size(); }); };
                 return size(false) == static_cast<std::size_t>(height * (3 * width + 1)) && size(true) == static_cast<std::size_t>(height * (4 * width + 1)) ? fuzz::pass() : fuzz::Verdict{"another size"};
             },
             fuzz::integers(1, 30), fuzz::integers(1, 30), fuzz::integers(0, 1'000'000))
        .function("png_chunk", [](const std::string& data) { return png_chunk("teST", data).size() == data.size() + 12; }, fuzz::any_string(40))
        .function("encode_png",
                  [](std::int64_t w, std::int64_t h) {
                      return encode_png({static_cast<std::size_t>(w), static_cast<std::size_t>(h),
                                         std::vector<Color>(static_cast<std::size_t>(w * h), kBlack)});
                  },
                  fuzz::integers(0, 9), fuzz::integers(0, 9))
        .function("zlib_compress", [](const std::string& s) { return zlib_compress(s); }, raw)
        .function("base64", [](const std::string& s) { return base64(s); }, raw)
        .function("decode_text", [](const std::string& s) { return decode_text(s).size(); }, raw)
        .function("encode_utf8", [](const std::string& s) { return encode_utf8(decode_text(s)); }, raw)
        .function("text_width", [](const std::string& s, double z) { return text_width(s, z); }, raw, sizes)
        .function("advance_width",
                  [](std::int64_t c) { return advance_width(static_cast<char32_t>(c)); }, fuzz::integers(0, 0x10FFFF))
        .function("fit_text", [](const std::string& s, double z, double room) { return fit_text(s, z, room); }, raw,
                  sizes, sizes)
        .function("text_bounds",
                  [](const std::string& s, double z, double angle) {
                      const Rect r = text_bounds(Text{.at = {1, 2}, .text = s, .size = z, .angle = angle});
                      return std::array{r.x, r.y, r.width, r.height};
                  },
                  raw, sizes, fuzz::reals(-400.0, 400.0))
        // Exercised through the scenes of the first two laws:
        // Path::move_to line_to cubic_to quad_to close arc, Scene::add, Style::filled stroked.
        .run();
}
