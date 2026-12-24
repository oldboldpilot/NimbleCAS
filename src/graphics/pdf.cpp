// The PDF backend: one page, base-14 fonts, no library.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graphics;

import std;
import nimblecas.core;

namespace nimblecas::graphics {

namespace {

// v with four decimals, from integers so that no locale or formatting choice can enter.
auto fixed4(double v) -> std::string {
    const auto n = static_cast<std::int64_t>(std::floor(v * 1e4 + 0.50003));
    return std::format("{}{}.{:04}", n < 0 ? "-" : "", std::abs(n) / 10'000, std::abs(n) % 10'000);
}

auto color_operands(Color c) -> std::string {
    return fixed4(c.r / 255.0) + " " + fixed4(c.g / 255.0) + " " + fixed4(c.b / 255.0);
}

// Where a code point lives: font 1 is Helvetica in WinAnsi, font 2 is Symbol.
auto encode_glyph(char32_t c) -> std::pair<int, unsigned> {
    constexpr std::array<std::pair<char32_t, unsigned>, 24> kSymbols{{
        {U'\u0393', 'G'}, {U'\u0394', 'D'}, {U'\u03A3', 'S'}, {U'\u03A6', 'F'}, {U'\u03A9', 'W'}, {U'\u03B1', 'a'},
        {U'\u03B2', 'b'}, {U'\u03B3', 'g'}, {U'\u03B4', 'd'}, {U'\u03B5', 'e'}, {U'\u03B8', 'q'}, {U'\u03BB', 'l'},
        {U'\u03BC', 'm'}, {U'\u03BD', 'n'}, {U'\u03C0', 'p'}, {U'\u03C1', 'r'}, {U'\u03C3', 's'}, {U'\u03C4', 't'},
        {U'\u03C6', 'j'}, {U'\u03C7', 'c'}, {U'\u03C9', 'w'}, {U'\u2212', '-'}, {U'\u2192', 0xAE},
        {U'\u221E', 0xA5}}};
    if ((c >= 32 && c < 127) || (c >= 0xA0 && c <= 0xFF)) {
        return {1, static_cast<unsigned>(c)};
    }
    const auto found = std::ranges::find(kSymbols, c, [](const auto& s) { return s.first; });
    return found == kSymbols.end() ? std::pair{1, static_cast<unsigned>('?')} : std::pair{2, found->second};
}

class Objects {
public:
    // Reserves a number; its body is set later.
    auto reserve() -> std::size_t {
        bodies_.emplace_back();
        return bodies_.size();
    }
    auto set(std::size_t number, std::string body) -> void { bodies_.at(number - 1) = std::move(body); }
    auto add(std::string body) -> std::size_t {
        const std::size_t number = reserve();
        set(number, std::move(body));
        return number;
    }
    auto stream(const std::string& dictionary, std::string_view data) -> std::size_t {
        const std::string packed = zlib_compress(data);
        return add(std::format("<< {} /Filter /FlateDecode /Length {} >>\nstream\n", dictionary, packed.size()) +
                   packed + "\nendstream");
    }
    // The file, with its cross-reference table. Object 1 is the catalog.
    [[nodiscard]] auto file() const -> std::string {
        std::string out = "%PDF-1.4\n%\xe2\xe3\xcf\xd3\n";
        std::vector<std::size_t> offsets;
        std::size_t number = 0;
        for (const std::string& body : bodies_) {
            offsets.push_back(out.size());
            out += std::format("{} 0 obj\n", ++number) + body + "\nendobj\n";
        }
        const std::size_t table = out.size();
        out += std::format("xref\n0 {}\n0000000000 65535 f \n", bodies_.size() + 1);
        for (const std::size_t offset : offsets) {
            out += std::format("{:010} 00000 n \n", offset);
        }
        out += std::format("trailer\n<< /Size {} /Root 1 0 R >>\nstartxref\n{}\n%%EOF\n", bodies_.size() + 1, table);
        return out;
    }

private:
    std::vector<std::string> bodies_;
};

}  // namespace

auto to_pdf(const Scene& scene) -> Result<std::string> {
    return flatten(scene).and_then([&](const auto& list) -> Result<std::string> {
        Objects objects;
        const std::size_t catalog = objects.reserve();
        const std::size_t pages = objects.reserve();
        const std::size_t page = objects.reserve();
        const std::size_t helvetica =
            objects.add("<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>");
        const std::size_t symbol = objects.add("<< /Type /Font /Subtype /Type1 /BaseFont /Symbol >>");

        std::vector<std::pair<std::uint8_t, std::uint8_t>> alphas;
        const auto transparency = [&](std::uint8_t fill, std::uint8_t stroke) {
            const std::pair key{fill, stroke};
            auto found = std::ranges::find(alphas, key);
            if (found == alphas.end()) {
                alphas.push_back(key);
                found = std::prev(alphas.end());
            }
            return std::format("/G{} gs\n", found - alphas.begin());
        };

        const std::int64_t height = list.height;
        const auto point = [&](Spot p) { return decimal(p.x) + " " + decimal(height - p.y); };
        std::string content = "1 J 1 j\n";
        std::string images;
        std::size_t image_count = 0;
        if (const auto& back = list.background) {
            content += std::format("{} rg 0 0 {} {} re f\n", color_operands(*back), decimal(list.width), decimal(height));
        }
        for (const Item& item : list.items) {
            content += "q\n";
            if (const auto path = get_ref<PathItem>(item)) {
                const Style& style = path->get().style;
                const std::uint8_t fill = style.fill ? style.fill->a : 255;
                const std::uint8_t stroke = style.stroke ? style.stroke->a : 255;
                if (fill != 255 || stroke != 255) {
                    content += transparency(fill, stroke);
                }
                if (style.fill) {
                    content += color_operands(*style.fill) + " rg\n";
                }
                if (style.stroke) {
                    content += color_operands(*style.stroke) + " RG " + decimal(quantize(style.width)) + " w\n";
                    if (!style.dash.empty()) {
                        content += "[";
                        for (const double d : style.dash) {
                            content += decimal(quantize(d)) + " ";
                        }
                        content += "] 0 d\n";
                    }
                }
                for (const FlatStep& s : path->get().steps) {
                    switch (s.kind) {
                        case Step::move: content += point(s.to) + " m\n"; break;
                        case Step::line: content += point(s.to) + " l\n"; break;
                        case Step::cubic:
                            content += point(s.first) + " " + point(s.second) + " " + point(s.to) + " c\n";
                            break;
                        case Step::close: content += "h\n"; break;
                    }
                }
                const bool odd = style.even_odd;
                content += style.fill && style.stroke ? (odd ? "B*\n" : "B\n") : style.fill ? (odd ? "f*\n" : "f\n") : "S\n";
            } else if (const auto text = get_ref<TextItem>(item)) {
                const TextItem& t = text->get();
                if (t.color.a != 255) {
                    content += transparency(t.color.a, t.color.a);
                }
                double width = 0.0;
                for (const char32_t c : t.text) {
                    width += advance_width(c) * t.size / 1000.0;
                }
                const double shift = t.anchor == Anchor::start ? 0.0 : t.anchor == Anchor::middle ? width / 2.0 : width;
                const double turn = t.angle * std::numbers::pi / 180.0;
                const double cosine = std::cos(turn);
                const double sine = std::sin(turn);
                const double x = static_cast<double>(t.at.x) / 100.0 - shift * cosine;
                const double y = static_cast<double>(height - t.at.y) / 100.0 - shift * sine;
                content += color_operands(t.color) + " rg\nBT\n";
                content += std::format("{} {} {} {} {} {} Tm\n", fixed4(cosine), fixed4(sine), fixed4(-sine),
                                       fixed4(cosine), fixed4(x), fixed4(y));
                // Runs of one font, as hexadecimal strings, which need no escaping.
                int font = 0;
                std::string run;
                const auto flush = [&] {
                    if (!run.empty()) {
                        content += std::format("/F{} {} Tf <{}> Tj\n", font, decimal(quantize(t.size)), run);
                        run.clear();
                    }
                };
                for (const char32_t c : t.text) {
                    const auto [wanted, code] = encode_glyph(c);
                    if (wanted != font) {
                        flush();
                        font = wanted;
                    }
                    run += std::format("{:02X}", code);
                }
                flush();
                content += "ET\n";
            } else {
                const ImageItem& image = std::get<ImageItem>(item);
                std::string rgb;
                std::string alpha;
                for (const Color& c : image.pixels) {
                    rgb += {static_cast<char>(c.r), static_cast<char>(c.g), static_cast<char>(c.b)};
                    alpha.push_back(static_cast<char>(c.a));
                }
                std::string dictionary = std::format(
                    "/Type /XObject /Subtype /Image /Width {} /Height {} /BitsPerComponent 8", image.columns, image.rows);
                std::string mask;
                if (std::ranges::any_of(image.pixels, [](const Color& c) { return c.a != 255; })) {
                    mask = std::format(" /SMask {} 0 R", objects.stream(dictionary + " /ColorSpace /DeviceGray", alpha));
                }
                const std::size_t number = objects.stream(dictionary + " /ColorSpace /DeviceRGB" + mask, rgb);
                images += std::format("/I{} {} 0 R ", image_count, number);
                content += std::format("{} 0 0 {} {} cm /I{} Do\n", decimal(image.extent.x), decimal(image.extent.y),
                                       point({image.corner.x, image.corner.y + image.extent.y}), image_count);
                ++image_count;
            }
            content += "Q\n";
        }
        const std::size_t stream = objects.stream("", content);
        std::string states;
        std::size_t k = 0;
        for (const auto& [fill, stroke] : alphas) {
            states += std::format("/G{} << /ca {} /CA {} >> ", k++, fixed4(fill / 255.0), fixed4(stroke / 255.0));
        }
        objects.set(catalog, std::format("<< /Type /Catalog /Pages {} 0 R >>", pages));
        objects.set(pages, std::format("<< /Type /Pages /Kids [{} 0 R] /Count 1 >>", page));
        objects.set(page, std::format("<< /Type /Page /Parent {} 0 R /MediaBox [0 0 {} {}] /Contents {} 0 R /Resources "
                                      "<< /Font << /F1 {} 0 R /F2 {} 0 R >> /ExtGState << {}>> /XObject << {}>> >> >>",
                                      pages, decimal(list.width), decimal(height), stream, helvetica, symbol, states,
                                      images));
        return objects.file();
    });
}

}  // namespace nimblecas::graphics
