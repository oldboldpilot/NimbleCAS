// The rasterizer and the PNG and zlib writers.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graphics;

import std;
import nimblecas.core;

namespace nimblecas::graphics {

namespace {

constexpr int kSamples = 5;  // scanlines to a pixel row; along the line coverage is exact

using Loop = std::vector<Point>;

struct Canvas {
    Bitmap bitmap;

    auto blend(std::size_t at, Color source, double coverage) -> void {
        Color& out = bitmap.pixels[at];
        const double sa = std::min(coverage, 1.0) * source.a / 255.0;
        if (sa <= 0.0) {
            return;
        }
        const double da = out.a / 255.0 * (1.0 - sa);
        const double total = sa + da;
        const auto mix = [&](std::uint8_t s, std::uint8_t d) {
            return static_cast<std::uint8_t>((s * sa + d * da) / total + 0.50003);
        };
        out = {mix(source.r, out.r), mix(source.g, out.g), mix(source.b, out.b),
               static_cast<std::uint8_t>(total * 255.0 + 0.50003)};
    }

    // Fills the union (nonzero) or the even-odd interior of closed loops given in pixels.
    auto fill(const std::vector<Loop>& loops, Color color, bool even_odd) -> void {
        struct Edge {
            double top;
            double bottom;
            double x;  // at the top
            double slope;
            int winding;
        };
        std::vector<Edge> edges;
        double left = static_cast<double>(bitmap.width);
        double right = 0.0;
        for (const Loop& loop : loops) {
            if (loop.size() < 3) {
                continue;
            }
            Point a = loop.back();
            for (const Point& b : loop) {
                left = std::min(left, b.x);
                right = std::max(right, b.x);
                if (a.y != b.y) {
                    const Point& high = a.y < b.y ? a : b;
                    const Point& low = a.y < b.y ? b : a;
                    edges.push_back({high.y, low.y, high.x, (low.x - high.x) / (low.y - high.y), a.y < b.y ? 1 : -1});
                }
                a = b;
            }
        }
        if (edges.empty()) {
            return;
        }
        std::ranges::stable_sort(edges, {}, &Edge::top);
        const auto width = static_cast<double>(bitmap.width);
        const auto first_column = static_cast<std::size_t>(std::clamp(std::floor(left), 0.0, width));
        const auto last_column = static_cast<std::size_t>(std::clamp(std::ceil(right), 0.0, width));
        if (first_column >= last_column) {
            return;
        }
        double lowest = edges.front().bottom;
        for (const Edge& e : edges) {
            lowest = std::max(lowest, e.bottom);
        }
        const auto height = static_cast<double>(bitmap.height);
        const auto first_row = static_cast<std::size_t>(std::clamp(std::floor(edges.front().top), 0.0, height));
        const auto last_row = static_cast<std::size_t>(std::clamp(std::ceil(lowest), 0.0, height));
        std::vector<double> coverage(bitmap.width + 1);
        std::vector<Edge> active;
        std::vector<std::pair<double, int>> crossings;
        auto next = edges.begin();
        for (std::size_t row = first_row; row < last_row; ++row) {
            std::ranges::fill(coverage, 0.0);
            while (next != edges.end() && next->top < static_cast<double>(row) + 1.0) {
                active.push_back(*next++);
            }
            std::erase_if(active, [&](const Edge& e) { return e.bottom <= static_cast<double>(row); });
            for (int sample = 0; sample < kSamples; ++sample) {
                const double y = static_cast<double>(row) + (sample + 0.5) / kSamples;
                crossings.clear();
                for (const Edge& e : active) {
                    if (e.top <= y && y < e.bottom) {
                        crossings.emplace_back(e.x + (y - e.top) * e.slope, e.winding);
                    }
                }
                std::ranges::sort(crossings);
                int winding = 0;
                double from = 0.0;
                for (const auto& [x, turn] : crossings) {
                    const bool was = even_odd ? winding % 2 != 0 : winding != 0;
                    winding += turn;
                    const bool is = even_odd ? winding % 2 != 0 : winding != 0;
                    if (!was && is) {
                        from = x;
                    } else if (was && !is) {
                        add_span(coverage, from, x, width);
                    }
                }
            }
            for (std::size_t column = first_column; column < last_column; ++column) {
                if (coverage[column] > 0.0) {
                    blend(row * bitmap.width + column, color, coverage[column]);
                }
            }
        }
    }

    static auto add_span(std::vector<double>& coverage, double from, double to, double width) -> void {
        from = std::clamp(from, 0.0, width);
        to = std::clamp(to, 0.0, width);
        constexpr double weight = 1.0 / kSamples;
        for (auto column = static_cast<std::size_t>(from); static_cast<double>(column) < to; ++column) {
            const double left = std::max(from, static_cast<double>(column));
            const double right = std::min(to, static_cast<double>(column) + 1.0);
            coverage[column] += (right - left) * weight;
        }
    }
};

// A twelve-sided disc, turning the same way as the quadrilaterals of a stroke.
auto disc(Point c, double r) -> Loop {
    constexpr double h = 0.8660254037844386;
    constexpr std::array<std::pair<double, double>, 12> units{{{1, 0}, {h, -0.5}, {0.5, -h}, {0, -1}, {-0.5, -h},
                                                              {-h, -0.5}, {-1, 0}, {-h, 0.5}, {-0.5, h}, {0, 1},
                                                              {0.5, h}, {h, 0.5}}};
    Loop out;
    for (const auto& [x, y] : units) {
        out.push_back({c.x + r * x, c.y + r * y});
    }
    return out;
}

// The outline of a polyline with round ends and joins.
auto stroke_loops(const Loop& line, double width, std::vector<Loop>& out) -> void {
    const double half = width / 2.0;
    std::optional<Point> before;
    for (const Point& p : line) {
        if (before) {
            const double dx = p.x - before->x;
            const double dy = p.y - before->y;
            const double length = std::sqrt(dx * dx + dy * dy);
            if (length > 0.0) {
                const double nx = -dy / length * half;
                const double ny = dx / length * half;
                out.push_back({{before->x + nx, before->y + ny},
                               {p.x + nx, p.y + ny},
                               {p.x - nx, p.y - ny},
                               {before->x - nx, before->y - ny}});
            }
        }
        out.push_back(disc(p, half));
        before = p;
    }
}

// The dashes of a polyline.
auto dashed(const Loop& line, const std::vector<double>& dash) -> std::vector<Loop> {
    if (dash.empty() || line.empty()) {
        return {line};
    }
    double total = 0.0;
    Point last = line.front();
    for (const Point& p : line) {
        total += std::abs(p.x - last.x) + std::abs(p.y - last.y);
        last = p;
    }
    // A pattern too fine for the length is drawn solid.
    if (total / *std::ranges::min_element(dash) > 20'000.0) {
        return {line};
    }
    std::vector<Loop> out;
    std::size_t entry = 0;
    double left = dash.front();
    bool on = true;
    Point at = line.front();
    Loop piece{at};
    for (const Point& to : line) {
        for (;;) {
            const double dx = to.x - at.x;
            const double dy = to.y - at.y;
            const double length = std::sqrt(dx * dx + dy * dy);
            if (length <= left) {
                left -= length;
                at = to;
                if (on) {
                    piece.push_back(at);
                }
                break;
            }
            at = {at.x + dx * (left / length), at.y + dy * (left / length)};
            if (on) {
                piece.push_back(at);
                out.push_back(std::move(piece));
                piece.clear();
            } else {
                piece = {at};
            }
            on = !on;
            entry = (entry + 1) % (dash.size() % 2 == 0 ? dash.size() : 2 * dash.size());
            const std::size_t phase = entry % dash.size();
            left = dash[phase];
        }
    }
    if (on && piece.size() > 1) {
        out.push_back(std::move(piece));
    }
    return out;
}

// The subpaths of an item in pixels, curves cut into lines.
auto loops_of(const PathItem& item, double scale) -> std::vector<std::pair<Loop, bool>> {
    std::vector<std::pair<Loop, bool>> out;
    const auto pixel = [scale](Spot s) {
        return Point{static_cast<double>(s.x) * scale / 100.0, static_cast<double>(s.y) * scale / 100.0};
    };
    for (const FlatStep& s : item.steps) {
        if (s.kind == Step::move || out.empty()) {
            out.push_back({{pixel(s.to)}, false});
        } else if (s.kind == Step::line) {
            out.back().first.push_back(pixel(s.to));
        } else if (s.kind == Step::close) {
            out.back().second = true;
        } else {
            const Point a = out.back().first.back();
            const Point b = pixel(s.first);
            const Point c = pixel(s.second);
            const Point d = pixel(s.to);
            const double around = std::abs(b.x - a.x) + std::abs(b.y - a.y) + std::abs(c.x - b.x) +
                                  std::abs(c.y - b.y) + std::abs(d.x - c.x) + std::abs(d.y - c.y);
            const int pieces = static_cast<int>(std::clamp(around / 4.0, 4.0, 96.0));
            for (int i = 1; i <= pieces; ++i) {
                const double t = static_cast<double>(i) / pieces;
                const double u = 1.0 - t;
                out.back().first.push_back(
                    {u * u * u * a.x + 3 * u * u * t * b.x + 3 * u * t * t * c.x + t * t * t * d.x,
                     u * u * u * a.y + 3 * u * u * t * b.y + 3 * u * t * t * c.y + t * t * t * d.y});
            }
        }
    }
    return out;
}

auto draw_path(Canvas& canvas, const PathItem& item, double scale) -> void {
    const auto loops = loops_of(item, scale);
    if (item.style.fill) {
        std::vector<Loop> areas;
        for (const auto& [loop, closed] : loops) {
            areas.push_back(loop);
        }
        canvas.fill(areas, *item.style.fill, item.style.even_odd);
    }
    if (item.style.stroke) {
        std::vector<double> dash = item.style.dash;
        for (double& d : dash) {
            d = std::max(d * scale, 0.25);
        }
        std::vector<Loop> outline;
        for (const auto& [loop, closed] : loops) {
            Loop line = loop;
            if (closed) {
                line.push_back(loop.front());
            }
            for (const Loop& piece : dashed(line, dash)) {
                stroke_loops(piece, item.style.width * scale, outline);
            }
        }
        canvas.fill(outline, *item.style.stroke, false);
    }
}

auto draw_text(Canvas& canvas, const TextItem& item, double scale) -> void {
    const double size = item.size * scale;
    double width = 0.0;
    for (const char32_t c : item.text) {
        width += advance_width(c) * size / 1000.0;
    }
    const double turn = -item.angle * std::numbers::pi / 180.0;
    const double cosine = std::cos(turn);
    const double sine = std::sin(turn);
    const Point origin{static_cast<double>(item.at.x) * scale / 100.0,
                       static_cast<double>(item.at.y) * scale / 100.0};
    double pen = item.anchor == Anchor::start ? 0.0 : item.anchor == Anchor::middle ? -width / 2.0 : -width;
    const double thickness = std::max(size * 0.078, 0.9);
    std::vector<Loop> outline;
    for (const char32_t c : item.text) {
        const double advance = advance_width(c) * size / 1000.0;
        // Raised and lowered digits are the digit, smaller and off the line.
        char32_t drawn = c;
        double shrink = 1.0;
        double shift = 0.0;
        if (c >= 0x2080 && c <= 0x2089) {
            drawn = U'0' + (c - 0x2080);
            shrink = 0.65;
            shift = 0.16 * size;
        } else if (c == 0x2070 || (c >= 0x2074 && c <= 0x2079) || c == 0xB9 || c == 0xB2 || c == 0xB3) {
            drawn = c == 0xB9 ? U'1' : c == 0xB2 ? U'2' : c == 0xB3 ? U'3' : U'0' + (c - 0x2070);
            shrink = 0.65;
            shift = -0.33 * size;
        }
        const std::string_view strokes = glyph_strokes(drawn);
        int widest = 0;
        bool is_x = true;
        for (const char digit : strokes) {
            if (digit == ' ') {
                is_x = true;
                continue;
            }
            if (is_x) {
                widest = std::max(widest, digit - '0');
            }
            is_x = !is_x;
        }
        for (const auto part : std::views::split(strokes, ' ')) {
            Loop line;
            std::optional<int> x;
            for (const char digit : part) {
                if (!x) {
                    x = digit - '0';
                    continue;
                }
                const double u = pen + (widest == 0 ? advance / 2.0 : advance * (0.12 + 0.7 * *x / widest));
                const double v = -(digit - '0' - 2) * size * shrink * 0.718 / 6.0 + shift;
                line.push_back({origin.x + u * cosine - v * sine, origin.y + u * sine + v * cosine});
                x.reset();
            }
            stroke_loops(line, thickness, outline);
        }
        pen += advance;
    }
    canvas.fill(outline, item.color, false);
}

auto draw_image(Canvas& canvas, const ImageItem& image, double scale) -> void {
    const double left = static_cast<double>(image.corner.x) * scale / 100.0;
    const double top = static_cast<double>(image.corner.y) * scale / 100.0;
    const double wide = static_cast<double>(image.extent.x) * scale / 100.0;
    const double high = static_cast<double>(image.extent.y) * scale / 100.0;
    const auto first = [](double v) { return static_cast<std::size_t>(std::max(0.0, std::floor(v + 0.5))); };
    const std::size_t right = std::min(canvas.bitmap.width, first(left + wide));
    const std::size_t bottom = std::min(canvas.bitmap.height, first(top + high));
    const auto cell = [](double offset, double extent, std::size_t count) {
        const double k = std::floor(offset / extent * static_cast<double>(count));
        return static_cast<std::size_t>(std::clamp(k, 0.0, static_cast<double>(count - 1)));
    };
    for (std::size_t y = first(top); y < bottom; ++y) {
        const std::size_t j = cell(static_cast<double>(y) + 0.5 - top, high, image.rows);
        for (std::size_t x = first(left); x < right; ++x) {
            const std::size_t i = cell(static_cast<double>(x) + 0.5 - left, wide, image.columns);
            const std::size_t source = j * image.columns + i;
            canvas.blend(y * canvas.bitmap.width + x, image.pixels[source], 1.0);
        }
    }
}

// --- zlib ----------------------------------------------------------------------

class BitWriter {
public:
    std::string out;
    // `count` bits of `value`, least significant first.
    auto put(std::uint32_t value, int count) -> void {
        buffer_ |= static_cast<std::uint64_t>(value) << held_;
        held_ += count;
        while (held_ >= 8) {
            out.push_back(static_cast<char>(static_cast<unsigned char>(buffer_ & 0xFFU)));
            buffer_ >>= 8U;
            held_ -= 8;
        }
    }
    // A Huffman code goes most significant bit first.
    auto code(std::uint32_t value, int count) -> void {
        std::uint32_t reversed = 0;
        for (int i = 0; i < count; ++i) {
            reversed |= ((value >> i) & 1U) << (count - 1 - i);
        }
        put(reversed, count);
    }
    auto flush() -> void {
        if (held_ > 0) {
            put(0, 8 - held_);
        }
    }

private:
    std::uint64_t buffer_{0};
    int held_{0};
};

auto literal(BitWriter& w, std::uint32_t symbol) -> void {
    if (symbol < 144) {
        w.code(0x30 + symbol, 8);
    } else if (symbol < 256) {
        w.code(0x190 + symbol - 144, 9);
    } else if (symbol < 280) {
        w.code(symbol - 256, 7);
    } else {
        w.code(0xC0 + symbol - 280, 8);
    }
}

constexpr std::array<std::uint16_t, 29> kLengthBase{3,  4,  5,  6,  7,  8,  9,  10,  11,  13,  15,  17,  19,  23, 27,
                                                    31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
constexpr std::array<std::uint8_t, 29> kLengthExtra{0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2,
                                                    2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
constexpr std::array<std::uint16_t, 30> kDistanceBase{
    1,   2,   3,   4,   5,    7,    9,    13,   17,   25,   33,   49,    65,    97,    129,
    193, 257, 385, 513, 769,  1025, 1537, 2049, 3073, 4097, 6145, 8193,  12289, 16385, 24577};
constexpr std::array<std::uint8_t, 30> kDistanceExtra{0, 0, 0, 0, 1, 1, 2, 2,  3,  3,  4,  4,  5,  5,  6,
                                                      6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};

auto back_reference(BitWriter& w, std::uint32_t length, std::uint32_t distance) -> void {
    const auto l = static_cast<std::size_t>(std::ranges::upper_bound(kLengthBase, length) - kLengthBase.begin() - 1);
    literal(w, static_cast<std::uint32_t>(257 + l));
    w.put(length - kLengthBase.at(l), kLengthExtra.at(l));
    const auto d =
        static_cast<std::size_t>(std::ranges::upper_bound(kDistanceBase, distance) - kDistanceBase.begin() - 1);
    w.code(static_cast<std::uint32_t>(d), 5);
    w.put(distance - kDistanceBase.at(d), kDistanceExtra.at(d));
}

auto big_endian(std::string& out, std::uint32_t v) -> void {
    for (const int shift : {24, 16, 8, 0}) {
        out.push_back(static_cast<char>(static_cast<unsigned char>((v >> shift) & 0xFFU)));
    }
}

auto crc32(std::string_view bytes) -> std::uint32_t {
    static constexpr auto table = [] {
        std::array<std::uint32_t, 256> t{};
        std::uint32_t n = 0;
        for (auto& entry : t) {
            std::uint32_t c = n++;
            for (int k = 0; k < 8; ++k) {
                c = (c & 1U) != 0 ? 0xEDB88320U ^ (c >> 1U) : c >> 1U;
            }
            entry = c;
        }
        return t;
    }();
    std::uint32_t c = 0xFFFFFFFFU;
    for (const char b : bytes) {
        c = table.at((c ^ static_cast<unsigned char>(b)) & 0xFFU) ^ (c >> 8U);
    }
    return c ^ 0xFFFFFFFFU;
}

}  // namespace

auto png_chunk(std::string_view type, std::string_view data) -> std::string {
    std::string out;
    big_endian(out, static_cast<std::uint32_t>(data.size()));
    std::string body{type};
    body += data;
    out += body;
    big_endian(out, crc32(body));
    return out;
}

auto zlib_compress(std::string_view bytes) -> std::string {
    constexpr std::size_t kWindow = 32'768;
    constexpr std::size_t kHash = 32'768;
    constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();
    BitWriter w;
    w.out = "\x78\x9c";
    w.put(1, 1);  // the last block
    w.put(1, 2);  // fixed codes
    std::vector<std::size_t> head(kHash, kNone);
    std::vector<std::size_t> before(kWindow, kNone);
    const auto byte = [&](std::size_t i) { return static_cast<std::uint32_t>(static_cast<unsigned char>(bytes[i])); };
    const auto remember = [&](std::size_t i) {
        if (bytes.size() - i < 3) {
            return;
        }
        const std::size_t h = ((byte(i) << 10U) ^ (byte(i + 1) << 5U) ^ byte(i + 2)) % kHash;
        const std::size_t slot = i % kWindow;
        before[slot] = head[h];
        head[h] = i;
    };
    std::size_t at = 0;
    while (at < bytes.size()) {
        std::size_t best = 0;
        std::size_t from = 0;
        if (bytes.size() - at >= 3) {
            const std::size_t h = ((byte(at) << 10U) ^ (byte(at + 1) << 5U) ^ byte(at + 2)) % kHash;
            std::size_t candidate = head[h];
            const std::size_t most = std::min<std::size_t>(258, bytes.size() - at);
            const std::string_view here = bytes.substr(at, most);
            for (int tries = 0; tries < 48 && candidate != kNone && at - candidate <= kWindow; ++tries) {
                const std::string_view there = bytes.substr(candidate, most);
                const auto length =
                    static_cast<std::size_t>(std::ranges::mismatch(here, there).in1 - here.begin());
                if (length > best) {
                    best = length;
                    from = candidate;
                }
                const std::size_t slot = candidate % kWindow;
                const std::size_t older = before[slot];
                if (older >= candidate) {
                    break;  // the slot has been reused
                }
                candidate = older;
            }
        }
        if (best >= 3) {
            back_reference(w, static_cast<std::uint32_t>(best), static_cast<std::uint32_t>(at - from));
            for (std::size_t i = 0; i < best; ++i) {
                remember(at++);
            }
        } else {
            literal(w, byte(at));
            remember(at++);
        }
    }
    literal(w, 256);
    w.flush();
    std::uint32_t a = 1;
    std::uint32_t b = 0;
    for (const char c : bytes) {
        a = (a + static_cast<unsigned char>(c)) % 65521U;
        b = (b + a) % 65521U;
    }
    big_endian(w.out, (b << 16U) | a);
    return std::move(w.out);
}

auto base64(std::string_view bytes) -> std::string {
    constexpr std::string_view alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    std::string out;
    std::uint32_t buffer = 0;
    int held = 0;
    for (const char c : bytes) {
        buffer = ((buffer << 8U) | static_cast<unsigned char>(c)) & 0xFFFFFFU;
        held += 8;
        while (held >= 6) {
            held -= 6;
            out.push_back(alphabet[(buffer >> held) & 63U]);
        }
    }
    if (held > 0) {
        const std::uint32_t last = (buffer << (6 - held)) & 63U;
        out.push_back(alphabet[last]);
    }
    out.append((4 - out.size() % 4) % 4, '=');
    return out;
}

auto png_rows(const Bitmap& bitmap, bool alpha) -> Result<std::string> {
    if (bitmap.width == 0 || bitmap.height == 0 || bitmap.pixels.size() / bitmap.width != bitmap.height ||
        bitmap.pixels.size() % bitmap.width != 0) {
        return make_error<std::string>(MathError::domain_error);
    }
    if (bitmap.pixels.size() > kMaxBitmapPixels) {
        return make_error<std::string>(MathError::not_implemented);
    }
    const std::size_t step = alpha ? 4 : 3;
    std::string filtered;
    std::vector<std::uint8_t> above(bitmap.width * step);
    std::vector<std::uint8_t> row(bitmap.width * step);
    for (std::size_t y = 0; y < bitmap.height; ++y) {
        std::size_t k = 0;
        for (const Color& c : std::span{bitmap.pixels}.subspan(y * bitmap.width, bitmap.width)) {
            row[k++] = c.r;
            row[k++] = c.g;
            row[k++] = c.b;
            if (alpha) {
                row[k++] = c.a;
            }
        }
        // None, Sub or Up, whichever leaves the smallest differences.
        std::array<std::string, 3> tries;
        std::array<std::size_t, 3> cost{};
        for (std::size_t kind = 0; kind < 3; ++kind) {
            std::string& text = tries.at(kind);
            text.reserve(row.size());
            std::array<std::uint8_t, 4> left{};
            std::size_t i = 0;
            for (const std::uint8_t v : row) {
                const std::uint8_t base = kind == 0 ? 0 : kind == 1 ? left.at(i % step) : above[i];
                const auto d = static_cast<std::uint8_t>(v - base);
                text.push_back(static_cast<char>(d));
                cost.at(kind) += std::min<std::size_t>(d, 256U - d);
                left.at(i % step) = v;
                ++i;
            }
        }
        const auto kind = static_cast<std::size_t>(std::ranges::min_element(cost) - cost.begin());
        filtered.push_back(static_cast<char>(kind));
        filtered += tries.at(kind);
        above = row;
    }
    return zlib_compress(filtered);
}

auto encode_png(const Bitmap& bitmap) -> Result<std::string> {
    const bool alpha = !std::ranges::all_of(bitmap.pixels, [](const Color& c) { return c.a == 255; });
    return png_rows(bitmap, alpha).transform([&](const std::string& rows) {
        std::string header;
        big_endian(header, static_cast<std::uint32_t>(bitmap.width));
        big_endian(header, static_cast<std::uint32_t>(bitmap.height));
        header.push_back(8);
        header.push_back(alpha ? 6 : 2);
        header.append(3, '\0');
        return "\x89PNG\r\n\x1a\n" + png_chunk("IHDR", header) + png_chunk("IDAT", rows) + png_chunk("IEND", {});
    });
}

auto rasterize(const Scene& scene, double scale) -> Result<Bitmap> {
    if (!(scale >= 0.1 && scale <= 8.0)) {
        return make_error<Bitmap>(MathError::domain_error);
    }
    return flatten(scene).and_then([&](const auto& list) -> Result<Bitmap> {
        const auto side = [scale](std::int64_t hundredths) {
            return static_cast<std::size_t>(std::max(1.0, std::floor(static_cast<double>(hundredths) * scale / 100.0 + 0.5)));
        };
        const std::size_t width = side(list.width);
        const std::size_t height = side(list.height);
        if (width > kMaxBitmapPixels / height) {
            return make_error<Bitmap>(MathError::not_implemented);
        }
        Canvas canvas{{width, height, std::vector<Color>(width * height, list.background.value_or(Color{0, 0, 0, 0}))}};
        for (const Item& item : list.items) {
            if (const auto path = get_ref<PathItem>(item)) {
                draw_path(canvas, path->get(), scale);
            } else if (const auto text = get_ref<TextItem>(item)) {
                draw_text(canvas, text->get(), scale);
            } else {
                draw_image(canvas, std::get<ImageItem>(item), scale);
            }
        }
        return std::move(canvas.bitmap);
    });
}

auto to_png(const Scene& scene, double scale) -> Result<std::string> {
    const auto bitmap = rasterize(scene, scale);
    return bitmap ? encode_png(*bitmap) : make_error<std::string>(bitmap.error());
}

}  // namespace nimblecas::graphics
