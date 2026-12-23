// Sets on the line of numbers, clouds of words, and the diagram of colours.
// @author Olumuyiwa Oluwasanmi

module nimblecas.charts;

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.plot;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::charts {

namespace {

using graphics::Anchor;
using graphics::Color;
using graphics::Point;
using graphics::Rect;
using graphics::Style;
using plot::series_color;

}  // namespace

// --- Numbers ---------------------------------------------------------------------------------------------------

auto number_line(std::span<const NumberSet> sets, const Options& options) -> Result<Scene> {
    std::vector<double> ends;
    bool good = !sets.empty();
    bool small = sets.size() <= 40;
    for (const NumberSet& s : sets) {
        small = small && s.points.size() <= 1000 && s.intervals.size() <= 1000;
        good = good && finite(s.points);
        ends.insert(ends.end(), s.points.begin(), s.points.end());
        for (const Interval& i : s.intervals) {
            good = good && i.low <= i.high && i.low < std::numeric_limits<double>::infinity() &&
                   i.high > -std::numeric_limits<double>::infinity();
            for (const double v : {i.low, i.high}) {
                if (std::isfinite(v)) {
                    good = good && finite(v);
                    ends.push_back(v);
                }
            }
        }
    }
    return demand(good).and_then([&] { return demand(small, MathError::not_implemented); }).and_then([&] {
        if (ends.empty()) {
            ends = {-1.0, 1.0};
        }
        const auto [a, b] = range_of(ends);
        const double pad = b > a ? 0.1 * (b - a) : std::max(0.5 * std::abs(a), 1.0);
        Options o = options;
        preset(o.x_min, a - pad);
        preset(o.x_max, b + pad);
        const double from = o.x_min.value_or(0.0);
        const double to = o.x_max.value_or(1.0);
        const double arrow = 0.02 * (to - from);
        Board board{o, {}};
        std::vector<plot::Tick> names;
        double y = static_cast<double>(sets.size());
        std::size_t i = 0;
        for (const NumberSet& s : sets) {
            const Color color = series_color(i);
            board.line({from, y}, {to, y}, Style::stroked(board.page().faint, 1.0));
            for (const Interval& part : s.intervals) {
                const double lo = std::isfinite(part.low) ? part.low : from;
                const double hi = std::isfinite(part.high) ? part.high : to;
                board.line({lo, y}, {hi, y}, Style::stroked(color, 3.0));
                const auto end = [&](double v, double place, bool with, double side) {
                    if (std::isfinite(v)) {
                        board.disc({place, y}, 4.0, {.fill = with ? color : board.page().background, .stroke = color, .width = 1.6, .dash = {}});
                    } else {
                        board.polygon({{place, y}, {place - side * arrow, y + 0.13}, {place - side * arrow, y - 0.13}}, Style::filled(color));
                    }
                };
                end(part.low, lo, part.with_low, -1.0);
                end(part.high, hi, part.with_high, 1.0);
            }
            for (const double p : s.points) {
                board.disc({p, y}, 4.0, Style::filled(color));
            }
            names.push_back({y, s.label});
            y -= 1.0;
            ++i;
        }
        preset(board.options.y_ticks, std::move(names));
        preset(board.options.y_min, 0.4);
        preset(board.options.y_max, static_cast<double>(sets.size()) + 0.6);
        return board.render();
    });
}

// --- Words -------------------------------------------------------------------------------------------------------

auto word_cloud(std::span<const Word> words, const Options& options) -> Result<Scene> {
    const bool good = !words.empty() && std::ranges::all_of(words, [](const Word& w) {
        return finite(w.weight) && w.weight > 0.0 && w.text.size() <= graphics::kMaxTextLength;
    });
    return demand(good)
        .and_then([&] { return demand(words.size() <= kMaxWords, MathError::not_implemented); })
        .and_then([&] { return sheet(options); })
        .transform([&](Sheet page) {
            std::vector<std::size_t> order(words.size());
            std::ranges::iota(order, std::size_t{0});
            std::ranges::stable_sort(order, std::greater{}, [&](std::size_t i) { return words[i].weight; });
            const double most = words[order.front()].weight;
            // The letters of the heaviest word: as high as the words together have room for, and it fits alone.
            double area = 0.0;
            double widest = 0.0;
            for (const Word& w : words) {
                const double part = w.weight / most;
                area += graphics::text_width(w.text, 1.0) * part * part;
                widest = std::max(widest, graphics::text_width(w.text, 1.0) * part);
            }
            const Rect& room = page.room;
            double size = std::min({std::sqrt(0.42 * room.width * room.height / std::max(area, 1e-6)), 0.3 * room.height,
                                    0.95 * room.width / std::max(widest, 1e-6)});
            size = std::floor(size * 4.0 + 0.003) / 4.0;
            const Point centre{std::floor(room.x + 0.5 * room.width), std::floor(room.y + 0.5 * room.height)};
            std::vector<Rect> taken;
            std::size_t rank = 0;
            for (const std::size_t i : order) {
                const double letters = std::max(std::floor(size * (words[i].weight / most) * 4.0 + 0.003) / 4.0, 6.0);
                graphics::Text text{.at = {}, .text = words[i].text, .size = letters, .color = series_color(rank++), .anchor = Anchor::middle};
                const Rect box = graphics::text_bounds(text);  // about the origin
                // Places evenly spread over an ellipse, from the middle outwards, rounded to whole pixels.
                constexpr int kPlaces = 8000;
                for (int step = 0; step < kPlaces; ++step) {
                    const double angle = 2.399963229728653 * step;  // the golden angle
                    const double far = 0.6 * std::sqrt(static_cast<double>(step) / kPlaces);
                    const double x = centre.x + std::floor(far * room.width * std::cos(angle) + 0.50003);
                    const double y = centre.y + std::floor(far * room.height * std::sin(angle) + 0.50003) + std::floor(0.25 * letters);
                    const Rect here{x + box.x - 1.0, y + box.y - 1.0, box.width + 2.0, box.height + 2.0};
                    const bool inside = here.x >= room.x && here.y >= room.y && here.x + here.width <= room.x + room.width &&
                                        here.y + here.height <= room.y + room.height;
                    const bool free = std::ranges::none_of(taken, [&](const Rect& r) {
                        return here.x < r.x + r.width && r.x < here.x + here.width && here.y < r.y + r.height && r.y < here.y + here.height;
                    });
                    if (inside && free) {
                        taken.push_back(here);
                        text.at = {x, y};
                        page.scene.add(std::move(text));
                        break;
                    }
                }
            }
            return std::move(page.scene);
        });
}

// --- Colours -------------------------------------------------------------------------------------------------------

namespace {

// CIE 15, table of the spectral chromaticities of the standard colorimetric observer of 1931.
constexpr std::array<std::array<double, 2>, 65> kSpectrum{{
    {0.1741, 0.0050}, {0.1740, 0.0050}, {0.1738, 0.0049}, {0.1736, 0.0049}, {0.1733, 0.0048}, {0.1730, 0.0048}, {0.1726, 0.0048},
    {0.1721, 0.0048}, {0.1714, 0.0051}, {0.1703, 0.0058}, {0.1689, 0.0069}, {0.1669, 0.0086}, {0.1644, 0.0109}, {0.1611, 0.0138},
    {0.1566, 0.0177}, {0.1510, 0.0227}, {0.1440, 0.0297}, {0.1355, 0.0399}, {0.1241, 0.0578}, {0.1096, 0.0868}, {0.0913, 0.1327},
    {0.0687, 0.2007}, {0.0454, 0.2950}, {0.0235, 0.4127}, {0.0082, 0.5384}, {0.0039, 0.6548}, {0.0139, 0.7502}, {0.0389, 0.8120},
    {0.0743, 0.8338}, {0.1142, 0.8262}, {0.1547, 0.8059}, {0.1929, 0.7816}, {0.2296, 0.7543}, {0.2658, 0.7243}, {0.3016, 0.6923},
    {0.3374, 0.6588}, {0.3731, 0.6245}, {0.4087, 0.5896}, {0.4441, 0.5547}, {0.4788, 0.5202}, {0.5125, 0.4866}, {0.5448, 0.4544},
    {0.5752, 0.4242}, {0.6029, 0.3965}, {0.6270, 0.3725}, {0.6482, 0.3514}, {0.6658, 0.3340}, {0.6801, 0.3197}, {0.6915, 0.3083},
    {0.7006, 0.2993}, {0.7079, 0.2920}, {0.7140, 0.2859}, {0.7190, 0.2809}, {0.7230, 0.2769}, {0.7260, 0.2740}, {0.7283, 0.2717},
    {0.7300, 0.2700}, {0.7311, 0.2689}, {0.7320, 0.2680}, {0.7327, 0.2673}, {0.7334, 0.2666}, {0.7340, 0.2660}, {0.7344, 0.2656},
    {0.7346, 0.2654}, {0.7347, 0.2653},
}};

// IEC 61966-2-1.
auto linear_of(std::uint8_t v) -> double {
    const double s = v / 255.0;
    return s <= 0.04045 ? s / 12.92 : std::pow((s + 0.055) / 1.055, 2.4);
}
auto coded(double v) -> std::uint8_t {
    const double s = v <= 0.0031308 ? 12.92 * v : 1.055 * std::pow(v, 1.0 / 2.4) - 0.055;
    return static_cast<std::uint8_t>(std::clamp(s * 255.0 + 0.50003, 0.0, 255.0));
}

// The brightest colour of a chromaticity that sRGB can show; one outside is moved towards white.
auto color_of(double x, double y) -> Color {
    const double big_x = x / y;
    const double big_z = (1.0 - x - y) / y;
    std::array rgb{3.2406 * big_x - 1.5372 - 0.4986 * big_z, -0.9689 * big_x + 1.8758 + 0.0415 * big_z,
                   0.0557 * big_x - 0.2040 + 1.0570 * big_z};
    const double least = std::min(std::ranges::min(rgb), 0.0);
    double most = 1e-9;
    for (double& v : rgb) {
        v -= least;
        most = std::max(most, v);
    }
    const auto& [r, g, b] = rgb;
    return {coded(r / most), coded(g / most), coded(b / most), 255};
}

auto is_inside(std::span<const Point> polygon, Point p) -> bool {
    bool in = false;
    Point before = polygon.back();
    for (const Point& q : polygon) {
        if ((q.y > p.y) != (before.y > p.y) && p.x < before.x + (q.x - before.x) * (p.y - before.y) / (q.y - before.y)) {
            in = !in;
        }
        before = q;
    }
    return in;
}

}  // namespace

auto spectral_chromaticities() -> std::vector<Point> {
    std::vector<Point> out;
    for (const auto& [x, y] : kSpectrum) {
        out.push_back({x, y});
    }
    return out;
}

auto chromaticity_of(Color color) -> Result<Point> {
    const double r = linear_of(color.r);
    const double g = linear_of(color.g);
    const double b = linear_of(color.b);
    const double x = 0.4124 * r + 0.3576 * g + 0.1805 * b;
    const double y = 0.2126 * r + 0.7152 * g + 0.0722 * b;
    const double z = 0.0193 * r + 0.1192 * g + 0.9505 * b;
    const double sum = x + y + z;
    return demand(sum > 0.0).transform([&] { return Point{x / sum, y / sum}; });
}

auto chromaticity_plot(std::span<const ColorPoint> points, const Options& options) -> Result<Scene> {
    const bool good = std::ranges::all_of(points, [](const ColorPoint& p) { return finite(p.at.x) && finite(p.at.y); });
    return demand(good).and_then([&] { return demand(points.size() <= 1000, MathError::not_implemented); }).and_then([&] {
        const std::vector<Point> border = spectral_chromaticities();
        constexpr std::size_t kSide = 270;
        constexpr double kEnd = 0.9;
        plot::DataImage image{0.0, kEnd, 0.0, kEnd, kSide, kSide, {}};
        for (std::size_t j = kSide; j-- > 0;) {
            for (std::size_t i = 0; i < kSide; ++i) {
                const Point p{kEnd * (static_cast<double>(i) + 0.5) / kSide, kEnd * (static_cast<double>(j) + 0.5) / kSide};
                image.pixels.push_back(is_inside(border, p) ? color_of(p.x, p.y) : Color{0, 0, 0, 0});
            }
        }
        Options o = options;
        o.true_shape = true;
        o.x_label = o.x_label.empty() ? "x" : o.x_label;
        o.y_label = o.y_label.empty() ? "y" : o.y_label;
        preset(o.x_min, 0.0);
        preset(o.x_max, kEnd);
        preset(o.y_min, 0.0);
        preset(o.y_max, kEnd);
        Board board{o, {}};
        board.layer.shapes.emplace_back(std::move(image));
        const Color ink = board.page().ink;
        board.polygon(border, Style::stroked(ink, 1.2));
        // The primaries and the white of ITU-R BT.709 and sRGB.
        board.polygon({{0.64, 0.33}, {0.30, 0.60}, {0.15, 0.06}}, Style::stroked(graphics::kBlack, 1.0));
        board.disc({0.3127, 0.3290}, 2.5, Style::stroked(graphics::kBlack, 1.2));
        // Wave lengths in nanometres, off the border.
        for (const auto& [index, length, dx, dy] : {std::tuple{std::size_t{16}, 460, -14.0, 4.0}, {20, 480, -14.0, 4.0}, {24, 500, -14.0, 4.0},
                                                    {28, 520, 0.0, -6.0}, {32, 540, 14.0, -3.0}, {36, 560, 14.0, -3.0}, {40, 580, 14.0, -3.0},
                                                    {44, 600, 14.0, -3.0}, {48, 620, 14.0, -3.0}, {64, 700, 14.0, 8.0}}) {
            const Point& p = border.at(index);
            board.disc(p, 1.8, Style::filled(ink));
            board.words({.at = p, .text = std::format("{}", length), .size = 9.0, .color = {}, .shift = {dx, dy}});
        }
        for (const ColorPoint& p : points) {
            board.disc(p.at, 4.0, {.fill = graphics::kWhite, .stroke = graphics::kBlack, .width = 1.4, .dash = {}});
            board.words({.at = p.at, .text = p.label, .size = kLabel, .anchor = Anchor::start, .color = graphics::kBlack, .shift = {6.0, 4.0}});
        }
        return board.render();
    });
}

}  // namespace nimblecas::charts
