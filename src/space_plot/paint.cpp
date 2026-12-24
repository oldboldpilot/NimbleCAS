// The two painters: from the back to the front as shapes, and with a depth buffer as pixels.
// @author Olumuyiwa Oluwasanmi

module nimblecas.space_plot;

import std;
import nimblecas.core;
import nimblecas.graphics;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::space_plot {

namespace {

using graphics::Color;
using graphics::Path;
using graphics::Point;
using graphics::Polygon;
using graphics::Style;

auto color_of(const Paint& paint, const std::vector<Color>& map, double value) -> Color {
    if (!paint.mapped) {
        return paint.color;
    }
    const double at = std::floor(std::clamp(value, 0.0, 1.0) * 255.0 + 0.50003);
    Color out = map.at(static_cast<std::size_t>(std::isnan(at) ? 0.0 : at));
    out.a = paint.color.a;
    return out;
}

auto darker(Color c) -> Color {
    const auto part = [](std::uint8_t v) { return static_cast<std::uint8_t>(v * 0.6 + 0.50003); };
    return {part(c.r), part(c.g), part(c.b), c.a};
}

// Chains of lines with one style are one shape.
class Pen {
public:
    explicit Pen(graphics::Scene& scene) : scene_(scene) {}

    auto line(Point from, Point to, const Style& style) -> void {
        if (!chain_.empty() && (!(style_ == style) || !(chain_.back() == from))) {
            lift();
        }
        if (chain_.empty()) {
            chain_.push_back(from);
            style_ = style;
        }
        chain_.push_back(to);
    }
    auto lift() -> void {
        if (!chain_.empty()) {
            scene_.add(Polygon{.points = std::exchange(chain_, {}), .style = style_, .closed = false});
        }
    }

private:
    graphics::Scene& scene_;
    std::vector<Point> chain_;
    Style style_;
};

auto face_shapes(graphics::Scene& scene, const Piece& p, const Paint& paint, Color color) -> void {
    const std::size_t drawn = static_cast<std::size_t>(std::ranges::count(p.corners, true, &Corner::side));
    Polygon face{.points = {}, .style = Style::filled(color)};
    for (const Corner& c : p.corners) {
        face.points.push_back({c.x, c.y});
    }
    if (drawn == p.corners.size() && paint.line.a > 0) {
        face.style.stroke = paint.line;
        face.style.width = paint.line_width;
        scene.add(std::move(face));
        return;
    }
    if (color.a == 255) {  // the outline closes the hairlines between neighbours
        face.style.stroke = color;
        face.style.width = 0.6;
    }
    scene.add(std::move(face));
    if (drawn == 0 || paint.line.a == 0) {
        return;
    }
    Path sides;
    sides.style = Style::stroked(paint.line, paint.line_width);
    Corner before = p.corners.back();
    for (const Corner& c : p.corners) {
        if (before.side) {
            sides.move_to({before.x, before.y}).line_to({c.x, c.y});
        }
        before = c;
    }
    scene.add(std::move(sides));
}

}  // namespace

auto shade(Color color, Vec3 normal, const Light& light) -> Color {
    if (!light.on) {
        return color;
    }
    Vec3 n = unit_of(normal);
    if (n == Vec3{}) {
        return color;
    }
    n = n.z < 0.0 ? n * -1.0 : n;  // both sides of a face are lit
    const Vec3 lamp = unit_of(light.direction);
    const Vec3 half = unit_of(lamp + Vec3{0.0, 0.0, 1.0});
    const double facing = std::max(0.0, dot(n, lamp));
    const double glance = std::max(0.0, dot(n, half));
    const double two = glance * glance;
    const double four = two * two;
    const double eight = four * four;
    const double gloss = 255.0 * light.specular * eight * eight * eight;
    const double level = light.ambient + light.diffuse * facing;
    const auto part = [&](std::uint8_t v) {
        return static_cast<std::uint8_t>(std::clamp(v * level + gloss, 0.0, 255.0) + 0.50003);
    };
    return {part(color.r), part(color.g), part(color.b), color.a};
}

namespace {

auto paint_in_order(Picture picture, const std::vector<Piece>& order) -> graphics::Scene {
    graphics::Scene out = std::move(picture.under);
    Pen pen(out);
    for (const Piece& p : order) {
        const Paint& paint = picture.paints.at(p.paint);
        double value = 0.0;
        Vec3 normal;
        for (const Corner& c : p.corners) {
            value += c.value / static_cast<double>(p.corners.size());
            normal = normal + c.normal;
        }
        Color color = color_of(paint, picture.map, value);
        const Point first{p.corners.front().x, p.corners.front().y};
        if (p.corners.size() == 2) {
            pen.line(first, {p.corners.back().x, p.corners.back().y}, Style::stroked(color, 2.0 * p.radius));
            continue;
        }
        pen.lift();
        if (p.corners.size() == 1) {
            Style style = Style::filled(color);
            if (paint.lit && picture.light.on) {
                style.stroke = darker(color);
                style.width = 0.6;
            }
            out.add(graphics::Circle{first, p.radius, std::move(style)});
            continue;
        }
        // The faces of the plot are flat: one normal, and that of the plane.
        color = paint.lit ? shade(color, normal, picture.light) : color;
        face_shapes(out, p, paint, color);
    }
    pen.lift();
    for (graphics::Element& e : picture.over.elements) {
        out.elements.push_back(std::move(e));
    }
    return out;
}

}  // namespace

auto paint_sorted(Picture picture) -> Result<graphics::Scene> {
    return arrange(std::exchange(picture.pieces, {}), picture.under.width, picture.under.height)
        .transform([&](const std::vector<Piece>& order) { return paint_in_order(std::move(picture), order); });
}

// --- The depth buffer --------------------------------------------------------------------------------

namespace {

constexpr double kTouch = 0.05;
constexpr std::size_t kNobody = std::numeric_limits<std::size_t>::max();

struct Sample {
    double depth{-std::numeric_limits<double>::infinity()};
    std::size_t owner{kNobody};
    Color color{0, 0, 0, 0};
};
struct Fragment {  // of something that light passes
    std::size_t sample;
    double depth;
    std::size_t order;
    Color color;
};

class Band {
public:
    // Rows first .. first + rows - 1 of samples, `width` to a row, `fine` samples to a page pixel.
    Band(const Picture& picture, std::size_t width, std::size_t rows, double fine)
        : picture_(picture), width_(width), rows_(rows), fine_(fine) {}

    [[nodiscard]] auto samples() const -> std::span<const Sample> { return samples_; }

    auto paint(std::size_t first, std::span<const std::size_t> pieces) -> bool {
        first_ = first;
        samples_.assign(width_ * rows_, {});
        glass_.clear();
        // Solid faces, then what lies on them, then glass.
        for (const int pass : {0, 1, 2}) {
            for (const std::size_t i : pieces) {
                const Piece& p = picture_.pieces.at(i);
                const bool face = p.corners.size() > 2;
                const bool solid = picture_.paints.at(p.paint).color.a == 255;
                if (pass == (solid ? (face ? 0 : 1) : 2)) {
                    draw(i, p);
                }
            }
            if (glass_.size() > 40'000'000) {
                return false;
            }
        }
        mix_glass();
        return true;
    }

private:
    const Picture& picture_;
    std::size_t width_;
    std::size_t rows_;
    std::size_t first_{0};
    double fine_;
    std::vector<Sample> samples_;
    std::vector<Fragment> glass_;

    [[nodiscard]] auto page(std::size_t n) const -> double { return (static_cast<double>(n) + 0.5) / fine_; }

    // The rows of the band whose middles are in [top, bottom).
    [[nodiscard]] auto range(double from, double to, std::size_t begin, std::size_t count) const
        -> std::pair<std::size_t, std::size_t> {
        const auto index = [&](double v) {
            const double n = std::ceil(v * fine_ - 0.5) - static_cast<double>(begin);
            return static_cast<std::size_t>(std::clamp(n, 0.0, static_cast<double>(count)));
        };
        return {index(from), index(to)};
    }

    static auto lift(const Piece& face) -> double {
        return 0.5 + std::min(3.0, 0.05 * (std::abs(face.a) + std::abs(face.b)));
    }

    auto put(std::size_t index, std::size_t piece, double depth, Color color) -> void {
        Sample& s = samples_[index];
        const Piece& mine = picture_.pieces.at(piece);
        const bool thin = mine.corners.size() < 3;
        double slack = 0.0;  // how far behind the sample still counts as seen
        if (s.owner != kNobody) {
            const Piece& other = picture_.pieces.at(s.owner);
            const bool other_thin = other.corners.size() < 3;
            slack = thin && !other_thin   ? lift(other)
                    : !thin && other_thin ? -lift(mine)
                    : mine.layer != other.layer ? (mine.layer > other.layer ? kTouch : -kTouch)
                                                : 0.0;
        }
        if (!(depth > s.depth - slack)) {
            return;
        }
        if (color.a == 255) {
            s = {depth, piece, color};
        } else {
            glass_.push_back({index, depth, piece, color});
        }
    }

    auto draw(std::size_t i, const Piece& p) -> void {
        if (p.corners.size() == 1) {
            draw_dot(i, p);
        } else if (p.corners.size() == 2) {
            draw_line(i, p);
        } else {
            for (std::size_t k = 1; k + 1 < p.corners.size(); ++k) {
                draw_triangle(i, p, p.corners.front(), p.corners[k], p.corners.at(k + 1));
            }
        }
    }

    auto draw_triangle(std::size_t i, const Piece& p, const Corner& a, const Corner& b, const Corner& c) -> void {
        const double twice = (b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y);
        if (!(std::abs(twice) > 1e-12)) {
            return;
        }
        const Paint& paint = picture_.paints.at(p.paint);
        const auto [top, bottom] = std::ranges::minmax({a.y, b.y, c.y});
        const auto [from, to] = range(top, bottom, first_, rows_);
        for (std::size_t row = from; row < to; ++row) {
            const double y = page(first_ + row);
            double left = std::numeric_limits<double>::infinity();
            double right = -left;
            for (const auto& [p1, p2] : {std::pair{a, b}, std::pair{b, c}, std::pair{c, a}}) {
                if ((p1.y <= y) != (p2.y <= y)) {
                    // From the upper end, so that both neighbours of a side find the same place.
                    const Corner& u = p1.y < p2.y ? p1 : p2;
                    const Corner& l = p1.y < p2.y ? p2 : p1;
                    const double x = u.x + (l.x - u.x) * ((y - u.y) / (l.y - u.y));
                    left = std::min(left, x);
                    right = std::max(right, x);
                }
            }
            const auto [begin, end] = range(left, right, 0, width_);
            for (std::size_t column = begin; column < end; ++column) {
                const double x = page(column);
                const double v = ((x - a.x) * (c.y - a.y) - (c.x - a.x) * (y - a.y)) / twice;
                const double w = ((b.x - a.x) * (y - a.y) - (x - a.x) * (b.y - a.y)) / twice;
                const double u = 1.0 - v - w;
                Color color = color_of(paint, picture_.map, u * a.value + v * b.value + w * c.value);
                if (paint.lit) {
                    color = shade(color, a.normal * u + b.normal * v + c.normal * w, picture_.light);
                }
                put(row * width_ + column, i, std::clamp(p.a * x + p.b * y + p.c, p.low, p.high), color);
            }
        }
    }

    auto draw_line(std::size_t i, const Piece& p) -> void {
        const Corner& a = p.corners.front();
        const Corner& b = p.corners.back();
        const Paint& paint = picture_.paints.at(p.paint);
        const double dx = b.x - a.x;
        const double dy = b.y - a.y;
        const double square = dx * dx + dy * dy;
        const double r = p.radius;
        const auto [from, to] = range(std::min(a.y, b.y) - r, std::max(a.y, b.y) + r, first_, rows_);
        for (std::size_t row = from; row < to; ++row) {
            const double y = page(first_ + row);
            double left = std::min(a.x, b.x) - r;
            double right = std::max(a.x, b.x) + r;
            if (std::abs(dy) > 1e-9) {  // within the strip of the line
                const double x = a.x + dx * (y - a.y) / dy;
                const double reach = r * std::sqrt(square) / std::abs(dy);
                left = std::max(left, x - reach);
                right = std::min(right, x + reach);
            }
            const auto [begin, end] = range(left, right, 0, width_);
            for (std::size_t column = begin; column < end; ++column) {
                const double x = page(column);
                const double t =
                    square > 0.0 ? std::clamp(((x - a.x) * dx + (y - a.y) * dy) / square, 0.0, 1.0) : 0.0;
                const double ex = a.x + t * dx - x;
                const double ey = a.y + t * dy - y;
                if (ex * ex + ey * ey <= r * r) {
                    put(row * width_ + column, i, std::lerp(a.q, b.q, t),
                        color_of(paint, picture_.map, std::lerp(a.value, b.value, t)));
                }
            }
        }
    }

    auto draw_dot(std::size_t i, const Piece& p) -> void {
        const Corner& c = p.corners.front();
        const Paint& paint = picture_.paints.at(p.paint);
        const Color flat = color_of(paint, picture_.map, c.value);
        const double r = p.radius;
        const auto [from, to] = range(c.y - r, c.y + r, first_, rows_);
        const auto [begin, end] = range(c.x - r, c.x + r, 0, width_);
        for (std::size_t row = from; row < to; ++row) {
            for (std::size_t column = begin; column < end; ++column) {
                const double x = page(column) - c.x;
                const double y = page(first_ + row) - c.y;
                const double left = r * r - x * x - y * y;
                if (left >= 0.0) {
                    const double up = std::sqrt(left);
                    put(row * width_ + column, i, c.q + up,
                        paint.lit ? shade(flat, {x, -y, up}, picture_.light) : flat);
                }
            }
        }
    }

    auto mix_glass() -> void {
        std::ranges::sort(glass_, [](const Fragment& a, const Fragment& b) {
            return std::tie(a.sample, a.depth, a.order) < std::tie(b.sample, b.depth, b.order);
        });
        for (const Fragment& f : glass_) {
            Color& below = samples_[f.sample].color;
            const double a = f.color.a / 255.0;
            const double rest = below.a / 255.0 * (1.0 - a);
            const double total = a + rest;
            const auto part = [&](std::uint8_t over, std::uint8_t under) {
                return static_cast<std::uint8_t>((over * a + under * rest) / total + 0.50003);
            };
            below = {part(f.color.r, below.r), part(f.color.g, below.g), part(f.color.b, below.b),
                     static_cast<std::uint8_t>(total * 255.0 + 0.50003)};
        }
    }
};

}  // namespace

auto paint_buffered(const Picture& picture, double scale) -> Result<graphics::Bitmap> {
    const auto side = [scale](double v) {
        const double hundredths = std::floor(v * 100.0 + 0.50003);  // as the page is measured
        return static_cast<std::size_t>(std::max(1.0, std::floor(hundredths * scale / 100.0 + 0.5)));
    };
    const std::size_t width = side(picture.under.width);
    const std::size_t height = side(picture.under.height);
    const std::size_t n = picture.samples;
    if (width > graphics::kMaxBitmapPixels / height) {
        return make_error<graphics::Bitmap>(MathError::not_implemented);
    }
    graphics::Bitmap out{width, height, {}};
    out.pixels.reserve(width * height);
    constexpr std::size_t kRows = 32;  // of pixels in a band
    // The pieces of each band, in their order.
    std::vector<std::vector<std::size_t>> members((height + kRows - 1) / kRows);
    const double tall = static_cast<double>(kRows) / scale;
    std::size_t index = 0;
    for (const Piece& p : picture.pieces) {
        const auto [low, high] = std::ranges::minmax(p.corners | std::views::transform(&Corner::y));
        const auto band = [&](double y) {
            return static_cast<std::size_t>(
                std::clamp(std::floor(y / tall), 0.0, static_cast<double>(members.size() - 1)));
        };
        for (std::size_t b = band(low - p.radius - 1.0); b <= band(high + p.radius + 1.0); ++b) {
            members[b].push_back(index);
        }
        ++index;
    }
    std::size_t done = 0;
    for (const auto& pieces : members) {
        const std::size_t rows = std::min(kRows, height - done);
        Band band(picture, width * n, rows * n, scale * static_cast<double>(n));
        if (!band.paint(done * n, pieces)) {
            return make_error<graphics::Bitmap>(MathError::not_implemented);
        }
        const auto samples = band.samples();
        for (std::size_t row = 0; row < rows; ++row) {
            for (std::size_t column = 0; column < width; ++column) {
                std::uint32_t r = 0;
                std::uint32_t g = 0;
                std::uint32_t b = 0;
                std::uint32_t a = 0;
                for (std::size_t s = 0; s < n; ++s) {
                    const std::size_t at = (row * n + s) * width * n + column * n;
                    for (const Sample& one : samples.subspan(at, n)) {
                        r += std::uint32_t{one.color.r} * one.color.a;
                        g += std::uint32_t{one.color.g} * one.color.a;
                        b += std::uint32_t{one.color.b} * one.color.a;
                        a += one.color.a;
                    }
                }
                const auto mean = [](std::uint32_t sum, std::uint32_t count) {
                    return static_cast<std::uint8_t>(count == 0 ? 0 : (sum + count / 2) / count);
                };
                const auto all = static_cast<std::uint32_t>(n * n);
                out.pixels.push_back({mean(r, a), mean(g, a), mean(b, a), mean(a, all)});
            }
        }
        done += rows;
    }
    return out;
}

}  // namespace nimblecas::space_plot
