// The scene, its display list, and the two text backends.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graphics;

import std;
import nimblecas.core;
import nimblecas.railway;

namespace nimblecas::graphics {

namespace {

constexpr double kLimit = 1e9;
constexpr int kMaxDepth = 32;
constexpr double kKappa = 0.5522847498307936;  // control distance of a quarter circle

auto usable(double v) -> bool { return std::abs(v) <= kLimit; }  // false for NaN
auto usable(Point p) -> bool { return usable(p.x) && usable(p.y); }

struct Box {
    double left;
    double top;
    double right;
    double bottom;
    [[nodiscard]] auto holds(Point p) const -> bool {
        return p.x >= left && p.x <= right && p.y >= top && p.y <= bottom;
    }
};

struct Frame {
    Affine transform;
    Box clip;
    int depth{0};
};

struct Run {
    std::vector<Point> points;
    bool closed{false};
};

// Sutherland-Hodgman against one side.
template <class Inside, class Cross>
auto cut(const std::vector<Point>& in, Inside inside, Cross cross) -> std::vector<Point> {
    std::vector<Point> out;
    if (in.empty()) {
        return out;
    }
    Point before = in.back();
    for (const Point& p : in) {
        if (inside(p) != inside(before)) {
            out.push_back(cross(before, p));
        }
        if (inside(p)) {
            out.push_back(p);
        }
        before = p;
    }
    return out;
}

auto at_x(Point a, Point b, double x) -> Point { return {x, a.y + (b.y - a.y) * ((x - a.x) / (b.x - a.x))}; }
auto at_y(Point a, Point b, double y) -> Point { return {a.x + (b.x - a.x) * ((y - a.y) / (b.y - a.y)), y}; }

auto held(Point p, const Box& box) -> Point {
    return {std::clamp(p.x, box.left, box.right), std::clamp(p.y, box.top, box.bottom)};
}

auto clip_polygon(std::vector<Point> p, const Box& box) -> std::vector<Point> {
    p = cut(p, [&](Point q) { return q.x >= box.left; }, [&](Point a, Point b) { return at_x(a, b, box.left); });
    p = cut(p, [&](Point q) { return q.x <= box.right; }, [&](Point a, Point b) { return at_x(a, b, box.right); });
    p = cut(p, [&](Point q) { return q.y >= box.top; }, [&](Point a, Point b) { return at_y(a, b, box.top); });
    p = cut(p, [&](Point q) { return q.y <= box.bottom; }, [&](Point a, Point b) { return at_y(a, b, box.bottom); });
    for (Point& q : p) {
        q = held(q, box);
    }
    return p;
}

// Liang-Barsky: the part of the segment inside the box.
auto clip_segment(Point a, Point b, const Box& box) -> std::optional<std::pair<Point, Point>> {
    const double dx = b.x - a.x;
    const double dy = b.y - a.y;
    double enter = 0.0;
    double leave = 1.0;
    const auto side = [&](double p, double q) {
        if (p == 0.0) {
            return q >= 0.0;
        }
        const double t = q / p;
        if (p < 0.0) {
            enter = std::max(enter, t);
        } else {
            leave = std::min(leave, t);
        }
        return enter <= leave;
    };
    if (!(side(-dx, a.x - box.left) && side(dx, box.right - a.x) && side(-dy, a.y - box.top) &&
          side(dy, box.bottom - a.y))) {
        return std::nullopt;
    }
    return std::pair{held({a.x + enter * dx, a.y + enter * dy}, box), held({a.x + leave * dx, a.y + leave * dy}, box)};
}

auto spot(Point p) -> Spot { return {quantize(p.x), quantize(p.y)}; }

// The subpaths of a path as polylines.
auto runs_of(const std::vector<PathStep>& steps) -> std::vector<Run> {
    std::vector<Run> out;
    Point start;
    Point current;
    bool open = false;
    const auto begin = [&](Point p) {
        out.push_back({.points = {p}});
        start = current = p;
        open = true;
    };
    for (const PathStep& s : steps) {
        if (s.kind == Step::move) {
            begin(s.to);
            continue;
        }
        if (s.kind == Step::close) {
            if (open) {
                out.back().closed = true;
                current = start;
                open = false;
            }
            continue;
        }
        if (!open) {
            begin(out.empty() ? s.to : current);
        }
        if (s.kind == Step::line) {
            out.back().points.push_back(s.to);
        } else {
            const auto length = [](Point a, Point b) { return std::abs(a.x - b.x) + std::abs(a.y - b.y); };
            const double around = length(current, s.first) + length(s.first, s.second) + length(s.second, s.to);
            const int pieces = static_cast<int>(std::clamp(around / 4.0, 4.0, 128.0));
            for (int i = 1; i <= pieces; ++i) {
                const double t = static_cast<double>(i) / pieces;
                const double u = 1.0 - t;
                const double a = u * u * u;
                const double b = 3.0 * u * u * t;
                const double c = 3.0 * u * t * t;
                const double d = t * t * t;
                out.back().points.push_back({a * current.x + b * s.first.x + c * s.second.x + d * s.to.x,
                                             a * current.y + b * s.first.y + c * s.second.y + d * s.to.y});
            }
        }
        current = s.to;
    }
    return out;
}

class Flattener {
public:
    DisplayList out;

    auto walk(const std::vector<Element>& elements, const Frame& frame) -> std::optional<MathError> {
        for (const Element& element : elements) {
            if (++elements_ > kMaxElements) {
                return MathError::not_implemented;
            }
            const auto problem = std::visit([&](const auto& shape) { return draw(shape, frame); }, element.shape);
            if (problem) {
                return problem;
            }
        }
        return std::nullopt;
    }

private:
    std::size_t elements_{0};
    std::size_t points_{0};
    std::size_t pixels_{0};

    auto draw(const Line& line, const Frame& frame) -> std::optional<MathError> {
        Style style = line.style;
        style.fill.reset();
        return path({{Step::move, line.from, {}, {}}, {Step::line, line.to, {}, {}}}, style, frame);
    }
    auto draw(const Polygon& polygon, const Frame& frame) -> std::optional<MathError> {
        std::vector<PathStep> steps;
        for (const Point& p : polygon.points) {
            steps.push_back({steps.empty() ? Step::move : Step::line, p, {}, {}});
        }
        if (polygon.closed && !steps.empty()) {
            steps.push_back({Step::close, {}, {}, {}});
        }
        return path(steps, polygon.style, frame);
    }
    auto draw(const Circle& circle, const Frame& frame) -> std::optional<MathError> {
        const double r = circle.radius;
        const Point c = circle.centre;
        if (!usable(r) || r < 0.0 || !usable(c)) {
            return MathError::domain_error;
        }
        const double k = r * kKappa;
        return path({{Step::move, {c.x + r, c.y}, {}, {}},
                     {Step::cubic, {c.x, c.y + r}, {c.x + r, c.y + k}, {c.x + k, c.y + r}},
                     {Step::cubic, {c.x - r, c.y}, {c.x - k, c.y + r}, {c.x - r, c.y + k}},
                     {Step::cubic, {c.x, c.y - r}, {c.x - r, c.y - k}, {c.x - k, c.y - r}},
                     {Step::cubic, {c.x + r, c.y}, {c.x + k, c.y - r}, {c.x + r, c.y - k}},
                     {Step::close, {}, {}, {}}},
                    circle.style, frame);
    }
    auto draw(const Path& shape, const Frame& frame) -> std::optional<MathError> {
        return path(shape.steps, shape.style, frame);
    }

    auto path(std::vector<PathStep> steps, Style style, const Frame& frame) -> std::optional<MathError> {
        points_ += steps.size();
        if (points_ > kMaxPoints) {
            return MathError::not_implemented;
        }
        const Affine& m = frame.transform;
        const double stretch = std::sqrt(std::abs(m.a * m.d - m.b * m.c));
        if (!usable(style.width) || style.width < 0.0 || !usable(stretch) ||
            !std::ranges::all_of(style.dash, [](double d) { return usable(d) && d > 0.0; })) {
            return MathError::domain_error;
        }
        style.width *= stretch;
        for (double& d : style.dash) {
            d = std::max(d * stretch, 0.01);
        }
        if (!usable(style.width) || !std::ranges::all_of(style.dash, [](double d) { return usable(d); })) {
            return MathError::domain_error;
        }
        bool inside = true;
        for (PathStep& s : steps) {
            const auto move = [&](Point& p) -> bool {
                if (!usable(p)) {
                    return false;
                }
                p = m.apply(p);
                inside = inside && frame.clip.holds(p);
                return std::abs(p.x) <= 1e12 && std::abs(p.y) <= 1e12;
            };
            const bool good = s.kind == Step::close ||
                              (move(s.to) && (s.kind != Step::cubic || (move(s.first) && move(s.second))));
            if (!good) {
                return MathError::domain_error;
            }
        }
        if (style.stroke && quantize(style.width) == 0) {
            style.stroke.reset();
        }
        if (steps.size() < 2 || (!style.fill && !style.stroke)) {
            return std::nullopt;
        }
        if (inside) {
            PathItem item{.steps = {}, .style = std::move(style)};
            item.steps.reserve(steps.size() + 1);
            if (steps.front().kind != Step::move) {
                item.steps.push_back({Step::move, spot(steps.front().to), {}, {}});
            }
            for (const PathStep& s : steps) {
                item.steps.push_back({s.kind, s.kind == Step::close ? Spot{} : spot(s.to),
                                      s.kind == Step::cubic ? spot(s.first) : Spot{},
                                      s.kind == Step::cubic ? spot(s.second) : Spot{}});
            }
            out.items.emplace_back(std::move(item));
            return std::nullopt;
        }
        const std::vector<Run> runs = runs_of(steps);
        if (style.fill) {
            PathItem item{.steps = {}, .style = style};
            item.style.stroke.reset();
            for (const Run& run : runs) {
                const auto kept = clip_polygon(run.points, frame.clip);
                if (kept.size() < 3) {
                    continue;
                }
                for (const Point& p : kept) {
                    const bool first = &p == &kept.front();
                    item.steps.push_back({first ? Step::move : Step::line, spot(p), {}, {}});
                }
                item.steps.push_back({Step::close, {}, {}, {}});
            }
            if (!item.steps.empty()) {
                out.items.emplace_back(std::move(item));
            }
        }
        if (style.stroke) {
            PathItem item{.steps = {}, .style = style};
            item.style.fill.reset();
            for (const Run& run : runs) {
                std::optional<Point> pen;
                const auto segment = [&](Point a, Point b) {
                    const auto kept = clip_segment(a, b, frame.clip);
                    if (!kept) {
                        pen.reset();
                        return;
                    }
                    if (!pen || !(*pen == kept->first)) {
                        item.steps.push_back({Step::move, spot(kept->first), {}, {}});
                    }
                    item.steps.push_back({Step::line, spot(kept->second), {}, {}});
                    pen = kept->second;
                };
                for (const auto& [a, b] : run.points | std::views::adjacent<2>) {
                    segment(a, b);
                }
                if (run.closed && run.points.size() > 1) {
                    segment(run.points.back(), run.points.front());
                }
            }
            if (!item.steps.empty()) {
                out.items.emplace_back(std::move(item));
            }
        }
        return std::nullopt;
    }

    auto draw(const Text& text, const Frame& frame) -> std::optional<MathError> {
        const Affine& m = frame.transform;
        const double stretch = std::sqrt(std::abs(m.a * m.d - m.b * m.c));
        const double size = text.size * stretch;
        if (!usable(text.at) || !usable(text.size) || text.size < 0.0 || !usable(text.angle) || !usable(size)) {
            return MathError::domain_error;
        }
        if (text.text.size() > kMaxTextLength) {
            return MathError::not_implemented;
        }
        const Point at = m.apply(text.at);
        if (!frame.clip.holds(at) || text.text.empty() || quantize(size) == 0) {
            return std::nullopt;
        }
        const double turned = text.angle - std::atan2(m.b, m.a) * 180.0 / std::numbers::pi;
        out.items.emplace_back(TextItem{.at = spot(at),
                                        .text = decode_text(text.text),
                                        .size = static_cast<double>(quantize(size)) / 100.0,
                                        .color = text.color,
                                        .anchor = text.anchor,
                                        .angle = static_cast<double>(quantize(std::fmod(turned, 360.0))) / 100.0});
        return std::nullopt;
    }

    // The box of an upright rectangle after the transform.
    static auto upright(const Affine& m, const Rect& r) -> std::optional<Box> {
        if (m.b != 0.0 || m.c != 0.0 || !usable({r.x, r.y}) || !usable({r.width, r.height}) || r.width < 0.0 ||
            r.height < 0.0) {
            return std::nullopt;
        }
        const Point a = m.apply({r.x, r.y});
        const Point b = m.apply({r.x + r.width, r.y + r.height});
        if (!(std::abs(a.x) <= 1e12 && std::abs(a.y) <= 1e12 && std::abs(b.x) <= 1e12 && std::abs(b.y) <= 1e12)) {
            return std::nullopt;
        }
        return Box{std::min(a.x, b.x), std::min(a.y, b.y), std::max(a.x, b.x), std::max(a.y, b.y)};
    }

    auto draw(const Image& image, const Frame& frame) -> std::optional<MathError> {
        const auto box = upright(frame.transform, image.box);
        if (!box || frame.transform.a <= 0.0 || frame.transform.d <= 0.0 || image.columns == 0 || image.rows == 0 ||
            image.pixels.size() / image.columns != image.rows || image.pixels.size() % image.columns != 0) {
            return MathError::domain_error;
        }
        pixels_ += image.pixels.size();
        if (pixels_ > kMaxImagePixels) {
            return MathError::not_implemented;
        }
        if (frame.clip.holds({box->left, box->top}) && frame.clip.holds({box->right, box->bottom})) {
            const Spot corner = spot({box->left, box->top});
            const Spot end = spot({box->right, box->bottom});
            if (end.x > corner.x && end.y > corner.y) {
                out.items.emplace_back(ImageItem{.corner = corner,
                                                 .extent = {end.x - corner.x, end.y - corner.y},
                                                 .columns = image.columns,
                                                 .rows = image.rows,
                                                 .pixels = image.pixels});
            }
            return std::nullopt;
        }
        // Cut by the clip: the visible cells as rectangles.
        const double wide = (box->right - box->left) / static_cast<double>(image.columns);
        const double high = (box->bottom - box->top) / static_cast<double>(image.rows);
        std::size_t index = 0;
        for (const Color& color : image.pixels) {
            const double x = box->left + wide * static_cast<double>(index % image.columns);
            const double y = box->top + high * static_cast<double>(index / image.columns);
            ++index;
            const double left = std::max(x, frame.clip.left);
            const double top = std::max(y, frame.clip.top);
            const double right = std::min(x + wide, frame.clip.right);
            const double bottom = std::min(y + high, frame.clip.bottom);
            if (right > left && bottom > top) {
                PathItem item{.steps = {{Step::move, spot({left, top}), {}, {}},
                                        {Step::line, spot({right, top}), {}, {}},
                                        {Step::line, spot({right, bottom}), {}, {}},
                                        {Step::line, spot({left, bottom}), {}, {}},
                                        {Step::close, {}, {}, {}}},
                              .style = Style::filled(color)};
                out.items.emplace_back(std::move(item));
            }
        }
        return std::nullopt;
    }

    auto draw(const Group& group, const Frame& frame) -> std::optional<MathError> {
        const Affine& t = group.transform;
        if (!(usable(t.a) && usable(t.b) && usable(t.c) && usable(t.d) && usable(t.e) && usable(t.f))) {
            return MathError::domain_error;
        }
        Frame inner{.transform = frame.transform.after(t), .clip = frame.clip, .depth = frame.depth + 1};
        if (inner.depth > kMaxDepth) {
            return MathError::not_implemented;
        }
        if (group.clip) {
            const auto box = upright(inner.transform, *group.clip);
            if (!box) {
                return MathError::domain_error;
            }
            inner.clip = {std::max(inner.clip.left, box->left), std::max(inner.clip.top, box->top),
                          std::min(inner.clip.right, box->right), std::min(inner.clip.bottom, box->bottom)};
            if (inner.clip.left >= inner.clip.right || inner.clip.top >= inner.clip.bottom) {
                return std::nullopt;
            }
        }
        return walk(group.elements, inner);
    }
};

auto hex_color(Color c) -> std::string { return std::format("#{:02x}{:02x}{:02x}", c.r, c.g, c.b); }
auto opacity(std::uint8_t a) -> std::string { return decimal((static_cast<std::int64_t>(a) * 100 + 127) / 255); }

auto escape_xml(std::string_view text) -> std::string {
    std::string out;
    for (const char c : text) {
        switch (c) {
            case '&': out += "&amp;"; break;
            case '<': out += "&lt;"; break;
            case '>': out += "&gt;"; break;
            case '"': out += "&quot;"; break;
            case '\'': out += "&#39;"; break;
            default: out.push_back(c);
        }
    }
    return out;
}

auto pair_of(Spot p, char separator) -> std::string {
    return decimal(p.x) + separator + decimal(p.y);
}

auto svg_path(const PathItem& item) -> std::string {
    std::string d;
    for (const FlatStep& s : item.steps) {
        switch (s.kind) {
            case Step::move: d += "M" + pair_of(s.to, ' '); break;
            case Step::line: d += "L" + pair_of(s.to, ' '); break;
            case Step::cubic:
                d += "C" + pair_of(s.first, ' ') + " " + pair_of(s.second, ' ') + " " + pair_of(s.to, ' ');
                break;
            case Step::close: d += "Z"; break;
        }
    }
    const Style& style = item.style;
    std::string out = "<path d=\"" + d + "\"";
    out += style.fill ? std::format(" fill=\"{}\"", hex_color(*style.fill)) : std::string{" fill=\"none\""};
    if (style.fill && style.fill->a != 255) {
        out += std::format(" fill-opacity=\"{}\"", opacity(style.fill->a));
    }
    if (style.fill && style.even_odd) {
        out += " fill-rule=\"evenodd\"";
    }
    if (style.stroke) {
        out += std::format(" stroke=\"{}\" stroke-width=\"{}\" stroke-linecap=\"round\" stroke-linejoin=\"round\"",
                           hex_color(*style.stroke), decimal(quantize(style.width)));
        if (style.stroke->a != 255) {
            out += std::format(" stroke-opacity=\"{}\"", opacity(style.stroke->a));
        }
        if (!style.dash.empty()) {
            std::string dashes;
            for (const double d_length : style.dash) {
                dashes += (dashes.empty() ? "" : ",") + decimal(quantize(d_length));
            }
            out += " stroke-dasharray=\"" + dashes + "\"";
        }
    }
    return out + "/>\n";
}

auto svg_text(const TextItem& item) -> std::string {
    const std::string text = encode_utf8(item.text);
    std::string out = std::format(
        "<text x=\"{}\" y=\"{}\" font-family=\"Helvetica, Arial, sans-serif\" font-size=\"{}\" fill=\"{}\"",
        decimal(item.at.x), decimal(item.at.y), decimal(quantize(item.size)), hex_color(item.color));
    if (item.color.a != 255) {
        out += std::format(" fill-opacity=\"{}\"", opacity(item.color.a));
    }
    if (item.anchor != Anchor::start) {
        out += item.anchor == Anchor::middle ? " text-anchor=\"middle\"" : " text-anchor=\"end\"";
    }
    if (item.angle != 0.0) {
        out += std::format(" transform=\"rotate({} {} {})\"", decimal(-quantize(item.angle)), decimal(item.at.x),
                           decimal(item.at.y));
    }
    out += std::format(" textLength=\"{}\" lengthAdjust=\"spacingAndGlyphs\" xml:space=\"preserve\">{}</text>\n",
                       decimal(quantize(text_width(text, item.size))), escape_xml(text));
    return out;
}

auto tikz_color(Color c) -> std::string {
    return std::format("{{rgb,255:red,{};green,{};blue,{}}}", c.r, c.g, c.b);
}

auto tikz_text(std::u32string_view text) -> std::string {
    constexpr std::array<std::pair<char32_t, std::string_view>, 30> kMacros{{
        {U'\\', "\\textbackslash{}"}, {U'{', "\\{"}, {U'}', "\\}"}, {U'#', "\\#"}, {U'$', "\\$"}, {U'%', "\\%"},
        {U'&', "\\&"}, {U'_', "\\_"}, {U'~', "\\textasciitilde{}"}, {U'^', "\\textasciicircum{}"},
        {U'\u03B1', "$\\alpha$"}, {U'\u03B2', "$\\beta$"}, {U'\u03B3', "$\\gamma$"}, {U'\u03B4', "$\\delta$"},
        {U'\u03B5', "$\\epsilon$"}, {U'\u03B8', "$\\theta$"}, {U'\u03BB', "$\\lambda$"}, {U'\u03BC', "$\\mu$"},
        {U'\u03BD', "$\\nu$"}, {U'\u03C0', "$\\pi$"}, {U'\u03C3', "$\\sigma$"}, {U'\u03C4', "$\\tau$"},
        {U'\u03C6', "$\\varphi$"}, {U'\u03C9', "$\\omega$"}, {U'\u0394', "$\\Delta$"}, {U'\u03A9', "$\\Omega$"},
        {U'\u2212', "$-$"}, {U'\u2192', "$\\to$"}, {U'<', "$<$"}, {U'>', "$>$"}}};
    std::string out;
    for (const char32_t c : text) {
        const auto found = std::ranges::find(kMacros, c, [](const auto& m) { return m.first; });
        if (found != kMacros.end()) {
            out += found->second;
        } else if (c < 127 || (c >= 0xA0 && c <= 0xFF)) {
            out += encode_utf8(std::u32string_view{&c, 1});
        } else {
            out += '?';
        }
    }
    return out;
}

}  // namespace

// --- Small parts --------------------------------------------------------------

// The offset is not one half, so that values that are exactly between two hundredths, which round
// sums of halves and quarters produce, do not depend on the last bit of how they were computed.
auto quantize(double v) -> std::int64_t { return static_cast<std::int64_t>(std::floor(v * 100.0 + 0.50003)); }

auto decimal(std::int64_t hundredths) -> std::string {
    const std::int64_t size = std::abs(hundredths);
    std::string out = std::format("{}{}", hundredths < 0 ? "-" : "", size / 100);
    if (const std::int64_t part = size % 100; part != 0) {
        out += part % 10 == 0 ? std::format(".{}", part / 10) : std::format(".{:02}", part);
    }
    return out;
}

auto Affine::translate(double dx, double dy) -> Affine { return {1.0, 0.0, 0.0, 1.0, dx, dy}; }
auto Affine::scale(double sx, double sy) -> Affine { return {sx, 0.0, 0.0, sy, 0.0, 0.0}; }
auto Affine::rotate(double radians) -> Affine {
    return {std::cos(radians), std::sin(radians), -std::sin(radians), std::cos(radians), 0.0, 0.0};
}
auto Affine::after(const Affine& in) const -> Affine {
    return {a * in.a + c * in.b,     b * in.a + d * in.b,     a * in.c + c * in.d,
            b * in.c + d * in.d,     a * in.e + c * in.f + e, b * in.e + d * in.f + f};
}
auto Affine::apply(Point p) const -> Point { return {a * p.x + c * p.y + e, b * p.x + d * p.y + f}; }

auto Group::operator==(const Group& other) const -> bool {
    return elements == other.elements && transform == other.transform && clip == other.clip;
}

auto Path::move_to(Point p) -> Path& {
    steps.push_back({Step::move, p, {}, {}});
    return *this;
}
auto Path::line_to(Point p) -> Path& {
    steps.push_back({Step::line, p, {}, {}});
    return *this;
}
auto Path::cubic_to(Point first, Point second, Point to) -> Path& {
    steps.push_back({Step::cubic, to, first, second});
    return *this;
}
auto Path::quad_to(Point control, Point to) -> Path& {
    const Point from = steps.empty() ? control : steps.back().to;
    const auto towards = [&](Point end) {
        return Point{end.x + (control.x - end.x) * 2.0 / 3.0, end.y + (control.y - end.y) * 2.0 / 3.0};
    };
    return cubic_to(towards(from), towards(to), to);
}
auto Path::close() -> Path& {
    steps.push_back({Step::close, {}, {}, {}});
    return *this;
}
auto Path::arc(Point centre, double radius, double from, double to) -> Path& {
    const double turn = std::clamp(to - from, -2.0 * std::numbers::pi, 2.0 * std::numbers::pi);
    const int pieces = std::isfinite(turn) ? std::max(1, static_cast<int>(std::ceil(std::abs(turn) / 1.5708))) : 1;
    const double each = turn / pieces;
    const double reach = radius * (4.0 / 3.0) * std::tan(each / 4.0);
    const auto on = [&](double angle) {
        return Point{centre.x + radius * std::cos(angle), centre.y + radius * std::sin(angle)};
    };
    steps.push_back({steps.empty() ? Step::move : Step::line, on(from), {}, {}});
    for (int i = 0; i < pieces; ++i) {
        const double a = from + each * i;
        const double b = from + each * (i + 1);
        const Point p = on(a);
        const Point q = on(b);
        cubic_to({p.x - reach * std::sin(a), p.y + reach * std::cos(a)},
                 {q.x + reach * std::sin(b), q.y - reach * std::cos(b)}, q);
    }
    return *this;
}

auto flatten(const Scene& scene) -> Result<DisplayList> {
    const auto side = [](double v) { return v >= 1.0 && v <= 4096.0; };
    if (!side(scene.width) || !side(scene.height)) {
        return make_error<DisplayList>(MathError::domain_error);
    }
    if (scene.title.size() > kMaxTextLength) {
        return make_error<DisplayList>(MathError::not_implemented);
    }
    Flattener flattener;
    flattener.out.width = quantize(scene.width);
    flattener.out.height = quantize(scene.height);
    flattener.out.background = scene.background;
    flattener.out.title = encode_utf8(decode_text(scene.title));
    const Frame page{.transform = {}, .clip = {0.0, 0.0, scene.width, scene.height}};
    if (const auto problem = flattener.walk(scene.elements, page)) {
        return make_error<DisplayList>(*problem);
    }
    return std::move(flattener.out);
}

// --- SVG and TikZ -------------------------------------------------------------

auto to_svg(const Scene& scene) -> Result<std::string> {
    return flatten(scene).and_then([&](const auto& list) -> Result<std::string> {
        const std::string w = decimal(list.width);
        const std::string h = decimal(list.height);
        std::string out = std::format(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{}\" height=\"{}\" viewBox=\"0 0 {} {}\">\n", w, h, w, h);
        if (!list.title.empty()) {
            out += "<title>" + escape_xml(list.title) + "</title>\n";
        }
        if (const auto& back = list.background) {
            out += std::format("<rect width=\"{}\" height=\"{}\" fill=\"{}\"/>\n", w, h, hex_color(*back));
        }
        return try_for_each(list.items, [&](const Item& item) -> Result<void> {
            const auto branch = [&]() -> Result<void> {
                if (const auto path = get_ref<PathItem>(item)) {
                    out += svg_path(path->get());
                } else if (const auto text = get_ref<TextItem>(item)) {
                    out += svg_text(text->get());
                } else {
                    const ImageItem& image = std::get<ImageItem>(item);
                    return encode_png({image.columns, image.rows, image.pixels}).transform([&](const auto& png) {
                        out += std::format(
                            "<image x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" preserveAspectRatio=\"none\" "
                            "image-rendering=\"pixelated\" href=\"data:image/png;base64,{}\"/>\n",
                            decimal(image.corner.x), decimal(image.corner.y), decimal(image.extent.x), decimal(image.extent.y),
                            base64(png));
                    });
                }
                return {};
            };
            return branch();
        }).and_then([&]() -> Result<std::string> { return out + "</svg>\n"; });
    });
}

auto to_tikz(const Scene& scene) -> Result<std::string> {
    return flatten(scene).and_then([&](const auto& list) -> Result<std::string> {
        const std::int64_t height = list.height;
        const auto at = [&](Spot p) { return std::format("({},{})", decimal(p.x), decimal(height - p.y)); };
        std::string out = "\\begin{tikzpicture}[x=1bp,y=1bp]\n";
        out += std::format("\\useasboundingbox (0,0) rectangle ({},{});\n", decimal(list.width), decimal(height));
        if (const auto& back = list.background) {
            out += std::format("\\fill[fill={}] (0,0) rectangle ({},{});\n", tikz_color(*back), decimal(list.width),
                               decimal(height));
        }
        const auto rectangle = [&](Spot corner, Spot extent, Color c) {
            out += std::format("\\fill[fill={}, fill opacity={}] {} rectangle {};\n", tikz_color(c), opacity(c.a),
                               at(corner), at({corner.x + extent.x, corner.y + extent.y}));
        };
        for (const Item& item : list.items) {
            if (const auto path = get_ref<PathItem>(item)) {
                const Style& style = path->get().style;
                std::string options = "line cap=round, line join=round";
                if (style.fill) {
                    options += std::format(", fill={}, fill opacity={}", tikz_color(*style.fill), opacity(style.fill->a));
                }
                if (style.even_odd) {
                    options += ", even odd rule";
                }
                if (style.stroke) {
                    options += std::format(", draw={}, draw opacity={}, line width={}bp", tikz_color(*style.stroke),
                                           opacity(style.stroke->a), decimal(quantize(style.width)));
                    if (!style.dash.empty()) {
                        options += ", dash pattern=";
                        const std::size_t count = style.dash.size() % 2 == 0 ? style.dash.size() : 2 * style.dash.size();
                        for (std::size_t i = 0; i < count; ++i) {
                            options += std::format("{}{} {}bp", i == 0 ? "" : " ", i % 2 == 0 ? "on" : "off",
                                                   decimal(quantize(style.dash.at(i % style.dash.size()))));
                        }
                    }
                }
                out += "\\path[" + options + "]";
                for (const FlatStep& s : path->get().steps) {
                    switch (s.kind) {
                        case Step::move: out += " " + at(s.to); break;
                        case Step::line: out += " -- " + at(s.to); break;
                        case Step::cubic:
                            out += " .. controls " + at(s.first) + " and " + at(s.second) + " .. " + at(s.to);
                            break;
                        case Step::close: out += " -- cycle"; break;
                    }
                }
                out += ";\n";
            } else if (const auto text = get_ref<TextItem>(item)) {
                const TextItem& t = text->get();
                const std::string_view anchor = t.anchor == Anchor::start    ? "base west"
                                                : t.anchor == Anchor::middle ? "base"
                                                                             : "base east";
                const std::string size = decimal(quantize(t.size));
                out += std::format(
                    "\\node[anchor={}, inner sep=0, rotate={}, text={}, font=\\fontsize{{{}bp}}{{{}bp}}\\selectfont] at {} "
                    "{{{}}};\n",
                    anchor, decimal(quantize(t.angle)), tikz_color(t.color), size, size, at(t.at), tikz_text(t.text));
            } else {
                const ImageItem& image = std::get<ImageItem>(item);
                if (image.pixels.size() > 65'536) {
                    return make_error<std::string>(MathError::not_implemented);  // too large for TeX
                }
                const auto columns = static_cast<std::int64_t>(image.columns);
                const auto rows = static_cast<std::int64_t>(image.rows);
                std::int64_t index = 0;
                for (const Color& c : image.pixels) {
                    const std::int64_t i = index % columns;
                    const std::int64_t j = index / columns;
                    ++index;
                    const Spot corner{image.corner.x + image.extent.x * i / columns,
                                      image.corner.y + image.extent.y * j / rows};
                    const Spot end{image.corner.x + image.extent.x * (i + 1) / columns,
                                   image.corner.y + image.extent.y * (j + 1) / rows};
                    rectangle(corner, {end.x - corner.x, end.y - corner.y}, c);
                }
            }
        }
        return out + "\\end{tikzpicture}\n";
    });
}

}  // namespace nimblecas::graphics
