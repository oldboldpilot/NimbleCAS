// From the layers to pieces on the page: ranges, the camera, the axes and the fit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.space_plot;

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.plot;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::space_plot {

namespace {

using graphics::Anchor;
using graphics::Color;
using graphics::Line;
using graphics::Point;
using graphics::Scene;
using graphics::Style;
using plot::ScaleKind;

constexpr double kPad = 8.0;
constexpr double kSmallest = 0.002;  // square pixels of a face that is left out

auto with_opacity(Color c, double opacity) -> Color {
    const double a = std::clamp(opacity, 0.0, 1.0) * c.a;
    return {c.r, c.g, c.b, static_cast<std::uint8_t>(std::isnan(a) ? 255.0 : a + 0.50003)};
}

struct Range {
    double lo{0.0};
    double hi{0.0};
    bool seen{false};
    auto take(double v) -> void {
        if (usable(v)) {
            lo = seen ? std::min(lo, v) : v;
            hi = seen ? std::max(hi, v) : v;
            seen = true;
        }
    }
};

// One axis of the box, from its data to -1 .. 1.
struct Scale3 {
    ScaleKind kind{ScaleKind::linear};
    double lo{0.0};
    double hi{1.0};
    [[nodiscard]] auto unit(double v) const -> double {
        if (kind == ScaleKind::logarithmic) {
            return v > 0.0 ? 2.0 * (std::log10(v) - std::log10(lo)) / (std::log10(hi) - std::log10(lo)) - 1.0
                           : std::numeric_limits<double>::quiet_NaN();
        }
        return 2.0 * ((0.5 * v - 0.5 * lo) / (0.5 * hi - 0.5 * lo)) - 1.0;
    }
};

auto widened(Range r, const std::optional<double>& lo, const std::optional<double>& hi, ScaleKind kind)
    -> std::optional<Scale3> {
    const bool log = kind == ScaleKind::logarithmic;
    if ((lo && (!usable(*lo) || (log && *lo <= 0.0))) || (hi && (!usable(*hi) || (log && *hi <= 0.0))) ||
        (lo && hi && !(*lo < *hi))) {
        return std::nullopt;
    }
    double low = lo.value_or(r.seen ? r.lo : log ? 1.0 : 0.0);
    double high = hi.value_or(r.seen ? r.hi : log ? 10.0 : 1.0);
    if (log) {
        low = std::clamp(low, 1e-290, 1e290);
        high = std::clamp(high, 1e-290, 1e290);
        if (!(high > low * (1.0 + 1e-8))) {
            low = lo ? low : (hi ? std::min(low, high) : low) / 2.0;
            high = hi ? high : std::max(low, high) * 2.0;
        }
    } else {
        const double size = std::max(std::abs(low), std::abs(high));
        if (!(high - low >= std::max(size * 1e-8, 1e-280))) {
            const double pad = std::max(size * 0.5, size > 0.0 ? 1e-280 : 1.0);
            const double from = std::min(low, high);
            const double to = std::max(low, high);
            low = lo ? low : hi ? high - pad : std::max(from - pad, -1e300);
            high = hi ? high : lo ? low + pad : std::min(to + pad, 1e300);
        }
    }
    return low < high ? std::optional{Scale3{kind, low, high}} : std::nullopt;
}

// The camera: a frame, and the way from the box to the page.
struct Eye {
    Vec3 right;
    Vec3 up;
    Vec3 towards;  // the viewer
    bool perspective{false};
    double distance{0.0};
    double size{1.0};  // pixels to a unit of the box
    Point centre;

    // In units of the box: across, up, and nearer to the viewer.
    [[nodiscard]] auto seen(Vec3 p) const -> Vec3 {
        const Vec3 c{dot(p, right), dot(p, up), dot(p, towards)};
        if (!perspective) {
            return c;
        }
        const double k = distance / (distance - c.z);
        return {c.x * k, c.y * k, distance * k - distance};
    }
    [[nodiscard]] auto corner(Vec3 p) const -> Corner {
        const Vec3 s = seen(p);
        return {.x = centre.x + size * s.x, .y = centre.y - size * s.y, .q = size * s.z, .value = 0.0, .normal = {}};
    }
    [[nodiscard]] auto turned(Vec3 n) const -> Vec3 { return {dot(n, right), dot(n, up), dot(n, towards)}; }
};

struct Frame3 {
    Eye eye;
    Vec3 half;  // of the sides of the box
    Scale3 x;
    Scale3 y;
    Scale3 z;
    double color_lo{0.0};
    double color_hi{1.0};
    bool colored{false};
    plot::Theme theme;
    graphics::Rect area;  // the page without title, legend and colour bar
    double side_width{0.0};
    double bar_width{0.0};
    std::vector<plot::Tick> bar_ticks;

    [[nodiscard]] auto place(Vec3 p, bool on_floor = false) const -> Vec3 {
        return {half.x * x.unit(p.x), half.y * y.unit(p.y), on_floor ? -half.z : half.z * z.unit(p.z)};
    }
    [[nodiscard]] auto shown(double v) const -> double { return (v - color_lo) / (color_hi - color_lo); }
};

auto options_good(const Options3& o) -> bool {
    const auto degrees = [](double v) { return std::abs(v) <= 3600.0; };
    const auto strength = [](double v) { return v >= 0.0 && v <= 10.0; };
    const auto kinds = {o.x_scale, o.y_scale, o.z_scale};
    return o.width >= 160.0 && o.width <= 4096.0 && o.height >= 120.0 && o.height <= 4096.0 &&
           degrees(o.camera.azimuth) && degrees(o.camera.roll) && std::abs(o.camera.elevation) <= 90.0 &&
           o.camera.distance >= 1.2 && o.camera.distance <= 1000.0 && plot::colormap(o.colormap, 0.0).has_value() &&
           usable(o.light.direction) && length(o.light.direction) > 0.0 && strength(o.light.ambient) &&
           strength(o.light.diffuse) && strength(o.light.specular) && o.samples >= 1 && o.samples <= 6 &&
           o.resolution >= 0.1 && o.resolution <= 8.0 &&
           std::ranges::all_of(kinds, [](ScaleKind k) { return static_cast<int>(k) <= 2; });
}

// The heights of a surface without the arms of its poles.
auto robust_range(const std::vector<Vec3>& vertices, Range& z) -> void {
    std::vector<double> heights;
    for (const Vec3& v : vertices) {
        if (usable(v)) {
            heights.push_back(v.z);
        }
    }
    if (heights.empty()) {
        return;
    }
    std::ranges::sort(heights);
    const std::size_t cut = heights.size() / 20;
    double lo = heights.front();
    double hi = heights.back();
    const double low = heights.at(cut);
    const double high = heights.at(heights.size() - 1 - cut);
    if (high - low > 0.0 && hi - lo > 8.0 * (high - low)) {
        lo = std::max(lo, low - (high - low));
        hi = std::min(hi, high + (high - low));
    }
    z.take(lo);
    z.take(hi);
}

struct Ranges {
    Range x;
    Range y;
    Range z;
    Range color;
    bool height_colored{false};
    bool colored{false};
    ScaleKind kx;
    ScaleKind ky;
    ScaleKind kz;

    auto point(const Vec3& p, bool with_z = true) -> void {
        const auto good = [](double v, ScaleKind k) { return usable(v) && (k != ScaleKind::logarithmic || v > 0.0); };
        if (good(p.x, kx) && good(p.y, ky) && (!with_z || good(p.z, kz))) {
            x.take(p.x);
            y.take(p.y);
            if (with_z) {
                z.take(p.z);
            }
        }
    }
    auto points(const std::vector<Vec3>& all, bool with_z = true) -> void {
        for (const Vec3& p : all) {
            point(p, with_z);
        }
    }
    auto operator()(const Body& b) -> void {
        points(b.vertices, !b.robust && !b.on_floor);
        if (b.robust) {
            robust_range(b.vertices, z);
        }
        if (b.color || !b.look.fill || b.look.opacity == 0.0) {
            return;
        }
        colored = true;
        bool from_facets = false;
        for (const Facet& f : b.facets) {
            if (f.value) {
                color.take(*f.value);
                from_facets = true;
            }
        }
        if (!from_facets) {
            values(b.values);
        }
    }
    auto operator()(const Strands& s) -> void {
        for (const auto& line : s.lines) {
            points(line, !s.on_floor);
        }
        if (!s.color) {
            colored = true;
            for (const auto& v : s.values) {
                std::ranges::for_each(v, [&](double d) { color.take(d); });
            }
            height_colored = height_colored || s.values.empty();
        }
    }
    auto operator()(const Dots& d) -> void {
        points(d.at);
        if (!d.color) {
            colored = true;
            values(d.values);
        }
    }
    auto operator()(const Arrows& a) -> void {
        for (const auto& [from, to] : a.spans) {
            point(from);
            point(to);
        }
        if (!a.color) {
            colored = true;
            std::ranges::for_each(a.values, [&](double d) { color.take(d); });
        }
    }
    auto operator()(const Words& w) -> void { point(w.at); }

private:
    auto values(const std::vector<double>& given) -> void {
        std::ranges::for_each(given, [&](double d) { color.take(d); });
        height_colored = height_colored || given.empty();
    }
};

auto make_frame(const Stage3& stage) -> Result<Frame3> {
    const Options3& o = stage.options;
    if (stage.problem) {
        return make_error<Frame3>(*stage.problem);
    }
    if (!options_good(o)) {
        return make_error<Frame3>(MathError::domain_error);
    }
    if (stage.layers.size() > plot::kMaxLayers * 16) {
        return make_error<Frame3>(MathError::not_implemented);
    }
    Ranges ranges{.x = {}, .y = {}, .z = {}, .color = {}, .kx = o.x_scale, .ky = o.y_scale, .kz = o.z_scale};
    for (const Layer3& layer : stage.layers) {
        std::visit(ranges, layer);
    }
    const auto x = widened(ranges.x, o.x_min, o.x_max, o.x_scale);
    const auto y = widened(ranges.y, o.y_min, o.y_max, o.y_scale);
    const auto z = widened(ranges.z, o.z_min, o.z_max, o.z_scale);
    if (!x || !y || !z) {
        return make_error<Frame3>(MathError::domain_error);
    }
    Frame3 f;
    f.x = *x;
    f.y = *y;
    f.z = *z;
    f.theme = plot::theme(o.dark);
    f.colored = ranges.colored;
    if (ranges.colored) {
        if (ranges.height_colored) {
            ranges.color.take(z->lo);
            ranges.color.take(z->hi);
        }
        const auto color = widened(ranges.color, o.color_min, o.color_max, ScaleKind::linear);
        if (!color) {
            return make_error<Frame3>(MathError::domain_error);
        }
        f.color_lo = color->lo;
        f.color_hi = color->hi;
    }

    Vec3 sides{1.0, 1.0, 0.7};
    if (o.true_shape) {
        sides = {x->hi - x->lo, y->hi - y->lo, z->hi - z->lo};
    } else if (o.proportions) {
        sides = *o.proportions;
    }
    const double longest = std::max({sides.x, sides.y, sides.z});
    if (!usable(sides) || !(std::min({sides.x, sides.y, sides.z}) >= longest * 1e-3) || !(longest > 0.0)) {
        return make_error<Frame3>(MathError::domain_error);
    }
    f.half = {sides.x / longest, sides.y / longest, sides.z / longest};

    const double top = kPad + (o.title.empty() ? 0.0 : 22.0);
    const double height = o.height - top - kPad;
    f.side_width = plot::legend_width(stage.legend, o.width);
    if (f.colored && o.color_bar) {
        f.bar_ticks = plot::color_bar_ticks(f.color_lo, f.color_hi, 0.7 * height);
        f.bar_width = plot::color_bar_width(f.bar_ticks, o.width);
    }
    f.area = {kPad, top, o.width - 2.0 * kPad - f.side_width - f.bar_width, height};

    const double a = o.camera.azimuth * std::numbers::pi / 180.0;
    const double e = o.camera.elevation * std::numbers::pi / 180.0;
    const double r = o.camera.roll * std::numbers::pi / 180.0;
    const Vec3 right{-std::sin(a), std::cos(a), 0.0};
    const Vec3 up{-std::cos(a) * std::sin(e), -std::sin(a) * std::sin(e), std::cos(e)};
    f.eye.right = right * std::cos(r) + up * std::sin(r);
    f.eye.up = up * std::cos(r) - right * std::sin(r);
    f.eye.towards = {std::cos(a) * std::cos(e), std::sin(a) * std::cos(e), std::sin(e)};
    f.eye.perspective = o.camera.perspective;
    const double radius = length(f.half);
    f.eye.distance = o.camera.distance * radius;

    // The box, or the ball around it, fills the area but for the room of the labels.
    Vec3 least{1e300, 1e300, 0.0};
    Vec3 most{-1e300, -1e300, 0.0};
    if (o.steady) {
        const double reach =
            o.camera.perspective ? radius * o.camera.distance / std::sqrt(o.camera.distance * o.camera.distance - 1.0)
                                 : radius;
        least = {-reach, -reach, 0.0};
        most = {reach, reach, 0.0};
    } else {
        for (const double sx : {-1.0, 1.0}) {
            for (const double sy : {-1.0, 1.0}) {
                for (const double sz : {-1.0, 1.0}) {
                    const Vec3 s = f.eye.seen({sx * f.half.x, sy * f.half.y, sz * f.half.z});
                    least = {std::min(least.x, s.x), std::min(least.y, s.y), 0.0};
                    most = {std::max(most.x, s.x), std::max(most.y, s.y), 0.0};
                }
            }
        }
    }
    const double room_x = o.axes ? std::min(52.0, 0.16 * f.area.width) : 4.0;
    const double room_y = o.axes ? std::min(40.0, 0.14 * f.area.height) : 4.0;
    const double wide = f.area.width - 2.0 * room_x;
    const double tall = f.area.height - 2.0 * room_y;
    if (!(wide >= 20.0) || !(tall >= 20.0)) {
        return make_error<Frame3>(MathError::domain_error);
    }
    f.eye.size = std::min(wide / (most.x - least.x), tall / (most.y - least.y));
    f.eye.centre = {f.area.x + 0.5 * f.area.width - 0.5 * f.eye.size * (least.x + most.x),
                    f.area.y + 0.5 * f.area.height + 0.5 * f.eye.size * (least.y + most.y)};
    return f;
}

// --- The box and its axes ------------------------------------------------------------------------------

auto ticks_of(const Scale3& s, const std::vector<std::string>& names, std::size_t target) -> std::vector<plot::Tick> {
    std::vector<plot::Tick> out;
    if (!names.empty()) {
        double k = 1.0;
        for (const std::string& name : names) {
            out.push_back({k, name});
            k += 1.0;
        }
    } else {
        for (std::size_t wanted = target; wanted <= target + 6 && out.size() < 3; wanted += 2) {
            const auto made = s.kind == ScaleKind::logarithmic ? plot::log_ticks(s.lo, s.hi, wanted)
                              : s.kind == ScaleKind::date      ? plot::date_ticks(s.lo, s.hi, wanted)
                                                               : plot::linear_ticks(s.lo, s.hi, wanted);
            out = made.value_or(std::vector<plot::Tick>{});
            std::erase_if(out, [&](const plot::Tick& t) { return !(std::abs(s.unit(t.value)) <= 1.0 + 2e-6); });
        }
    }
    std::erase_if(out, [&](const plot::Tick& t) { return !(std::abs(s.unit(t.value)) <= 1.0 + 2e-6); });
    return out;
}

class Cage {
public:
    Cage(const Frame3& frame, const Options3& o, const Stage3& stage, Picture& picture)
        : f_(frame), o_(o), picture_(picture) {
        ticks_ = {ticks_of(f_.x, stage.x_names, 5), ticks_of(f_.y, stage.y_names, 5), ticks_of(f_.z, {}, 5)};
        scales_ = {f_.x, f_.y, f_.z};
    }

    auto draw() -> void {
        const Style faint = Style::stroked(f_.theme.faint, 1.0);
        const Style ink = Style::stroked(f_.theme.ink, 1.0);
        if (o_.walls && o_.axes) {
            for (std::size_t axis = 0; axis < 3; ++axis) {
                for (const double side : {-1.0, 1.0}) {
                    if (!in_front(axis, side)) {
                        grid(axis, side, faint);
                    }
                }
            }
        }
        if (!o_.axes) {
            return;
        }
        for (std::size_t axis = 0; axis < 3; ++axis) {
            for (const double u : {-1.0, 1.0}) {
                for (const double v : {-1.0, 1.0}) {
                    const std::size_t p = (axis + 1) % 3;
                    const std::size_t q = (axis + 2) % 3;
                    const bool near = in_front(p, u) && in_front(q, v);
                    if (near && !o_.full_box) {
                        continue;
                    }
                    const Line edge{page(axis, -1.0, u, v), page(axis, 1.0, u, v), near ? ink : faint};
                    (near ? picture_.over : picture_.under).add(edge);
                }
            }
        }
        const std::array<std::string, 3> names{o_.x_label, o_.y_label, o_.z_label};
        for (std::size_t axis = 0; axis < 3; ++axis) {
            axis_line(axis, names.at(axis));
        }
    }

private:
    const Frame3& f_;
    const Options3& o_;
    Picture& picture_;
    std::array<std::vector<plot::Tick>, 3> ticks_;
    std::array<Scale3, 3> scales_;
    std::vector<graphics::Rect> taken_;  // by labels of the axes

    // A place on the box: `at` along an axis, u and v along the next two.
    [[nodiscard]] auto place(std::size_t axis, double at, double u, double v) const -> Vec3 {
        std::array<double, 3> c{};
        c.at(axis) = at;
        c.at((axis + 1) % 3) = u;
        c.at((axis + 2) % 3) = v;
        return {c[0] * f_.half.x, c[1] * f_.half.y, c[2] * f_.half.z};
    }
    [[nodiscard]] auto page(std::size_t axis, double at, double u, double v) const -> Point {
        const Corner c = f_.eye.corner(place(axis, at, u, v));
        return {c.x, c.y};
    }
    // Whether a side of the box turns its outside to the viewer.
    [[nodiscard]] auto in_front(std::size_t axis, double side) const -> bool {
        const Vec3 normal = place(axis, side, 0.0, 0.0);
        const Vec3 eye = f_.eye.perspective ? f_.eye.towards * f_.eye.distance - normal : f_.eye.towards;
        return dot(normal, eye) > 1e-9;
    }

    auto grid(std::size_t axis, double side, const Style& style) -> void {
        const std::size_t p = (axis + 1) % 3;
        const std::size_t q = (axis + 2) % 3;
        for (const plot::Tick& t : ticks_.at(p)) {
            const double u = std::clamp(scales_.at(p).unit(t.value), -1.0, 1.0);
            picture_.under.add(Line{page(axis, side, u, -1.0), page(axis, side, u, 1.0), style});
        }
        for (const plot::Tick& t : ticks_.at(q)) {
            const double v = std::clamp(scales_.at(q).unit(t.value), -1.0, 1.0);
            picture_.under.add(Line{page(axis, side, -1.0, v), page(axis, side, 1.0, v), style});
        }
    }

    // The scale along an edge that is seen with nothing beside it: the lowest one, or for the vertical
    // axis the leftmost.
    auto axis_line(std::size_t axis, const std::string& name) -> void {
        struct Edge {
            double score;
            Point from;
            Point to;
            double u;
            double v;
        };
        std::optional<Edge> best;
        const std::size_t p = (axis + 1) % 3;
        const std::size_t q = (axis + 2) % 3;
        for (const double u : {-1.0, 1.0}) {
            for (const double v : {-1.0, 1.0}) {
                if (in_front(p, u) == in_front(q, v)) {
                    continue;
                }
                const Point from = page(axis, -1.0, u, v);
                const Point to = page(axis, 1.0, u, v);
                // Rounded, so that of two at one height the choice does not hang on a last bit.
                const double at = axis == 2 ? -(from.x + to.x) : from.y + to.y;
                const double score = std::floor(at * 10.0 + 0.50003);
                if (!best || score > best->score) {
                    best = Edge{score, from, to, u, v};
                }
            }
        }
        if (!best) {
            return;
        }
        const double dx = best->to.x - best->from.x;
        const double dy = best->to.y - best->from.y;
        const double size = std::hypot(dx, dy);
        if (size < 12.0) {
            return;  // seen along itself
        }
        const Point middle{0.5 * best->from.x + 0.5 * best->to.x, 0.5 * best->from.y + 0.5 * best->to.y};
        Point out{-dy / size, dx / size};
        const Corner centre = f_.eye.corner({});
        if ((middle.x - centre.x) * out.x + (middle.y - centre.y) * out.y < 0.0) {
            out = {-out.x, -out.y};
        }
        Scene& scene = picture_.over;
        const Color ink = f_.theme.ink;
        scene.add(Line{best->from, best->to, Style::stroked(ink, 1.0)});
        const Anchor anchor = out.x > 0.35 ? Anchor::start : out.x < -0.35 ? Anchor::end : Anchor::middle;
        const auto word = [&](Point at, double away, std::string text, double text_size, Anchor where) {
            text = graphics::fit_text(text, text_size, 0.2 * scene.width);
            const graphics::Text shape{.at = {at.x + out.x * away, at.y + out.y * away + text_size * (0.35 + 0.35 * out.y)},
                                       .text = text,
                                       .size = text_size,
                                       .color = ink,
                                       .anchor = where};
            return shape;
        };
        double widest = 0.0;
        for (const plot::Tick& t : ticks_.at(axis)) {
            const Point at = page(axis, std::clamp(scales_.at(axis).unit(t.value), -1.0, 1.0), best->u, best->v);
            scene.add(Line{at, {at.x + 4.0 * out.x, at.y + 4.0 * out.y}, Style::stroked(ink, 1.0)});
            const graphics::Text shape = word(at, 7.0, t.label, 10.0, anchor);
            const graphics::Rect box = graphics::text_bounds(shape);
            if (std::ranges::any_of(taken_, [&](const graphics::Rect& other) {
                    return box.x < other.x + other.width + 7.0 && other.x < box.x + box.width + 7.0 &&
                           box.y < other.y + other.height - 1.0 && other.y < box.y + box.height - 1.0;
                })) {
                continue;
            }
            taken_.push_back(box);
            widest = std::max(widest, box.width);
            plot::put_label(scene, shape);
        }
        if (!name.empty()) {
            const double away = 18.0 + std::abs(out.x) * widest + (anchor == Anchor::middle ? 6.0 : 0.0);
            plot::put_label(scene, word(middle, away, name, 12.0, Anchor::middle));
        }
    }
};

// --- The layers as pieces -------------------------------------------------------------------------------

class Projector {
public:
    Projector(const Frame3& frame, const Options3& o, Picture& picture, bool buffered)
        : f_(frame), o_(o), picture_(picture), buffered_(buffered), box_{f_.half * -1.0, f_.half} {}

    bool too_many{false};

    auto layer(std::size_t n) -> void { layer_ = n; }

    auto operator()(const Body& b) -> void {
        std::vector<Vec3> at;
        at.reserve(b.vertices.size());
        for (const Vec3& v : b.vertices) {
            at.push_back(usable(v) ? f_.place(v, b.on_floor) : Vec3{kNone, kNone, kNone});
        }
        const bool wire = !b.look.fill;
        const bool glass = b.look.opacity == 0.0;
        const bool plain = b.color || wire || glass;
        Paint paint{.mapped = !plain,
                    .color = wire ? f_.theme.background : with_opacity(b.color.value_or(Color{}), b.look.opacity),
                    .lit = !wire && b.lit,
                    .line = wire || glass ? (b.color ? *b.color : f_.theme.ink) : Color{0, 0, 0, 90},
                    .line_width = wire || glass ? 0.8 : 0.5};
        if (wire || glass) {
            paint.color.a = glass ? 0 : 255;
        }
        const std::size_t base = add_paint(paint);
        const std::size_t line_paint = add_paint({.mapped = false, .color = paint.line, .lit = false});
        std::map<std::array<std::uint8_t, 4>, std::size_t> own;
        const auto normals =
            buffered_ && paint.lit && !glass ? round_normals(at, b.facets) : std::vector<std::vector<Vec3>>{};
        std::set<std::pair<std::size_t, std::size_t>> sides_done;
        std::size_t index = 0;
        for (const Facet& facet : b.facets) {
            const std::size_t mine = index++;
            if (stop() || !std::ranges::all_of(facet.corners, [&](std::size_t v) { return usable(at.at(v)); })) {
                continue;
            }
            std::vector<Vec3> polygon;
            std::vector<double> values;
            for (const std::size_t v : facet.corners) {
                polygon.push_back(at.at(v));
                values.push_back(plain ? 0.0
                                 : facet.value ? *facet.value
                                 : b.values.empty() ? b.vertices.at(v).z
                                                    : b.values.at(v));
            }
            if (!plain && !std::ranges::all_of(values, [](double v) { return usable(v); })) {
                continue;
            }
            // The sides of a buffered or a clear face are lines of their own, each once.
            const bool apart = buffered_ || glass;
            const std::size_t n = facet.corners.size();
            const auto drawn = [&](std::size_t k) { return facet.sides.empty() || facet.sides.at(k); };
            if (apart) {
                for (std::size_t k = 0; k < n; ++k) {
                    const std::size_t next = (k + 1) % n;
                    if (drawn(k) && sides_done.insert(std::minmax(facet.corners.at(k), facet.corners.at(next))).second) {
                        line(polygon.at(k), polygon.at(next), 0.0, 0.0, 0.5 * paint.line_width, line_paint);
                    }
                }
            }
            if (glass) {
                continue;
            }
            std::size_t mine_paint = base;
            if (facet.color) {
                const std::array key{facet.color->r, facet.color->g, facet.color->b, facet.color->a};
                const auto known = own.find(key);
                if (known == own.end()) {
                    Paint special = paint;
                    special.mapped = false;
                    special.color = with_opacity(*facet.color, b.look.opacity);
                    mine_paint = add_paint(special);
                    own.emplace(key, mine_paint);
                } else {
                    mine_paint = known->second;
                }
            }
            const auto part = [&](const std::vector<std::size_t>& corners) {
                std::vector<Marked> cut;
                std::vector<Vec3> smooth;
                for (std::size_t i = 0; i < corners.size(); ++i) {
                    const std::size_t k = corners.at(i);
                    const bool whole_side = corners.at((i + 1) % corners.size()) == (k + 1) % n;
                    cut.push_back({polygon.at(k), plain ? 0.0 : f_.shown(values.at(k)), !apart && whole_side && drawn(k)});
                    if (!normals.empty()) {
                        smooth.push_back(normals.at(mine).at(k));
                    }
                }
                face(std::move(cut), smooth, mine_paint);
            };
            if (flat_and_convex(polygon)) {
                std::vector<std::size_t> all(n);
                std::ranges::iota(all, std::size_t{0});
                part(all);
            } else {
                for (const auto& t : triangles_of(polygon)) {
                    part({t.begin(), t.end()});
                }
            }
        }
    }

    auto operator()(const Strands& s) -> void {
        const std::size_t paint = add_paint(
            {.mapped = !s.color, .color = with_opacity(s.color.value_or(Color{}), s.look.opacity), .lit = false});
        std::size_t n = 0;
        for (const auto& strand : s.lines) {
            std::optional<Vec3> before;
            double was = 0.0;
            std::size_t k = 0;
            for (const Vec3& p : strand) {
                const Vec3 here = usable(p) ? f_.place(p, s.on_floor) : Vec3{kNone, kNone, kNone};
                const double value = s.color ? 0.0 : f_.shown(s.values.empty() ? p.z : s.values.at(n).at(k));
                ++k;
                if (!usable(here) || !usable(value)) {
                    before.reset();
                    continue;
                }
                if (before && !stop()) {
                    line(*before, here, was, value, 0.5 * s.look.width, paint);
                }
                before = here;
                was = value;
            }
            ++n;
        }
    }

    auto operator()(const Dots& d) -> void {
        const std::size_t paint = add_paint(
            {.mapped = !d.color, .color = with_opacity(d.color.value_or(Color{}), d.look.opacity), .lit = true});
        const double unit = std::min(o_.width, o_.height) / 480.0;
        std::size_t k = 0;
        for (const Vec3& p : d.at) {
            const std::size_t mine = k++;
            const Vec3 here = usable(p) ? f_.place(p) : Vec3{kNone, kNone, kNone};
            const double value = d.color ? 0.0 : f_.shown(d.values.empty() ? p.z : d.values.at(mine));
            const double radius = d.radii.empty() ? d.look.size : d.radii.at(mine) * unit;
            if (!usable(here) || !usable(value) || !inside(here) || !(radius > 0.0) || stop()) {
                continue;
            }
            Piece piece = blank(paint);
            piece.corners = {f_.eye.corner(here)};
            piece.corners.front().value = value;
            piece.radius = radius;
            finish(piece);
            picture_.pieces.push_back(std::move(piece));
        }
    }

    // A shaft, and a head that is a small cone, both of the size they have in the box.
    auto operator()(const Arrows& a) -> void {
        const Color color = with_opacity(a.color.value_or(Color{}), a.look.opacity);
        const std::size_t shaft = add_paint({.mapped = !a.color, .color = color, .lit = false});
        const std::size_t head = add_paint({.mapped = !a.color, .color = color, .lit = true, .line = {0, 0, 0, 0}});
        const double thick = a.look.width / f_.eye.size;  // of the line, in the box
        std::size_t k = 0;
        for (const auto& [from, to] : a.spans) {
            const std::size_t mine = k++;
            if (!usable(from) || !usable(to) || stop()) {
                continue;
            }
            const Vec3 p = f_.place(from);
            const Vec3 q = f_.place(to);
            const double value = a.color ? 0.0 : f_.shown(a.values.empty() ? to.z : a.values.at(mine));
            const double size = length(q - p);
            if (!usable(p) || !usable(q) || !usable(value) || !(size > 1e-9) || !inside(q)) {
                continue;
            }
            const Vec3 way = unit_of(q - p);
            const double tall = a.shafts ? std::min(0.45 * size, 5.0 * thick) : 5.0 * thick;
            const Vec3 neck = q - way * tall;
            if (a.shafts) {
                line(p, neck, value, value, 0.5 * a.look.width, shaft);
            }
            const auto cone = cone_mesh(neck, q, 0.36 * tall, 8);
            if (!cone) {
                continue;
            }
            for (const auto& corners : cone->faces) {
                std::vector<Marked> polygon;
                for (const std::size_t v : corners) {
                    polygon.push_back({cone->vertices.at(v), value, false});
                }
                face(std::move(polygon), {}, head);
            }
        }
    }

    auto operator()(const Words& w) -> void {
        const Vec3 here = usable(w.at) ? f_.place(w.at) : Vec3{kNone, kNone, kNone};
        if (usable(here) && inside(here)) {
            const Corner c = f_.eye.corner(here);
            plot::put_label(picture_.over, {.at = {c.x, c.y + 4.0},
                                            .text = graphics::fit_text(w.text, 11.0, 0.4 * o_.width),
                                            .size = 11.0,
                                            .color = f_.theme.ink,
                                            .anchor = Anchor::middle});
        }
    }

    [[nodiscard]] auto inside(const Vec3& p) const -> bool {
        const auto in = [](double v, double half) { return std::abs(v) <= half * (1.0 + 1e-9); };
        return in(p.x, f_.half.x) && in(p.y, f_.half.y) && in(p.z, f_.half.z);
    }

private:
    static constexpr double kNone = std::numeric_limits<double>::quiet_NaN();
    const Frame3& f_;
    const Options3& o_;
    Picture& picture_;
    bool buffered_;
    Box3 box_;
    std::size_t layer_{0};

    [[nodiscard]] auto stop() -> bool {
        too_many = too_many || picture_.pieces.size() > (buffered_ ? kMaxBufferedPieces : kMaxSortedPieces);
        return too_many;
    }
    auto add_paint(Paint p) -> std::size_t {
        picture_.paints.push_back(p);
        return picture_.paints.size() - 1;
    }
    [[nodiscard]] auto blank(std::size_t paint) const -> Piece {
        Piece p;
        p.paint = paint;
        p.layer = layer_;
        return p;
    }

    // Whether a polygon may be drawn whole: flat to a twentieth of a pixel, and turning one way.
    [[nodiscard]] auto flat_and_convex(const std::vector<Vec3>& polygon) const -> bool {
        if (polygon.size() == 3) {
            return true;
        }
        Vec3 normal;
        Vec3 before = polygon.back();
        for (const Vec3& p : polygon) {
            normal = normal + cross(before - polygon.front(), p - polygon.front());
            before = p;
        }
        normal = unit_of(normal);
        const std::size_t n = polygon.size();
        for (std::size_t i = 0; i < n; ++i) {
            const Vec3& a = polygon.at(i);
            const Vec3& b = polygon.at((i + 1) % n);
            const Vec3& c = polygon.at((i + 2) % n);
            if (std::abs(dot(a - polygon.front(), normal)) * f_.eye.size > 0.05 ||
                dot(cross(b - a, c - b), normal) < -1e-12) {
                return false;
            }
        }
        return true;
    }

    // The normals of the corners of each face: the mean over the faces about the place that differ in
    // direction by less than 40 degrees. Places count, not vertices, so that a seam does not show.
    static auto round_normals(const std::vector<Vec3>& at, const std::vector<Facet>& facets)
        -> std::vector<std::vector<Vec3>> {
        using Key = std::array<std::int64_t, 3>;
        const auto key = [](const Vec3& p) {
            const auto whole = [](double v) { return static_cast<std::int64_t>(std::floor(v * 1e6 + 0.50003)); };
            return Key{whole(p.x), whole(p.y), whole(p.z)};
        };
        std::map<Key, std::vector<std::size_t>> about;
        std::vector<Vec3> flat;
        std::size_t n = 0;
        const auto holds = [&](const Facet& f) {
            return std::ranges::all_of(f.corners, [&](std::size_t v) { return length(at.at(v)) < 1e9; });
        };
        for (const Facet& f : facets) {
            Vec3 normal;
            if (holds(f)) {
                const Vec3& o = at.at(f.corners.front());
                Vec3 before = at.at(f.corners.back());
                for (const std::size_t v : f.corners) {
                    normal = normal + cross(before - o, at.at(v) - o);
                    before = at.at(v);
                }
                for (const std::size_t v : f.corners) {
                    about[key(at.at(v))].push_back(n);
                }
            }
            flat.push_back(normal);
            ++n;
        }
        std::vector<std::vector<Vec3>> out;
        n = 0;
        for (const Facet& f : facets) {
            const Vec3 mine = unit_of(flat.at(n++));
            std::vector<Vec3> corners(f.corners.size(), mine);
            if (holds(f)) {
                std::size_t k = 0;
                for (const std::size_t v : f.corners) {
                    Vec3 sum;
                    for (const std::size_t other : about[key(at.at(v))]) {
                        const double turn = dot(unit_of(flat.at(other)), mine);
                        if (std::abs(turn) > 0.766) {
                            sum = turn < 0.0 ? sum - flat.at(other) : sum + flat.at(other);
                        }
                    }
                    const Vec3 mean = unit_of(sum);
                    corners.at(k++) = mean == Vec3{} ? mine : mean;
                }
            }
            out.push_back(std::move(corners));
        }
        return out;
    }

    auto face(std::vector<Marked> polygon, const std::vector<Vec3>& smooth, std::size_t paint) -> void {
        Vec3 normal;
        Vec3 before = polygon.back().at;
        for (const Marked& k : polygon) {
            normal = normal + cross(before - polygon.front().at, k.at - polygon.front().at);
            before = k.at;
        }
        const Vec3 flat = f_.eye.turned(unit_of(normal));
        const std::size_t whole = polygon.size();
        const bool cut = std::ranges::any_of(polygon, [&](const Marked& k) { return !within(k.at); });
        if (cut) {
            polygon = cut_to_box(std::move(polygon), box_);
        }
        if (polygon.size() < 3) {
            return;
        }
        Piece piece = blank(paint);
        std::size_t k = 0;
        for (const Marked& m : polygon) {
            Corner c = f_.eye.corner(m.at);
            c.value = m.value;
            c.side = m.side;
            c.normal = !cut && smooth.size() == whole ? f_.eye.turned(smooth.at(k)) : flat;
            piece.corners.push_back(c);
            ++k;
        }
        if (std::abs(page_area(piece)) < kSmallest) {
            return;
        }
        finish(piece);
        picture_.pieces.push_back(std::move(piece));
    }
    [[nodiscard]] auto within(const Vec3& p) const -> bool {
        return std::abs(p.x) <= f_.half.x && std::abs(p.y) <= f_.half.y && std::abs(p.z) <= f_.half.z;
    }

    auto line(Vec3 from, Vec3 to, double was, double value, double radius, std::size_t paint) -> void {
        double enter = 0.0;
        double leave = 1.0;
        const auto side = [&](double a, double b, double half) {
            // Room at the sides of the box for what is on them up to rounding.
            const double limit = half * (1.0 + 1e-9);
            for (const double sign : {-1.0, 1.0}) {
                const double g = limit - sign * a;
                const double h = limit - sign * b;
                if (g < 0.0 && h < 0.0) {
                    leave = -1.0;
                } else if (g < 0.0) {
                    enter = std::max(enter, g / (g - h));
                } else if (h < 0.0) {
                    leave = std::min(leave, g / (g - h));
                }
            }
        };
        side(from.x, to.x, f_.half.x);
        side(from.y, to.y, f_.half.y);
        side(from.z, to.z, f_.half.z);
        if (!(enter < leave) || !(radius > 0.0)) {
            return;
        }
        const Vec3 way = to - from;
        Piece piece = blank(paint);
        for (const double t : {enter, leave}) {
            Corner c = f_.eye.corner(t == 0.0 ? from : t == 1.0 ? to : from + way * t);
            c.value = std::lerp(was, value, t);
            piece.corners.push_back(c);
        }
        piece.radius = radius;
        finish(piece);
        picture_.pieces.push_back(std::move(piece));
    }
};

}  // namespace

namespace {

auto picture_in(const Frame3& f, const Stage3& stage, bool buffered) -> Result<Picture> {
    const Options3& o = stage.options;
    Picture out;
    out.under = {.width = o.width, .height = o.height, .background = f.theme.background, .title = o.title,
                 .elements = {}};
    out.over = {.width = o.width, .height = o.height, .background = {}, .title = {}, .elements = {}};
    out.light = o.light;
    out.samples = o.samples;
    for (int i = 0; i < 256; ++i) {
        out.map.push_back(plot::colormap(o.colormap, i / 255.0).value_or(Color{}));
    }
    if (!o.title.empty()) {
        plot::put_label(out.under, {.at = {o.width / 2.0, 20.0}, .text = o.title, .size = 14.0, .color = f.theme.ink,
                                    .anchor = Anchor::middle});
    }
    Cage(f, o, stage, out).draw();
    Projector projector(f, o, out, buffered);
    std::size_t n = 0;
    for (const Layer3& layer : stage.layers) {
        projector.layer(n++);
        std::visit(projector, layer);
    }
    if (projector.too_many) {
        return make_error<Picture>(MathError::not_implemented);
    }
    const double left = o.width - kPad - f.side_width - f.bar_width;
    if (f.bar_width > 0.0) {
        plot::draw_color_bar(out.over, o.colormap, f.color_lo, f.color_hi, f.bar_ticks,
                             {left + 10.0, f.area.y + 0.15 * f.area.height}, 0.7 * f.area.height, f.theme.ink);
    }
    if (f.side_width > 0.0) {
        plot::draw_legend(out.over, stage.legend, {left + f.bar_width, f.area.y, f.side_width, f.area.height},
                          f.theme.ink);
    }
    return out;
}

}  // namespace

auto make_picture(const Stage3& stage, bool buffered) -> Result<Picture> {
    return make_frame(stage).and_then([&](const Frame3& f) { return picture_in(f, stage, buffered); });
}

auto locate(const Stage3& stage, Vec3 p) -> Result<Projected> {
    return make_frame(stage).and_then([&](const Frame3& f) -> Result<Projected> {
        const Vec3 at = usable(p) ? f.place(p) : Vec3{std::nan(""), 0.0, 0.0};
        const auto in = [](double v, double half) { return std::abs(v) <= half * (1.0 + 1e-9); };
        if (!in(at.x, f.half.x) || !in(at.y, f.half.y) || !in(at.z, f.half.z)) {
            return make_error<Projected>(MathError::domain_error);
        }
        const Corner c = f.eye.corner(at);
        return Projected{c.x, c.y, c.q};
    });
}

}  // namespace nimblecas::space_plot
