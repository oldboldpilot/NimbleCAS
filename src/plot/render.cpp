// The axes and the two-dimensional layers, pie and polar plots.
// @author Olumuyiwa Oluwasanmi

module nimblecas.plot;

import std;
import nimblecas.core;
import nimblecas.graphics;

namespace nimblecas::plot {

namespace {

using graphics::Anchor;
using graphics::Circle;
using graphics::Color;
using graphics::Group;
using graphics::Line;
using graphics::Path;
using graphics::Point;
using graphics::Polygon;
using graphics::Rect;
using graphics::Scene;
using graphics::Style;
using graphics::Text;

constexpr double kSize = 11.0;   // tick and legend labels
constexpr double kPad = 8.0;

auto with_alpha(Color c, std::uint8_t a) -> Color { return {c.r, c.g, c.b, a}; }

// --- Ranges -------------------------------------------------------------------

struct Range {
    std::optional<double> lo;
    std::optional<double> hi;
    // Takes in v when it can be shown on the scale.
    auto take(double v, ScaleKind scale) -> void {
        if (!usable(v) || (scale == ScaleKind::logarithmic && !(v > 0.0))) {
            return;
        }
        lo = lo ? std::min(*lo, v) : v;
        hi = hi ? std::max(*hi, v) : v;
    }
};

// Limits that a scale can be built on: apart, and not too narrow for their size.
auto widen(double lo, double hi, ScaleKind scale) -> std::pair<double, double> {
    if (scale == ScaleKind::logarithmic) {
        lo = std::clamp(lo, 1e-290, 1e290);
        hi = std::clamp(hi, 1e-290, 1e290);
        return hi > lo * (1.0 + 1e-8) ? std::pair{lo, hi} : std::pair{lo / 2.0, lo * 2.0};
    }
    const double size = std::max(std::abs(lo), std::abs(hi));
    if (hi - lo >= std::max(size * 1e-8, 1e-290)) {
        return {lo, hi};
    }
    const double middle = 0.5 * lo + 0.5 * hi;
    const double pad = std::max(std::abs(middle) * (hi - lo <= 1e-12 * size ? 0.5 : 1e-8), 1e-290);
    const double half = std::abs(middle) < 1e-290 ? 1.0 : pad;
    return {std::max(middle - half, -1e300), std::min(middle + half, 1e300)};
}

struct Axis {
    ScaleKind scale{ScaleKind::linear};
    double lo{0.0};
    double hi{1.0};
    double from{0.0};  // pixels of lo
    double to{1.0};    // pixels of hi

    [[nodiscard]] auto unit(double v) const -> double {
        if (scale == ScaleKind::logarithmic) {
            return v > 0.0 ? (std::log10(v) - std::log10(lo)) / (std::log10(hi) - std::log10(lo))
                           : std::numeric_limits<double>::quiet_NaN();
        }
        return (v - lo) / (hi - lo);
    }
    // Far outside the plot the position is held, where only the direction of a line matters.
    [[nodiscard]] auto pixel(double v) const -> double { return from + std::clamp(unit(v), -1e4, 1e4) * (to - from); }
    [[nodiscard]] auto value(double t) const -> double {
        if (scale == ScaleKind::logarithmic) {
            return std::pow(10.0, std::lerp(std::log10(lo), std::log10(hi), t));
        }
        return std::lerp(lo, hi, t);
    }
};

struct Canvas {
    Scene scene;
    Group data;  // clipped to the plot area
    Theme colors;
    Axis x;
    Axis y;
    Rect area;

    [[nodiscard]] auto at(double u, double v) const -> std::optional<Point> {
        const Point p{x.pixel(u), y.pixel(v)};
        return std::isfinite(p.x) && std::isfinite(p.y) ? std::optional{p} : std::nullopt;
    }
    template <class Shape>
    auto draw(Shape shape) -> void {
        data.elements.push_back({std::move(shape)});
    }
    auto polyline(std::vector<Point> points, const Style& style) -> void {
        if (points.size() == 1) {
            draw(Circle{points.front(), style.width, Style::filled(style.stroke.value_or(colors.ink))});
        } else if (!points.empty()) {
            draw(Polygon{.points = std::move(points), .style = style, .closed = false});
        }
    }
    // The pieces of a sequence of data points between the gaps.
    [[nodiscard]] auto pieces(std::span<const double> xs, std::span<const double> ys) const
        -> std::vector<std::vector<Point>> {
        std::vector<std::vector<Point>> out(1);
        for (const auto& [u, v] : std::views::zip(xs, ys)) {
            const auto p = usable(u) && usable(v) ? at(u, v) : std::nullopt;
            if (p) {
                out.back().push_back(*p);
            } else if (!out.back().empty()) {
                out.emplace_back();
            }
        }
        return out;
    }
    [[nodiscard]] auto base_pixel() const -> double {
        return y.scale == ScaleKind::logarithmic ? y.from : std::clamp(y.pixel(0.0), y.to, y.from);
    }
    auto rectangle(double x0, double x1, double y_value, double base, Color c) -> void {
        const auto a = at(x0, y_value);
        const auto b = at(x1, y_value);
        if (a && b) {
            draw(Polygon{.points = {{a->x, base}, {a->x, a->y}, {b->x, b->y}, {b->x, base}},
                         .style = {.fill = c, .stroke = colors.background, .width = 0.8, .dash = {}}});
        }
    }
};

// --- Curves in the plane ------------------------------------------------------

using PlanePoint = std::function<std::optional<Point>(double)>;

// A curve t -> pixel: refined where it bends, broken where halving does not close a step.
class CurveSampler {
public:
    CurveSampler(const PlanePoint& at, double reach) : at_(at), reach_(reach) {}
    std::vector<std::vector<Point>> pieces{{}};

    auto run(double a, double b) -> void {
        constexpr int count = 200;
        std::optional<Point> before = at_(a);
        if (before) {
            pieces.back().push_back(*before);
        }
        double t = a;
        for (int i = 1; i <= count; ++i) {
            const double next = i == count ? b : std::lerp(a, b, static_cast<double>(i) / count);
            const auto p = at_(next);
            step(t, before, next, p, 0);
            t = next;
            before = p;
        }
    }

private:
    const PlanePoint& at_;
    double reach_;  // a step this long after all halving is a jump
    std::size_t samples_{0};

    static auto apart(Point a, Point b) -> double { return std::abs(a.x - b.x) + std::abs(a.y - b.y); }

    auto cut() -> void {
        if (!pieces.back().empty()) {
            pieces.emplace_back();
        }
    }
    auto step(double l, std::optional<Point> pl, double r, std::optional<Point> pr, int level) -> void {
        const double m = 0.5 * l + 0.5 * r;
        if (level < 9 && m > l && m < r && samples_ < 60'000) {
            const auto pm = at_(m);
            ++samples_;
            const bool mixed = (pl || pm || pr) && !(pl && pm && pr);
            // A long step along a straight piece is no jump yet: halving shows it.
            if (mixed || (pl && pm && pr &&
                          (apart(*pl, *pr) > reach_ || apart(*pm, {0.5 * (pl->x + pr->x), 0.5 * (pl->y + pr->y)}) > 0.3))) {
                step(l, pl, m, pm, level + 1);
                step(m, pm, r, pr, level + 1);
                return;
            }
        }
        if (!pr) {
            cut();
            return;
        }
        if (!pl || apart(*pl, *pr) > reach_) {
            cut();
        }
        pieces.back().push_back(*pr);
    }
};

// --- Kernel density, for violins ----------------------------------------------

struct Density {
    std::vector<double> at;
    std::vector<double> value;  // at most 1
};

auto kernel_density(std::span<const double> values) -> std::optional<Density> {
    std::vector<double> v;
    std::ranges::copy_if(values, std::back_inserter(v), usable);
    const auto stats = box_stats(v);
    if (!stats) {
        return std::nullopt;
    }
    const auto n = static_cast<double>(v.size());
    const auto [least, most] = std::ranges::minmax(v);
    double mean = 0.0;
    for (const double x : v) {
        mean += x / n;
    }
    double squares = 0.0;
    for (const double x : v) {
        squares += (x - mean) * (x - mean) / n;
    }
    // Silverman's rule of thumb.
    double spread = std::sqrt(squares);
    const double iqr = (stats->third_quartile - stats->first_quartile) / 1.34;
    spread = iqr > 0.0 ? std::min(spread, iqr) : spread;
    double width = 0.9 * spread * std::pow(n, -0.2);
    if (!(width > 0.0)) {
        width = std::max(0.5, std::abs(mean) * 1e-6);
    }
    Density out;
    double largest = 0.0;
    const std::size_t stride = std::max<std::size_t>(1, v.size() / 2000);
    for (int i = 0; i <= 80; ++i) {
        const double x = std::lerp(least - width, most + width, i / 80.0);
        double sum = 0.0;
        for (std::size_t k = 0; k < v.size(); k += stride) {
            const double z = (x - v[k]) / width;
            sum += std::exp(-0.5 * z * z);
        }
        out.at.push_back(x);
        out.value.push_back(sum);
        largest = std::max(largest, sum);
    }
    if (!(largest > 0.0)) {
        return std::nullopt;
    }
    for (double& d : out.value) {
        d /= largest;
    }
    return out;
}

// --- Layout --------------------------------------------------------------------

using Entry = LegendEntry;

struct ColorBar {
    double lo;
    double hi;
};

struct Plan {
    Range x;
    Range y;
    Range z;  // of heat maps and contours
    bool tight_x{false};
    bool tight_y{false};
    bool zero_in_y{false};
    std::vector<std::string> categories;
    std::vector<Entry> legend;
    std::size_t series{0};
    bool bar_layer{false};
};

auto check_series(std::size_t a, std::size_t b) -> std::optional<MathError> {
    if (a > kMaxData) {
        return MathError::not_implemented;
    }
    return a == b && a > 0 ? std::nullopt : std::optional{MathError::domain_error};
}

auto categorical(Plan& plan, std::size_t count, const std::vector<std::string>& names) -> std::optional<MathError> {
    if (count == 0 || (!names.empty() && names.size() != count)) {
        return MathError::domain_error;
    }
    if (count > 2000) {
        return MathError::not_implemented;
    }
    for (std::size_t i = 0; i < count; ++i) {
        if (i >= plan.categories.size()) {
            plan.categories.push_back(names.empty() ? std::format("{}", i + 1) : names[i]);
        }
    }
    plan.x.take(0.5, ScaleKind::linear);
    plan.x.take(static_cast<double>(plan.categories.size()) + 0.5, ScaleKind::linear);
    plan.tight_x = true;
    return std::nullopt;
}

auto grid_problem(const Grid& g) -> std::optional<MathError> {
    if (g.columns > kMaxGrid || g.rows > kMaxGrid) {
        return MathError::not_implemented;
    }
    const bool good = g.columns >= 2 && g.rows >= 2 && g.values.size() == g.columns * g.rows && usable(g.x0) &&
                      usable(g.x1) && usable(g.y0) && usable(g.y1) && g.x0 < g.x1 && g.y0 < g.y1;
    return good ? std::nullopt : std::optional{MathError::domain_error};
}

auto box_problem(double x0, double x1, double y0, double y1) -> std::optional<MathError> {
    const bool good = usable(x0) && usable(x1) && usable(y0) && usable(y1) && x0 < x1 && y0 < y1;
    return good ? std::nullopt : std::optional{MathError::domain_error};
}

template <class... Fs>
struct Cases : Fs... {
    using Fs::operator()...;
};

// What the layers need of the axes. Positive values only count on a logarithmic axis.
class Planner {
public:
    explicit Planner(const Options& options) : options_(options) {}
    Plan plan;

    auto entry(const std::string& label) -> void {
        if (!label.empty()) {
            plan.legend.push_back({label, series_color(plan.series)});
        }
        ++plan.series;
    }
    auto x(double v) -> void { plan.x.take(v, options_.x_scale); }
    auto y(double v) -> void { plan.y.take(v, options_.y_scale); }
    auto box(double x0, double x1, double y0, double y1) -> void {
        x(x0);
        x(x1);
        y(y0);
        y(y1);
        plan.tight_x = plan.tight_y = true;
    }
    [[nodiscard]] auto logarithmic() const -> bool {
        return options_.x_scale == ScaleKind::logarithmic || options_.y_scale == ScaleKind::logarithmic;
    }

    auto operator()(const XyLayer& l) -> std::optional<MathError> {
        if (const auto bad = check_series(l.xs.size(), l.ys.size())) {
            return bad;
        }
        for (const auto& [u, v] : std::views::zip(l.xs, l.ys)) {
            if ((options_.x_scale == ScaleKind::logarithmic && u <= 0.0) ||
                (options_.y_scale == ScaleKind::logarithmic && v <= 0.0)) {
                return MathError::domain_error;
            }
            if (usable(u) && usable(v)) {
                x(u);
                y(v);
            }
        }
        plan.zero_in_y = plan.zero_in_y || l.mark == Mark::area || l.mark == Mark::stem;
        entry(l.label);
        return std::nullopt;
    }
    auto operator()(const BarLayer& l) -> std::optional<MathError> {
        if (plan.bar_layer || logarithmic()) {
            return MathError::domain_error;
        }
        plan.bar_layer = true;
        for (const double v : l.values) {
            y(v);
        }
        plan.zero_in_y = true;
        entry(l.label);
        return categorical(plan, l.values.size(), l.names);
    }
    auto operator()(const HistogramLayer& l) -> std::optional<MathError> {
        const auto bins = histogram_bins(l.values, l.rule, l.bins);
        if (!bins) {
            return bins.error();
        }
        if (logarithmic()) {
            return MathError::domain_error;
        }
        x(bins->edges.front());
        x(bins->edges.back());
        plan.tight_x = true;
        for (const std::size_t c : bins->counts) {
            y(static_cast<double>(c));
        }
        plan.zero_in_y = true;
        entry(l.label);
        return std::nullopt;
    }
    auto operator()(const SpreadLayer& l) -> std::optional<MathError> {
        if (logarithmic()) {
            return MathError::domain_error;
        }
        for (const auto& group : l.groups) {
            if (l.violin) {
                const auto d = kernel_density(group);
                if (!d) {
                    return MathError::domain_error;
                }
                y(d->at.front());
                y(d->at.back());
            } else {
                const auto stats = box_stats(group);
                if (!stats) {
                    return stats.error();
                }
                y(stats->low);
                y(stats->high);
                for (const double v : stats->outliers) {
                    y(v);
                }
            }
        }
        return categorical(plan, l.groups.size(), l.names);
    }
    auto operator()(const ErrorLayer& l) -> std::optional<MathError> {
        if (const auto bad = check_series(l.xs.size(), l.ys.size())) {
            return bad;
        }
        if (l.errors.size() != l.ys.size() || std::ranges::any_of(l.errors, [](double e) { return e < 0.0; })) {
            return MathError::domain_error;
        }
        for (const auto& [u, v, e] : std::views::zip(l.xs, l.ys, l.errors)) {
            if ((options_.x_scale == ScaleKind::logarithmic && u <= 0.0) ||
                (options_.y_scale == ScaleKind::logarithmic && v <= 0.0)) {
                return MathError::domain_error;
            }
            x(u);
            y(v);
            y(v - e);
            y(v + e);
        }
        entry(l.label);
        return std::nullopt;
    }
    auto operator()(const FunctionLayer& l) -> std::optional<MathError> {
        if (!usable(l.a) || !usable(l.b) || !(l.a < l.b) ||
            (options_.x_scale == ScaleKind::logarithmic && l.a <= 0.0)) {
            return MathError::domain_error;
        }
        x(l.a);
        x(l.b);
        plan.tight_x = true;
        // The range that shows the function without the arms of its poles.
        std::vector<double> values;
        const Axis across{options_.x_scale, l.a, l.b, 0.0, 1.0};
        for (int i = 0; i <= 1000; ++i) {
            const double v = l.f(across.value(i / 1000.0));
            if (usable(v) && (options_.y_scale != ScaleKind::logarithmic || v > 0.0)) {
                values.push_back(v);
            }
        }
        if (!values.empty()) {
            std::ranges::sort(values);
            const std::size_t cut = values.size() / 20;
            double lo = values.front();
            double hi = values.back();
            const double low = values[cut];
            const double high = *std::next(values.rbegin(), static_cast<std::ptrdiff_t>(cut));
            const double spread = high - low;
            if (spread > 0.0 && hi - lo > 8.0 * spread) {
                lo = std::max(lo, low - spread);
                hi = std::min(hi, high + spread);
            }
            y(lo);
            y(hi);
        }
        entry(l.label);
        return std::nullopt;
    }
    auto operator()(const CurveLayer& l) -> std::optional<MathError> {
        if (!usable(l.t0) || !usable(l.t1) || !(l.t0 < l.t1)) {
            return MathError::domain_error;
        }
        for (int i = 0; i <= 1000; ++i) {
            const double t = std::lerp(l.t0, l.t1, i / 1000.0);
            const double u = l.x(t);
            const double v = l.y(t);
            if (usable(u) && usable(v)) {
                x(u);
                y(v);
            }
        }
        entry(l.label);
        return std::nullopt;
    }
    auto operator()(const ImplicitLayer& l) -> std::optional<MathError> {
        if (const auto bad = grid_problem(l.grid)) {
            return bad;
        }
        box(l.grid.x0, l.grid.x1, l.grid.y0, l.grid.y1);
        entry(l.label);
        return std::nullopt;
    }
    auto operator()(const RegionLayer& l) -> std::optional<MathError> {
        box(l.x0, l.x1, l.y0, l.y1);
        return box_problem(l.x0, l.x1, l.y0, l.y1);
    }
    auto operator()(const HeatLayer& l) -> std::optional<MathError> { return surface(l.grid); }
    auto operator()(const ContourLayer& l) -> std::optional<MathError> {
        if (l.levels.size() > 100 || (l.filled && (l.grid.columns > 201 || l.grid.rows > 201))) {
            return MathError::not_implemented;
        }
        if (!std::ranges::all_of(l.levels, usable) || !std::ranges::is_sorted(l.levels)) {
            return MathError::domain_error;
        }
        return surface(l.grid);
    }
    auto operator()(const FieldLayer& l) -> std::optional<MathError> {
        if (const auto bad = box_problem(l.x0, l.x1, l.y0, l.y1)) {
            return bad;
        }
        if (!l.u || !l.v) {
            return MathError::domain_error;
        }
        box(l.x0, l.x1, l.y0, l.y1);
        for (int j = 0; l.color_by && j <= 30; ++j) {
            for (int i = 0; i <= 40; ++i) {
                plan.z.take(l.color_by(std::lerp(l.x0, l.x1, i / 40.0), std::lerp(l.y0, l.y1, j / 30.0)), ScaleKind::linear);
            }
        }
        return std::nullopt;
    }
    auto operator()(const ShapeLayer& l) -> std::optional<MathError> {
        if (l.shapes.size() > kMaxData) {
            return MathError::not_implemented;
        }
        bool good = true;
        const auto take = [&](double u, double v) {
            good = good && usable(u) && usable(v) && (options_.x_scale != ScaleKind::logarithmic || u > 0.0) &&
                   (options_.y_scale != ScaleKind::logarithmic || v > 0.0);
            x(u);
            y(v);
        };
        for (const DataShape& shape : l.shapes) {
            std::visit(Cases{[&](const DataPolygon& p) {
                                 good = good && !p.at.empty();
                                 std::ranges::for_each(p.at, [&](Point c) { take(c.x, c.y); });
                             },
                             [&](const DataDisc& d) {
                                 good = good && d.radius >= 0.0 && d.radius <= 1e4;
                                 take(d.at.x, d.at.y);
                             },
                             [&](const DataCross& c) {
                                 good = good && c.radius >= 0.0 && c.radius <= 1e4;
                                 take(c.at.x, c.at.y);
                             },
                             [&](const DataText& w) { take(w.at.x, w.at.y); },
                             [&](const DataImage& p) {
                                 good = good && p.x0 < p.x1 && p.y0 < p.y1 && !logarithmic() && p.columns > 0 && p.rows > 0 &&
                                        p.columns <= graphics::kMaxImagePixels / p.rows && p.pixels.size() == p.columns * p.rows;
                                 take(p.x0, p.y0);
                                 take(p.x1, p.y1);
                             }},
                       shape);
        }
        if (l.values) {
            good = good && std::ranges::all_of(*l.values, usable);
            std::ranges::for_each(*l.values, [&](double z) { plan.z.take(z, ScaleKind::linear); });
        }
        plan.tight_x = plan.tight_x || l.tight;
        plan.tight_y = plan.tight_y || l.tight;
        plan.legend.insert(plan.legend.end(), l.legend.begin(), l.legend.end());
        return good ? std::nullopt : std::optional{MathError::domain_error};
    }
    auto operator()(const DomainLayer& l) -> std::optional<MathError> {
        box(l.x0, l.x1, l.y0, l.y1);
        return box_problem(l.x0, l.x1, l.y0, l.y1);
    }
    auto operator()(const Note& l) -> std::optional<MathError> {
        return usable(l.x) && usable(l.y) ? std::nullopt : std::optional{MathError::domain_error};
    }

private:
    const Options& options_;

    auto surface(const Grid& g) -> std::optional<MathError> {
        if (const auto bad = grid_problem(g)) {
            return bad;
        }
        box(g.x0, g.x1, g.y0, g.y1);
        for (const double v : g.values) {
            plan.z.take(v, ScaleKind::linear);
        }
        return std::nullopt;
    }
};

// --- Drawing the layers --------------------------------------------------------

auto level_values(const ContourLayer& l, double lo, double hi) -> std::vector<double> {
    if (!l.levels.empty()) {
        return l.levels;
    }
    std::vector<double> out;
    if (const auto ticks = linear_ticks(lo, hi, 10)) {
        for (const Tick& t : *ticks) {
            out.push_back(t.value);
        }
    }
    return out;
}

struct Corner {
    Point at;  // in data units
    double z;
};

// The part of a polygon on which z, linear along its sides, is at least (or at most) the level.
auto cut_level(const std::vector<Corner>& in, double level, double sign) -> std::vector<Corner> {
    std::vector<Corner> out;
    if (in.empty()) {
        return out;
    }
    Corner before = in.back();
    for (const Corner& c : in) {
        const bool inside = sign * (c.z - level) >= 0.0;
        if (inside != (sign * (before.z - level) >= 0.0)) {
            const double t = std::clamp((level - before.z) / (c.z - before.z), 0.0, 1.0);
            out.push_back({{std::lerp(before.at.x, c.at.x, t), std::lerp(before.at.y, c.at.y, t)}, level});
        }
        if (inside) {
            out.push_back(c);
        }
        before = c;
    }
    return out;
}

class Painter {
public:
    Painter(Canvas& canvas, const Options& options, ColorBar bar)
        : canvas_(canvas), options_(options), bar_(bar) {}

    bool unresolved{false};  // a curve fell into more than kMaxPieces pieces

    auto next_color() -> Color { return series_color(series_++); }

    [[nodiscard]] auto map_color(double z) const -> Color {
        const double t = (z - bar_.lo) / (bar_.hi - bar_.lo);
        return colormap(options_.colormap, std::isnan(t) ? 0.0 : t).value_or(Color{});
    }

    auto operator()(const XyLayer& l) -> void {
        const Color color = next_color();
        const Style stroke = Style::stroked(color, 1.8);
        const double base = canvas_.base_pixel();
        for (auto& piece : canvas_.pieces(l.xs, l.ys)) {
            switch (l.mark) {
                case Mark::line: canvas_.polyline(std::move(piece), stroke); break;
                case Mark::scatter:
                    for (const Point& p : piece) {
                        canvas_.draw(Circle{p, 3.0, Style::filled(with_alpha(color, 210))});
                    }
                    break;
                case Mark::area:
                    if (!piece.empty()) {
                        std::vector<Point> outline{{piece.front().x, base}};
                        outline.insert(outline.end(), piece.begin(), piece.end());
                        outline.push_back({piece.back().x, base});
                        canvas_.draw(Polygon{.points = std::move(outline),
                                             .style = Style::filled(with_alpha(color, 90))});
                        canvas_.polyline(std::move(piece), stroke);
                    }
                    break;
                case Mark::stem:
                    for (const Point& p : piece) {
                        canvas_.draw(Line{{p.x, base}, p, Style::stroked(color, 1.2)});
                        canvas_.draw(Circle{p, 3.0, Style::filled(color)});
                    }
                    break;
                case Mark::step: {
                    std::vector<Point> stairs;
                    for (const Point& p : piece) {
                        if (!stairs.empty()) {
                            stairs.push_back({p.x, stairs.back().y});
                        }
                        stairs.push_back(p);
                    }
                    canvas_.polyline(std::move(stairs), stroke);
                    break;
                }
            }
        }
    }
    auto operator()(const BarLayer& l) -> void {
        const Color color = next_color();
        double k = 1.0;
        for (const double v : l.values) {
            if (usable(v)) {
                canvas_.rectangle(k - 0.4, k + 0.4, v, canvas_.base_pixel(), color);
            }
            k += 1.0;
        }
    }
    auto operator()(const HistogramLayer& l) -> void {
        const Color color = next_color();
        const auto bins = histogram_bins(l.values, l.rule, l.bins);
        if (!bins) {
            return;
        }
        for (const auto& [edges, count] : std::views::zip(bins->edges | std::views::adjacent<2>, bins->counts)) {
            const auto& [left, right] = edges;
            canvas_.rectangle(left, right, static_cast<double>(count), canvas_.base_pixel(), color);
        }
    }
    auto operator()(const SpreadLayer& l) -> void {
        double k = 1.0;
        for (const auto& group : l.groups) {
            const Color color = series_color(static_cast<std::size_t>(k) - 1);
            const Style outline{.fill = with_alpha(color, 90), .stroke = color, .width = 1.4, .dash = {}};
            if (l.violin) {
                if (const auto d = kernel_density(group)) {
                    std::vector<Point> right;
                    std::vector<Point> left;
                    for (const auto& [v, w] : std::views::zip(d->at, d->value)) {
                        const auto a = canvas_.at(k + 0.4 * w, v);
                        const auto b = canvas_.at(k - 0.4 * w, v);
                        if (a && b) {
                            right.push_back(*a);
                            left.push_back(*b);
                        }
                    }
                    right.insert(right.end(), left.rbegin(), left.rend());
                    canvas_.draw(Polygon{.points = std::move(right), .style = outline});
                }
            } else if (const auto s = box_stats(group)) {
                const auto corner = [&](double dx, double v) {
                    return canvas_.at(k + dx, v).value_or(Point{});
                };
                canvas_.draw(Line{corner(0, s->low), corner(0, s->first_quartile), Style::stroked(color, 1.4)});
                canvas_.draw(Line{corner(0, s->third_quartile), corner(0, s->high), Style::stroked(color, 1.4)});
                canvas_.draw(Line{corner(-0.15, s->low), corner(0.15, s->low), Style::stroked(color, 1.4)});
                canvas_.draw(Line{corner(-0.15, s->high), corner(0.15, s->high), Style::stroked(color, 1.4)});
                canvas_.draw(Polygon{.points = {corner(-0.3, s->first_quartile), corner(0.3, s->first_quartile),
                                                corner(0.3, s->third_quartile), corner(-0.3, s->third_quartile)},
                                     .style = outline});
                canvas_.draw(Line{corner(-0.3, s->median), corner(0.3, s->median), Style::stroked(color, 2.4)});
                for (const double v : s->outliers) {
                    canvas_.draw(Circle{corner(0, v), 2.5, Style::stroked(color, 1.0)});
                }
            }
            k += 1.0;
        }
    }
    auto operator()(const ErrorLayer& l) -> void {
        const Color color = next_color();
        for (const auto& [u, v, e] : std::views::zip(l.xs, l.ys, l.errors)) {
            const auto p = usable(u) && usable(v) ? canvas_.at(u, v) : std::nullopt;
            if (!p) {
                continue;
            }
            if (usable(e)) {
                const bool low_ok = canvas_.y.scale != ScaleKind::logarithmic || v - e > 0.0;
                const double low = low_ok ? canvas_.y.pixel(v - e) : canvas_.y.from;
                const double high = canvas_.y.pixel(v + e);
                canvas_.draw(Line{{p->x, low}, {p->x, high}, Style::stroked(color, 1.2)});
                for (const double end : {low, high}) {
                    canvas_.draw(Line{{p->x - 4, end}, {p->x + 4, end}, Style::stroked(color, 1.2)});
                }
            }
            canvas_.draw(Circle{*p, 3.0, Style::filled(color)});
        }
    }
    auto operator()(const FunctionLayer& l) -> void {
        const Color color = next_color();
        // Sampled in the coordinates of the page, so that "bends" means what is seen.
        const Axis across{canvas_.x.scale, l.a, l.b, 0.0, 1.0};
        const Function seen = [&](double t) {
            const double v = l.f(across.value(t));
            return usable(v) ? std::clamp(canvas_.y.unit(v), -1e4, 1e4) : std::numeric_limits<double>::quiet_NaN();
        };
        SampleOptions sampling{.exclusions = {}};
        for (const double x : l.exclusions) {
            sampling.exclusions.push_back(across.unit(x));
        }
        if (const auto pieces = sample_function(seen, 0.0, 1.0, sampling)) {
            if (pieces->size() > kMaxPieces) {
                unresolved = true;
                return;
            }
            for (const Points& piece : *pieces) {
                std::vector<Point> out;
                for (const Point& p : piece) {
                    out.push_back({canvas_.x.pixel(across.value(p.x)),
                                   canvas_.y.from + p.y * (canvas_.y.to - canvas_.y.from)});
                }
                canvas_.polyline(std::move(out), Style::stroked(color, 1.8));
            }
        }
    }
    auto operator()(const CurveLayer& l) -> void {
        const Color color = next_color();
        const PlanePoint at = [&](double t) -> std::optional<Point> {
            const double u = l.x(t);
            const double v = l.y(t);
            return usable(u) && usable(v) ? canvas_.at(u, v) : std::nullopt;
        };
        CurveSampler sampler(at, 0.05 * (canvas_.area.width + canvas_.area.height));
        sampler.run(l.t0, l.t1);
        if (sampler.pieces.size() > kMaxPieces) {
            unresolved = true;
            return;
        }
        for (auto& piece : sampler.pieces) {
            canvas_.polyline(std::move(piece), Style::stroked(color, 1.8));
        }
    }
    auto operator()(const ImplicitLayer& l) -> void {
        const Color color = next_color();
        const auto lines = contour_lines(l.grid, 0.0);
        if (!lines) {
            return;
        }
        const double dx = (l.grid.x1 - l.grid.x0) / static_cast<double>(l.grid.columns - 1);
        const double dy = (l.grid.y1 - l.grid.y0) / static_cast<double>(l.grid.rows - 1);
        const auto index = [](double t, std::size_t count) {
            return static_cast<std::size_t>(std::clamp(std::floor(t), 0.0, static_cast<double>(count - 2)));
        };
        for (const Segment& s : *lines) {
            const std::size_t i = index((0.5 * (s[0].x + s[1].x) - l.grid.x0) / dx, l.grid.columns);
            const std::size_t j = index((0.5 * (s[0].y + s[1].y) - l.grid.y0) / dy, l.grid.rows);
            const double most = std::max({std::abs(l.grid.at(i, j)), std::abs(l.grid.at(i + 1, j)),
                                          std::abs(l.grid.at(i, j + 1)), std::abs(l.grid.at(i + 1, j + 1))});
            const bool pole = l.f && !std::ranges::all_of(s, [&](Point p) { return std::abs(l.f(p.x, p.y)) <= most; });
            const auto a = canvas_.at(s[0].x, s[0].y);
            const auto b = canvas_.at(s[1].x, s[1].y);
            if (!pole && a && b) {
                canvas_.draw(Line{*a, *b, Style::stroked(color, 1.8)});
            }
        }
    }
    // An image over [x0, x1] x [y0, y1] with a colour for the value at each cell centre.
    template <class ColorAt>
    auto picture(double x0, double x1, double y0, double y1, std::size_t columns, std::size_t rows, ColorAt color_at)
        -> void {
        const auto a = canvas_.at(x0, y1);
        const auto b = canvas_.at(x1, y0);
        if (!a || !b || !(b->x > a->x) || !(b->y > a->y)) {
            return;
        }
        graphics::Image image{{a->x, a->y, b->x - a->x, b->y - a->y}, columns, rows, {}};
        for (std::size_t j = 0; j < rows; ++j) {
            const double v = std::lerp(y1, y0, (static_cast<double>(j) + 0.5) / static_cast<double>(rows));
            for (std::size_t i = 0; i < columns; ++i) {
                const double u = std::lerp(x0, x1, (static_cast<double>(i) + 0.5) / static_cast<double>(columns));
                image.pixels.push_back(color_at(u, v, i, rows - 1 - j));
            }
        }
        canvas_.draw(std::move(image));
    }
    auto operator()(const RegionLayer& l) -> void {
        const Color color = with_alpha(series_color(5), 110);
        const auto columns = static_cast<std::size_t>(std::clamp(canvas_.area.width, 2.0, 400.0));
        const auto rows = static_cast<std::size_t>(std::clamp(canvas_.area.height, 2.0, 300.0));
        picture(l.x0, l.x1, l.y0, l.y1, columns, rows,
                [&](double u, double v, std::size_t, std::size_t) { return l.inside(u, v) ? color : Color{0, 0, 0, 0}; });
    }
    auto operator()(const HeatLayer& l) -> void {
        picture(l.grid.x0, l.grid.x1, l.grid.y0, l.grid.y1, l.grid.columns, l.grid.rows,
                [&](double, double, std::size_t i, std::size_t j) {
                    const double z = l.grid.at(i, j);
                    return usable(z) ? map_color(z) : Color{0, 0, 0, 0};
                });
    }
    auto operator()(const ContourLayer& l) -> void {
        const std::vector<double> levels = level_values(l, bar_.lo, bar_.hi);
        if (!l.filled) {
            for (const double level : levels) {
                if (const auto lines = contour_lines(l.grid, level)) {
                    Path path;
                    path.style = Style::stroked(map_color(level), 1.5);
                    for (const Segment& s : *lines) {
                        const auto a = canvas_.at(s[0].x, s[0].y);
                        const auto b = canvas_.at(s[1].x, s[1].y);
                        if (a && b) {
                            path.move_to(*a).line_to(*b);
                        }
                    }
                    canvas_.draw(std::move(path));
                }
            }
            return;
        }
        std::vector<double> edges{bar_.lo};
        const double slack = 1e-12 * (bar_.hi - bar_.lo);  // a level at an end of the range, up to rounding, is no edge of its own
        std::ranges::copy_if(levels, std::back_inserter(edges), [&](double v) { return v > bar_.lo + slack && v < bar_.hi - slack; });
        edges.push_back(bar_.hi);
        const Grid grid = settled(l.grid, edges);
        for (const auto& [low, high] : edges | std::views::adjacent<2>) {
            band(grid, low, high);
        }
    }
    auto band(const Grid& g, double low, double high) -> void {
        Path path;
        const Color color = map_color(0.5 * low + 0.5 * high);
        path.style = {.fill = color, .stroke = color, .width = 0.6, .dash = {}};
        const auto add = [&](const std::vector<Corner>& polygon) {
            const auto part = cut_level(cut_level(polygon, low, 1.0), high, -1.0);
            if (part.size() < 3) {
                return;
            }
            bool first = true;
            for (const Corner& c : part) {
                const auto p = canvas_.at(c.at.x, c.at.y);
                if (!p) {
                    return;
                }
                if (std::exchange(first, false)) {
                    path.move_to(*p);
                } else {
                    path.line_to(*p);
                }
            }
            path.close();
        };
        for (std::size_t j = 0; j + 1 < g.rows; ++j) {
            for (std::size_t i = 0; i + 1 < g.columns; ++i) {
                const std::array<Corner, 4> c{{{{g.x(i), g.y(j)}, g.at(i, j)},
                                               {{g.x(i + 1), g.y(j)}, g.at(i + 1, j)},
                                               {{g.x(i + 1), g.y(j + 1)}, g.at(i + 1, j + 1)},
                                               {{g.x(i), g.y(j + 1)}, g.at(i, j + 1)}}};
                if (!std::ranges::all_of(c, [](const Corner& k) { return usable(k.z); })) {
                    continue;
                }
                const auto [least, most] = std::ranges::minmax(c, {}, &Corner::z);
                if (most.z < low || least.z > high) {
                    continue;
                }
                if (least.z >= low && most.z <= high) {
                    add({c.begin(), c.end()});
                    continue;
                }
                Corner centre{{0.5 * c[0].at.x + 0.5 * c[2].at.x, 0.5 * c[0].at.y + 0.5 * c[2].at.y},
                              0.25 * c[0].z + 0.25 * c[1].z + 0.25 * c[2].z + 0.25 * c[3].z};
                for (const double level : {low, high}) {
                    // On the level up to rounding, as settled() has it for the corners.
                    if (std::abs(centre.z - level) <= 1e-12 * (most.z - least.z) + 1e-15 * std::abs(level)) {
                        centre.z = level;
                    }
                }
                for (std::size_t k = 0; k < 4; ++k) {
                    const std::size_t n = (k + 1) % 4;
                    add({c.at(k), c.at(n), centre});
                }
            }
        }
        canvas_.draw(std::move(path));
    }
    auto operator()(const FieldLayer& l) -> void {
        const Color color = l.color.value_or(series_color(0));
        if (l.stream) {
            streams(l, color);
        } else {
            arrows(l, color);
        }
    }
    auto operator()(const ShapeLayer& l) -> void {
        for (const DataShape& shape : l.shapes) {
            std::visit(Cases{[&](const DataPolygon& p) {
                                 std::vector<Point> points;
                                 for (const Point& c : p.at) {
                                     points.push_back(canvas_.at(c.x, c.y).value_or(Point{}));
                                 }
                                 canvas_.draw(Polygon{.points = std::move(points), .style = p.style, .closed = p.closed});
                             },
                             [&](const DataDisc& d) {
                                 canvas_.draw(Circle{canvas_.at(d.at.x, d.at.y).value_or(Point{}), d.radius, d.style});
                             },
                             [&](const DataCross& c) {
                                 const Point p = canvas_.at(c.at.x, c.at.y).value_or(Point{});
                                 const double r = c.radius * 0.7071067811865476;
                                 Path strokes;
                                 strokes.style = c.style;
                                 strokes.move_to({p.x - r, p.y - r}).line_to({p.x + r, p.y + r}).move_to({p.x - r, p.y + r}).line_to({p.x + r, p.y - r});
                                 canvas_.draw(std::move(strokes));
                             },
                             [](const DataText&) {},  // above the frame, by render()
                             [&](const DataImage& p) {
                                 const Point a = canvas_.at(p.x0, p.y1).value_or(Point{});
                                 const Point b = canvas_.at(p.x1, p.y0).value_or(Point{});
                                 if (b.x > a.x && b.y > a.y) {
                                     canvas_.draw(graphics::Image{{a.x, a.y, b.x - a.x, b.y - a.y}, p.columns, p.rows, p.pixels});
                                 }
                             }},
                       shape);
        }
    }
    auto operator()(const DomainLayer& l) -> void {
        const auto columns = static_cast<std::size_t>(std::clamp(canvas_.area.width, 2.0, 360.0));
        const auto rows = static_cast<std::size_t>(std::clamp(canvas_.area.height, 2.0, 360.0));
        picture(l.x0, l.x1, l.y0, l.y1, columns, rows,
                [&](double u, double v, std::size_t, std::size_t) { return domain_color(l.f({u, v})); });
    }
    auto operator()(const Note& l) -> void {
        if (const auto p = canvas_.at(l.x, l.y)) {
            canvas_.draw(Circle{*p, 2.5, Style::filled(canvas_.colors.ink)});
        }
    }

private:
    Canvas& canvas_;
    const Options& options_;
    ColorBar bar_;
    std::size_t series_{0};

    [[nodiscard]] auto data_at(Point p) const -> Point {
        return {canvas_.x.value((p.x - canvas_.x.from) / (canvas_.x.to - canvas_.x.from)),
                canvas_.y.value((p.y - canvas_.y.from) / (canvas_.y.to - canvas_.y.from))};
    }
    [[nodiscard]] auto field_color(const FieldLayer& l, Point p, Color plain) const -> Color {
        const Point q = data_at(p);
        return l.color_by ? map_color(l.color_by(q.x, q.y)) : plain;
    }
    // The direction of the field at a point of the plot area, in pixels, of length 1.
    [[nodiscard]] auto heading(const FieldLayer& l, Point p) const -> std::optional<Point> {
        const Point q = data_at(p);
        const double a = l.u(q.x, q.y);
        const double b = l.v(q.x, q.y);
        const double dx = a / (canvas_.x.hi - canvas_.x.lo) * canvas_.area.width;
        const double dy = -b / (canvas_.y.hi - canvas_.y.lo) * canvas_.area.height;
        const double length = std::hypot(dx, dy);
        if (!usable(dx) || !usable(dy) || !(length > 0.0) || !usable(length)) {
            return std::nullopt;
        }
        return Point{dx / length, dy / length};
    }
    auto head(Point tip, Point d, double size, Color color) -> void {
        canvas_.draw(Polygon{.points = {tip,
                                        {tip.x - d.x * size - d.y * size * 0.5, tip.y - d.y * size + d.x * size * 0.5},
                                        {tip.x - d.x * size + d.y * size * 0.5, tip.y - d.y * size - d.x * size * 0.5}},
                             .style = Style::filled(color)});
    }
    auto arrows(const FieldLayer& l, Color color) -> void {
        constexpr int across = 20;
        constexpr int up = 15;
        struct Arrow {
            Point at;
            Point d;
            double size;
        };
        std::vector<Arrow> all;
        double largest = 0.0;
        for (int j = 0; j < up; ++j) {
            for (int i = 0; i < across; ++i) {
                const Point p{canvas_.area.x + canvas_.area.width * (i + 0.5) / across,
                              canvas_.area.y + canvas_.area.height * (j + 0.5) / up};
                const auto d = heading(l, p);
                if (!d) {
                    continue;
                }
                const Point q = data_at(p);
                const double size = std::hypot(l.u(q.x, q.y), l.v(q.x, q.y));
                if (usable(size)) {
                    largest = std::max(largest, size);
                    all.push_back({p, *d, size});
                }
            }
        }
        const double cell = std::min(canvas_.area.width / across, canvas_.area.height / up);
        for (const Arrow& a : all) {
            const double length = cell * (0.35 + 0.6 * std::sqrt(a.size / largest));
            const Point tail{a.at.x - a.d.x * length / 2, a.at.y - a.d.y * length / 2};
            const Point tip{a.at.x + a.d.x * length / 2, a.at.y + a.d.y * length / 2};
            const Color here = field_color(l, a.at, color);
            canvas_.draw(Line{tail, tip, Style::stroked(here, 1.2)});
            head(tip, a.d, std::min(5.0, length * 0.45), here);
        }
    }
    // Lines of the direction field from a grid of seeds, kept apart by an occupancy grid.
    auto streams(const FieldLayer& l, Color color) -> void {
        constexpr int cells = 24;
        std::vector<int> owner(static_cast<std::size_t>(cells * cells), 0);
        const Rect& area = canvas_.area;
        const auto cell_of = [&](Point p) -> std::optional<std::size_t> {
            const double i = std::floor((p.x - area.x) / area.width * cells);
            const double j = std::floor((p.y - area.y) / area.height * cells);
            if (!(i >= 0 && i < cells && j >= 0 && j < cells)) {
                return std::nullopt;
            }
            return static_cast<std::size_t>(j * cells + i);
        };
        constexpr double step = 3.0;
        int line = 0;
        for (int seed = 0; seed < cells * cells; seed += 1) {
            const int i = (seed * 7) % cells;
            const int j = seed / cells;
            const Point start{area.x + area.width * (i + 0.5) / cells, area.y + area.height * (j + 0.5) / cells};
            const auto first = cell_of(start);
            if (i % 2 != 0 || j % 2 != 0 || !first || owner[*first] != 0) {
                continue;
            }
            ++line;
            std::array<std::vector<Point>, 2> halves;
            for (const int side : {0, 1}) {
                const double h = side == 0 ? step : -step;
                Point p = start;
                for (int n = 0; n < 400; ++n) {
                    // Midpoint step.
                    const auto a = heading(l, p);
                    const auto b = a ? heading(l, {p.x + a->x * h / 2, p.y + a->y * h / 2}) : std::nullopt;
                    if (!b) {
                        break;
                    }
                    p = {p.x + b->x * h, p.y + b->y * h};
                    const auto here = cell_of(p);
                    if (!here || (owner[*here] != 0 && owner[*here] != line) ||
                        (n > 8 && std::hypot(p.x - start.x, p.y - start.y) < step)) {
                        break;
                    }
                    owner[*here] = line;
                    halves.at(static_cast<std::size_t>(side)).push_back(p);
                }
            }
            owner[*first] = line;
            std::vector<Point> path(halves[1].rbegin(), halves[1].rend());
            path.push_back(start);
            path.insert(path.end(), halves[0].begin(), halves[0].end());
            if (path.size() < 6) {
                continue;
            }
            const std::size_t middle = path.size() / 2;
            const Point tip = path[middle];
            const auto d = heading(l, tip);
            const Color at_tip = field_color(l, tip, color);
            if (l.color_by) {
                // Each piece of four steps in the colour of its first point.
                for (std::size_t k = 0; k + 1 < path.size(); k += 4) {
                    const auto piece = std::span{path}.subspan(k, std::min<std::size_t>(5, path.size() - k));
                    canvas_.polyline({piece.begin(), piece.end()},
                                     Style::stroked(field_color(l, piece.front(), color), 1.5));
                }
            } else {
                canvas_.polyline(std::move(path), Style::stroked(color, 1.2));
            }
            if (d) {
                head(tip, *d, 6.0, at_tip);
            }
        }
    }
};

// --- Ticks and frames ----------------------------------------------------------

auto ticks_of(const Axis& axis, std::size_t target) -> std::vector<Tick> {
    const auto made = axis.scale == ScaleKind::logarithmic ? log_ticks(axis.lo, axis.hi, target)
                      : axis.scale == ScaleKind::date      ? date_ticks(axis.lo, axis.hi, target)
                                                           : linear_ticks(axis.lo, axis.hi, target);
    return made.value_or(std::vector<Tick>{});
}

// Ticks for an axis whose limits stay as they are: enough of them must fall inside.
auto ticks_inside(const Axis& axis, std::size_t target) -> std::vector<Tick> {
    std::vector<Tick> out;
    for (std::size_t wanted = target; wanted <= target + 6 && out.size() < 3; wanted += 2) {
        out = ticks_of(axis, wanted);
        std::erase_if(out, [&](const Tick& t) {
            const double u = axis.unit(t.value);
            return !(u >= -1e-6 && u <= 1.0 + 1e-6);
        });
    }
    return out;
}

auto widest(const std::vector<Tick>& ticks) -> double {
    double out = 0.0;
    for (const Tick& t : ticks) {
        out = std::max(out, graphics::text_width(t.label, kSize));
    }
    return out;
}

auto label(Scene& scene, double x, double y, std::string text, double size, Color color, Anchor anchor,
           double angle = 0.0) -> void {
    put_label(scene, Text{.at = {x, y}, .text = std::move(text), .size = size, .color = color, .anchor = anchor,
                          .angle = angle});
}

auto check_page(const Options& o) -> bool {
    return o.width >= 80.0 && o.width <= 4096.0 && o.height >= 60.0 && o.height <= 4096.0;
}

// Ticks of the caller: at usable places, not too many.
auto check_ticks(const std::vector<Tick>& ticks) -> bool {
    return ticks.size() <= 2000 && std::ranges::all_of(ticks, [](const Tick& t) { return usable(t.value); });
}

auto new_page(const Options& o) -> Scene {
    Scene out{.width = o.width, .height = o.height, .background = theme(o.dark).background, .title = o.title,
              .elements = {}};
    if (!o.title.empty()) {
        label(out, o.width / 2.0, 20.0, o.title, 14.0, theme(o.dark).ink, Anchor::middle);
    }
    return out;
}

}  // namespace

// --- Shared --------------------------------------------------------------------

auto theme(bool dark) -> Theme {
    return dark ? Theme{{24, 24, 27, 255}, {228, 228, 231, 255}, {63, 63, 70, 255}}
                : Theme{{255, 255, 255, 255}, {39, 39, 42, 255}, {228, 228, 231, 255}};
}

auto blank_page(const Options& options) -> Result<Scene> {
    return check_page(options) ? Result<Scene>{new_page(options)} : make_error<Scene>(MathError::domain_error);
}

auto domain_color(std::complex<double> w) -> Color {
    const double size = std::hypot(w.real(), w.imag());
    if (!usable(w.real()) || !usable(w.imag()) || !usable(size)) {
        return {128, 128, 128, 255};
    }
    const double turn = std::atan2(w.imag(), w.real()) / (2.0 * std::numbers::pi);
    const Color hue = colormap("hsv", turn - std::floor(turn)).value_or(Color{});
    // Bands of the modulus: brightness rises through each doubling; zeros are dark and large values pale.
    double light = 0.0;
    if (size > 0.0) {
        const double octave = std::log2(size);
        light = 0.82 + 0.18 * (octave - std::floor(octave));
        light *= std::min(1.0, 0.35 + size);
    }
    const double pale = std::clamp(std::log2(size + 1.0) / 40.0, 0.0, 0.8);
    const auto mix = [&](std::uint8_t c) {
        return static_cast<std::uint8_t>(std::clamp((c + (255.0 - c) * pale) * light + 0.50003, 0.0, 255.0));
    };
    return {mix(hue.r), mix(hue.g), mix(hue.b), 255};
}

auto put_label(Scene& scene, Text text) -> void {
    const bool upright = std::abs(std::abs(text.angle) - 90.0) < 45.0;
    text.text = graphics::fit_text(text.text, text.size, (upright ? scene.height : scene.width) - 4.0);
    if (text.text.empty()) {
        return;
    }
    const Rect box = graphics::text_bounds(text);
    const auto shift = [](double low, double extent, double page) {
        return low < 1.0 ? 1.0 - low : low + extent > page - 1.0 ? std::max(page - 1.0 - low - extent, 1.0 - low) : 0.0;
    };
    text.at.x += shift(box.x, box.width, scene.width);
    text.at.y += shift(box.y, box.height, scene.height);
    scene.add(std::move(text));
}

auto legend_width(const std::vector<LegendEntry>& entries, double page) -> double {
    double out = 0.0;
    for (const LegendEntry& e : entries) {
        out = std::max(out, graphics::text_width(e.label, kSize) + 30.0);
    }
    return std::min(out, page * 0.32);
}

auto draw_legend(Scene& scene, const std::vector<LegendEntry>& entries, const Rect& area, Color ink) -> void {
    const double left = area.x;
    const auto room = static_cast<std::size_t>(std::max(0.0, std::floor(area.height / 16.0)));
    std::size_t row = 0;
    for (const LegendEntry& e : entries) {
        if (row >= room) {
            break;
        }
        const double y = area.y + 16.0 * static_cast<double>(row);
        if (row + 1 == room && entries.size() > room) {
            label(scene, left + 8.0, y + 12.0, "...", kSize, ink, Anchor::start);
            break;
        }
        scene.add(Polygon{.points = {{left + 8, y + 4}, {left + 20, y + 4}, {left + 20, y + 12}, {left + 8, y + 12}},
                          .style = Style::filled(e.color)});
        label(scene, left + 24.0, y + 12.0, graphics::fit_text(e.label, kSize, area.width - 26.0), kSize, ink,
              Anchor::start);
        ++row;
    }
}

auto color_bar_ticks(double lo, double hi, double height) -> std::vector<Tick> {
    const auto target = static_cast<std::size_t>(std::isfinite(height) ? std::clamp(height / 45.0, 2.0, 10.0) : 2.0);
    return linear_ticks(lo, hi, target).value_or(std::vector<Tick>{});
}

auto color_bar_width(const std::vector<Tick>& ticks, double page) -> double {
    return 28.0 + std::min(widest(ticks), page * 0.2);
}

auto draw_color_bar(Scene& scene, std::string_view map, double lo, double hi, const std::vector<Tick>& ticks,
                    Point corner, double height, Color ink) -> void {
    const double bottom = corner.y + height;
    graphics::Image strip{{corner.x, corner.y, 12.0, height}, 1, 128, {}};
    for (int i = 0; i < 128; ++i) {
        strip.pixels.push_back(colormap(map, 1.0 - (i + 0.5) / 128.0).value_or(Color{}));
    }
    scene.add(std::move(strip));
    double previous = 1e9;
    for (const Tick& t : ticks) {
        const double part = (t.value - lo) / (hi - lo);
        const double y = bottom - part * height;
        if (part >= -1e-6 && part <= 1.0 + 1e-6 && y < previous - 13.0) {
            scene.add(Line{{corner.x + 12, y}, {corner.x + 15, y}, Style::stroked(ink, 1.0)});
            label(scene, corner.x + 17.0, y + 4.0, graphics::fit_text(t.label, kSize, scene.width * 0.2), kSize, ink,
                  Anchor::start);
            previous = y;
        }
    }
}

// --- Plot ------------------------------------------------------------------------

auto Plot::xy(Mark mark, std::vector<double> xs, std::vector<double> ys, std::string label_text) -> Plot& {
    layers_.emplace_back(XyLayer{mark, std::move(xs), std::move(ys), std::move(label_text)});
    return *this;
}
auto Plot::line(std::vector<double> xs, std::vector<double> ys, std::string name) -> Plot& {
    return xy(Mark::line, std::move(xs), std::move(ys), std::move(name));
}
auto Plot::scatter(std::vector<double> xs, std::vector<double> ys, std::string name) -> Plot& {
    return xy(Mark::scatter, std::move(xs), std::move(ys), std::move(name));
}
auto Plot::area(std::vector<double> xs, std::vector<double> ys, std::string name) -> Plot& {
    return xy(Mark::area, std::move(xs), std::move(ys), std::move(name));
}
auto Plot::stem(std::vector<double> xs, std::vector<double> ys, std::string name) -> Plot& {
    return xy(Mark::stem, std::move(xs), std::move(ys), std::move(name));
}
auto Plot::step(std::vector<double> xs, std::vector<double> ys, std::string name) -> Plot& {
    return xy(Mark::step, std::move(xs), std::move(ys), std::move(name));
}
auto Plot::bars(std::vector<double> values, std::vector<std::string> names, std::string name) -> Plot& {
    layers_.emplace_back(BarLayer{std::move(values), std::move(names), std::move(name)});
    return *this;
}
auto Plot::histogram(std::vector<double> values, BinRule rule, std::size_t bins, std::string name) -> Plot& {
    layers_.emplace_back(HistogramLayer{std::move(values), rule, bins, std::move(name)});
    return *this;
}
auto Plot::box(std::vector<std::vector<double>> groups, std::vector<std::string> names) -> Plot& {
    layers_.emplace_back(SpreadLayer{false, std::move(groups), std::move(names)});
    return *this;
}
auto Plot::violin(std::vector<std::vector<double>> groups, std::vector<std::string> names) -> Plot& {
    layers_.emplace_back(SpreadLayer{true, std::move(groups), std::move(names)});
    return *this;
}
auto Plot::error_bars(std::vector<double> xs, std::vector<double> ys, std::vector<double> errors, std::string name)
    -> Plot& {
    layers_.emplace_back(ErrorLayer{std::move(xs), std::move(ys), std::move(errors), std::move(name)});
    return *this;
}
auto Plot::function(Function f, double a, double b, std::string name, std::vector<double> exclusions) -> Plot& {
    layers_.emplace_back(FunctionLayer{std::move(f), a, b, std::move(name), std::move(exclusions)});
    return *this;
}
auto Plot::parametric(Function x, Function y, double t0, double t1, std::string name) -> Plot& {
    layers_.emplace_back(CurveLayer{std::move(x), std::move(y), t0, t1, std::move(name)});
    return *this;
}
auto Plot::implicit(Field f, double x0, double x1, double y0, double y1, std::string name, std::size_t points)
    -> Plot& {
    Grid grid = sample_grid(f, x0, x1, y0, y1, points, points)
                    .value_or(Grid{.columns = points, .rows = points, .values = {}});
    layers_.emplace_back(ImplicitLayer{std::move(grid), std::move(f), std::move(name)});
    return *this;
}
auto Plot::region(std::function<bool(double, double)> inside, double x0, double x1, double y0, double y1) -> Plot& {
    layers_.emplace_back(RegionLayer{std::move(inside), x0, x1, y0, y1});
    return *this;
}
auto Plot::heat_map(Grid grid) -> Plot& {
    layers_.emplace_back(HeatLayer{std::move(grid)});
    return *this;
}
auto Plot::contour(Grid grid, std::vector<double> levels) -> Plot& {
    layers_.emplace_back(ContourLayer{std::move(grid), std::move(levels), false});
    return *this;
}
auto Plot::filled_contour(Grid grid, std::vector<double> levels) -> Plot& {
    layers_.emplace_back(ContourLayer{std::move(grid), std::move(levels), true});
    return *this;
}
auto Plot::vector_field(Field u, Field v, double x0, double x1, double y0, double y1) -> Plot& {
    layers_.emplace_back(FieldLayer{std::move(u), std::move(v), x0, x1, y0, y1, false});
    return *this;
}
auto Plot::streamlines(Field u, Field v, double x0, double x1, double y0, double y1) -> Plot& {
    layers_.emplace_back(FieldLayer{std::move(u), std::move(v), x0, x1, y0, y1, true});
    return *this;
}
auto Plot::field(FieldLayer layer) -> Plot& {
    layers_.emplace_back(std::move(layer));
    return *this;
}
auto Plot::shapes(ShapeLayer layer) -> Plot& {
    layers_.emplace_back(std::move(layer));
    return *this;
}
auto Plot::domain_colouring(ComplexFunction f, double x0, double x1, double y0, double y1) -> Plot& {
    layers_.emplace_back(DomainLayer{std::move(f), x0, x1, y0, y1});
    return *this;
}
auto Plot::annotate(double x, double y, std::string text) -> Plot& {
    layers_.emplace_back(Note{x, y, std::move(text)});
    return *this;
}

auto Plot::render() const -> Result<Scene> {
    const Options& o = options_;
    const bool linear = o.x_scale == ScaleKind::linear && o.y_scale == ScaleKind::linear;
    if (!check_page(o) || !colormap(o.colormap, 0.0) || !check_ticks(o.x_ticks) || !check_ticks(o.y_ticks) ||
        (o.true_shape && !linear)) {
        return make_error<Scene>(MathError::domain_error);
    }
    if (layers_.size() > kMaxLayers) {
        return make_error<Scene>(MathError::not_implemented);
    }
    Planner planner(o);
    for (const Layer& layer : layers_) {
        if (const auto bad = std::visit(planner, layer)) {
            return make_error<Scene>(*bad);
        }
    }
    const Plan& plan = planner.plan;
    Canvas canvas{.scene = new_page(o), .data = {}, .colors = theme(o.dark), .x = {}, .y = {}, .area = {}};

    // Limits of an axis: as asked, else from the data, else 0 to 1.
    const auto limits = [](const std::optional<double>& lo, const std::optional<double>& hi, const Range& data,
                           ScaleKind scale) -> std::optional<std::pair<double, double>> {
        const bool log = scale == ScaleKind::logarithmic;
        const double low = lo.value_or(data.lo.value_or(log ? 1.0 : 0.0));
        const double high = hi.value_or(data.hi.value_or(log ? 10.0 : 1.0));
        if ((lo && (!usable(*lo) || (log && *lo <= 0.0))) || (hi && (!usable(*hi) || (log && *hi <= 0.0))) ||
            (lo && hi && !(*lo < *hi))) {
            return std::nullopt;
        }
        return widen(std::min(low, high), std::max(low, high), scale);
    };
    Range up = plan.y;
    if (plan.zero_in_y && o.y_scale == ScaleKind::linear) {
        up.take(0.0, o.y_scale);
    }
    const auto across = limits(o.x_min, o.x_max, plan.x, o.x_scale);
    const auto along = limits(o.y_min, o.y_max, up, o.y_scale);
    if (!across || !along) {
        return make_error<Scene>(MathError::domain_error);
    }
    canvas.x = {o.x_scale, across->first, across->second, 0.0, 1.0};
    canvas.y = {o.y_scale, along->first, along->second, 0.0, 1.0};

    std::optional<ColorBar> bar;
    if (plan.z.lo) {
        const auto [lo, hi] = widen(*plan.z.lo, *plan.z.hi, ScaleKind::linear);
        bar = ColorBar{lo, hi};
    }

    double top = kPad + (o.title.empty() ? 0.0 : 22.0);
    double bottom = o.height - kPad - (o.axes ? 16.0 : 0.0) - (o.x_label.empty() ? 0.0 : 18.0);
    if (bottom - top < 30.0) {
        return make_error<Scene>(MathError::domain_error);
    }
    // The y ticks, and with them the limits, decide the width of the left margin.
    const auto y_target = static_cast<std::size_t>(std::clamp((bottom - top) / 45.0, 2.0, 10.0));
    std::vector<Tick> y_ticks = !o.y_ticks.empty() ? o.y_ticks
                                : plan.tight_y     ? ticks_inside(canvas.y, y_target)
                                                   : ticks_of(canvas.y, y_target);
    if (!plan.tight_y && o.y_ticks.empty() && o.y_scale != ScaleKind::date && y_ticks.size() >= 2) {
        canvas.y.lo = o.y_min ? canvas.y.lo : std::min(canvas.y.lo, y_ticks.front().value);
        canvas.y.hi = o.y_max ? canvas.y.hi : std::max(canvas.y.hi, y_ticks.back().value);
    }
    double left = std::max(kPad + (o.y_label.empty() ? 0.0 : 18.0) + (o.axes ? std::min(widest(y_ticks), o.width * 0.25) + 8.0 : 0.0),
                           std::min(o.left_margin, o.width * 0.5));

    std::vector<Tick> z_ticks;
    double bar_width = 0.0;
    if (bar) {
        z_ticks = color_bar_ticks(bar->lo, bar->hi, bottom - top);
        bar_width = color_bar_width(z_ticks, o.width);
    }
    const double side = legend_width(plan.legend, o.width);
    double right = o.width - kPad - side - bar_width - (side + bar_width > 0.0 ? 0.0 : 8.0);
    if (right - left < 30.0) {
        return make_error<Scene>(MathError::domain_error);
    }
    canvas.area = {left, top, right - left, bottom - top};
    canvas.data.clip = canvas.area;
    canvas.x.from = left;
    canvas.x.to = right;
    canvas.y.from = bottom;
    canvas.y.to = top;

    std::vector<Tick> x_ticks = o.x_ticks;
    if (!x_ticks.empty()) {
        // As the caller wants them.
    } else if (!plan.categories.empty()) {
        double k = 1.0;
        for (const std::string& name : plan.categories) {
            x_ticks.push_back({k, name});
            k += 1.0;
        }
    } else {
        const auto x_target = static_cast<std::size_t>(std::clamp((right - left) / 55.0, 2.0, 12.0));
        x_ticks = plan.tight_x ? ticks_inside(canvas.x, x_target) : ticks_of(canvas.x, x_target);
        if (!plan.tight_x && o.x_scale != ScaleKind::date && x_ticks.size() >= 2) {
            canvas.x.lo = o.x_min ? canvas.x.lo : std::min(canvas.x.lo, x_ticks.front().value);
            canvas.x.hi = o.x_max ? canvas.x.hi : std::max(canvas.x.hi, x_ticks.back().value);
        }
    }

    if (o.true_shape) {
        // The longer side of the area is cut down.
        const double unit = std::min((right - left) / (canvas.x.hi - canvas.x.lo), (bottom - top) / (canvas.y.hi - canvas.y.lo));
        const double spare_x = std::max(right - left - unit * (canvas.x.hi - canvas.x.lo), 0.0);
        const double spare_y = std::max(bottom - top - unit * (canvas.y.hi - canvas.y.lo), 0.0);
        if (right - left - spare_x < 10.0 || bottom - top - spare_y < 10.0) {
            return make_error<Scene>(MathError::domain_error);
        }
        left += 0.5 * spare_x;
        right -= 0.5 * spare_x;
        top += 0.5 * spare_y;
        bottom -= 0.5 * spare_y;
        canvas.area = {left, top, right - left, bottom - top};
        canvas.data.clip = canvas.area;
        canvas.x.from = left;
        canvas.x.to = right;
        canvas.y.from = bottom;
        canvas.y.to = top;
    }

    // Those of the caller may come in any order.
    std::ranges::stable_sort(x_ticks, {}, &Tick::value);
    std::ranges::stable_sort(y_ticks, {}, &Tick::value);

    Scene& scene = canvas.scene;
    const Theme& colors = canvas.colors;
    const auto inside = [](const Axis& a, double v) {
        const double t = a.unit(v);
        return t >= -1e-6 && t <= 1.0 + 1e-6;
    };
    // Vertical grid lines and labels; labels that would meet are left out.
    double used = -1e9;
    for (const Tick& t : x_ticks) {
        if (!o.axes || !inside(canvas.x, t.value)) {
            continue;
        }
        const double x = canvas.x.pixel(t.value);
        if (o.grid && plan.categories.empty() && o.x_ticks.empty()) {
            scene.add(Line{{x, top}, {x, bottom}, Style::stroked(colors.faint, 1.0)});
        }
        scene.add(Line{{x, bottom}, {x, bottom + 4}, Style::stroked(colors.ink, 1.0)});
        const std::size_t named = plan.categories.empty() ? o.x_ticks.size() : plan.categories.size();
        const double band = named == 0 ? o.width / 3.0 : std::max(36.0, (right - left) / static_cast<double>(named) - 6.0);
        const std::string name = graphics::fit_text(t.label, kSize, band);
        const double half = graphics::text_width(name, kSize) / 2.0;
        const double centre = std::clamp(x, half + 1.0, std::max(half + 1.0, o.width - half - 1.0));
        if (centre - half > used + 6.0) {
            label(scene, centre, bottom + 15.0, name, kSize, colors.ink, Anchor::middle);
            used = centre + half;
        }
    }
    double last = 1e9;
    for (const Tick& t : y_ticks) {
        if (!o.axes || !inside(canvas.y, t.value)) {
            continue;
        }
        const double y = canvas.y.pixel(t.value);
        if (o.grid && o.y_ticks.empty()) {
            scene.add(Line{{left, y}, {right, y}, Style::stroked(colors.faint, 1.0)});
        }
        scene.add(Line{{left - 4, y}, {left, y}, Style::stroked(colors.ink, 1.0)});
        if (y < last - 13.0) {
            label(scene, left - 6.0, y + 4.0, graphics::fit_text(t.label, kSize, o.width * 0.25), kSize, colors.ink,
                  Anchor::end);
            last = y;
        }
    }

    Painter painter(canvas, o, bar.value_or(ColorBar{0.0, 1.0}));
    for (const Layer& layer : layers_) {
        std::visit(painter, layer);
    }
    if (painter.unresolved) {
        return make_error<Scene>(MathError::not_implemented);
    }
    scene.add(std::move(canvas.data));
    if (o.axes) {
        scene.add(Polygon{.points = {{left, top}, {right, top}, {right, bottom}, {left, bottom}},
                          .style = Style::stroked(colors.ink, 1.0)});
    }
    for (const Layer& layer : layers_) {
        if (const auto shapes = get_ref<ShapeLayer>(layer)) {
            for (const DataShape& shape : shapes->get().shapes) {
                const auto words = get_ref<DataText>(shape);
                if (words && inside(canvas.x, words->get().at.x) && inside(canvas.y, words->get().at.y)) {
                    const DataText& w = words->get();
                    const Point p = canvas.at(w.at.x, w.at.y).value_or(Point{});
                    put_label(scene, {.at = {p.x + w.shift.x, p.y + w.shift.y}, .text = w.text, .size = w.size,
                                      .color = w.color.value_or(colors.ink), .anchor = w.anchor, .angle = w.angle});
                }
            }
        }
        if (const auto note = get_ref<Note>(layer)) {
            const auto p = canvas.at(note->get().x, note->get().y);
            if (p && inside(canvas.x, note->get().x) && inside(canvas.y, note->get().y)) {
                const bool far_right = p->x > 0.5 * (left + right);
                label(scene, p->x + (far_right ? -5.0 : 5.0), p->y - 5.0,
                      graphics::fit_text(note->get().text, kSize, (right - left) / 2.0), kSize, colors.ink,
                      far_right ? Anchor::end : Anchor::start);
            }
        }
    }
    if (!o.x_label.empty()) {
        label(scene, 0.5 * (left + right), std::min(bottom + 32.0, o.height - kPad - 2.0), o.x_label, 12.0, colors.ink, Anchor::middle);
    }
    if (!o.y_label.empty()) {
        label(scene, kPad + 10.0, 0.5 * (top + bottom),
              graphics::fit_text(o.y_label, 12.0, bottom - top + 2.0 * kPad), 12.0, colors.ink, Anchor::middle, 90.0);
    }
    if (bar) {
        draw_color_bar(scene, o.colormap, bar->lo, bar->hi, z_ticks, {right + 10.0, top}, bottom - top, colors.ink);
    }
    if (side > 0.0) {
        draw_legend(scene, plan.legend, {right + bar_width, top, side, bottom - top}, colors.ink);
    }
    return std::move(canvas.scene);
}

// --- Pie, polar and grids --------------------------------------------------------

auto pie_chart(std::span<const double> values, std::span<const std::string> names, const Options& o) -> Result<Scene> {
    if (!check_page(o) || values.empty() || (!names.empty() && names.size() != values.size()) ||
        !std::ranges::all_of(values, [](double v) { return usable(v) && v >= 0.0; })) {
        return make_error<Scene>(MathError::domain_error);
    }
    if (values.size() > 1000) {
        return make_error<Scene>(MathError::not_implemented);
    }
    const double largest = std::ranges::max(values);
    double total = 0.0;
    for (const double v : values) {
        total += largest > 0.0 ? v / largest : 0.0;
    }
    if (!(total > 0.0)) {
        return make_error<Scene>(MathError::domain_error);
    }
    const Theme colors = theme(o.dark);
    Scene scene = new_page(o);
    std::vector<Entry> entries;
    std::size_t index = 0;
    for (const double v : values) {
        const std::string name = names.empty() ? std::format("{}", index + 1) : names[index];
        entries.push_back({std::format("{} ({}%)", name, short_number(100.0 * (v / largest) / total, 3)),
                           series_color(index)});
        ++index;
    }
    const double side = legend_width(entries, o.width);
    const double top = kPad + (o.title.empty() ? 0.0 : 22.0);
    const double radius = std::min((o.width - side - 2 * kPad) / 2.0, (o.height - top - kPad) / 2.0);
    if (radius < 15.0) {
        return make_error<Scene>(MathError::domain_error);
    }
    const Point centre{kPad + (o.width - side - 2 * kPad) / 2.0, top + (o.height - top - kPad) / 2.0};
    double from = -std::numbers::pi / 2.0;
    std::vector<Text> percents;
    index = 0;
    for (const double v : values) {
        const double part = (v / largest) / total;
        const double to = from + part * 2.0 * std::numbers::pi;
        if (part > 0.0) {
            Path slice;
            slice.style = {.fill = series_color(index), .stroke = colors.background, .width = 1.0, .dash = {}};
            slice.move_to(centre).arc(centre, radius, from, to).close();
            scene.add(std::move(slice));
        }
        const double middle = 0.5 * (from + to);
        if (part >= 0.06 && radius >= 40.0) {
            percents.push_back({.at = {centre.x + 0.68 * radius * std::cos(middle),
                                       centre.y + 0.68 * radius * std::sin(middle) + 4.0},
                                .text = short_number(100.0 * part, 3) + "%",
                                .size = kSize,
                                .color = graphics::kBlack,
                                .anchor = Anchor::middle});
        }
        from = to;
        ++index;
    }
    for (Text& t : percents) {
        put_label(scene, std::move(t));
    }
    draw_legend(scene, entries, {o.width - kPad - side, top, side, o.height - top - kPad}, colors.ink);
    return scene;
}

auto polar_plot(const Function& r, double t0, double t1, const Options& o) -> Result<Scene> {
    if (!check_page(o) || !usable(t0) || !usable(t1) || !(t0 < t1)) {
        return make_error<Scene>(MathError::domain_error);
    }
    std::vector<double> sizes;
    for (int i = 0; i <= 2000; ++i) {
        const double v = r(std::lerp(t0, t1, i / 2000.0));
        if (usable(v)) {
            sizes.push_back(std::abs(v));
        }
    }
    std::ranges::sort(sizes);
    double reach = 1.0;
    if (!sizes.empty() && sizes.back() > 0.0) {
        const double typical = *std::next(sizes.rbegin(), static_cast<std::ptrdiff_t>(sizes.size() / 20));
        reach = typical > 0.0 && sizes.back() > 8.0 * typical ? 2.0 * typical : sizes.back();
    }
    return polar_page(std::clamp(reach, 1e-280, 1e280), o).and_then([&](PolarPage page) -> Result<Scene> {
        const PlanePoint at = [&](double angle) -> std::optional<Point> {
            const double v = r(angle);
            if (!usable(v)) {
                return std::nullopt;
            }
            const Point p = page.at(angle, v);
            return std::isfinite(p.x) && std::isfinite(p.y) ? std::optional{p} : std::nullopt;
        };
        const double radius = page.radius;
        CurveSampler sampler(at, 0.1 * radius);
        sampler.run(t0, t1);
        if (sampler.pieces.size() > kMaxPieces) {
            return make_error<Scene>(MathError::not_implemented);
        }
        Group data;
        data.clip = Rect{page.centre.x - radius - 2, page.centre.y - radius - 2, 2 * radius + 4, 2 * radius + 4};
        for (auto& piece : sampler.pieces) {
            if (piece.size() > 1) {
                data.elements.push_back(
                    {Polygon{.points = std::move(piece), .style = Style::stroked(series_color(0), 1.8), .closed = false}});
            }
        }
        page.scene.add(std::move(data));
        return std::move(page.scene);
    });
}

auto PolarPage::at(double angle, double r) const -> Point {
    const double length = std::clamp(r / outer, -1e4, 1e4) * radius;
    return {centre.x + length * std::cos(angle), centre.y - length * std::sin(angle)};
}

auto polar_page(double reach, const Options& o) -> Result<PolarPage> {
    if (!check_page(o) || !(reach > 0.0 && reach <= 1e280)) {
        return make_error<PolarPage>(MathError::domain_error);
    }
    const double top = kPad + (o.title.empty() ? 0.0 : 22.0);
    const double radius = std::min(o.width - 2 * kPad - 60.0, o.height - top - kPad - 36.0) / 2.0;
    if (radius < 15.0) {
        return make_error<PolarPage>(MathError::domain_error);
    }
    const Point centre{o.width / 2.0, top + (o.height - top - kPad) / 2.0};
    return linear_ticks(0.0, reach, 5).transform([&](const std::vector<Tick>& ticks) {
        const Theme colors = theme(o.dark);
        PolarPage page{new_page(o), centre, radius, ticks.back().value};
        Scene& scene = page.scene;
        for (int k = 0; k < 12; ++k) {
            const double a = k * std::numbers::pi / 6.0;
            const Point end{centre.x + radius * std::cos(a), centre.y - radius * std::sin(a)};
            scene.add(Line{centre, end, Style::stroked(colors.faint, 1.0)});
            label(scene, centre.x + (radius + 16.0) * std::cos(a), centre.y - (radius + 14.0) * std::sin(a) + 4.0,
                  std::format("{}\u00B0", 30 * k), kSize, colors.ink, Anchor::middle);
        }
        double used = 0.0;
        for (const Tick& t : ticks) {
            const double at = radius * t.value / page.outer;
            if (at <= 0.0) {
                continue;
            }
            scene.add(Circle{centre, at, Style::stroked(colors.faint, 1.0)});
            if (at - used > 24.0) {
                label(scene, centre.x + at * 0.9659, centre.y + at * 0.2588 + 12.0, t.label, 9.0, colors.ink,
                      Anchor::middle);
                used = at;
            }
        }
        return page;
    });
}

auto plot_grid(std::span<const Scene> scenes, std::size_t columns) -> Result<Scene> {
    if (scenes.empty() || columns == 0) {
        return make_error<Scene>(MathError::domain_error);
    }
    double cell_width = 0.0;
    double cell_height = 0.0;
    for (const Scene& s : scenes) {
        cell_width = std::max(cell_width, s.width);
        cell_height = std::max(cell_height, s.height);
    }
    columns = std::min(columns, scenes.size());
    const std::size_t rows = (scenes.size() + columns - 1) / columns;
    const double width = cell_width * static_cast<double>(columns);
    const double height = cell_height * static_cast<double>(rows);
    if (!(width <= 4096.0 && height <= 4096.0)) {
        return make_error<Scene>(MathError::not_implemented);
    }
    Scene out{.width = width, .height = height, .background = scenes.front().background, .title = {}, .elements = {}};
    std::size_t index = 0;
    for (const Scene& s : scenes) {
        Group cell;
        cell.transform = graphics::Affine::translate(cell_width * static_cast<double>(index % columns),
                                                     cell_height * static_cast<double>(index / columns));
        cell.clip = Rect{0, 0, s.width, s.height};
        if (s.background) {
            cell.elements.push_back({Polygon{.points = {{0, 0}, {s.width, 0}, {s.width, s.height}, {0, s.height}},
                                             .style = Style::filled(*s.background)}});
        }
        cell.elements.insert(cell.elements.end(), s.elements.begin(), s.elements.end());
        out.add(std::move(cell));
        ++index;
    }
    return out;
}

}  // namespace nimblecas::plot
