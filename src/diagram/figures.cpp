// Diagrams with their own rules of placement.
// @author Olumuyiwa Oluwasanmi

module nimblecas.diagram;

import std;
import nimblecas.core;
import nimblecas.graphics;

namespace nimblecas::diagram {

namespace {

using graphics::Anchor;
using graphics::Circle;
using graphics::Color;
using graphics::Path;
using graphics::Point;
using graphics::Polygon;
using graphics::Scene;
using graphics::Style;
using graphics::Text;

auto usable(double v) -> bool { return std::abs(v) <= 1e9; }

auto text(Scene& scene, Point at, std::string_view what, double size, Color color, Anchor anchor = Anchor::middle,
          double room = 160.0) -> void {
    put_label(scene, {.at = at, .text = graphics::fit_text(what, size, std::max(room, 1.0)), .size = size,
                      .color = color, .anchor = anchor});
}

auto line(Scene& scene, std::vector<Point> points, const Style& style) -> void {
    scene.add(Polygon{.points = std::move(points), .style = style, .closed = false});
}

auto arrow_head(Scene& scene, Point tip, Point from, double size, Color color) -> void {
    const double length = std::hypot(tip.x - from.x, tip.y - from.y);
    if (!(length > 0.0)) {
        return;
    }
    const double ux = (tip.x - from.x) / length;
    const double uy = (tip.y - from.y) / length;
    scene.add(Polygon{.points = {tip,
                                 {tip.x - ux * size - uy * size * 0.45, tip.y - uy * size + ux * size * 0.45},
                                 {tip.x - ux * size + uy * size * 0.45, tip.y - uy * size - ux * size * 0.45}},
                      .style = Style::filled(color)});
}

auto rectangle(double x0, double y0, double x1, double y1, const Style& style) -> Polygon {
    return {.points = {{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}}, .style = style};
}

// Black or white, whichever reads better on the colour.
auto contrast(Color c) -> Color {
    return 299 * c.r + 587 * c.g + 114 * c.b > 128'000 ? graphics::kBlack : graphics::kWhite;
}

}  // namespace

// --- State machines --------------------------------------------------------------

auto state_machine(std::span<const std::string> states, std::span<const Transition> transitions, std::size_t start,
                   std::span<const std::size_t> accepting, const Options& options) -> Result<Scene> {
    if (states.size() >= kMaxNodes || transitions.size() >= kMaxEdges) {
        return make_error<Scene>(MathError::not_implemented);
    }
    if (start >= states.size() || !std::ranges::all_of(accepting, [&](std::size_t a) { return a < states.size(); }) ||
        !std::ranges::all_of(transitions,
                             [&](const Transition& t) { return t.from < states.size() && t.to < states.size(); })) {
        return make_error<Scene>(MathError::domain_error);
    }
    Network n;
    // A point before the start state carries the arrow into it.
    n.nodes.push_back({"", Shape::plain});
    for (const std::string& s : states) {
        n.nodes.push_back({s, Shape::circle});
    }
    for (const std::size_t a : accepting) {
        const std::size_t node = a + 1;
        n.nodes[node].shape = Shape::double_circle;
    }
    n.edges.push_back({0, start + 1});
    for (const Transition& t : transitions) {
        // Transitions between the same states share one arrow and list their labels.
        const auto same = std::ranges::find_if(n.edges, [&](const Edge& e) {
            return e.from == t.from + 1 && e.to == t.to + 1;
        });
        if (same == n.edges.end()) {
            n.edges.push_back({t.from + 1, t.to + 1, t.label});
        } else if (!t.label.empty()) {
            same->label += same->label.empty() ? t.label : ", " + t.label;
        }
    }
    return draw(n, Layout::layered, options);
}

// --- Commutative diagrams ----------------------------------------------------------

auto commutative_diagram(std::span<const Object> objects, std::span<const Edge> arrows, const Options& options)
    -> Result<Scene> {
    constexpr std::size_t side = 12;
    if (objects.size() > side * side || arrows.size() > 300) {
        return make_error<Scene>(MathError::not_implemented);
    }
    std::set<std::pair<std::size_t, std::size_t>> taken;
    std::size_t rows = 1;
    std::size_t columns = 1;
    double wide = 40.0;
    for (const Object& o : objects) {
        if (o.row >= side || o.column >= side || !taken.emplace(o.row, o.column).second) {
            return make_error<Scene>(MathError::domain_error);
        }
        rows = std::max(rows, o.row + 1);
        columns = std::max(columns, o.column + 1);
        wide = std::max(wide, std::min(graphics::text_width(o.label, 15.0), 120.0));
    }
    if (!std::ranges::all_of(arrows, [&](const Edge& e) {
            return e.from < objects.size() && e.to < objects.size() && e.from != e.to;
        })) {
        return make_error<Scene>(MathError::domain_error);
    }
    const double across = wide + 80.0;
    const double down = 96.0;
    Page sheet = page(static_cast<double>(columns - 1) * across + wide,
                      static_cast<double>(rows - 1) * down + 40.0, options);
    const Theme colors = theme(options.dark);
    const double k = sheet.scale;
    const auto centre = [&](const Object& o) {
        return sheet.at({wide / 2.0 + static_cast<double>(o.column) * across,
                         20.0 + static_cast<double>(o.row) * down});
    };
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> joined;
    for (const Edge& e : arrows) {
        ++joined[std::minmax(e.from, e.to)];
    }
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> drawn;
    for (const Edge& e : arrows) {
        const Point a = centre(objects[e.from]);
        const Point b = centre(objects[e.to]);
        const double length = std::hypot(b.x - a.x, b.y - a.y);
        const double ux = (b.x - a.x) / length;
        const double uy = (b.y - a.y) / length;
        // Stop short of the names at both ends.
        const auto gap = [&](const Object& o) {
            const double w = std::min(graphics::text_width(o.label, 15.0), 120.0) * k / 2.0 + 8.0 * k;
            const double h = 14.0 * k;
            return std::min(w / std::max(std::abs(ux), 1e-9), h / std::max(std::abs(uy), 1e-9));
        };
        const double total = static_cast<double>(joined[std::minmax(e.from, e.to)]);
        const double index = static_cast<double>(drawn[std::minmax(e.from, e.to)]++);
        // Arrows both ways between two objects are moved apart, each to its own right.
        const double forward = e.from < e.to ? 1.0 : -1.0;
        const double shift = (index - (total - 1.0) / 2.0) * 16.0 * k * forward;
        const Point from{a.x + ux * gap(objects[e.from]) - uy * shift, a.y + uy * gap(objects[e.from]) + ux * shift};
        const Point to{b.x - ux * gap(objects[e.to]) - uy * shift, b.y - uy * gap(objects[e.to]) + ux * shift};
        Style style = Style::stroked(colors.edge, 1.3 * k);
        if (e.dash != Dash::solid) {
            style.dash = e.dash == Dash::dashed ? std::vector{6.0 * k, 4.0 * k} : std::vector{1.5 * k, 3.0 * k};
        }
        line(sheet.scene, {from, to}, style);
        arrow_head(sheet.scene, to, from, 8.0 * k, colors.edge);
        if (!e.label.empty()) {
            // Beside the arrow, above a horizontal one.
            // Parallel arrows carry their names on the outer side.
            const double sign = shift > 0.0 ? 1.0 : -1.0;
            const double nx = shift != 0.0 ? -uy * sign : uy;
            const double ny = shift != 0.0 ? ux * sign : -ux;
            const Anchor anchor = nx > 0.3 ? Anchor::start : nx < -0.3 ? Anchor::end : Anchor::middle;
            text(sheet.scene, {(from.x + to.x) / 2.0 + nx * 8.0 * k, (from.y + to.y) / 2.0 + ny * 11.0 * k + 4.0 * k},
                 e.label, 12.0 * k, colors.ink, anchor, 90.0);
        }
    }
    for (const Object& o : objects) {
        const Point c = centre(o);
        text(sheet.scene, {c.x, c.y + 5.0 * k}, o.label, 15.0 * k, colors.ink, Anchor::middle, 120.0 * k);
    }
    return std::move(sheet.scene);
}

// --- Block diagrams ------------------------------------------------------------------

auto block_diagram(std::span<const Block> blocks, std::span<const Wire> wires, const Options& options)
    -> Result<Scene> {
    if (blocks.size() > 100 || wires.size() > 300 ||
        std::ranges::any_of(blocks, [](const Block& b) { return b.inputs > 16 || b.outputs > 16; })) {
        return make_error<Scene>(MathError::not_implemented);
    }
    if (!std::ranges::all_of(wires, [&](const Wire& w) {
            return w.from < blocks.size() && w.to < blocks.size() && w.output < blocks[w.from].outputs &&
                   w.input < blocks[w.to].inputs;
        })) {
        return make_error<Scene>(MathError::domain_error);
    }
    std::vector<std::pair<std::size_t, std::size_t>> arrows;
    for (const Wire& w : wires) {
        arrows.emplace_back(w.from, w.to);
    }
    const std::vector<std::size_t> column = layers_of(blocks.size(), arrows);
    const std::size_t columns = blocks.empty() ? 1 : std::ranges::max(column) + 1;
    double wide = 70.0;
    for (const Block& b : blocks) {
        wide = std::max(wide, std::min(graphics::text_width(b.label, 13.0), 160.0) + 24.0);
    }
    // Every wire has its own track in each gap between columns that it uses, and long wires
    // their own lane below the blocks.
    const double gap = 40.0 + 6.0 * static_cast<double>(wires.size() + 1);
    std::vector<double> height(columns, 0.0);
    std::vector<std::pair<double, double>> corner(blocks.size());  // top left
    std::vector<double> tall(blocks.size());
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        const Block& b = blocks[i];
        tall[i] = 24.0 + 18.0 * static_cast<double>(std::max({b.inputs, b.outputs, std::size_t{1}}));
        corner[i] = {gap + static_cast<double>(column[i]) * (wide + gap), height[column[i]]};
        height[column[i]] += tall[i] + 30.0;
    }
    const double floor = std::ranges::max(height);
    const auto adjacent = [&](const Wire& w) { return column[w.to] == column[w.from] + 1; };
    const auto lanes = static_cast<double>(std::ranges::count_if(wires, [&](const Wire& w) { return !adjacent(w); }));
    Page sheet = page(gap + static_cast<double>(columns) * (wide + gap), floor + 12.0 * lanes, options);
    const Theme colors = theme(options.dark);
    const double k = sheet.scale;
    const auto port = [&](std::size_t block, std::size_t index, std::size_t of, bool output) {
        const double x = corner[block].first + (output ? wide : 0.0);
        const double y = corner[block].second + tall[block] * (static_cast<double>(index) + 1.0) /
                                                    (static_cast<double>(of) + 1.0);
        return Point{x, y};
    };
    double lane = floor;
    double track = 0.0;
    for (const Wire& w : wires) {
        const Point a = port(w.from, w.output, blocks[w.from].outputs, true);
        const Point b = port(w.to, w.input, blocks[w.to].inputs, false);
        track += 6.0;
        std::vector<Point> path{a};
        if (adjacent(w)) {
            const double x = a.x + 18.0 + track;
            path.insert(path.end(), {{x, a.y}, {x, b.y}});
        } else {
            const double out = a.x + 18.0 + track;
            const double back = b.x - 18.0 - track;
            path.insert(path.end(), {{out, a.y}, {out, lane}, {back, lane}, {back, b.y}});
            lane += 12.0;
        }
        path.push_back(b);
        for (Point& p : path) {
            p = sheet.at(p);
        }
        const Point tip = path.back();
        const Point before = *std::next(path.rbegin());
        line(sheet.scene, std::move(path), Style::stroked(colors.edge, 1.3 * k));
        arrow_head(sheet.scene, tip, before, 7.0 * k, colors.edge);
    }
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        const Point a = sheet.at({corner[i].first, corner[i].second});
        const Point b = sheet.at({corner[i].first + wide, corner[i].second + tall[i]});
        sheet.scene.add(rectangle(a.x, a.y, b.x, b.y,
                                  {.fill = colors.fill, .stroke = colors.ink, .width = 1.3 * k, .dash = {}}));
        text(sheet.scene, {(a.x + b.x) / 2.0, (a.y + b.y) / 2.0 + 4.5 * k}, blocks[i].label, 13.0 * k, colors.ink,
             Anchor::middle, (wide - 10.0) * k);
    }
    return std::move(sheet.scene);
}

// --- Feynman diagrams -------------------------------------------------------------

auto feynman_diagram(std::span<const Point> vertices, std::span<const Line> lines, const Options& options)
    -> Result<Scene> {
    if (vertices.size() > 100 || lines.size() > 200) {
        return make_error<Scene>(MathError::not_implemented);
    }
    if (vertices.empty() || !std::ranges::all_of(vertices, [](Point p) { return usable(p.x) && usable(p.y); }) ||
        !std::ranges::all_of(lines, [&](const Line& l) {
            return l.from < vertices.size() && l.to < vertices.size() && l.from != l.to && std::abs(l.bend) <= 2.0 &&
                   (vertices[l.from].x != vertices[l.to].x || vertices[l.from].y != vertices[l.to].y);
        })) {
        return make_error<Scene>(MathError::domain_error);
    }
    double x0 = vertices.front().x;
    double x1 = x0;
    double y0 = vertices.front().y;
    double y1 = y0;
    for (const Point& p : vertices) {
        x0 = std::min(x0, p.x);
        x1 = std::max(x1, p.x);
        y0 = std::min(y0, p.y);
        y1 = std::max(y1, p.y);
    }
    const double span = std::max({x1 - x0, y1 - y0, 1e-9});
    const double unit = 320.0 / span;
    constexpr double room = 50.0;
    Page sheet = page((x1 - x0) * unit + 2.0 * room, (y1 - y0) * unit + 2.0 * room, options);
    const Theme colors = theme(options.dark);
    const auto at = [&](Point p) { return sheet.at({room + (p.x - x0) * unit, room + (y1 - p.y) * unit}); };
    std::vector<std::size_t> degree(vertices.size(), 0);
    for (const Line& l : lines) {
        ++degree[l.from];
        ++degree[l.to];
        const Point a = at(vertices[l.from]);
        const Point b = at(vertices[l.to]);
        const double length = std::hypot(b.x - a.x, b.y - a.y);
        if (!(length > 0.5)) {
            continue;
        }
        const double nx = -(b.y - a.y) / length;
        const double ny = (b.x - a.x) / length;
        const Point control{(a.x + b.x) / 2.0 + nx * l.bend * length, (a.y + b.y) / 2.0 + ny * l.bend * length};
        // A point of the curve and the unit normal there.
        const auto curve = [&](double t) {
            const double u = 1.0 - t;
            const Point p{u * u * a.x + 2.0 * u * t * control.x + t * t * b.x,
                          u * u * a.y + 2.0 * u * t * control.y + t * t * b.y};
            const double dx = 2.0 * (u * (control.x - a.x) + t * (b.x - control.x));
            const double dy = 2.0 * (u * (control.y - a.y) + t * (b.y - control.y));
            const double d = std::max(std::hypot(dx, dy), 1e-9);
            return std::pair{p, Point{-dy / d, dx / d}};
        };
        Style style = Style::stroked(colors.ink, 1.4);
        std::vector<Point> path;
        const bool wavy = l.kind == Propagator::photon;
        const bool coiled = l.kind == Propagator::gluon;
        const double arc = length * (1.0 + 0.6 * std::abs(l.bend));
        const int turns = std::clamp(static_cast<int>(arc / (coiled ? 13.0 : 18.0)), 2, 60);
        const int steps = wavy || coiled ? turns * 16 : 48;
        for (int i = 0; i <= steps; ++i) {
            const double t = static_cast<double>(i) / steps;
            auto [p, n] = curve(t);
            const double phase = 2.0 * std::numbers::pi * turns * t;
            if (wavy) {
                p = {p.x + n.x * 5.0 * std::sin(phase), p.y + n.y * 5.0 * std::sin(phase)};
            } else if (coiled) {
                // A coil: a circle carried along the line.
                const double side = 7.0 * std::sin(phase);
                const double along = 7.0 * (std::cos(phase) - 1.0);
                p = {p.x + n.x * side + n.y * along, p.y + n.y * side - n.x * along};
            }
            path.push_back(p);
        }
        if (l.kind == Propagator::scalar) {
            style.dash = {8.0, 5.0};
        } else if (l.kind == Propagator::ghost) {
            style.dash = {1.5, 4.0};
        }
        line(sheet.scene, std::move(path), style);
        if (l.kind == Propagator::fermion || l.kind == Propagator::antifermion) {
            const double way = l.kind == Propagator::fermion ? 1.0 : -1.0;
            const auto [p, n] = curve(0.5);
            const Point along{n.y * way, -n.x * way};
            arrow_head(sheet.scene, {p.x + along.x * 5.0, p.y + along.y * 5.0}, {p.x - along.x, p.y - along.y}, 10.0,
                       colors.ink);
        }
        if (!l.label.empty()) {
            const auto [p, n] = curve(0.5);
            const double side = l.bend < 0.0 ? -1.0 : 1.0;
            const double away = wavy || coiled ? 22.0 : 15.0;
            const double lx = n.x * side * away;
            const Anchor anchor = lx > 6.0 ? Anchor::start : lx < -6.0 ? Anchor::end : Anchor::middle;
            text(sheet.scene, {p.x + lx, p.y + n.y * side * away + 4.0}, l.label, 13.0, colors.ink, anchor, 90.0);
        }
    }
    for (std::size_t i = 0; i < vertices.size(); ++i) {
        if (degree[i] > 1) {
            sheet.scene.add(Circle{at(vertices[i]), 3.5, Style::filled(colors.ink)});
        }
    }
    return std::move(sheet.scene);
}

// --- Circuits -----------------------------------------------------------------------

auto circuit_diagram(std::span<const Part> parts, const Options& options) -> Result<Scene> {
    if (parts.size() > 300) {
        return make_error<Scene>(MathError::not_implemented);
    }
    const auto good = [](Point p) { return std::abs(p.x) <= 1000.0 && std::abs(p.y) <= 1000.0; };
    if (parts.empty() || !std::ranges::all_of(parts, [&](const Part& p) {
            return good(p.a) && (p.kind == Component::ground || (good(p.b) && (p.a.x != p.b.x || p.a.y != p.b.y)));
        })) {
        return make_error<Scene>(MathError::domain_error);
    }
    double x0 = parts.front().a.x;
    double x1 = x0;
    double y0 = parts.front().a.y;
    double y1 = y0;
    std::map<std::pair<double, double>, std::size_t> ends;
    const auto take = [&](Point p) {
        x0 = std::min(x0, p.x);
        x1 = std::max(x1, p.x);
        y0 = std::min(y0, p.y);
        y1 = std::max(y1, p.y);
        ++ends[{p.x, p.y}];
    };
    for (const Part& p : parts) {
        take(p.a);
        if (p.kind != Component::ground) {
            take(p.b);
        }
    }
    constexpr double unit = 90.0;
    constexpr double room = 60.0;
    Page sheet = page((x1 - x0) * unit + 2.0 * room, (y1 - y0) * unit + 2.0 * room, options);
    const Theme colors = theme(options.dark);
    const double k = sheet.scale;
    const auto at = [&](Point p) { return sheet.at({room + (p.x - x0) * unit, room + (y1 - p.y) * unit}); };
    const Style ink = Style::stroked(colors.ink, 1.5 * k);
    Scene& scene = sheet.scene;
    for (const Part& part : parts) {
        const Point a = at(part.a);
        if (part.kind == Component::ground) {
            line(scene, {a, {a.x, a.y + 14 * k}}, ink);
            for (const auto& [drop, half] : {std::pair{14.0, 14.0}, std::pair{20.0, 9.0}, std::pair{26.0, 4.0}}) {
                line(scene, {{a.x - half * k, a.y + drop * k}, {a.x + half * k, a.y + drop * k}}, ink);
            }
            text(scene, {a.x + 18 * k, a.y + 20 * k}, part.label, 12.0 * k, colors.ink, Anchor::start, 80.0 * k);
            continue;
        }
        const Point b = at(part.b);
        const double length = std::hypot(b.x - a.x, b.y - a.y);
        const Point u{(b.x - a.x) / length, (b.y - a.y) / length};
        const Point n{u.y, -u.x};  // to the left of the direction on the screen
        const Point middle{(a.x + b.x) / 2.0, (a.y + b.y) / 2.0};
        // A point by its offsets along and across the part from the middle.
        const auto p = [&](double along, double across) {
            return Point{middle.x + u.x * along * k + n.x * across * k, middle.y + u.y * along * k + n.y * across * k};
        };
        const double body = part.kind == Component::wire ? 0.0 : std::min(22.0, length / k / 2.0 - 1.0);
        const auto leads = [&](double half) {
            line(scene, {a, p(-half, 0)}, ink);
            line(scene, {p(half, 0), b}, ink);
        };
        const double s = std::max(body, 1.0) / 22.0;
        switch (part.kind) {
            case Component::wire: line(scene, {a, b}, ink); break;
            case Component::resistor: {
                leads(body);
                std::vector<Point> zig{p(-body, 0)};
                for (int i = 0; i < 6; ++i) {
                    zig.push_back(p(-body + body * (2 * i + 1) / 6.0, i % 2 == 0 ? 8.0 * s : -8.0 * s));
                }
                zig.push_back(p(body, 0));
                line(scene, std::move(zig), ink);
                break;
            }
            case Component::capacitor:
                leads(5.0 * s);
                line(scene, {p(-5 * s, 13 * s), p(-5 * s, -13 * s)}, ink);
                line(scene, {p(5 * s, 13 * s), p(5 * s, -13 * s)}, ink);
                break;
            case Component::inductor: {
                leads(body);
                Path coil;
                coil.style = ink;
                coil.move_to(p(-body, 0));
                for (int i = 0; i < 4; ++i) {
                    const double from = -body + body * i / 2.0;
                    const double to = from + body / 2.0;
                    coil.cubic_to(p(from, 11 * s), p(to, 11 * s), p(to, 0));
                }
                scene.add(std::move(coil));
                break;
            }
            case Component::voltage_source:
            case Component::current_source:
                leads(15.0 * s);
                scene.add(Circle{middle, 15.0 * s * k, ink});
                if (part.kind == Component::voltage_source) {
                    // The end b is positive.
                    line(scene, {p(4 * s, 0), p(10 * s, 0)}, ink);
                    line(scene, {p(7 * s, -3 * s), p(7 * s, 3 * s)}, ink);
                    line(scene, {p(-7 * s, -3 * s), p(-7 * s, 3 * s)}, ink);
                } else {
                    line(scene, {p(-9 * s, 0), p(5 * s, 0)}, ink);
                    arrow_head(scene, p(10 * s, 0), p(0, 0), 7.0 * s * k, colors.ink);
                }
                break;
            case Component::diode:
                leads(8.0 * s);
                scene.add(Polygon{.points = {p(-8 * s, 9 * s), p(-8 * s, -9 * s), p(8 * s, 0)},
                                  .style = Style::filled(colors.ink)});
                line(scene, {p(8 * s, 9 * s), p(8 * s, -9 * s)}, ink);
                break;
            case Component::toggle:
                leads(14.0 * s);
                line(scene, {p(-14 * s, 0), p(11 * s, 13 * s)}, ink);
                scene.add(Circle{p(-14 * s, 0), 2.5 * k, Style::filled(colors.ink)});
                scene.add(Circle{p(14 * s, 0), 2.5 * k, Style::filled(colors.ink)});
                break;
            case Component::ground: break;
        }
        if (!part.label.empty()) {
            const double lx = n.x * 20.0 * k;
            const Anchor anchor = lx > 5.0 ? Anchor::start : lx < -5.0 ? Anchor::end : Anchor::middle;
            text(scene, {middle.x + lx, middle.y + n.y * 22.0 * k + 4.0 * k}, part.label, 12.0 * k, colors.ink, anchor,
                 90.0 * k);
        }
    }
    for (const auto& [point, count] : ends) {
        if (count >= 3) {
            scene.add(Circle{at({point.first, point.second}), 3.5 * k, Style::filled(colors.ink)});
        }
    }
    return std::move(sheet.scene);
}

// --- Venn ---------------------------------------------------------------------------

auto venn(std::span<const std::string> names, std::span<const std::string> regions, const Options& options)
    -> Result<Scene> {
    const bool two = names.size() == 2 && regions.size() == 3;
    const bool three = names.size() == 3 && regions.size() == 7;
    if (!two && !three) {
        return make_error<Scene>(MathError::domain_error);
    }
    Page sheet = page(440.0, three ? 410.0 : 270.0, options);
    const Theme colors = theme(options.dark);
    constexpr double r = 115.0;
    const std::vector<Point> centres =
        two ? std::vector<Point>{{155, 150}, {285, 150}} : std::vector<Point>{{155, 148}, {285, 148}, {220, 260}};
    for (std::size_t i = 0; i < centres.size(); ++i) {
        const Color c = series(i);
        sheet.scene.add(Circle{sheet.at(centres[i]), r,
                               {.fill = Color{c.r, c.g, c.b, 60}, .stroke = c, .width = 1.8, .dash = {}}});
    }
    // Where the text of each membership goes, by its bits.
    const std::vector<Point> places =
        two ? std::vector<Point>{{105, 150}, {335, 150}, {220, 150}}
            : std::vector<Point>{{105, 128}, {335, 128}, {220, 108}, {220, 320}, {156, 228}, {284, 228}, {220, 188}};
    for (std::size_t i = 0; i < regions.size(); ++i) {
        const Point p = sheet.at(places[i]);
        text(sheet.scene, {p.x, p.y + 5.0}, regions[i], 14.0, colors.ink, Anchor::middle, 60.0);
    }
    const std::vector<Point> titles =
        two ? std::vector<Point>{{110, 22}, {330, 22}} : std::vector<Point>{{90, 24}, {350, 24}, {220, 396}};
    for (std::size_t i = 0; i < names.size(); ++i) {
        text(sheet.scene, sheet.at(titles[i]), names[i], 14.0, colors.ink, Anchor::middle, 170.0);
    }
    return std::move(sheet.scene);
}

// --- Gantt ---------------------------------------------------------------------------

auto gantt(std::span<const Task> tasks, const Options& options) -> Result<Scene> {
    if (tasks.size() > 150) {
        return make_error<Scene>(MathError::not_implemented);
    }
    if (tasks.empty() || !std::ranges::all_of(tasks, [](const Task& t) {
            return usable(t.start) && usable(t.duration) && t.duration >= 0.0;
        })) {
        return make_error<Scene>(MathError::domain_error);
    }
    double lo = tasks.front().start;
    double hi = lo;
    double names = 30.0;
    for (const Task& t : tasks) {
        lo = std::min(lo, t.start);
        hi = std::max(hi, t.start + t.duration);
        names = std::max(names, std::min(graphics::text_width(t.name, 12.0), 180.0));
    }
    if (!(hi - lo >= std::max(1e-9, std::max(std::abs(lo), std::abs(hi)) * 1e-9))) {
        hi = lo + std::max(1.0, std::abs(lo) * 1e-6);
    }
    constexpr double wide = 520.0;
    constexpr double row = 26.0;
    const double left = names + 12.0;
    const auto rows = static_cast<double>(tasks.size());
    Page sheet = page(left + wide + 30.0, rows * row + 28.0, options);
    const Theme colors = theme(options.dark);
    const double k = sheet.scale;
    const auto x = [&](double v) { return left + (v - lo) / (hi - lo) * wide; };
    // Ticks at multiples of a round step inside the range.
    const double raw = (hi - lo) / 6.0;
    const double power = std::pow(10.0, std::floor(std::log10(raw)));
    const double step = power * (raw / power < 1.5 ? 1.0 : raw / power < 3.5 ? 2.0 : raw / power < 7.5 ? 5.0 : 10.0);
    for (double i = std::ceil(lo / step - 1e-9); i * step <= hi + step * 1e-9; i += 1.0) {
        const Point top = sheet.at({x(i * step), 0.0});
        const Point bottom = sheet.at({x(i * step), rows * row});
        line(sheet.scene, {top, bottom}, Style::stroked(colors.fill, 1.0 * k));
        text(sheet.scene, {bottom.x, bottom.y + 17.0 * k}, std::format("{:.6g}", i * step + 0.0), 11.0 * k, colors.ink,
             Anchor::middle, 70.0 * k);
    }
    double y = 0.0;
    for (const Task& t : tasks) {
        const Point a = sheet.at({x(t.start), y + 5.0});
        const Point b = sheet.at({x(t.start + t.duration), y + row - 5.0});
        if (t.duration > 0.0) {
            sheet.scene.add(rectangle(a.x, a.y, std::max(b.x, a.x + 1.0), b.y, Style::filled(series(0))));
        } else {
            // A milestone.
            const Point c{a.x, (a.y + b.y) / 2.0};
            sheet.scene.add(Polygon{.points = {{c.x, c.y - 8 * k}, {c.x + 8 * k, c.y}, {c.x, c.y + 8 * k},
                                               {c.x - 8 * k, c.y}},
                                    .style = Style::filled(series(1))});
        }
        const Point name = sheet.at({names, y + row / 2.0 + 4.0});
        text(sheet.scene, name, t.name, 12.0 * k, colors.ink, Anchor::end, 180.0 * k);
        y += row;
    }
    line(sheet.scene, {sheet.at({left, 0.0}), sheet.at({left, rows * row}), sheet.at({left + wide, rows * row})},
         Style::stroked(colors.ink, 1.0 * k));
    return std::move(sheet.scene);
}

// --- Tree map ------------------------------------------------------------------------

auto treemap(std::span<const double> values, std::span<const std::string> names, const Options& options)
    -> Result<Scene> {
    if (values.size() > 1000) {
        return make_error<Scene>(MathError::not_implemented);
    }
    if (values.empty() || (!names.empty() && names.size() != values.size()) ||
        !std::ranges::all_of(values, [](double v) { return v >= 0.0 && v <= 1e300; }) ||
        !(std::ranges::max(values) > 0.0)) {
        return make_error<Scene>(MathError::domain_error);
    }
    constexpr double wide = 560.0;
    constexpr double high = 360.0;
    const double largest = std::ranges::max(values);
    double total = 0.0;
    for (const double v : values) {
        total += v / largest;
    }
    std::vector<std::pair<double, std::size_t>> areas;  // largest first
    for (std::size_t i = 0; i < values.size(); ++i) {
        const double area = values[i] / largest / total * wide * high;
        if (area > 1e-6) {
            areas.emplace_back(area, i);
        }
    }
    std::ranges::stable_sort(areas, std::ranges::greater{}, &std::pair<double, std::size_t>::first);
    Page sheet = page(wide, high, options);
    const Theme colors = theme(options.dark);
    graphics::Rect free{0, 0, wide, high};
    std::size_t next = 0;
    while (next < areas.size()) {
        const double side = std::max(std::min(free.width, free.height), 1e-9);
        // Take rectangles into the row while the worst of their shapes improves.
        double sum = 0.0;
        double worst = std::numeric_limits<double>::infinity();
        std::size_t end = next;
        while (end < areas.size()) {
            const double grown = sum + areas[end].first;
            const double s2 = side * side;
            const double shape = std::max(s2 * areas[next].first / (grown * grown), grown * grown / (s2 * areas[end].first));
            if (shape > worst) {
                break;
            }
            worst = shape;
            sum = grown;
            ++end;
        }
        const double thick = sum / side;
        const bool upright = free.width >= free.height;  // the row is a column at the left
        double along = 0.0;
        for (std::size_t i = next; i < end; ++i) {
            const double extent = areas[i].first / std::max(thick, 1e-12);
            const graphics::Rect cell = upright ? graphics::Rect{free.x, free.y + along, thick, extent}
                                                : graphics::Rect{free.x + along, free.y, extent, thick};
            along += extent;
            const std::size_t index = areas[i].second;
            const Color fill = series(index);
            const Point a = sheet.at({cell.x, cell.y});
            const Point b = sheet.at({cell.x + cell.width, cell.y + cell.height});
            sheet.scene.add(rectangle(a.x, a.y, b.x, b.y,
                                      {.fill = fill, .stroke = colors.background, .width = 2.0, .dash = {}}));
            const std::string name = names.empty() ? std::format("{:.6g}", values[index]) : names[index];
            if (b.x - a.x >= 30.0 && b.y - a.y >= 18.0) {
                text(sheet.scene, {(a.x + b.x) / 2.0, (a.y + b.y) / 2.0 + 4.0}, name, 12.0, contrast(fill),
                     Anchor::middle, b.x - a.x - 6.0);
            }
        }
        if (upright) {
            free = {free.x + thick, free.y, std::max(free.width - thick, 0.0), free.height};
        } else {
            free = {free.x, free.y + thick, free.width, std::max(free.height - thick, 0.0)};
        }
        next = end;
    }
    return std::move(sheet.scene);
}

// --- Sankey ---------------------------------------------------------------------------

auto sankey(std::span<const std::string> names, std::span<const Flow> flows, const Options& options)
    -> Result<Scene> {
    if (names.size() > 100 || flows.size() > 300) {
        return make_error<Scene>(MathError::not_implemented);
    }
    if (flows.empty() || !std::ranges::all_of(flows, [&](const Flow& f) {
            return f.from < names.size() && f.to < names.size() && f.from != f.to && f.value > 0.0 && f.value <= 1e300;
        })) {
        return make_error<Scene>(MathError::domain_error);
    }
    std::vector<std::pair<std::size_t, std::size_t>> arrows;
    for (const Flow& f : flows) {
        arrows.emplace_back(f.from, f.to);
    }
    const std::vector<std::size_t> column = layers_of(names.size(), arrows);
    // A cycle leaves some arrow that does not go forward.
    if (std::ranges::any_of(flows, [&](const Flow& f) { return column[f.from] >= column[f.to]; })) {
        return make_error<Scene>(MathError::domain_error);
    }
    double most = 0.0;
    for (const Flow& f : flows) {
        most = std::max(most, f.value);
    }
    std::vector<double> in(names.size(), 0.0);
    std::vector<double> out(names.size(), 0.0);
    for (const Flow& f : flows) {
        out[f.from] += f.value / most;
        in[f.to] += f.value / most;
    }
    const std::size_t columns = std::ranges::max(column) + 1;
    std::vector<double> sum(columns, 0.0);
    std::vector<double> count(columns, 0.0);
    for (std::size_t i = 0; i < names.size(); ++i) {
        sum[column[i]] += std::max(in[i], out[i]);
        count[column[i]] += 1.0;
    }
    constexpr double high = 380.0;
    constexpr double pad = 14.0;
    const double span = 150.0;
    double unit = std::numeric_limits<double>::infinity();
    double tallest = high;
    for (std::size_t c = 0; c < columns; ++c) {
        tallest = std::max(tallest, count[c] * (pad + 4.0));
    }
    for (std::size_t c = 0; c < columns; ++c) {
        if (sum[c] > 0.0) {
            unit = std::min(unit, (tallest - count[c] * pad) / sum[c]);
        }
    }
    constexpr double edge = 90.0;  // room for names at both sides
    Page sheet = page(static_cast<double>(columns - 1) * span + 16.0 + 2.0 * edge, tallest, options);
    const Theme colors = theme(options.dark);
    const double k = sheet.scale;
    std::vector<Point> top(names.size());
    std::vector<double> filled(columns, 0.0);
    for (std::size_t i = 0; i < names.size(); ++i) {
        top[i] = {edge + static_cast<double>(column[i]) * span, filled[column[i]]};
        filled[column[i]] += std::max(in[i], out[i]) * unit + pad;
    }
    std::vector<double> leaving(names.size(), 0.0);
    std::vector<double> arriving(names.size(), 0.0);
    for (const Flow& f : flows) {
        const double w = f.value / most * unit;
        const Point a{top[f.from].x + 16.0, top[f.from].y + leaving[f.from]};
        const Point b{top[f.to].x, top[f.to].y + arriving[f.to]};
        leaving[f.from] += w;
        arriving[f.to] += w;
        const double mid = (a.x + b.x) / 2.0;
        const Color c = series(f.from);
        Path ribbon;
        ribbon.style = Style::filled({c.r, c.g, c.b, 110});
        ribbon.move_to(sheet.at(a))
            .cubic_to(sheet.at({mid, a.y}), sheet.at({mid, b.y}), sheet.at(b))
            .line_to(sheet.at({b.x, b.y + w}))
            .cubic_to(sheet.at({mid, b.y + w}), sheet.at({mid, a.y + w}), sheet.at({a.x, a.y + w}))
            .close();
        sheet.scene.add(std::move(ribbon));
    }
    for (std::size_t i = 0; i < names.size(); ++i) {
        const double h = std::max(std::max(in[i], out[i]) * unit, 1.0);
        const Point a = sheet.at(top[i]);
        sheet.scene.add(rectangle(a.x, a.y, a.x + 16.0 * k, a.y + h * k, Style::filled(series(i))));
        const bool last = column[i] + 1 == columns && columns > 1;
        const bool first = column[i] == 0;
        const Point label_at = sheet.at({top[i].x + (first ? -6.0 : 22.0), top[i].y + h / 2.0 + 4.0});
        text(sheet.scene, label_at, names[i], 12.0 * k, colors.ink, first ? Anchor::end : Anchor::start,
             (first || last ? edge - 10.0 : span - 30.0) * k);
    }
    return std::move(sheet.scene);
}

}  // namespace nimblecas::diagram
