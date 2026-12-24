// Fuzz tests for nimblecas.diagram (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Diagrams are drawn from arbitrary networks, numbers and names. Either one is refused, or it is
// a sound SVG and PNG with every label on the page. Layouts put no two nodes on each other and
// end every edge on the outlines of its nodes; the text forms stay quoted.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.symbolic;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graphics;
import nimblecas.diagram;
import nimblecas.scene_fuzz;

using namespace nimblecas;
using namespace nimblecas::diagram;
using nimblecas::graphics::Scene;
using nimblecas::scene_fuzz::holds;
using nimblecas::scene_fuzz::sound_scene;

namespace {

auto words(fuzz::Source& s) -> std::string {
    constexpr std::array<std::string_view, 10> pieces{"node ", "<", "&", "\"", "\\", "\n", "|]", "\x02", "\xff",
                                                      "WWWWWWWWWW"};
    std::string out;
    const std::size_t count = s.chance(0.05) ? 60 : s.below(4);
    for (std::size_t i = 0; i < count; ++i) {
        out += pieces.at(s.below(10));
    }
    return out;
}

auto number(fuzz::Source& s) -> double {
    switch (s.below(30)) {
        case 0: return std::numeric_limits<double>::quiet_NaN();
        case 1: return s.chance(0.5) ? std::numeric_limits<double>::infinity() : -1e300;
        case 2: return 0.0;
        case 3: return 1e9;
        default: return std::floor(s.unit() * 20.0) / 2.0 - 3.0;
    }
}

auto network(fuzz::Source& s) -> Network {
    Network n;
    const std::size_t nodes = s.chance(0.1) ? s.below(3) : 1 + s.below(14);
    for (std::size_t i = 0; i < nodes; ++i) {
        n.nodes.push_back({words(s), static_cast<Shape>(s.below(7))});
    }
    const bool forest = s.chance(0.3);
    if (forest) {
        for (std::size_t i = 1; i < nodes; ++i) {
            if (s.chance(0.85)) {
                n.edges.push_back({s.below(i), i, s.chance(0.2) ? words(s) : ""});
            }
        }
    } else if (nodes > 0) {
        const std::size_t edges = s.below(22);
        for (std::size_t i = 0; i < edges; ++i) {
            const std::size_t from = s.below(nodes);
            n.edges.push_back({from, s.chance(0.01) ? nodes : s.below(nodes), s.chance(0.3) ? words(s) : "",
                               static_cast<Dash>(s.below(3))});
        }
    }
    n.directed = s.chance(0.7);
    return n;
}

// Is p on the outline of a node, to within a pixel?
auto on_outline(graphics::Point p, graphics::Point c, graphics::Point size, Shape shape) -> bool {
    const double dx = std::abs(p.x - c.x) / (size.x / 2.0);
    const double dy = std::abs(p.y - c.y) / (size.y / 2.0);
    const double reach = shape == Shape::ellipse || shape == Shape::circle || shape == Shape::double_circle
                             ? std::hypot(dx, dy)
                         : shape == Shape::diamond ? dx + dy
                                                   : std::max(dx, dy);
    return std::abs(reach - 1.0) < 0.1;
}

auto is_planar(const Network& n) -> bool {
    std::vector<nimblecas::Edge> edges;
    for (const diagram::Edge& e : n.edges) {
        edges.push_back({e.from, e.to, 1});
    }
    return Graph::make(n.nodes.size(), edges, Directedness::undirected)
        .and_then([](const Graph& g) { return planarity(g); })
        .transform([](const auto& p) { return p.planar; })
        .value_or(false);
}

using graphics::Point;
// On which side of the line from a to b the point c lies: 1, -1, or 0 when that is a matter of rounding.
auto turn(Point a, Point b, Point c) -> int {
    const double area = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
    return area > 1e-6 ? 1 : area < -1e-6 ? -1 : 0;
}
auto meet(Point a, Point b, Point c, Point d) -> bool { return turn(a, b, c) * turn(a, b, d) < 0 && turn(c, d, a) * turn(c, d, b) < 0; }
// Whether a segment passes through the inside of a box.
auto enters(Point a, Point b, Point c, Point size) -> bool {
    double low = 0.0;
    double high = 1.0;
    for (const auto& [from, to, lo, hi] : {std::tuple{a.x, b.x, c.x - size.x / 2, c.x + size.x / 2}, std::tuple{a.y, b.y, c.y - size.y / 2, c.y + size.y / 2}}) {
        if (from == to) {
            if (from <= lo || from >= hi) {
                return false;
            }
            continue;
        }
        const double s = (lo - from) / (to - from);
        const double t = (hi - from) / (to - from);
        low = std::max(low, std::min(s, t));
        high = std::min(high, std::max(s, t));
    }
    return low < high;
}
// No two edges cross and none passes through a node that is not its end.
auto drawn_flat(const Network& n, const Placement& p) -> fuzz::Verdict {
    struct Piece {
        std::size_t edge;
        Point a;
        Point b;
    };
    std::vector<Piece> pieces;
    for (std::size_t i = 0; i < p.routes.size(); ++i) {
        for (std::size_t k = 0; k + 1 < p.routes[i].size(); ++k) {
            pieces.push_back({i, p.routes[i][k], p.routes[i].at(k + 1)});
        }
    }
    for (std::size_t i = 0; i < pieces.size(); ++i) {
        for (std::size_t j = i + 1; j < pieces.size(); ++j) {
            if (meet(pieces[i].a, pieces[i].b, pieces[j].a, pieces[j].b)) {
                return std::format("edges {} and {} cross", pieces[i].edge, pieces[j].edge);
            }
        }
        for (std::size_t v = 0; v < n.nodes.size(); ++v) {
            const diagram::Edge& e = n.edges[pieces[i].edge];
            if (v != e.from && v != e.to && enters(pieces[i].a, pieces[i].b, p.centres[v], p.sizes[v])) {
                return std::format("edge {} passes through node {}", pieces[i].edge, v);
            }
        }
    }
    return fuzz::pass();
}

auto placements(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    const Network n = network(s);
    const auto layout = static_cast<Layout>(s.below(6));
    const auto p = place(n, layout);
    if (!p) {
        const bool missing = std::ranges::any_of(
            n.edges, [&](const diagram::Edge& e) { return e.from >= n.nodes.size() || e.to >= n.nodes.size(); });
        return holds(missing || layout == Layout::tree || (layout == Layout::planar && !is_planar(n)), "refused a good network");
    }
    if (p->centres.size() != n.nodes.size() || p->routes.size() != n.edges.size()) {
        return "something is missing";
    }
    for (std::size_t i = 0; i < n.nodes.size(); ++i) {
        const auto a = p->centres[i];
        const auto size = p->sizes[i];
        if (!(a.x - size.x / 2 >= -1e-6 && a.x + size.x / 2 <= p->width + 1e-6 && a.y - size.y / 2 >= -1e-6 &&
              a.y + size.y / 2 <= p->height + 1e-6)) {
            return "a node outside the drawing";
        }
        for (std::size_t j = i + 1; j < n.nodes.size(); ++j) {
            const auto b = p->centres[j];
            if (std::abs(a.x - b.x) < (size.x + p->sizes[j].x) / 2 - 1e-6 &&
                std::abs(a.y - b.y) < (size.y + p->sizes[j].y) / 2 - 1e-6) {
                return std::format("nodes {} and {} lie on each other", i, j);
            }
        }
    }
    for (const auto& [e, route] : std::views::zip(n.edges, p->routes)) {
        if (route.size() < 2 ||
            !on_outline(route.front(), p->centres[e.from], p->sizes[e.from], n.nodes[e.from].shape) ||
            !on_outline(route.back(), p->centres[e.to], p->sizes[e.to], n.nodes[e.to].shape)) {
            return "an edge that does not end at its nodes";
        }
    }
    if (layout == Layout::planar) {
        if (const auto bad = drawn_flat(n, *p)) {
            return bad;
        }
    }
    const auto again = place(n, layout);
    return holds(again && std::ranges::equal(again->centres, p->centres, [](auto a, auto b) {
                     return a.x == b.x && a.y == b.y;
                 }),
                 "the same input gave two placements");
}

// Edges are added as long as the graph stays planar; then it must be drawn, and flat.
auto planar_networks(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    Network n;
    const std::size_t nodes = 1 + s.below(12);
    for (std::size_t i = 0; i < nodes; ++i) {
        n.nodes.push_back({words(s), static_cast<Shape>(s.below(7))});
    }
    for (std::uint64_t k = s.below(40); k > 0; --k) {
        const std::size_t from = s.below(nodes);
        n.edges.push_back({from, s.below(nodes)});
        if (!is_planar(n)) {
            n.edges.pop_back();
        }
    }
    const auto p = place(n, Layout::planar);
    return p ? drawn_flat(n, *p) : fuzz::Verdict{std::format("refused with {}", to_string_view(p.error()))};
}

auto networks_draw(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    const Network n = network(s);
    const Options options{words(s), s.chance(0.5)};
    const auto layout = static_cast<Layout>(s.below(6));
    const auto first = draw(n, layout, options);
    const auto second = draw(n, layout, options);
    if (first && !(second && *first == *second)) {
        return "the same input gave two scenes";
    }
    return sound_scene(first);
}

// Quotes come in pairs and every line has its own.
auto text_forms(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    const Network n = network(s);
    const auto dot = to_dot(n);
    const auto mermaid = to_mermaid(n);
    if (!dot || !mermaid) {
        return dot.has_value() == mermaid.has_value() ? fuzz::skip() : fuzz::Verdict{"one form refused"};
    }
    const std::size_t lines = n.nodes.size() + n.edges.size();
    for (const std::string& out : {*dot, *mermaid}) {
        const bool is_dot = out.front() != 'f';
        if (static_cast<std::size_t>(std::ranges::count(out, '\n')) != lines + (is_dot ? 2 : 1)) {
            return "a label broke a line";
        }
        for (const auto line : std::views::split(out, '\n')) {
            bool quoted = false;
            bool escaped = false;
            for (const char c : line) {
                if (c == '"' && !escaped) {
                    quoted = !quoted;
                }
                escaped = is_dot && !escaped && c == '\\';
            }
            if (quoted) {
                return "a quote left open";
            }
        }
    }
    return fuzz::pass();
}

auto figures(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    const Options options{words(s), s.chance(0.5)};
    const std::size_t count = s.below(8);
    const auto names = [&](std::size_t n) {
        std::vector<std::string> out(n);
        std::ranges::generate(out, [&] { return words(s); });
        return out;
    };
    const auto index = [&] { return count == 0 || s.chance(0.02) ? count : s.below(count); };
    const auto point = [&] {
        const double x = number(s);
        return graphics::Point{x, number(s)};
    };
    switch (s.below(9)) {
        case 0: {
            std::vector<Transition> moves(s.below(10));
            std::ranges::generate(moves, [&] {
                const std::size_t from = index();
                return Transition{from, index(), words(s)};
            });
            const std::vector<std::size_t> accepting{index()};
            return sound_scene(state_machine(names(count), moves, index(), accepting, options));
        }
        case 1: {
            std::vector<Object> objects(count);
            std::ranges::generate(objects, [&] {
                const std::size_t row = s.below(4);
                return Object{words(s), row, s.below(4)};
            });
            std::vector<diagram::Edge> arrows(s.below(8));
            std::ranges::generate(arrows, [&] {
                const std::size_t from = index();
                return diagram::Edge{from, index(), words(s), static_cast<Dash>(s.below(3))};
            });
            return sound_scene(commutative_diagram(objects, arrows, options));
        }
        case 2: {
            std::vector<Block> blocks(count);
            std::ranges::generate(blocks, [&] {
                const std::size_t in = s.below(4);
                return Block{words(s), in, s.below(4)};
            });
            std::vector<Wire> wires(s.below(9));
            std::ranges::generate(wires, [&] {
                const std::size_t from = index();
                const std::size_t out = s.below(3);
                const std::size_t to = index();
                return Wire{from, out, to, s.below(3)};
            });
            return sound_scene(block_diagram(blocks, wires, options));
        }
        case 3: {
            std::vector<graphics::Point> vertices(count);
            std::ranges::generate(vertices, point);
            std::vector<Line> lines(s.below(7));
            std::ranges::generate(lines, [&] {
                const std::size_t from = index();
                const std::size_t to = index();
                const auto kind = static_cast<Propagator>(s.below(6));
                std::string label = words(s);
                return Line{from, to, kind, std::move(label), s.chance(0.5) ? 0.0 : number(s) / 3.0};
            });
            return sound_scene(feynman_diagram(vertices, lines, options));
        }
        case 4: {
            std::vector<Part> parts(count);
            std::ranges::generate(parts, [&] {
                const auto kind = static_cast<Component>(s.below(9));
                const auto a = point();
                const auto b = point();
                return Part{kind, a, b, words(s)};
            });
            return sound_scene(circuit_diagram(parts, options));
        }
        case 5: {
            const std::size_t sets = 2 + s.below(2);
            return sound_scene(venn(names(sets), names(sets == 2 ? 3 : 7), options));
        }
        case 6: {
            std::vector<Task> tasks(count);
            std::ranges::generate(tasks, [&] {
                std::string name = words(s);
                const double start = number(s);
                return Task{std::move(name), start, std::abs(number(s))};
            });
            return sound_scene(gantt(tasks, options));
        }
        case 7: {
            std::vector<double> values(count);
            std::ranges::generate(values, [&] { return std::abs(number(s)); });
            return sound_scene(treemap(values, names(s.chance(0.5) ? count : 0), options));
        }
        default: {
            std::vector<Flow> flows(s.below(10));
            std::ranges::generate(flows, [&] {
                const std::size_t a = index();
                const std::size_t b = index();
                const bool forward = a < b || s.chance(0.05);
                return Flow{forward ? a : b, forward ? b : a, std::abs(number(s))};
            });
            return sound_scene(sankey(names(count), flows, options));
        }
    }
}

// An expression tree has a node for every part and one edge fewer.
auto trees(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    Expr e = Expr::symbol("x");
    const std::size_t steps = s.below(20);
    for (std::size_t i = 0; i < steps; ++i) {
        const Expr leaf = Expr::integer(static_cast<std::int64_t>(s.below(100)));
        switch (s.below(4)) {
            case 0: e = Expr::sum({e, leaf, Expr::symbol("y")}); break;
            case 1: e = Expr::product({leaf, e}); break;
            case 2: e = Expr::power(e, leaf); break;
            default: e = Expr::apply("sin", {e}); break;
        }
    }
    const auto n = expression_tree(e);
    if (!n) {
        return n == std::unexpected(MathError::not_implemented) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    if (n->edges.size() + 1 != n->nodes.size()) {
        return "not a tree";
    }
    const auto drawn = draw(*n, Layout::tree);
    return drawn ? sound_scene(drawn) : fuzz::Verdict{"the tree does not draw"};
}

auto a_graph(std::int64_t vertices) -> Graph {
    return cycle_graph(static_cast<std::size_t>(vertices)).value_or(Graph{});
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::integers(0, std::numeric_limits<std::int64_t>::max());
    return fuzz::Suite("fuzz: nimblecas.diagram", 200)
        .law("planar_networks", planar_networks, seeds)
        .law("layouts_keep_nodes_apart_and_edges_joined", placements, seeds)
        .law("networks_draw_soundly", networks_draw, seeds)
        .law("text_forms_stay_quoted", text_forms, seeds)
        .law("figures_are_sound", figures, seeds)
        .law("expression_trees", trees, seeds)
        .function("place",
                  [](std::int64_t n) {
                      return place({.nodes = std::vector<Node>(static_cast<std::size_t>(n)), .edges = {}}, Layout::grid)
                          .transform([](const Placement& p) { return p.centres.size(); });
                  },
                  fuzz::integers(0, 50))
        .function("draw",
                  [](std::int64_t n) {
                      return draw(network_of(a_graph(n)).value_or(Network{})).transform([](const Scene& s) {
                          return s.elements.size();
                      });
                  },
                  fuzz::integers(3, 12))
        .function("network_of",
                  [](std::int64_t n) { return network_of(a_graph(n)).transform([](const Network& x) { return x.edges.size(); }); },
                  fuzz::integers(3, 50))
        .function("expression_tree",
                  [](std::int64_t n) {
                      return expression_tree(Expr::integer(n)).transform([](const Network& x) { return x.nodes.size(); });
                  },
                  fuzz::integers(-100, 100))
        .function("to_dot", [](std::int64_t n) { return to_dot(network_of(a_graph(n)).value_or(Network{})); },
                  fuzz::integers(3, 12))
        .function("to_mermaid", [](std::int64_t n) { return to_mermaid(network_of(a_graph(n)).value_or(Network{})); },
                  fuzz::integers(3, 12))
        .function("state_machine",
                  [](std::int64_t start) {
                      const std::vector<std::string> states{"a", "b"};
                      return state_machine(states, {}, static_cast<std::size_t>(start), {})
                          .transform([](const Scene& s) { return s.elements.size(); });
                  },
                  fuzz::integers(0, 4))
        .function("commutative_diagram",
                  [](std::int64_t row) {
                      const std::vector<Object> one{{"A", static_cast<std::size_t>(row), 0}};
                      return commutative_diagram(one, {}).transform([](const Scene& s) { return s.elements.size(); });
                  },
                  fuzz::integers(0, 20))
        .function("block_diagram",
                  [](std::int64_t ports) {
                      const std::vector<Block> one{{"A", static_cast<std::size_t>(ports), 1}};
                      return block_diagram(one, {}).transform([](const Scene& s) { return s.elements.size(); });
                  },
                  fuzz::integers(0, 20))
        .function("feynman_diagram",
                  [](double x) {
                      const std::vector<graphics::Point> two{{0, 0}, {x, 1}};
                      const std::vector<Line> line{{0, 1}};
                      return feynman_diagram(two, line).transform([](const Scene& s) { return s.elements.size(); });
                  },
                  fuzz::any_real())
        .function("circuit_diagram",
                  [](double x) {
                      const std::vector<Part> one{{Component::resistor, {0, 0}, {x, 0}, "R"}};
                      return circuit_diagram(one).transform([](const Scene& s) { return s.elements.size(); });
                  },
                  fuzz::any_real())
        .function("venn",
                  [](const std::string& a) {
                      const std::vector<std::string> names{a, a};
                      const std::vector<std::string> regions{a, a, a};
                      return venn(names, regions).transform([](const Scene& s) { return s.elements.size(); });
                  },
                  fuzz::any_string(20))
        .function("gantt",
                  [](double start, double duration) {
                      const std::vector<Task> one{{"t", start, duration}};
                      return gantt(one).transform([](const Scene& s) { return s.elements.size(); });
                  },
                  fuzz::any_real(), fuzz::any_real())
        .function("treemap",
                  [](const std::vector<double>& v) {
                      return treemap(v, {}).transform([](const Scene& s) { return s.elements.size(); });
                  },
                  fuzz::vectors_of(fuzz::any_real(), 0, 12))
        .function("sankey",
                  [](double v) {
                      const std::vector<std::string> names{"a", "b"};
                      const std::vector<Flow> flow{{0, 1, v}};
                      return sankey(names, flow).transform([](const Scene& s) { return s.elements.size(); });
                  },
                  fuzz::any_real())
        .run();
}
