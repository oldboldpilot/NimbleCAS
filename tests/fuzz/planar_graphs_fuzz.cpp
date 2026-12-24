// Fuzz tests for nimblecas.planar_graphs (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Drawings are checked segment by segment in integers, and against the rotation they must show; the dual
// is checked by its own dual; outerplanar graphs against a search over all orders.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_graphs;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.planar_graphs;

using namespace nimblecas;
using namespace nimblecas::planar_graphs;
using fuzz::GraphShape;
using fuzz::GraphSpace;
using fuzz::verdict;

namespace {

auto turn(GridPoint a, GridPoint b, GridPoint c) -> std::int64_t {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}
auto between(GridPoint a, GridPoint b, GridPoint c) -> bool {
    return turn(a, b, c) == 0 && std::min(a, b) <= c && c <= std::max(a, b);
}
auto collide(GridPoint a, GridPoint b, GridPoint c, GridPoint d) -> bool {
    const auto inside = [](GridPoint p, GridPoint q, GridPoint r) { return r != p && r != q && between(p, q, r); };
    const auto sign = [](std::int64_t v) { return (v > 0) - (v < 0); };
    return inside(a, b, c) || inside(a, b, d) || inside(c, d, a) || inside(c, d, b) ||
           (sign(turn(a, b, c)) * sign(turn(a, b, d)) < 0 && sign(turn(c, d, a)) * sign(turn(c, d, b)) < 0);
}
auto other(const Edge& e, Vertex v) -> Vertex { return e.from == v ? e.to : e.from; }

// The edges at each vertex by their directions, clockwise, must be a turn of the rotation.
auto shows(const Graph& g, const std::vector<GridPoint>& at, const Rotation& rotation) -> bool {
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        auto order = rotation[v];
        const auto way = [&](EdgeId e) {
            const GridPoint p = at[other(g.edges()[e], v)];
            return -std::atan2(static_cast<double>(p.y - at[v].y), static_cast<double>(p.x - at[v].x));
        };
        if (order.empty()) {
            continue;
        }
        std::ranges::rotate(order, std::ranges::min_element(order, {}, way));
        if (!std::ranges::is_sorted(order, {}, way)) {
            return false;
        }
    }
    return true;
}
auto simple_part(const Graph& g) -> Graph {
    std::set<std::pair<Vertex, Vertex>> seen;
    std::vector<Edge> edges;
    for (const Edge& e : g.edges()) {
        if (e.from != e.to && seen.emplace(std::min(e.from, e.to), std::max(e.from, e.to)).second) {
            edges.push_back(e);
        }
    }
    return Graph::make(g.vertex_count(), std::move(edges)).value_or(Graph{});
}

auto straight(const Graph& any) -> fuzz::Verdict {
    const auto p = planarity(any);
    if (!p) { return "planarity gives an error"; }
    const auto at = planar_drawing(any);
    if (!p->planar) {
        return verdict(at == std::unexpected(MathError::domain_error), "a drawing of a graph that has none");
    }
    if (!at) {
        return "no drawing of a planar graph";
    }
    const Graph g = simple_part(any);
    const auto n = static_cast<std::int64_t>(g.vertex_count());
    if (std::set<GridPoint>(std::from_range, *at).size() != g.vertex_count()) {
        return "two vertices at one place";
    }
    if (n > 2 && std::ranges::any_of(*at, [n](GridPoint q) { return q.x < 0 || q.y < 0 || q.x > 2 * n - 4 || q.y > n - 2; })) {
        return "off the grid";
    }
    for (EdgeId e = 0; e < g.edge_count(); ++e) {
        for (EdgeId f = 0; f < e; ++f) {
            const Edge& a = g.edges()[e];
            const Edge& b = g.edges()[f];
            if (collide(at->at(a.from), at->at(a.to), at->at(b.from), at->at(b.to))) {
                return "edges cross";
            }
        }
    }
    return planarity(g).transform([&](const auto& value) -> fuzz::Verdict { return verdict(shows(g, *at, value.rotation), "not the rotation"); }).value_or(fuzz::Verdict{"planarity gives an error"});
}

// Whether some renaming takes the ends of each edge of g to those of the same edge of h; the first edge
// that way or turned around. g is connected.
auto same_places(const Graph& g, const Graph& h, bool turned) -> bool {
    if (g.edge_count() == 0) {
        return true;
    }
    std::vector<std::optional<Vertex>> name(g.vertex_count());
    const Edge& first = h.edges().front();
    name[g.edges().front().from] = turned ? first.to : first.from;
    for (std::size_t round = 0; round < g.vertex_count(); ++round) {
        for (EdgeId e = 0; e < g.edge_count(); ++e) {
            const Edge& x = g.edges()[e];
            const Edge& y = h.edges()[e];
            for (const auto& [u, v] : {std::pair{x.from, x.to}, std::pair{x.to, x.from}}) {
                if (name[u]) {
                    if (*name[u] != y.from && *name[u] != y.to) {
                        return false;
                    }
                    const Vertex w = other(y, *name[u]);
                    if (name[v].value_or(w) != w) {
                        return false;
                    }
                    name[v] = w;
                }
            }
        }
    }
    return std::set<std::optional<Vertex>>(std::from_range, name).size() == g.vertex_count();
}

// The orders of a rotation without the names of the vertices and without a beginning.
auto rings(const Rotation& rotation) -> std::multiset<std::vector<EdgeId>> {
    std::multiset<std::vector<EdgeId>> out;
    for (auto ring : rotation) {
        auto least = ring;
        for (std::size_t i = 0; i < ring.size(); ++i) {
            std::ranges::rotate(ring, std::next(ring.begin()));
            least = std::min(least, ring);
        }
        out.insert(std::move(least));
    }
    return out;
}

auto dual_twice(const Graph& g) -> fuzz::Verdict {
    const auto p = planarity(g);
    if (!p) { return "planarity gives an error"; }
    if (!p->planar || connected_components(g)->count != 1) {
        return fuzz::skip();
    }
    const auto d = dual_graph(g, p->rotation);
    if (!d) {
        return "no dual";
    }
    if (rotation_genus(d->graph, d->rotation) != std::size_t{0}) {
        return "the dual has crossings";
    }
    const auto back = dual_graph(d->graph, d->rotation);
    if (!back || back->graph.vertex_count() != g.vertex_count()) {
        return "the dual of the dual has another size";
    }
    // Edge e must join the same two vertices again, under one renaming.
    for (std::size_t e = 0; e < g.edge_count(); ++e) {
        if (g.edges()[e].weight != back->graph.edges()[e].weight) {
            return "a weight is lost";
        }
    }
    // Around a vertex, the dual walks with it on the left: against the clock.
    Rotation walks;
    for (const FaceWalk& f : back->faces) {
        walks.emplace_back(std::from_range, f.edges | std::views::reverse);
    }
    if (rings(p->rotation) != rings(walks) || rings(p->rotation) != rings(back->rotation)) {
        return "turned the other way";
    }
    return verdict(same_places(g, back->graph, false) || same_places(g, back->graph, true), "edges are at other vertices");
}

// Any orders at the vertices: every edge is on two sides, and Euler's formula gives an integer.
auto walks(const Graph& g, std::int64_t seed) -> fuzz::Verdict {
    Rotation around(g.vertex_count());
    for (const std::size_t half : fuzz::permutation_of(2 * g.edge_count(), static_cast<std::uint64_t>(seed))) {
        const EdgeId e = half / 2;
        around[half % 2 == 0 ? g.edges()[e].from : g.edges()[e].to].push_back(e);
    }
    const auto all = faces(g, around);
    if (!all) {
        return "refused";
    }
    std::vector<std::size_t> times(g.edge_count(), 0);
    for (const FaceWalk& f : *all) {
        if (f.edges.empty() ? f.vertices.size() != 1 : f.vertices.size() != f.edges.size()) {
            return "sizes";
        }
        for (std::size_t i = 0; i < f.edges.size(); ++i) {
            const std::size_t j = (i + 1) % f.edges.size();
            const Edge& e = g.edges()[f.edges[i]];
            ++times[f.edges[i]];
            if (std::minmax({e.from, e.to}) != std::minmax({f.vertices[i], f.vertices[j]})) {
                return "not a walk";
            }
        }
    }
    if (std::ranges::any_of(times, [](std::size_t k) { return k != 2; })) {
        return "an edge has two sides";
    }
    const auto handles = rotation_genus(g, around);
    if (!handles) { return "rotation_genus gives an error"; }
    const std::size_t parts = connected_components(g)->count;
    return verdict(g.vertex_count() + all->size() + 2 * *handles == g.edge_count() + 2 * parts, "Euler's formula");
}

// Forces of any kind, drawn ones too, leave a drawing without crossings one without crossings.
auto forces_make_no_crossing(const Graph& any, std::int64_t seed) -> fuzz::Verdict {
    const auto simple = Graph::make(any.vertex_count(), [&] {
        std::map<std::pair<Vertex, Vertex>, Edge> once;
        for (const Edge& e : any.edges()) {
            if (e.from != e.to) {
                once.emplace(std::minmax(e.from, e.to), Edge{e.from, e.to, 1});
            }
        }
        return once | std::views::values | std::ranges::to<std::vector>();
    }(), Directedness::undirected);
    const auto grid = simple.and_then([](const Graph& g) { return planar_drawing(g); });
    if (!simple || !grid) {
        return fuzz::skip();
    }
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    Relaxation how{.length = 5.0 + s.unit() * 50.0, .rounds = static_cast<int>(s.below(60))};
    if (s.chance(0.5)) {
        how.more = [&s](const Places&, Places& force) { std::ranges::generate(force, [&s] {
            const double x = (s.unit() - 0.5) * 1e4;
            return std::pair{x, (s.unit() - 0.5) * 1e4};
        }); };
    }
    Places places;
    std::ranges::transform(*grid, std::back_inserter(places), [](const GridPoint& p) { return std::pair{10.0 * static_cast<double>(p.x), 10.0 * static_cast<double>(p.y)}; });
    return relaxed_drawing(*simple, places, how)
        .transform([&](const Places& at) -> fuzz::Verdict {
            const auto turn = [&](Vertex a, Vertex b, Vertex c) {
                const double left = (at[b].first - at[a].first) * (at[c].second - at[a].second);
                const double right = (at[b].second - at[a].second) * (at[c].first - at[a].first);
                return left > right ? 1 : left < right ? -1 : 0;
            };
            const auto edges = simple->edges();
            for (std::size_t i = 0; i < edges.size(); ++i) {
                for (std::size_t j = i + 1; j < edges.size(); ++j) {
                    const auto [a, b] = std::pair{edges[i].from, edges[i].to};
                    const auto [c, d] = std::pair{edges[j].from, edges[j].to};
                    const bool apart = a != c && a != d && b != c && b != d;
                    if (apart && turn(a, b, c) * turn(a, b, d) < 0 && turn(c, d, a) * turn(c, d, b) < 0) {
                        return std::format("the edges {}-{} and {}-{} cross", a, b, c, d);
                    }
                }
            }
            return fuzz::pass();
        })
        .value_or("refused");
}

auto barycentric(const Graph& g) -> fuzz::Verdict {
    const auto whole = triangulated(g);
    if (!whole) {
        return "a planar graph has a triangulation";
    }
    if (whole->edge_count() != 3 * g.vertex_count() - 6 || simple_part(*whole) != *whole) {
        return "not a triangulation";
    }
    const auto planarity_result = planarity(*whole);
    if (!planarity_result) { return "planarity gives an error"; }
    if (!planarity_result->planar ||
        !std::ranges::equal(whole->edges().first(g.edge_count()), g.edges())) {
        return "not a triangulation";
    }
    const auto at = convex_drawing(*whole);
    if (!at) {
        // Nested triangles shrink geometrically, and the margin is reached at some depth.
        return verdict(at == std::unexpected(MathError::not_implemented) && g.vertex_count() > 12, "a triangulation has a convex drawing");
    }
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        double x = 0.0;
        double y = 0.0;
        double k = 0.0;
        for (const Edge& e : whole->edges()) {
            if (e.from == v || e.to == v) {
                x += at->at(other(e, v)).first;
                y += at->at(other(e, v)).second;
                k += 1.0;
            }
        }
        const auto [px, py] = at->at(v);
        if (std::hypot(px, py) < 1.0 - 1e-9 && std::hypot(px - x / k, py - y / k) > 1e-12) {
            return "not at the mean of the neighbours";
        }
    }
    return fuzz::pass();
}

auto crossing_free(const Graph& g, const std::vector<Vertex>& order) -> bool {
    std::vector<std::size_t> place(order.size(), 0);
    for (std::size_t i = 0; i < order.size(); ++i) {
        place[order[i]] = i;
    }
    for (const Edge& e : g.edges()) {
        const auto [a, b] = std::minmax({place[e.from], place[e.to]});
        for (const Edge& f : g.edges()) {
            const auto [c, d] = std::minmax({place[f.from], place[f.to]});
            if (a < c && c < b && b < d) {
                return false;
            }
        }
    }
    return true;
}
auto on_a_circle(const Graph& g) -> fuzz::Verdict {
    const auto found = outerplanar_order(g);
    if (!found) {
        return "failed";
    }
    if (*found) {
        const std::set<Vertex> all(std::from_range, **found);
        return verdict(all.size() == g.vertex_count() && (*found)->size() == g.vertex_count() && crossing_free(g, **found), "edges cross in the circle");
    }
    std::vector<Vertex> order(std::from_range, std::views::iota(Vertex{0}, g.vertex_count()));
    do {
        if (crossing_free(g, order)) {
            return "there is an order";
        }
    } while (std::ranges::next_permutation(order).found);
    return fuzz::pass();
}

// Without a rotation, that of a plane drawing.
auto rotation_for(const Graph& g, const Rotation& r) -> Rotation {
    return r.empty() ? planarity(g).value_or(Planarity{}).rotation : r;
}

}  // namespace

auto main() -> int {
    const auto plain = fuzz::graphs({.most_vertices = 7, .most_edges = 12, .shape = GraphShape::either});
    const auto undirected = fuzz::graphs({.most_vertices = 8, .most_edges = 12, .weights = fuzz::integers(-3, 9)});
    const auto rotation = fuzz::vectors_of(fuzz::vectors_of(fuzz::mapped(fuzz::integers(0, 4), [](std::int64_t v) { return static_cast<EdgeId>(v); }), 0, 3), 0, 4);
    const auto tiny = fuzz::graphs({.most_vertices = 3, .most_edges = 3, .shape = GraphShape::either});
    return fuzz::Suite("nimblecas.planar_graphs", 300)
        .function("faces", [](const Graph& g, const Rotation& r) { return faces(g, rotation_for(g, r)); }, tiny, rotation)
        .function("rotation_genus", [](const Graph& g, const Rotation& r) { return rotation_genus(g, rotation_for(g, r)); }, tiny, rotation)
        .function("dual_graph", [](const Graph& g, const Rotation& r) { return dual_graph(g, rotation_for(g, r)).transform([](const DualGraph& d) { return d.graph; }); }, tiny, rotation)
        .function("planar_drawing", planar_drawing, plain)
        .law("relaxed_drawing", forces_make_no_crossing, undirected, fuzz::integers(0, 1'000'000'000))
        .function("convex_drawing", [](const Graph& g, std::int64_t outer) { return convex_drawing(g, outer < 0 ? std::nullopt : std::optional{static_cast<std::size_t>(outer)}); },
                  fuzz::graphs({.most_vertices = 6, .most_edges = 15, .shape = GraphShape::undirected, .fewest_vertices = 3, .simple = true}), fuzz::integers(-3, 6))
        .function("triangulated", triangulated, plain)
        .function("outerplanar_order", outerplanar_order, plain)
        .law("straight", straight, undirected)
        .law("straight_planar", straight, fuzz::planar_graphs_of(40))
        .law("dual_twice", dual_twice, undirected)
        .law("dual_twice_planar", dual_twice, fuzz::planar_graphs_of(30))
        .law("walks", walks, undirected, fuzz::integers(0, 999'999))
        .law("barycentric", barycentric, fuzz::planar_graphs_of(20))
        .law("on_a_circle", on_a_circle, fuzz::graphs({.most_vertices = 6, .most_edges = 9}))
        .run();
}
