// Fuzz tests for nimblecas.graph_algorithms (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Every answer is checked by its certificate where it has one, against exhaustive search on
// graphs small enough for it, and against a different algorithm where there is one.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.graph;
import nimblecas.graph_algorithms;

using namespace nimblecas;

namespace {

constexpr auto kMax = std::numeric_limits<std::int64_t>::max();
constexpr auto kMin = std::numeric_limits<std::int64_t>::min();

using Weights = fuzz::Domain<std::int64_t>;
using Longs = std::vector<std::int64_t>;
using Vertices = std::vector<Vertex>;
using EdgeIds = std::vector<EdgeId>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto index(std::int64_t v) -> std::size_t { return static_cast<std::size_t>(v); }

// --- Domains -----------------------------------------------------------------------

auto direction(const Graph& g) -> Directedness {
    return g.is_directed() ? Directedness::directed : Directedness::undirected;
}

// Fewer edges, fewer vertices, plainer weights.
auto smaller(const Graph& g) -> std::vector<Graph> {
    std::vector<Graph> out;
    const std::vector<Edge> edges(g.edges().begin(), g.edges().end());
    const std::size_t n = g.vertex_count();
    for (std::size_t i = 0; i < edges.size(); ++i) {
        auto fewer = edges;
        fewer.erase(std::next(fewer.begin(), static_cast<std::ptrdiff_t>(i)));
        out.push_back(Graph::make(n, std::move(fewer), direction(g)).value());
    }
    if (n > 0) {
        if (auto less = Graph::make(n - 1, edges, direction(g))) {
            out.push_back(*std::move(less));
        }
    }
    for (std::size_t i = 0; i < edges.size(); ++i) {
        if (edges[i].weight != 1) {
            auto plainer = edges;
            plainer[i].weight = 1;
            out.push_back(Graph::make(n, std::move(plainer), direction(g)).value());
        }
    }
    return out;
}

enum class Shape : std::uint8_t { undirected, directed, either, acyclic };

// Up to max_n vertices and max_m edges; loops and parallel edges happen.
auto graphs(std::size_t max_n, std::size_t max_m, Shape shape, Weights weights = fuzz::integers(0, 9),
            std::size_t min_n = 1) -> fuzz::Domain<Graph> {
    return {.draw =
                [=](fuzz::Source& s) {
                    const std::size_t n = min_n + s.below(max_n - min_n + 1);
                    const std::size_t m = n == 0 ? 0 : s.below(max_m + 1);
                    std::vector<Edge> edges;
                    for (std::size_t i = 0; i < m; ++i) {
                        const std::size_t u = s.below(n);
                        const std::size_t v = s.below(n);
                        if (shape != Shape::acyclic) {
                            edges.push_back({u, v, weights.draw(s)});
                        } else if (u != v) {  // the order of the ids is not the topological one
                            const auto place = [n](Vertex x) { return (x * 5 + 2) % n + x * 100 % 7; };
                            const bool up = std::pair{place(u), u} < std::pair{place(v), v};
                            edges.push_back({up ? u : v, up ? v : u, weights.draw(s)});
                        }
                    }
                    const bool directed = shape == Shape::directed || shape == Shape::acyclic ||
                                          (shape == Shape::either && s.chance(0.5));
                    return Graph::make(n, std::move(edges),
                                       directed ? Directedness::directed : Directedness::undirected)
                        .value();
                },
            .simpler = smaller};
}

// Weights at the ends of int64 now and then, where sums overflow.
auto wild_weights() -> Weights {
    return fuzz::mixed(fuzz::integers(-4, 9),
                       fuzz::one_of(std::vector<std::int64_t>{kMin, kMin + 1, kMaxTotalWeight / 2,
                                                              kMaxTotalWeight, kMaxTotalWeight + 1, kMax}),
                       0.1);
}

// --- Exhaustive search -----------------------------------------------------------------

struct Step {
    EdgeId edge;
    Vertex to;
};
auto steps(const Graph& g, Vertex v) -> std::vector<Step> {
    std::vector<Step> out;
    for (EdgeId id = 0; id < g.edge_count(); ++id) {
        const Edge& e = g.edges()[id];
        if (e.from == v) {
            out.push_back({id, e.to});
        } else if (!g.is_directed() && e.to == v) {
            out.push_back({id, e.from});
        }
    }
    return out;
}
auto weight(const Graph& g, const EdgeIds& edges) -> std::int64_t {
    std::int64_t sum = 0;
    for (const EdgeId e : edges) {
        sum += g.edges()[e].weight;
    }
    return sum;
}

// Every route from `from` that visits no vertex twice.
struct Walker {
    const Graph& g;
    std::vector<GraphRoute> found;

    auto walk(GraphRoute route) -> void {
        found.push_back(route);
        for (const Step& s : steps(g, route.vertices.back())) {
            if (!std::ranges::contains(route.vertices, s.to)) {
                GraphRoute next = route;
                next.vertices.push_back(s.to);
                next.edges.push_back(s.edge);
                next.length += g.edges()[s.edge].weight;
                walk(std::move(next));
            }
        }
    }
};
auto simple_routes(const Graph& g, Vertex from) -> std::vector<GraphRoute> {
    Walker w{.g = g, .found = {}};
    w.walk({.vertices = {from}, .edges = {}, .length = 0});
    return w.found;
}
// Every simple cycle, once for each of its vertices.
auto simple_cycles(const Graph& g) -> std::vector<EdgeIds> {
    std::vector<EdgeIds> out;
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        for (const GraphRoute& r : simple_routes(g, v)) {
            for (const Step& s : steps(g, r.vertices.back())) {
                if (s.to == v && !std::ranges::contains(r.edges, s.edge)) {
                    out.push_back(r.edges);
                    out.back().push_back(s.edge);
                }
            }
        }
    }
    return out;
}

auto is_route(const Graph& g, const GraphRoute& r) -> bool {
    if (r.vertices.size() != r.edges.size() + 1 || weight(g, r.edges) != r.length) {
        return false;
    }
    for (std::size_t i = 0; i < r.edges.size(); ++i) {
        const Edge& e = g.edges()[r.edges[i]];
        const std::pair ends{r.vertices[i], r.vertices.at(i + 1)};
        if (ends != std::pair{e.from, e.to} && (g.is_directed() || ends != std::pair{e.to, e.from})) {
            return false;
        }
    }
    return true;
}
auto is_closed_walk(const Graph& g, const EdgeIds& edges) -> bool {
    const Edge& first = g.edges()[edges.front()];
    for (const auto& [start, turned] : {std::pair{first.from, false}, std::pair{first.to, true}}) {
        if (turned && g.is_directed()) {
            continue;
        }
        Vertex at = start;
        bool good = true;
        for (const EdgeId id : edges) {
            const Edge& e = g.edges()[id];
            good = good && (e.from == at || (!g.is_directed() && e.to == at));
            at = e.from == at ? e.to : e.from;
        }
        if (good && at == start) {
            return true;
        }
    }
    return false;
}

// --- Laws: routes -------------------------------------------------------------------------

auto shortest(const Graph& g, std::int64_t a, std::int64_t b) -> fuzz::Verdict {
    const Vertex from = index(a) % g.vertex_count();
    const Vertex to = index(b) % g.vertex_count();
    const auto plain = shortest_route(g, from, to);
    const auto all = floyd_warshall(g).value().distance;
    const auto guided = shortest_route(g, from, to, [&](Vertex v) { return all[v][to].value_or(0) * 2 / 3; });
    const auto expected = all[from][to];
    for (const auto& r : {plain, guided}) {
        if (!r || r->has_value() != expected.has_value()) {
            return "found where there is none, or missed";
        }
        if (*r && ((*r)->length != *expected || !is_route(g, **r) || (*r)->vertices.front() != from ||
                   (*r)->vertices.back() != to)) {
            return "not a shortest route";
        }
    }
    return fuzz::pass();
}
auto all_pairs(const Graph& g) -> fuzz::Verdict {
    const auto sparse = johnson_all_pairs(g);
    const auto dense = floyd_warshall(g);
    if (!sparse || !dense) {
        return "failed";
    }
    if (!sparse->negative_cycle.empty() &&
        (!is_closed_walk(g, sparse->negative_cycle) || weight(g, sparse->negative_cycle) >= 0)) {
        return "not a negative cycle";
    }
    return holds(sparse->distance == dense->distance &&
                     sparse->negative_cycle.empty() == dense->negative_cycle.empty(),
                 "Johnson and Floyd-Warshall differ");
}
auto ranked(const Graph& g, std::int64_t a, std::int64_t b, std::int64_t k) -> fuzz::Verdict {
    const Vertex from = index(a) % g.vertex_count();
    const Vertex to = index(b) % g.vertex_count();
    const auto found = k_shortest_routes(g, from, to, index(k));
    if (!found) {
        return "failed";
    }
    Longs lengths;
    for (const GraphRoute& r : simple_routes(g, from)) {
        if (r.vertices.back() == to) {
            lengths.push_back(r.length);
        }
    }
    std::ranges::sort(lengths);
    lengths.resize(std::min(lengths.size(), index(k)));
    std::set<EdgeIds> distinct;
    for (const GraphRoute& r : *found) {
        distinct.insert(r.edges);
        const std::set<Vertex> visited(r.vertices.begin(), r.vertices.end());
        if (!is_route(g, r) || r.vertices.front() != from || r.vertices.back() != to ||
            visited.size() != r.vertices.size()) {
            return "not a simple route";
        }
    }
    return holds(distinct.size() == found->size() &&
                     std::ranges::equal(*found, lengths, {}, &GraphRoute::length),
                 "not the shortest routes");
}
auto longest(const Graph& g) -> fuzz::Verdict {
    const auto r = longest_route_in_dag(g);
    std::int64_t most = 0;
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        for (const GraphRoute& s : simple_routes(g, v)) {
            most = std::max(most, s.length);
        }
    }
    return holds(r && is_route(g, *r) && r->length == most, "not a longest route");
}
auto scheduled(const Graph& g, const Longs& durations) -> fuzz::Verdict {
    const auto time = std::span{durations}.first(g.vertex_count());
    const auto plan = critical_path(g, time);
    if (!plan) {
        return "failed";
    }
    const auto total = [&](const Vertices& chain) {
        return std::ranges::fold_left(chain, std::int64_t{0}, [&](std::int64_t s, Vertex v) { return s + time[v]; });
    };
    Longs before(g.vertex_count(), 0);  // the longest chain that ends in v, without v
    Longs after(g.vertex_count(), 0);   // the longest that starts in v, with v
    std::int64_t length = 0;
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        for (const GraphRoute& r : simple_routes(g, v)) {
            const Vertex end = r.vertices.back();
            before[end] = std::max(before[end], total(r.vertices) - time[end]);
            after[v] = std::max(after[v], total(r.vertices));
            length = std::max(length, total(r.vertices));
        }
    }
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        if (plan->earliest[v] != before[v] || plan->latest[v] != length - after[v]) {
            return "a wrong time";
        }
    }
    for (const auto [u, v] : plan->path | std::views::adjacent<2>) {
        if (std::ranges::none_of(steps(g, u), [&](const Step& s) { return s.to == v; })) {
            return "the critical path is not a chain";
        }
    }
    return holds(plan->length == length && total(plan->path) == length, "a wrong length");
}
auto mean(const Graph& g) -> fuzz::Verdict {
    const auto best = minimum_mean_cycle(g);
    const auto cycles = simple_cycles(g);
    if (!best || best->has_value() == cycles.empty()) {
        return "found where there is none, or missed";
    }
    if (cycles.empty()) {
        return fuzz::pass();
    }
    const MeanCycle& c = **best;
    if (!is_closed_walk(g, c.edges) || weight(g, c.edges) != c.weight) {
        return "not a cycle of that weight";
    }
    return holds(std::ranges::all_of(cycles, [&](const EdgeIds& other) {
                     return c.weight * static_cast<std::int64_t>(other.size()) <=
                            weight(g, other) * static_cast<std::int64_t>(c.edges.size());
                 }),
                 "another cycle has a smaller mean");
}
auto girth(const Graph& g) -> fuzz::Verdict {
    const auto best = shortest_cycle(g);
    const auto cycles = simple_cycles(g);
    if (!best || best->empty() != cycles.empty()) {
        return "found where there is none, or missed";
    }
    return holds(cycles.empty() ||
                     (is_closed_walk(g, *best) &&
                      std::set<EdgeId>(best->begin(), best->end()).size() == best->size() &&
                      best->size() == std::ranges::min(cycles | std::views::transform(&EdgeIds::size))),
                 "not a shortest cycle");
}
auto widest(const Graph& g) -> fuzz::Verdict {
    const auto d = diameter(g);
    std::vector<Edge> ones(g.edges().begin(), g.edges().end());
    for (Edge& e : ones) {
        e.weight = 1;
    }
    const auto all = floyd_warshall(Graph::make(g.vertex_count(), ones, direction(g)).value()).value().distance;
    bool everywhere = true;
    std::int64_t most = 0;
    for (const auto& row : all) {
        for (const auto& x : row) {
            everywhere = everywhere && x.has_value();
            most = std::max(most, x.value_or(0));
        }
    }
    if (!d || d->has_value() != everywhere) {
        return "connectedness is wrong";
    }
    return holds(!everywhere || (static_cast<std::int64_t>((*d)->hops) == most && all[(*d)->from][(*d)->to] == most),
                 "not the diameter");
}

// --- Laws: cuts and trees -------------------------------------------------------------------

auto crossing(const Graph& g, const std::vector<std::uint8_t>& side) -> EdgeIds {
    EdgeIds out;
    for (EdgeId id = 0; id < g.edge_count(); ++id) {
        if (side[g.edges()[id].from] != side[g.edges()[id].to]) {
            out.push_back(id);
        }
    }
    return out;
}
auto global_cut(const Graph& g) -> fuzz::Verdict {
    const auto cut = global_minimum_cut(g);
    if (!cut) {
        return "failed";
    }
    if (cut->edges != crossing(g, cut->side) || weight(g, cut->edges) != cut->weight ||
        std::ranges::count(cut->side, 1) == 0 || std::ranges::count(cut->side, 0) == 0) {
        return "not a cut of that weight";
    }
    std::int64_t least = kMax;
    for (Vertex v = 1; v < g.vertex_count(); ++v) {
        least = std::min(least, max_flow(g, 0, v).value().value);
    }
    return holds(cut->weight == least, "minimum cut and maximum flow differ");
}
auto cut_tree(const Graph& g) -> fuzz::Verdict {
    const auto tree = gomory_hu_tree(g);
    const std::size_t n = g.vertex_count();
    if (!tree || tree->edge_count() != n - 1 || tree->is_directed() || connected_components(*tree)->count != 1) {
        return "not a tree";
    }
    for (Vertex u = 0; u < n; ++u) {
        for (const GraphRoute& r : simple_routes(*tree, u)) {
            const Vertex v = r.vertices.back();
            if (v > u) {
                std::int64_t least = kMax;
                for (const EdgeId e : r.edges) {
                    least = std::min(least, tree->edges()[e].weight);
                }
                if (least != max_flow(g, u, v).value().value) {
                    return "the tree gives another flow";
                }
            }
        }
    }
    for (EdgeId id = 0; id < tree->edge_count(); ++id) {
        std::vector<Edge> rest(tree->edges().begin(), tree->edges().end());
        rest.erase(std::next(rest.begin(), static_cast<std::ptrdiff_t>(id)));
        const auto parts = connected_components(Graph::make(n, rest).value()).value();
        std::vector<std::uint8_t> side;
        for (const std::size_t label : parts.label) {
            side.push_back(label == 0 ? 1 : 0);
        }
        if (weight(g, crossing(g, side)) != tree->edges()[id].weight) {
            return "a tree edge is not a minimum cut";
        }
    }
    return fuzz::pass();
}

auto without(const Graph& g, Vertex v) -> Graph {
    std::vector<Edge> rest;
    for (const Edge& e : g.edges()) {
        if (e.from != v && e.to != v) {
            rest.push_back(e);
        }
    }
    return Graph::make(g.vertex_count(), rest, direction(g)).value();
}
auto reaches(const Graph& g, Vertex from) -> std::vector<bool> {
    std::vector<Edge> ones(g.edges().begin(), g.edges().end());
    for (Edge& e : ones) {
        e.weight = 1;  // no negative cycles
    }
    std::vector<bool> out;
    for (const auto& d : bellman_ford(Graph::make(g.vertex_count(), ones, direction(g)).value(), from)->distance) {
        out.push_back(d.has_value());
    }
    return out;
}
auto dominated(const Graph& g, std::int64_t r) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const Vertex root = index(r) % n;
    const auto above = immediate_dominators(g, root);
    if (!above) {
        return "failed";
    }
    const auto reached = reaches(g, root);
    for (Vertex v = 0; v < n; ++v) {
        if ((*above)[v].has_value() != reached[v]) {
            return "reachability is wrong";
        }
    }
    // u dominates v if v is lost with u. The ancestors in the tree must be exactly those.
    for (Vertex u = 0; u < n; ++u) {
        const auto left = u == root ? std::vector<bool>(n, false) : reaches(without(g, u), root);
        for (Vertex v = 0; v < n; ++v) {
            if (!reached[v] || !reached[u]) {
                continue;
            }
            bool ancestor = u == v;
            for (Vertex at = v; at != root && !ancestor;) {
                at = *(*above)[at];
                ancestor = at == u;
            }
            if (ancestor != (u == v || !left[v])) {
                return "the tree and the removals disagree";
            }
        }
    }
    return fuzz::pass();
}
auto closed(const Graph& g) -> fuzz::Verdict {
    const auto closure = transitive_closure(g);
    if (!closure) {
        return "failed";
    }
    for (Vertex u = 0; u < g.vertex_count(); ++u) {
        if (!std::ranges::equal((*closure)[u], reaches(g, u), {}, [](std::uint8_t b) { return b != 0; })) {
            return "reachability is wrong";
        }
    }
    return fuzz::pass();
}
auto reduced(const Graph& g) -> fuzz::Verdict {
    const auto kept = transitive_reduction(g);
    if (!kept) {
        return "failed";
    }
    const auto closure_without = [&](std::optional<EdgeId> skipped) {
        std::vector<Edge> edges;
        for (const EdgeId id : *kept) {
            if (id != skipped) {
                edges.push_back(g.edges()[id]);
            }
        }
        return transitive_closure(Graph::make(g.vertex_count(), edges, Directedness::directed).value()).value();
    };
    if (closure_without(std::nullopt) != transitive_closure(g).value()) {
        return "the closure changed";
    }
    return holds(std::ranges::none_of(*kept, [&](EdgeId e) {
                     return closure_without(e) == closure_without(std::nullopt);
                 }),
                 "an edge is not needed");
}

// The least weight over all sets of edges that `good` accepts.
template <class Good>
auto least_subset(const Graph& g, Good good) -> std::optional<std::int64_t> {
    std::optional<std::int64_t> least;
    for (std::uint64_t set = 0; set < std::uint64_t{1} << g.edge_count(); ++set) {
        EdgeIds chosen;
        for (EdgeId e = 0; e < g.edge_count(); ++e) {
            if ((set >> e & 1U) != 0) {
                chosen.push_back(e);
            }
        }
        if (good(chosen)) {
            least = std::min(least.value_or(kMax), weight(g, chosen));
        }
    }
    return least;
}
auto subgraph(const Graph& g, const EdgeIds& edges) -> Graph {
    std::vector<Edge> chosen;
    for (const EdgeId e : edges) {
        chosen.push_back(g.edges()[e]);
    }
    return Graph::make(g.vertex_count(), chosen, direction(g)).value();
}
auto arborescence(const Graph& g, std::int64_t r) -> fuzz::Verdict {
    const Vertex root = index(r) % g.vertex_count();
    const auto spans = [&](const EdgeIds& edges) {
        return edges.size() + 1 == g.vertex_count() &&
               !std::ranges::contains(reaches(subgraph(g, edges), root), false);
    };
    const auto best = minimum_arborescence(g, root);
    const auto least = least_subset(g, spans);
    if (!best || best->has_value() != least.has_value()) {
        return "found where there is none, or missed";
    }
    return holds(!least || (spans((*best)->edges) && weight(g, (*best)->edges) == *least &&
                            (*best)->weight == *least && std::ranges::is_sorted((*best)->edges)),
                 "not the lightest");
}
auto steiner(const Graph& g, const Longs& picks) -> fuzz::Verdict {
    Vertices terminals;
    for (const std::int64_t p : picks) {
        terminals.push_back(index(p) % g.vertex_count());
    }
    const auto joins = [&](const EdgeIds& edges) {
        const auto label = connected_components(subgraph(g, edges)).value().label;
        return std::ranges::all_of(terminals, [&](Vertex t) { return label[t] == label[terminals.front()]; });
    };
    const auto is_tree = [&](const SpanningForest& f) {
        const auto parts = connected_components(subgraph(g, f.edges)).value();
        const bool acyclic = parts.count + f.edges.size() == g.vertex_count();
        const bool together = std::ranges::all_of(f.edges, [&](EdgeId e) {
            return parts.label[g.edges()[e].from] == parts.label[terminals.front()];
        });
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            const auto degree = std::ranges::count_if(
                f.edges, [&](EdgeId e) { return g.edges()[e].from == v || g.edges()[e].to == v; });
            if (degree == 1 && !std::ranges::contains(terminals, v)) {
                return false;
            }
        }
        return joins(f.edges) && acyclic && together && weight(g, f.edges) == f.weight;
    };
    const auto exact = steiner_tree(g, terminals);
    const auto near = approximate_steiner_tree(g, terminals);
    const auto least = least_subset(g, joins);
    if (!exact || !near || exact->has_value() != least.has_value() || near->has_value() != least.has_value()) {
        return "found where there is none, or missed";
    }
    if (!least) {
        return fuzz::pass();
    }
    const auto k = static_cast<std::int64_t>(std::set<Vertex>(terminals.begin(), terminals.end()).size());
    if (!is_tree(**exact) || !is_tree(**near)) {
        return "not a tree with the terminals";
    }
    return holds((*exact)->weight == *least && (*near)->weight * k <= (2 * k - 2) * *least + (k == 1 ? *least : 0),
                 "not the lightest, or above the bound");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::vectors_of;
    const auto any = graphs(7, 12, Shape::either, wild_weights(), 0);
    const auto plain = graphs(6, 10, Shape::either);
    const auto signs = graphs(6, 10, Shape::either, fuzz::mixed(integers(0, 9), integers(-3, 0), 0.15));
    const auto directed = graphs(6, 11, Shape::directed, integers(-9, 9));
    const auto undirected = graphs(7, 12, Shape::undirected);
    const auto acyclic = graphs(7, 12, Shape::acyclic, integers(-4, 9));
    const auto dags = graphs(7, 12, Shape::acyclic, wild_weights());
    const auto vertex = integers(0, 7);
    const auto picks = vectors_of(integers(0, 6), 0, 4);
    const auto to_vertices = [](const Longs& v) { return Vertices(std::from_range, v | std::views::transform(index)); };
    return fuzz::Suite("graph_algorithms_fuzz", 400)
        .function("shortest_route",
                  [](const Graph& g, std::int64_t a, std::int64_t b) { return shortest_route(g, index(a), index(b)); },
                  any, vertex, vertex)
        .function("johnson_all_pairs", johnson_all_pairs, any)
        .function("k_shortest_routes",
                  [](const Graph& g, std::int64_t a, std::int64_t b) {
                      return k_shortest_routes(g, index(a), index(b), 5);
                  },
                  any, vertex, vertex)
        .function("longest_route_in_dag", longest_route_in_dag, fuzz::mixed(any, dags, 0.5))
        .function("critical_path", critical_path, fuzz::mixed(any, dags, 0.8),
                  vectors_of(wild_weights(), 0, 7))
        .function("minimum_mean_cycle", minimum_mean_cycle, any)
        .function("diameter", diameter, any)
        .function("shortest_cycle", shortest_cycle, any)
        .function("global_minimum_cut", global_minimum_cut, any)
        .function("gomory_hu_tree", gomory_hu_tree, any)
        .function("immediate_dominators",
                  [](const Graph& g, std::int64_t r) { return immediate_dominators(g, index(r)); }, any, vertex)
        .function("transitive_closure", transitive_closure, any)
        .function("transitive_reduction", transitive_reduction, fuzz::mixed(any, dags, 0.5))
        .function("minimum_arborescence",
                  [](const Graph& g, std::int64_t r) { return minimum_arborescence(g, index(r)); }, any, vertex)
        .function("steiner_tree",
                  [=](const Graph& g, const Longs& t) { return steiner_tree(g, to_vertices(t)); }, any, picks)
        .function("approximate_steiner_tree",
                  [=](const Graph& g, const Longs& t) { return approximate_steiner_tree(g, to_vertices(t)); }, any,
                  picks)
        .law("shortest", shortest, plain, vertex, vertex)
        .law("all_pairs", all_pairs, signs)
        .law("ranked", ranked, plain, vertex, vertex, integers(0, 12))
        .law("longest", longest, acyclic)
        .law("scheduled", scheduled, acyclic, vectors_of(integers(0, 5), 7, 7))
        .law("mean", mean, directed)
        .law("girth", girth, plain)
        .law("widest", widest, plain)
        .law("global_cut", global_cut, graphs(7, 14, Shape::undirected, integers(0, 9), 2))
        .law("cut_tree", cut_tree, undirected)
        .law("dominated", dominated, graphs(8, 16, Shape::directed), vertex)
        .law("closed", closed, plain)
        .law("reduced", reduced, acyclic)
        .law("arborescence", arborescence, graphs(5, 10, Shape::directed, integers(-9, 9)), vertex)
        .law("steiner", steiner, graphs(8, 10, Shape::undirected, integers(0, 4)), vectors_of(integers(0, 7), 1, 6))
        .run();
}
