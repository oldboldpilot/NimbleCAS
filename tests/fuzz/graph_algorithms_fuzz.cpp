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
        out.push_back(Graph::make(n, std::move(fewer), direction(g)).value_or(Graph{}));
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
            out.push_back(Graph::make(n, std::move(plainer), direction(g)).value_or(Graph{}));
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
                                       directed ? Directedness::directed : Directedness::undirected).value_or(Graph{});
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
    const auto floyd_warshall_result = floyd_warshall(g);
    if (!floyd_warshall_result) { return "floyd_warshall gives an error"; }
    const auto all = floyd_warshall_result->distance;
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
    const auto make_result = Graph::make(g.vertex_count(), ones, direction(g)).and_then([&](const auto& value) { return floyd_warshall(value); });
    if (!make_result) { return "make gives an error"; }
    const auto all = make_result->distance;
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
        const auto max_flow_result = max_flow(g, 0, v);
        if (!max_flow_result) { return "max_flow gives an error"; }
        least = std::min(least, max_flow_result->value);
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
                const auto max_flow_result = max_flow(g, u, v);
                if (!max_flow_result) { return "max_flow gives an error"; }
                if (least != max_flow_result->value) {
                    return "the tree gives another flow";
                }
            }
        }
    }
    for (EdgeId id = 0; id < tree->edge_count(); ++id) {
        std::vector<Edge> rest(tree->edges().begin(), tree->edges().end());
        rest.erase(std::next(rest.begin(), static_cast<std::ptrdiff_t>(id)));
        const auto parts = Graph::make(n, rest).and_then([&](const auto& value) { return connected_components(value); });
        if (!parts) { return "make gives an error"; }
        std::vector<std::uint8_t> side;
        for (const std::size_t label : parts->label) {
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
    return Graph::make(g.vertex_count(), rest, direction(g)).value_or(Graph{});
}
auto reaches(const Graph& g, Vertex from) -> std::vector<bool> {
    std::vector<Edge> ones(g.edges().begin(), g.edges().end());
    for (Edge& e : ones) {
        e.weight = 1;  // no negative cycles
    }
    std::vector<bool> out;
    for (const auto& d : Graph::make(g.vertex_count(), ones, direction(g)).and_then([&](const auto& value) { return bellman_ford(value, from); }).transform([](const auto& found) { return found.distance; }).value_or(std::vector<std::optional<std::int64_t>>{})) {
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
        return Graph::make(g.vertex_count(), edges, Directedness::directed).and_then([&](const auto& value) { return transitive_closure(value); });
    };
    const auto transitive_closure_result = transitive_closure(g);
    if (!transitive_closure_result) { return "transitive_closure gives an error"; }
    if (closure_without(std::nullopt) != *transitive_closure_result) {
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
    return Graph::make(g.vertex_count(), chosen, direction(g)).value_or(Graph{});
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
        return connected_components(subgraph(g, edges)).transform([&](const auto& found) {
            return std::ranges::all_of(terminals, [&](Vertex t) { return found.label[t] == found.label[terminals.front()]; });
        }).value_or(false);
    };
    const auto is_tree = [&](const SpanningForest& f) {
        const auto parts = connected_components(subgraph(g, f.edges));
        if (!parts) {
            return false;
        }
        const bool acyclic = parts->count + f.edges.size() == g.vertex_count();
        const bool together = std::ranges::all_of(f.edges, [&](EdgeId e) {
            return parts->label[g.edges()[e].from] == parts->label[terminals.front()];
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

// --- Laws: networks ---------------------------------------------------------------------------

using Scores = std::vector<double>;
auto near(double a, double b) -> bool { return std::abs(a - b) <= 1e-9 * (1.0 + std::abs(a) + std::abs(b)); }
auto near(const Scores& a, const Scores& b) -> bool {
    return std::ranges::equal(a, b, [](double x, double y) { return near(x, y); });
}
auto total(const Scores& x) -> double { return std::ranges::fold_left(x, 0.0, std::plus<>{}); }

// entry[u][v]: the weight of the arcs from u to v.
auto adjacency(const Graph& g) -> std::vector<Scores> {
    std::vector<Scores> a(g.vertex_count(), Scores(g.vertex_count(), 0.0));
    for (const Edge& e : g.edges()) {
        a[e.from][e.to] += static_cast<double>(e.weight);
        if (!g.is_directed() && e.from != e.to) {
            a[e.to][e.from] += static_cast<double>(e.weight);
        }
    }
    return a;
}
auto onto(const std::vector<Scores>& a, const Scores& x) -> Scores {  // A^T x
    Scores y(x.size(), 0.0);
    for (std::size_t u = 0; u < x.size(); ++u) {
        for (std::size_t v = 0; v < x.size(); ++v) {
            y[v] += a[u][v] * x[u];
        }
    }
    return y;
}
auto back(const std::vector<Scores>& a, const Scores& x) -> Scores {  // A x
    Scores y(x.size(), 0.0);
    for (std::size_t u = 0; u < x.size(); ++u) {
        for (std::size_t v = 0; v < x.size(); ++v) {
            y[u] += a[u][v] * x[v];
        }
    }
    return y;
}

auto degrees(const Graph& g) -> fuzz::Verdict {
    const VertexDegrees d = vertex_degrees(g);
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        std::size_t out = 0;
        std::size_t in = 0;
        for (const Edge& e : g.edges()) {
            out += static_cast<std::size_t>(e.from == v) + static_cast<std::size_t>(!g.is_directed() && e.to == v);
            in += static_cast<std::size_t>(e.to == v) + static_cast<std::size_t>(!g.is_directed() && e.from == v);
        }
        if (d.out[v] != out || d.in[v] != in) {
            return "a wrong degree";
        }
    }
    return fuzz::pass();
}
auto between(const Graph& g, bool weighted) -> fuzz::Verdict {
    std::vector<Edge> edges(g.edges().begin(), g.edges().end());
    for (Edge& e : edges) {
        e.weight = weighted ? e.weight : 1;
    }
    const auto h = Graph::make(g.vertex_count(), edges, direction(g));
    if (!h) { return "make gives an error"; }
    const RouteLength by = weighted ? RouteLength::weights : RouteLength::hops;
    const std::size_t n = g.vertex_count();
    Scores expected(n, 0.0);
    Scores sum(n, 0.0);
    Scores reaching(n, 0.0);
    for (Vertex s = 0; s < n; ++s) {
        const auto routes = simple_routes(*h, s);
        for (Vertex t = 0; t < n; ++t) {
            std::int64_t least = kMax;
            for (const GraphRoute& r : routes) {
                least = r.vertices.back() == t ? std::min(least, r.length) : least;
            }
            if (s == t || least == kMax) {
                continue;
            }
            sum[t] += static_cast<double>(least);
            reaching[t] += 1.0;
            Scores through(n, 0.0);
            double count = 0.0;
            for (const GraphRoute& r : routes) {
                if (r.vertices.back() == t && r.length == least) {
                    count += 1.0;
                    for (const Vertex v : r.vertices) {
                        through[v] += v == s || v == t ? 0.0 : 1.0;
                    }
                }
            }
            for (Vertex v = 0; v < n; ++v) {
                expected[v] += through[v] / count / (g.is_directed() ? 1.0 : 2.0);
            }
        }
    }
    const auto found = betweenness_centrality(g, by);
    if (!found || !near(*found, expected)) {
        return "betweenness differs from the count of routes";
    }
    for (Vertex v = 0; v < n; ++v) {
        const double k = reaching[v];
        sum[v] = k == 0.0 ? 0.0 : k / sum[v] * k / (static_cast<double>(n) - 1.0);
    }
    const auto close = closeness_centrality(g, by);
    return holds(close && near(*close, sum), "closeness differs from its definition");
}
auto dominant(const Graph& g) -> fuzz::Verdict {
    const auto a = adjacency(g);
    const auto x = eigenvector_centrality(g, {.iterations = 5000});
    const std::size_t n = g.vertex_count();
    if (!x) {
        const bool empty = std::ranges::all_of(g.edges(), [](const Edge& e) { return e.weight == 0; });
        return empty && x == std::unexpected(MathError::domain_error) ? fuzz::pass()
               : !empty && x == std::unexpected(MathError::not_converged)  // two eigenvalues are too close
                   ? fuzz::skip()
                   : fuzz::Verdict{"failed"};
    }
    const Scores y = onto(a, *x);
    const double value = total(y);
    for (Vertex v = 0; v < n; ++v) {
        if ((*x)[v] < 0.0 || std::abs(y[v] - value * (*x)[v]) > 1e-8 * (1.0 + value)) {
            return "not an eigenvector";
        }
    }
    // The trace of A^12 is the sum of the 12th powers of all eigenvalues.
    double trace = 0.0;
    for (Vertex v = 0; v < n && !g.is_directed(); ++v) {
        Scores unit(n, 0.0);
        unit[v] = 1.0;
        for (int i = 0; i < 12; ++i) {
            unit = onto(a, unit);
        }
        trace += unit[v];
    }
    return holds(near(total(*x), 1.0) && trace <= static_cast<double>(n) * std::pow(value, 12) * (1.0 + 1e-6),
                 "a larger eigenvalue exists");
}
auto katz(const Graph& g, double fraction, double beta) -> fuzz::Verdict {
    const auto a = adjacency(g);
    const Scores into = onto(a, Scores(g.vertex_count(), 1.0));
    const double most = std::ranges::max(into);
    const double alpha = most == 0.0 ? fraction : fraction / most;
    const auto x = katz_centrality(g, alpha, beta);
    if (!x) {
        return "it must converge for so small an alpha";
    }
    Scores y = onto(a, *x);
    for (double& v : y) {
        v = alpha * v + beta;
    }
    return holds(near(*x, y), "not a solution");
}
auto ranks(const Graph& g, double damping) -> fuzz::Verdict {
    const auto x = page_rank(g, damping);
    if (!x) {
        return "failed";
    }
    const auto a = adjacency(g);
    const double n = static_cast<double>(g.vertex_count());
    Scores y(g.vertex_count(), (1.0 - damping) / n);
    for (Vertex u = 0; u < g.vertex_count(); ++u) {
        const double leaving = total(a[u]);
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            y[v] += damping * (*x)[u] * (leaving == 0.0 ? 1.0 / n : a[u][v] / leaving);
        }
    }
    return holds(near(*x, y) && near(total(*x), 1.0), "not stationary");
}
auto hits(const Graph& g) -> fuzz::Verdict {
    const auto x = hubs_and_authorities(g, {.iterations = 5000});
    if (!x && x == std::unexpected(MathError::not_converged)) {
        return fuzz::skip();  // two singular values are too close
    }
    const auto a = adjacency(g);
    if (!x) {
        return holds(std::ranges::all_of(g.edges(), [](const Edge& e) { return e.weight == 0; }), "failed");
    }
    Scores authority = onto(a, x->hub);
    Scores hub = back(a, x->authority);
    const double s = total(authority);
    const double t = total(hub);
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        authority[v] /= s;
        hub[v] /= t;
    }
    return holds(near(x->authority, authority) && near(x->hub, hub), "hubs and authorities do not agree");
}
auto cores(const Graph& g) -> fuzz::Verdict {
    const auto core = core_numbers(g);
    if (!core) {
        return "failed";
    }
    const auto a = adjacency(g);
    std::vector<std::size_t> expected(g.vertex_count(), 0);
    for (std::size_t k = 1; k < g.vertex_count(); ++k) {
        std::vector<bool> in(g.vertex_count(), true);
        for (bool changed = true; changed;) {
            changed = false;
            for (Vertex v = 0; v < g.vertex_count(); ++v) {
                std::size_t degree = 0;
                for (Vertex w = 0; w < g.vertex_count(); ++w) {
                    degree += in[w] && w != v && a[v][w] > 0.0 ? 1 : 0;
                }
                if (in[v] && degree < k) {
                    in[v] = false;
                    changed = true;
                }
            }
        }
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            expected[v] = in[v] ? k : expected[v];
        }
    }
    return holds(*core == expected, "not what is left after deleting vertices of small degree");
}
auto closed_triples(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const auto a = adjacency(g);
    const auto count = triangle_counts(g);
    const auto c = clustering(g);
    if (!count || !c) {
        return "failed";
    }
    double closed = 0.0;
    double open = 0.0;
    double sum = 0.0;
    for (Vertex v = 0; v < n; ++v) {
        double triangles = 0.0;
        double pairs = 0.0;
        for (Vertex x = 0; x < n; ++x) {
            for (Vertex y = x + 1; y < n; ++y) {
                if (x != v && y != v && a[v][x] > 0.0 && a[v][y] > 0.0) {
                    pairs += 1.0;
                    triangles += a[x][y] > 0.0 ? 1.0 : 0.0;
                }
            }
        }
        const double local = pairs == 0.0 ? 0.0 : triangles / pairs;
        if (static_cast<double>((*count)[v]) != triangles || !near(c->local[v], local)) {
            return "a wrong count at a vertex";
        }
        closed += triangles;
        open += pairs;
        sum += local;
    }
    return holds(near(c->average, sum / static_cast<double>(n)) && near(c->global, open == 0.0 ? 0.0 : closed / open),
                 "a wrong summary");
}
auto quality(const Graph& g, const std::vector<std::size_t>& label) -> double {
    // (1 / 2m) times the sum over all pairs of A - k k' / 2m; a loop counts twice.
    auto a = adjacency(g);
    double twice = 0.0;
    Scores degree;
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        a[v][v] *= 2.0;
        degree.push_back(total(a[v]));
        twice += degree.back();
    }
    double q = 0.0;
    for (Vertex u = 0; u < g.vertex_count(); ++u) {
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            q += label[u] == label[v] ? (a[u][v] - degree[u] * degree[v] / twice) / twice : 0.0;
        }
    }
    return q;
}
auto partitioned(const Graph& g, const Longs& labels, std::int64_t seed) -> fuzz::Verdict {
    std::vector<std::size_t> label;
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        label.push_back(index(labels[v]));
    }
    const bool empty = std::ranges::all_of(g.edges(), [](const Edge& e) { return e.weight == 0; });
    const auto q = modularity(g, label);
    if (q.has_value() == empty || (q && !near(*q, quality(g, label)))) {
        return "modularity differs from its definition";
    }
    const auto found = louvain_communities(g, static_cast<std::uint64_t>(seed));
    if (!found || found->label.size() != g.vertex_count()) {
        return "failed";
    }
    if (empty) {
        return holds(found->count == g.vertex_count(), "joined without an edge");
    }
    const double best = quality(g, found->label);
    std::vector<std::size_t> alone(g.vertex_count());
    std::iota(alone.begin(), alone.end(), std::size_t{0});
    if (best < quality(g, alone) - 1e-9) {
        return "worse than where it began";
    }
    for (std::size_t c = 0; c < found->count; ++c) {
        for (std::size_t d = c + 1; d < found->count; ++d) {
            auto joined = found->label;
            std::ranges::replace(joined, d, c);
            if (quality(g, joined) > best + 1e-9) {
                return "joining two communities gains";
            }
        }
    }
    return fuzz::pass();
}
auto settled(const Graph& g, std::int64_t seed) -> fuzz::Verdict {
    const auto found = label_propagation(g, static_cast<std::uint64_t>(seed));
    if (!found) {
        return "failed";
    }
    const auto a = adjacency(g);
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        Scores votes(found->count, 0.0);
        for (Vertex w = 0; w < g.vertex_count(); ++w) {
            votes[found->label[w]] += w == v ? 0.0 : a[v][w];
        }
        if (votes[found->label[v]] < std::ranges::max(votes)) {
            return "another label is more frequent";
        }
    }
    const auto connected_components_result = connected_components(g);
    if (!connected_components_result) { return "connected_components gives an error"; }
    const auto parts = connected_components_result->label;
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        for (Vertex w = 0; w < g.vertex_count(); ++w) {
            if (found->label[v] == found->label[w] && parts[v] != parts[w]) {
                return "a label crossed between components";
            }
        }
    }
    return fuzz::pass();
}

// --- Laws: structure ------------------------------------------------------------------------

// The faces that the rotations give: from each side of each edge, always on to the next edge.
auto faces(const Graph& g, const std::vector<EdgeIds>& rotation) -> std::size_t {
    // A side is an edge and the place where it is left: position i in the rotation of v.
    using Side = std::pair<Vertex, std::size_t>;
    std::map<EdgeId, std::vector<Side>> sides;
    for (Vertex v = 0; v < rotation.size(); ++v) {
        for (std::size_t i = 0; i < rotation[v].size(); ++i) {
            sides[rotation[v][i]].emplace_back(v, i);
        }
    }
    std::set<Side> seen;
    std::size_t count = 0;
    for (const auto& ends : sides | std::views::values) {
        for (const Side& start : ends) {
            if (seen.contains(start)) {
                continue;
            }
            ++count;
            for (Side at = start; seen.insert(at).second;) {
                const auto& pair = sides.at(rotation[at.first][at.second]);
                const Side other = pair.front() == at ? pair.back() : pair.front();
                const std::size_t next = other.second + 1;
                at = {other.first, next == rotation[other.first].size() ? 0 : next};
            }
        }
    }
    (void)g;
    return count;
}
auto is_planar_drawing(const Graph& g, const std::vector<EdgeIds>& rotation) -> bool {
    std::vector<EdgeIds> expected(g.vertex_count());
    for (EdgeId e = 0; e < g.edge_count(); ++e) {
        expected[g.edges()[e].from].push_back(e);
        expected[g.edges()[e].to].push_back(e);
    }
    std::size_t isolated = 0;
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        if (rotation.size() != g.vertex_count() || !std::ranges::is_permutation(rotation[v], expected[v])) {
            return false;
        }
        isolated += expected[v].empty() ? 1 : 0;
    }
    const auto parts = connected_components(g).transform([](const auto& found) { return found.count; });
    return parts && faces(g, rotation) + g.vertex_count() + isolated == 2 * *parts + g.edge_count();
}
// Contracting the vertices of degree 2 must leave K5 or K3,3.
auto is_kuratowski(const Graph& g, const EdgeIds& edges) -> bool {
    std::vector<std::vector<Vertex>> at(g.vertex_count());
    for (const EdgeId e : edges) {
        at[g.edges()[e].from].push_back(g.edges()[e].to);
        at[g.edges()[e].to].push_back(g.edges()[e].from);
    }
    for (Vertex v = 0; v < at.size(); ++v) {
        if (at[v].size() == 2) {
            const Vertex a = at[v].front();
            const Vertex b = at[v].back();
            if (a == b || std::ranges::contains(at[a], b)) {
                return false;
            }
            std::ranges::replace(at[a], v, b);
            std::ranges::replace(at[b], v, a);
            at[v].clear();
        }
    }
    std::size_t three = 0;
    std::size_t four = 0;
    std::vector<Edge> left;
    std::map<Vertex, Vertex> number;
    for (Vertex v = 0; v < at.size(); ++v) {
        if (!at[v].empty()) {
            number.emplace(v, number.size());
            three += at[v].size() == 3 ? 1 : 0;
            four += at[v].size() == 4 ? 1 : 0;
        }
    }
    for (Vertex v = 0; v < at.size(); ++v) {
        for (const Vertex w : at[v]) {
            if (v < w) {
                left.push_back({number.at(v), number.at(w)});
            }
        }
    }
    return Graph::make(number.size(), left).transform([&](const Graph& core) -> bool {
        const auto simple = [&] {
            std::set<std::pair<Vertex, Vertex>> pairs;
            for (const Edge& e : left) {
                pairs.emplace(e.from, e.to);
            }
            return pairs.size() == left.size();
        };
        return simple() && ((four == 5 && number.size() == 5) ||
                            (three == 6 && number.size() == 6 && !bipartition(core).transform([](const auto& sides) { return sides.side.empty(); }).value_or(true)));
    }).value_or(false);
}
auto drawn(const Graph& g) -> fuzz::Verdict {
    const auto p = planarity(g);
    if (!p) {
        return "failed";
    }
    if (p->planar) {
        return holds(p->kuratowski.empty() && is_planar_drawing(g, p->rotation), "the drawing has crossings");
    }
    return holds(p->rotation.empty() && is_kuratowski(g, p->kuratowski), "not a Kuratowski subgraph");
}

// Vertices put into the faces of a triangle, one after the other, and some edges taken away.
auto planar_graphs(std::size_t max_n) -> fuzz::Domain<Graph> {
    return {.draw =
                [=](fuzz::Source& s) {
                    const std::size_t n = 3 + s.below(max_n - 2);
                    Vertices name(n);
                    std::iota(name.begin(), name.end(), Vertex{0});
                    for (std::size_t i = n; i > 1; --i) {
                        std::swap(name.at(i - 1), name.at(s.below(i)));
                    }
                    std::vector<std::array<Vertex, 3>> open{{0, 1, 2}, {0, 1, 2}};
                    std::vector<Edge> edges{{0, 1}, {1, 2}, {0, 2}};
                    for (Vertex v = 3; v < n; ++v) {
                        const std::size_t f = s.below(open.size());
                        const auto [a, b, c] = open[f];
                        open[f] = {a, b, v};
                        open.push_back({b, c, v});
                        open.push_back({a, c, v});
                        edges.append_range(std::array<Edge, 3>{{{a, v}, {b, v}, {c, v}}});
                    }
                    const double kept = 0.5 + 0.1 * static_cast<double>(s.below(6));
                    std::erase_if(edges, [&](const Edge&) { return !s.chance(kept); });
                    for (std::size_t i = edges.size(); i > 1; --i) {
                        std::swap(edges.at(i - 1), edges.at(s.below(i)));
                    }
                    for (Edge& e : edges) {
                        e = {name[e.from], name[e.to]};
                    }
                    return Graph::make(n, std::move(edges)).value_or(Graph{});
                },
            .simpler = smaller};
}
auto drawable(const Graph& g) -> fuzz::Verdict {
    const auto p = planarity(g);
    return holds(p && p->planar && is_planar_drawing(g, p->rotation), "planar by construction, but not drawn");
}

auto near_of(const Graph& g) -> std::vector<std::set<Vertex>> {
    std::vector<std::set<Vertex>> at(g.vertex_count());
    for (const Edge& e : g.edges()) {
        if (e.from != e.to) {
            at[e.from].insert(e.to);
            if (!g.is_directed()) {
                at[e.to].insert(e.from);
            }
        }
    }
    return at;
}
auto chordal(const Graph& g) -> fuzz::Verdict {
    const auto c = chordality(g);
    if (!c) {
        return "failed";
    }
    const auto at = near_of(g);
    if (!c->hole.empty()) {
        const std::size_t k = c->hole.size();
        const std::set<Vertex> distinct(c->hole.begin(), c->hole.end());
        for (std::size_t i = 0; i < k; ++i) {
            for (std::size_t j = i + 1; j < k; ++j) {
                const bool next = j == i + 1 || (i == 0 && j + 1 == k);
                if (at[c->hole[i]].contains(c->hole[j]) != next) {
                    return "not a cycle without chords";
                }
            }
        }
        return holds(k >= 4 && distinct.size() == k && c->elimination.empty(), "too short");
    }
    Vertices sorted = c->elimination;
    std::ranges::sort(sorted);
    if (!std::ranges::equal(sorted, std::views::iota(Vertex{0}, g.vertex_count()))) {
        return "not an order of the vertices";
    }
    for (auto v = c->elimination.begin(); v != c->elimination.end(); ++v) {
        for (auto a = std::next(v); a != c->elimination.end(); ++a) {
            for (auto b = std::next(a); b != c->elimination.end(); ++b) {
                if (at[*v].contains(*a) && at[*v].contains(*b) && !at[*a].contains(*b)) {
                    return "the later neighbours are not joined";
                }
            }
        }
    }
    return fuzz::pass();
}

// All sets of vertices that `good` accepts, as bit masks.
template <class Good>
auto subsets(std::size_t n, Good good) -> std::vector<std::uint64_t> {
    std::vector<std::uint64_t> out;
    for (std::uint64_t set = 0; set < std::uint64_t{1} << n; ++set) {
        if (good(set)) {
            out.push_back(set);
        }
    }
    return out;
}
auto in(std::uint64_t set, Vertex v) -> bool { return (set >> v & 1U) != 0; }
auto mask(const Vertices& vertices) -> std::uint64_t {
    std::uint64_t set = 0;
    for (const Vertex v : vertices) {
        set |= std::uint64_t{1} << v;
    }
    return set;
}
auto cliques(const Graph& g) -> fuzz::Verdict {
    const auto at = near_of(g);
    const std::size_t n = g.vertex_count();
    const auto is_clique = [&](std::uint64_t set) {
        for (Vertex u = 0; u < n; ++u) {
            for (Vertex v = u + 1; v < n; ++v) {
                if (in(set, u) && in(set, v) && !at[u].contains(v)) {
                    return false;
                }
            }
        }
        return true;
    };
    auto expected = subsets(n, [&](std::uint64_t set) {
        if (!is_clique(set)) {
            return false;
        }
        for (Vertex v = 0; v < n; ++v) {
            if (!in(set, v) && is_clique(set | std::uint64_t{1} << v)) {
                return false;
            }
        }
        return true;
    });
    const auto found = maximal_cliques(g);
    if (!found || !std::ranges::is_sorted(*found)) {
        return "failed";
    }
    std::vector<std::uint64_t> masks;
    for (const Vertices& c : *found) {
        masks.push_back(mask(c));
    }
    std::ranges::sort(masks);
    const auto fewer = maximal_cliques(g, expected.size() - 1);
    return holds(masks == expected && !fewer && fewer == std::unexpected(MathError::not_converged),
                 "not the maximal cliques");
}
auto vertex_sets(const Graph& g, std::int64_t budget) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const auto at = near_of(g);
    const auto independent = [&](std::uint64_t set) {
        return std::ranges::none_of(g.edges(), [&](const Edge& e) { return in(set, e.from) && in(set, e.to); });
    };
    const auto covers = [&](std::uint64_t set) {
        return std::ranges::all_of(g.edges(), [&](const Edge& e) { return in(set, e.from) || in(set, e.to); });
    };
    const auto dominates = [&](std::uint64_t set) {
        std::uint64_t reached = set;
        for (Vertex v = 0; v < n; ++v) {
            for (const Vertex w : at[v]) {
                reached |= in(set, v) ? std::uint64_t{1} << w : 0;
            }
        }
        return reached + 1 == std::uint64_t{1} << n;
    };
    const auto acyclic = [&](std::uint64_t set) {
        std::vector<Edge> rest;
        for (const Edge& e : g.edges()) {
            if (!in(set, e.from) && !in(set, e.to)) {
                rest.push_back(e);
            }
        }
        return Graph::make(n, rest, direction(g)).and_then([&](const Graph& h) {
            return g.is_directed() ? topological_order(h).transform([](const auto& found) { return found.cycle.empty(); })
                                   : connected_components(h).transform([&](const auto& found) { return found.count + rest.size() == n; });
        }).value_or(false);
    };
    const auto fits = [&](const Result<VertexSubset>& s, auto good, bool most, bool limited) {
        const auto all = subsets(n, good);
        const auto sizes = all | std::views::transform([](std::uint64_t x) { return std::popcount(x); });
        const auto best = static_cast<std::size_t>(most ? std::ranges::max(sizes) : std::ranges::min(sizes));
        if (!s || !std::ranges::is_sorted(s->vertices) || !std::ranges::contains(all, mask(s->vertices)) ||
            std::popcount(mask(s->vertices)) != std::ssize(s->vertices)) {
            return false;
        }
        const std::size_t size = s->vertices.size();
        const bool bounded = most ? size <= best && best <= s->bound : s->bound <= best && best <= size;
        return bounded && (limited || s->is_optimal());
    };
    for (const bool limited : {false, true}) {
        const std::uint64_t nodes = limited ? static_cast<std::uint64_t>(budget) : kDefaultNodeBudget;
        if (!g.is_directed()) {
            if (!fits(maximum_independent_set(g, nodes), independent, true, limited)) {
                return "not a largest independent set";
            }
            if (!fits(minimum_vertex_cover(g, nodes), covers, false, limited)) {
                return "not a smallest vertex cover";
            }
        }
        if (!fits(minimum_dominating_set(g, nodes), dominates, false, limited)) {
            return "not a smallest dominating set";
        }
        if (!fits(minimum_feedback_vertex_set(g, nodes), acyclic, false, limited)) {
            return "not a smallest feedback vertex set";
        }
    }
    return fuzz::pass();
}
auto weighted_matching(const Graph& g) -> fuzz::Verdict {
    const auto matches = [&](const EdgeIds& edges) {
        std::set<Vertex> ends;
        for (const EdgeId e : edges) {
            ends.insert(g.edges()[e].from);
            ends.insert(g.edges()[e].to);
        }
        return ends.size() == 2 * edges.size();
    };
    std::int64_t heaviest = 0;
    std::pair<std::size_t, std::int64_t> most{0, 0};
    for (std::uint64_t set = 0; set < std::uint64_t{1} << g.edge_count(); ++set) {
        EdgeIds chosen;
        for (EdgeId e = 0; e < g.edge_count(); ++e) {
            if (in(set, e)) {
                chosen.push_back(e);
            }
        }
        if (matches(chosen)) {
            heaviest = std::max(heaviest, weight(g, chosen));
            most = std::max(most, std::pair{chosen.size(), weight(g, chosen)});
        }
    }
    const auto any = maximum_weight_matching(g);
    const auto largest = maximum_weight_matching(g, true);
    if (!any || !largest || !matches(any->edges) || !matches(largest->edges) ||
        weight(g, any->edges) != any->weight || weight(g, largest->edges) != largest->weight) {
        return "not a matching of that weight";
    }
    if (std::pair{largest->edges.size(), largest->weight} != most) {
        return "not the heaviest of the largest";
    }
    const auto maximum_matching_result = maximum_matching(g);
    if (!maximum_matching_result) { return "maximum_matching gives an error"; }
    if (most.first != maximum_matching_result->edges.size()) {
        return "not the heaviest of the largest";
    }
    return holds(any->weight == heaviest, "not the heaviest");
}
auto postman(const Graph& g) -> fuzz::Verdict {
    const auto walk = chinese_postman(g);
    const auto label_of = [](const auto& found) { return found.label; };
    const auto labels = g.is_directed() ? strongly_connected_components(g).transform(label_of) : connected_components(g).transform(label_of);
    if (!labels) { return "the components give an error"; }
    const bool possible = std::ranges::all_of(g.edges(), [&](const Edge& e) {
        return labels->at(e.from) == labels->at(g.edges().front().from) && labels->at(e.to) == labels->at(e.from);
    });
    if (walk.has_value() != possible) {
        return "found where there is none, or missed";
    }
    if (!possible || g.edge_count() == 0) {
        return fuzz::pass();
    }
    const std::set<EdgeId> used(walk->edges.begin(), walk->edges.end());
    if (!is_route(g, *walk) || walk->vertices.front() != walk->vertices.back() || used.size() != g.edge_count()) {
        return "not a closed walk over all edges";
    }
    // Shortest routes over pairs of the place and the set of edges used.
    using State = std::pair<Vertex, std::uint64_t>;
    const State start{g.edges().front().from, 0};
    std::map<State, std::int64_t> distance{{start, 0}};
    std::set<std::pair<std::int64_t, State>> open{{0, start}};
    while (!open.empty()) {
        const auto [d, state] = *open.begin();
        open.erase(open.begin());
        const auto [v, set] = state;
        if (v == start.first && set + 1 == std::uint64_t{1} << g.edge_count()) {
            return holds(d == walk->length, "a shorter walk exists");
        }
        for (const Step& s : steps(g, v)) {
            const State next{s.to, set | std::uint64_t{1} << s.edge};
            const std::int64_t through = d + g.edges()[s.edge].weight;
            const auto [at, fresh] = distance.try_emplace(next, through);
            if (!fresh && at->second <= through) {
                continue;
            }
            if (!fresh) {
                open.erase({at->second, next});
                at->second = through;
            }
            open.emplace(through, next);
        }
    }
    return "no walk was found by exhaustive search";
}

// --- Laws: making graphs ---------------------------------------------------------------------

auto is_simple(const Graph& g) -> bool {
    std::set<std::pair<Vertex, Vertex>> pairs;
    for (const Edge& e : g.edges()) {
        const auto pair = g.is_directed() ? std::pair{e.from, e.to} : std::pair{std::min(e.from, e.to), std::max(e.from, e.to)};
        if (e.from == e.to || e.weight != 1 || !pairs.insert(pair).second) {
            return false;
        }
    }
    return true;
}
// Simple, with u and v joined exactly if the predicate says so.
template <class Joined>
auto is_graph_of(const Result<Graph>& g, std::size_t n, bool directed, Joined joined) -> bool {
    if (!g || g->vertex_count() != n || g->is_directed() != directed || !is_simple(*g)) {
        return false;
    }
    const auto at = near_of(*g);
    for (Vertex u = 0; u < n; ++u) {
        for (Vertex v = 0; v < n; ++v) {
            if (u != v && at[u].contains(v) != joined(u, v)) {
                return false;
            }
        }
    }
    return true;
}
auto derived(const Graph& g, const Graph& other) -> fuzz::Verdict {
    const auto at = near_of(g);
    const std::size_t n = g.vertex_count();
    if (!is_graph_of(complement_graph(g), n, g.is_directed(), [&](Vertex u, Vertex v) { return !at[u].contains(v); })) {
        return "not the complement";
    }
    if (!is_graph_of(line_graph(g), g.edge_count(), g.is_directed(), [&](EdgeId a, EdgeId b) {
            const Edge& e = g.edges()[a];
            const Edge& f = g.edges()[b];
            return e.to == f.from ||
                   (!g.is_directed() && (e.to == f.to || e.from == f.from || e.from == f.to));
        })) {
        return "not the line graph";
    }
    const auto h = Graph::make(other.vertex_count(), std::vector<Edge>(other.edges().begin(), other.edges().end()),
                                direction(g));
    if (!h) { return "make gives an error"; }
    const auto by = near_of(*h);
    const std::size_t m = h->vertex_count();
    using enum GraphProduct;
    for (const GraphProduct kind : {cartesian, tensor, strong, lexicographic}) {
        const auto joined = [&](Vertex a, Vertex b) {
            const Vertex u = a / m;
            const Vertex v = b / m;
            const Vertex x = a % m;
            const Vertex y = b % m;
            const bool one = (u == v && by[x].contains(y)) || (x == y && at[u].contains(v));
            const bool both = at[u].contains(v) && by[x].contains(y);
            return kind == cartesian ? one
                   : kind == tensor  ? both
                   : kind == strong  ? one || both
                                     : at[u].contains(v) || (u == v && by[x].contains(y));
        };
        if (!is_graph_of(graph_product(g, *h, kind), n * m, g.is_directed(), joined)) {
            return "not the product";
        }
    }
    return fuzz::pass();
}
auto families(std::int64_t size, const Longs& steps_of_ring) -> fuzz::Verdict {
    const std::size_t d = index(size) % 6;
    if (!is_graph_of(hypercube_graph(d), std::size_t{1} << d, false,
                     [](Vertex u, Vertex v) { return std::has_single_bit(u ^ v); })) {
        return "not a hypercube";
    }
    const std::size_t n = index(size) % 8 + 1;
    for (std::size_t k = 1; k <= n; ++k) {
        const auto sets = subsets(n, [&](std::uint64_t s) { return std::popcount(s) == static_cast<int>(k); });
        if (!is_graph_of(kneser_graph(n, k), sets.size(), false,
                         [&](Vertex u, Vertex v) { return (sets[u] & sets[v]) == 0; })) {
            return "not a Kneser graph";
        }
    }
    const std::size_t ring = index(size) + 1;
    std::vector<std::size_t> offsets;
    for (const std::int64_t s : steps_of_ring) {
        offsets.push_back(index(s));
    }
    const auto circulant = circulant_graph(ring, offsets);
    if (std::ranges::any_of(offsets, [&](std::size_t s) { return s % ring == 0; })) {
        return holds(!circulant && circulant == std::unexpected(MathError::domain_error), "a loop was accepted");
    }
    return holds(is_graph_of(circulant, ring, false,
                             [&](Vertex u, Vertex v) {
                                 return std::ranges::any_of(offsets, [&](std::size_t s) {
                                     return (u + s) % ring == v || (v + s) % ring == u;
                                 });
                             }),
                 "not a circulant graph");
}
auto coded(const Longs& entries) -> fuzz::Verdict {
    Vertices code;
    for (const std::int64_t e : entries) {
        code.push_back(index(e) % (entries.size() + 2));
    }
    const auto tree = tree_from_pruefer_code(code);
    if (!tree || tree->edge_count() + 1 != tree->vertex_count() || connected_components(*tree)->count != 1) {
        return "not a tree";
    }
    const auto degree = vertex_degrees(*tree).out;
    for (Vertex v = 0; v < degree.size(); ++v) {
        if (degree[v] != static_cast<std::size_t>(std::ranges::count(code, v)) + 1) {
            return "a wrong degree";
        }
    }
    return holds(pruefer_code(*tree) == Result<Vertices>{code}, "another code");
}
auto models(std::int64_t size, std::int64_t k, double p, std::int64_t s) -> fuzz::Verdict {
    const std::size_t n = index(size);
    const std::size_t d = index(k);
    const auto seed = static_cast<std::uint64_t>(s);
    const auto er = erdos_renyi_graph(n, p, seed);
    if (!er || !is_simple(*er)) {
        return "Erdos-Renyi";
    }
    const auto erdos_renyi_graph_result = erdos_renyi_graph(n, 0.0, seed);
    if (!erdos_renyi_graph_result) { return "erdos_renyi_graph gives an error"; }
    if (erdos_renyi_graph_result->edge_count() != 0) {
        return "Erdos-Renyi";
    }
    const auto erdos_renyi_graph_result_2 = erdos_renyi_graph(n, 1.0, seed);
    if (!erdos_renyi_graph_result_2) { return "erdos_renyi_graph gives an error"; }
    if (erdos_renyi_graph_result_2->edge_count() != n * (n - 1) / 2) {
        return "Erdos-Renyi";
    }
    const auto ba = barabasi_albert_graph(n, d, seed);
    if (ba.has_value() != (d >= 1 && d < n)) {
        return "Barabasi-Albert: wrong domain";
    }
    if (ba) {
        std::vector<std::size_t> older(n, 0);
        for (const Edge& e : ba->edges()) {
            ++older[std::max(e.from, e.to)];
        }
        bool right = is_simple(*ba);
        for (Vertex v = 1; v < n; ++v) {
            right = right && older[v] == (v <= d ? 1 : d);
        }
        if (!right) {
            return "Barabasi-Albert";
        }
    }
    const auto ws = watts_strogatz_graph(n, d, p, seed);
    if (ws.has_value() != (d % 2 == 0 && d < n)) {
        return "Watts-Strogatz: wrong domain";
    }
    if (ws) {
        std::vector<std::size_t> offsets(d / 2);
        std::iota(offsets.begin(), offsets.end(), std::size_t{1});
        const auto circulant_graph_result = circulant_graph(n, offsets);
        if (!circulant_graph_result) { return "circulant_graph gives an error"; }
        const auto lattice = near_of(*circulant_graph_result);
        // Each vertex keeps one end of the d / 2 edges that it started.
        if (!is_simple(*ws) || ws->edge_count() != n * d / 2) {
            return "Watts-Strogatz";
        }
        const auto watts_strogatz_graph_result = watts_strogatz_graph(n, d, 0.0, seed);
        if (!watts_strogatz_graph_result) { return "watts_strogatz_graph gives an error"; }
        if (near_of(*watts_strogatz_graph_result) != lattice ||
            std::ranges::any_of(vertex_degrees(*ws).out, [&](std::size_t x) { return x < d / 2; })) {
            return "Watts-Strogatz";
        }
    }
    const auto regular = random_regular_graph(n, d, seed);
    if (regular.has_value() != (d < n && n * d % 2 == 0)) {
        return "regular: wrong domain";
    }
    return holds(!regular || (is_simple(*regular) && std::ranges::all_of(vertex_degrees(*regular).out,
                                                                         [&](std::size_t x) { return x == d; })),
                 "regular");
}
auto paired(const Longs& wanted, std::int64_t seed) -> fuzz::Verdict {
    std::vector<std::size_t> degrees;
    for (const std::int64_t d : wanted) {
        degrees.push_back(index(d));
    }
    const std::size_t sum = std::ranges::fold_left(degrees, std::size_t{0}, std::plus<>{});
    const auto g = configuration_model(degrees, static_cast<std::uint64_t>(seed));
    return holds(sum % 2 == 1 ? !g && g == std::unexpected(MathError::domain_error) : g && vertex_degrees(*g).out == degrees, "other degrees");
}

// --- Laws: routes that change, and grids --------------------------------------------------------------

// Closes, reopens and reweights edges and moves the start; after each step the route must be as
// short as one planned afresh.
auto replanned(const Graph& g, bool grid, std::int64_t seed) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    std::uint64_t state = static_cast<std::uint64_t>(seed);
    const auto draw = [&](std::size_t below) {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<std::size_t>((state >> 33U) % below);
    };
    RoutePlanner::Bound bound;
    if (grid) {  // rows of four
        bound = [](Vertex a, Vertex b) {
            const auto apart = [](Vertex x, Vertex y) { return static_cast<std::int64_t>(std::max(x, y) - std::min(x, y)); };
            return apart(a / 4, b / 4) + apart(a % 4, b % 4);
        };
    }
    Vertex from = draw(n);
    const Vertex to = draw(n);
    auto planner = RoutePlanner::make(g, from, to, bound);
    if (!planner) {
        return "failed";
    }
    std::vector<std::optional<std::int64_t>> weights;
    for (const Edge& e : g.edges()) {
        weights.emplace_back(e.weight);
    }
    for (int round = 0; round < 12; ++round) {
        std::vector<Edge> open;
        for (EdgeId e = 0; e < g.edge_count(); ++e) {
            if (weights[e]) {
                open.push_back({g.edges()[e].from, g.edges()[e].to, *weights[e]});
            }
        }
        const auto fresh = Graph::make(n, open, direction(g)).and_then([&](const auto& value) { return shortest_route(value, from, to); });
        if (!fresh) { return "make gives an error"; }
        const auto kept = planner->route();
        const std::uint64_t work = planner->expansions();
        if (planner->route() != kept || planner->expansions() != work) {
            return "asking again without a change was work";
        }
        if (kept.has_value() != fresh->has_value()) {
            return "found where there is none, or missed";
        }
        if (kept) {
            std::int64_t sum = 0;
            for (const EdgeId e : kept->edges) {
                sum += weights[e].value_or(kMaxTotalWeight / 100);
            }
            GraphRoute plain = *kept;
            plain.length = weight(g, plain.edges);
            if (sum != kept->length || kept->length != (*fresh)->length || !is_route(g, plain) ||
                kept->vertices.front() != from || kept->vertices.back() != to) {
                return "not a shortest route after the changes";
            }
        }
        for (std::size_t changes = draw(4); changes > 0 && g.edge_count() > 0; --changes) {
            const EdgeId e = draw(g.edge_count());
            weights[e] = draw(4) == 0 ? std::nullopt : std::optional{static_cast<std::int64_t>(draw(9)) + 1};
            if (!planner->set_weight(e, weights[e])) {
                return "a change was refused";
            }
        }
        if (draw(2) == 0) {
            from = kept && kept->vertices.size() > 1 && draw(3) != 0 ? kept->vertices.at(1) : draw(n);
            if (!planner->move_to(from)) {
                return "a move was refused";
            }
        }
    }
    return fuzz::pass();
}

auto jumped(std::int64_t rows, const Longs& cells, std::int64_t a, std::int64_t b) -> fuzz::Verdict {
    const auto columns = static_cast<std::int64_t>(cells.size()) / rows;
    std::vector<std::vector<std::uint8_t>> blocked(index(rows));
    auto next = cells.begin();
    for (auto& row : blocked) {
        for (std::int64_t c = 0; c < columns; ++c) {
            row.push_back(*next++ < 3 ? 1 : 0);
        }
    }
    const auto cell = [&](std::int64_t i) { return GridCell{i / columns, i % columns}; };
    const auto open = [&](GridCell c) {
        return c.row >= 0 && c.column >= 0 && c.row < rows && c.column < columns &&
               blocked[index(c.row)][index(c.column)] == 0;
    };
    const GridCell from = cell(a % (rows * columns));
    const GridCell to = cell(b % (rows * columns));
    const auto route = jump_point_search(blocked, from, to);
    if (!open(from) || !open(to)) {
        return holds(!route && route == std::unexpected(MathError::domain_error), "a blocked end was accepted");
    }
    std::vector<Edge> edges;
    for (std::int64_t i = 0; i < rows * columns; ++i) {
        for (const auto& [dr, dc] : {std::pair{0, 1}, std::pair{1, 0}, std::pair{1, 1}, std::pair{1, -1}}) {
            const GridCell c = cell(i);
            const GridCell d{c.row + dr, c.column + dc};
            if (open(c) && open(d)) {
                edges.push_back({index(i), index(d.row * columns + d.column), dr != 0 && dc != 0 ? 14 : 10});
            }
        }
    }
    const auto g = Graph::make(index(rows * columns), edges);
    if (!g) { return "make gives an error"; }
    const auto expected = shortest_route(*g, index(from.row * columns + from.column),
                                         index(to.row * columns + to.column));
    if (!expected) { return "shortest_route gives an error"; }
    if (!route || route->has_value() != expected->has_value()) {
        return "found where there is none, or missed";
    }
    if (!*expected) {
        return fuzz::pass();
    }
    const auto& way = (*route)->cells;
    std::int64_t length = 0;
    for (const auto& [c, d] : way | std::views::adjacent<2>) {
        const std::int64_t dr = std::abs(static_cast<int>(c.row - d.row));
        const std::int64_t dc = std::abs(static_cast<int>(c.column - d.column));
        if (!open(d) || std::max(dr, dc) != 1) {
            return "not a step";
        }
        length += dr + dc == 2 ? 14 : 10;
    }
    return holds(way.front() == from && way.back() == to && length == (*route)->length &&
                     length == (*expected)->length,
                 "not a shortest route");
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
    const auto wild = fuzz::Arbitrary<std::int64_t>::make();
    const auto degree = integers(-1, 14);
    const PowerOptions brief{.tolerance = 1e-9, .iterations = 200};
    const auto parameter = fuzz::mixed(fuzz::reals(0.0, 1.0), fuzz::any_real(), 0.2);
    return grid_graph(4, 4).transform([&](const auto& value) -> int { return fuzz::Suite("graph_algorithms_fuzz", 400)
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
        .function("vertex_degrees", [](const Graph& g) { return vertex_degrees(g).out; }, any)
        .function("closeness_centrality", [](const Graph& g) { return closeness_centrality(g, RouteLength::weights); }, any)
        .function("betweenness_centrality", [](const Graph& g) { return betweenness_centrality(g, RouteLength::weights); }, any)
        .function("eigenvector_centrality", [=](const Graph& g) { return eigenvector_centrality(g, brief); }, any)
        .function("katz_centrality",
                  [=](const Graph& g, double alpha, double beta) { return katz_centrality(g, alpha, beta, brief); }, any,
                  parameter, parameter)
        .function("page_rank", [=](const Graph& g, double damping) { return page_rank(g, damping, brief); }, any, parameter)
        .function("hubs_and_authorities",
                  [=](const Graph& g) { return hubs_and_authorities(g, brief).transform([](const HubScores& h) { return h.hub; }); }, any)
        .function("core_numbers", core_numbers, any)
        .function("triangle_counts", triangle_counts, any)
        .function("clustering", [](const Graph& g) { return clustering(g).transform([](const Clustering& c) { return c.local; }); }, any)
        .function("modularity",
                  [=](const Graph& g, const Longs& c) { return modularity(g, to_vertices(c)); }, any,
                  vectors_of(integers(0, 3), 0, 7))
        .function("louvain_communities", [](const Graph& g) { return louvain_communities(g); }, any)
        .function("label_propagation", [](const Graph& g) { return label_propagation(g); }, any)
        .function("planarity", planarity, any)
        .function("chordality", chordality, any)
        .function("maximal_cliques", [](const Graph& g) { return maximal_cliques(g, 6); }, any)
        .function("maximum_independent_set", [](const Graph& g) { return maximum_independent_set(g); }, any)
        .function("minimum_vertex_cover", [](const Graph& g) { return minimum_vertex_cover(g); }, any)
        .function("minimum_dominating_set", [](const Graph& g) { return minimum_dominating_set(g); }, any)
        .function("minimum_feedback_vertex_set", [](const Graph& g) { return minimum_feedback_vertex_set(g); }, any)
        .function("maximum_weight_matching", maximum_weight_matching, any, fuzz::one_of(std::vector<bool>{false, true}))
        .function("chinese_postman", chinese_postman, any)
        .function("complement_graph", complement_graph, any)
        .function("line_graph", line_graph, any)
        .function("graph_product", [](const Graph& g, const Graph& h) { return graph_product(g, h, GraphProduct::strong); },
                  any, any)
        .function("hypercube_graph", [](std::int64_t d) { return hypercube_graph(index(d) % 20 == 16 ? 17 : index(d) % 20 % 12); },
                  integers(0, 40))
        .function("kneser_graph", [](std::int64_t n, std::int64_t k) { return kneser_graph(index(n), index(k)); },
                  integers(-1, 12), integers(-1, 12))
        .function("circulant_graph",
                  [=](std::int64_t n, const Longs& offsets) { return circulant_graph(index(n), to_vertices(offsets)); },
                  fuzz::mixed(integers(0, 40), wild, 0.2), vectors_of(wild, 0, 4))
        .function("tree_from_pruefer_code", [=](const Longs& c) { return tree_from_pruefer_code(to_vertices(c)); },
                  vectors_of(integers(-1, 8), 0, 7))
        .function("pruefer_code", pruefer_code, any)
        .function("erdos_renyi_graph",
                  [](std::int64_t n, double p) { return erdos_renyi_graph(index(n), p, 1); },
                  fuzz::mixed(integers(0, 30), integers(-3, -1), 0.2), parameter)
        .function("barabasi_albert_graph",
                  [](std::int64_t n, std::int64_t m) { return barabasi_albert_graph(index(n), index(m), 1); }, degree, degree)
        .function("watts_strogatz_graph",
                  [](std::int64_t n, std::int64_t k, double p) { return watts_strogatz_graph(index(n), index(k), p, 1); },
                  degree, degree, parameter)
        .function("configuration_model",
                  [=](const Longs& d) { return configuration_model(to_vertices(d), 1); }, vectors_of(degree, 0, 5))
        .function("random_regular_graph",
                  [](std::int64_t n, std::int64_t d) { return random_regular_graph(index(n), index(d), 1); }, degree, degree)
        .function("RoutePlanner",
                  [](const Graph& g, std::int64_t a, std::int64_t b, std::int64_t w) {
                      return RoutePlanner::make(g, index(a), index(b)).and_then([&](RoutePlanner p) {
                          return p.set_weight(index(b), w)
                              .and_then([&] { return p.move_to(index(b)); })
                              .transform([&] { return p.route(); });
                      });
                  },
                  fuzz::mixed(any, graphs(6, 9, Shape::either, integers(1, 9)), 0.8), vertex, vertex, wild_weights())
        .function("jump_point_search",
                  [](const Longs& row, std::int64_t r, std::int64_t c) {
                      const std::vector<std::vector<std::uint8_t>> cells(2, std::vector<std::uint8_t>(row.begin(), row.end()));
                      return jump_point_search(cells, {.row = 0, .column = 0}, {.row = r, .column = c});
                  },
                  vectors_of(integers(0, 1), 0, 4), integers(-1, 2), fuzz::mixed(integers(-1, 4), wild, 0.2))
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
        .law("degrees", degrees, plain)
        .law("between", between, graphs(6, 10, Shape::either, integers(1, 3)), fuzz::one_of(std::vector<bool>{false, true}))
        .law("dominant", dominant, graphs(7, 12, Shape::either, integers(0, 4)))
        .law("katz", katz, plain, fuzz::reals(0.0, 0.9), fuzz::reals(-2.0, 2.0))
        .law("ranks", ranks, plain, fuzz::reals(0.0, 0.95))
        .law("hits", hits, plain)
        .law("cores", cores, graphs(8, 20, Shape::undirected, integers(1, 1)))
        .law("closed_triples", closed_triples, graphs(8, 18, Shape::undirected, integers(1, 1)))
        .law("partitioned", partitioned, graphs(8, 14, Shape::undirected), vectors_of(integers(0, 3), 8, 8), integers(0, 999))
        .law("settled", settled, graphs(9, 16, Shape::undirected), integers(0, 999))
        .law("drawn", drawn, graphs(9, 22, Shape::undirected))
        .law("drawn_sparse", drawn, graphs(14, 22, Shape::undirected))
        .law("drawable", drawable, planar_graphs(40))
        .law("chordal", chordal, graphs(8, 24, Shape::undirected))
        .law("cliques", cliques, graphs(7, 20, Shape::undirected))
        .law("vertex_sets", vertex_sets, graphs(7, 13, Shape::either), integers(0, 6))
        .law("weighted_matching", weighted_matching, graphs(7, 9, Shape::undirected, integers(-3, 9)))
        .law("postman", postman, graphs(5, 8, Shape::either))
        .law("postman_streets", postman, graphs(4, 9, Shape::undirected, integers(0, 9), 4))
        .law("derived", derived, graphs(6, 10, Shape::either), graphs(5, 7, Shape::undirected))
        .law("families", families, integers(0, 23), vectors_of(integers(0, 40), 0, 4))
        .law("coded", coded, vectors_of(integers(0, 99), 0, 12))
        .law("models", models, integers(1, 14), integers(0, 14), fuzz::reals(0.0, 1.0), integers(0, 999))
        .law("paired", paired, vectors_of(integers(0, 5), 0, 7), integers(0, 999))
        .law("replanned", replanned, graphs(8, 16, Shape::either, integers(1, 9)), fuzz::one_of(std::vector<bool>{false}),
             integers(0, 999'999))
        .law("replanned_grid", replanned, fuzz::one_of(std::vector<Graph>{value}),
             fuzz::one_of(std::vector<bool>{true}), integers(0, 999'999))
        .law("jumped", jumped, integers(1, 7), vectors_of(integers(0, 9), 7, 63), integers(0, 999), integers(0, 999))
        .run(); }).value_or(std::numeric_limits<int>::min());
}
