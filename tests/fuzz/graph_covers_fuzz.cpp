// Fuzz tests for nimblecas.graph_covers (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Each answer is compared with all sets of edges or vertices of small graphs; a cover by routes that share vertices is
// proved by the vertices apart, one without sharing by all sets of edges that make disjoint routes.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_graphs;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_covers;
import nimblecas.graph_operations;

using namespace nimblecas;
using namespace nimblecas::graph_covers;
using fuzz::checked;
using fuzz::GraphShape;
using fuzz::verdict;

namespace {

auto has(std::size_t set, std::size_t i) -> bool { return (set >> i & 1U) != 0; }
auto mask_of(const std::vector<EdgeId>& edges) -> std::size_t {
    return std::ranges::fold_left(edges, std::size_t{0}, [](std::size_t m, EdgeId id) { return m | std::size_t{1} << id; });
}
auto weight_of(const Graph& g, std::size_t set) -> std::int64_t {
    std::int64_t sum = 0;
    for (EdgeId id = 0; id < g.edge_count(); ++id) {
        sum += has(set, id) ? g.edges()[id].weight : 0;
    }
    return sum;
}
// The least value over the sets of edges that are good; nullopt if none is.
template <class Good, class Value>
auto least(const Graph& g, Good good, Value value) -> std::optional<std::int64_t> {
    std::optional<std::int64_t> best;
    for (std::size_t set = 0; set < std::size_t{1} << g.edge_count(); ++set) {
        if (good(set)) {
            best = std::min(best.value_or(std::numeric_limits<std::int64_t>::max()), value(set));
        }
    }
    return best;
}
auto count(std::size_t set) -> std::int64_t { return std::popcount(set); }

auto touching(const Graph& g) -> fuzz::Verdict {
    const auto touches_all = [&](std::size_t set) {
        std::set<Vertex> ends;
        for (EdgeId id = 0; id < g.edge_count(); ++id) {
            if (has(set, id)) {
                ends.insert({g.edges()[id].from, g.edges()[id].to});
            }
        }
        return ends.size() == g.vertex_count();
    };
    const auto best = least(g, touches_all, count);
    return checked([&](const std::optional<std::vector<EdgeId>>& cover) {
        const bool same = cover.has_value() == best.has_value() && (!cover || (std::cmp_equal(cover->size(), *best) && touches_all(mask_of(*cover)) && std::ranges::is_sorted(*cover)));
        return verdict(same, "not the fewest edges");
    }, minimum_edge_cover(g));
}

auto acyclic_without(const Graph& g, std::size_t set) -> bool {
    std::vector<EdgeId> gone;
    for (EdgeId id = 0; id < g.edge_count(); ++id) {
        if (has(set, id)) {
            gone.push_back(id);
        }
    }
    return graph_operations::without_edges(g, gone).and_then([](const graph_operations::GraphPart& p) { return shortest_cycle(p.graph); }).transform([](const std::vector<EdgeId>& c) { return c.empty(); }).value_or(false);
}
auto feedback(const Graph& g) -> fuzz::Verdict {
    const auto best = least(g, [&](std::size_t set) { return acyclic_without(g, set); }, [&](std::size_t set) { return weight_of(g, set); });
    return checked([&](const EdgeChoice& c) { return verdict(best == c.weight && weight_of(g, mask_of(c.edges)) == c.weight && acyclic_without(g, mask_of(c.edges)), "not the lightest edges"); }, minimum_feedback_edges(g));
}

auto cut(const Graph& g) -> fuzz::Verdict {
    std::int64_t best = 0;
    for (std::size_t side = 0; side < std::size_t{1} << g.vertex_count(); ++side) {
        std::int64_t weight = 0;
        for (const Edge& e : g.edges()) {
            weight += has(side, e.from) != has(side, e.to) ? e.weight : 0;
        }
        best = std::max(best, weight);
    }
    return checked([&](const GlobalCut& c, const Components& parts) -> fuzz::Verdict {
        std::int64_t weight = 0;
        std::vector<EdgeId> edges;
        for (EdgeId id = 0; id < g.edge_count(); ++id) {
            if (c.side[g.edges()[id].from] != c.side[g.edges()[id].to]) {
                weight += g.edges()[id].weight;
                edges.push_back(id);
            }
        }
        std::set<std::size_t> met;
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            if (met.insert(parts.label[v]).second && c.side[v] != 0) {
                return "the first vertex is on side 1";
            }
        }
        return verdict(c.weight == best && weight == best && edges == c.edges, "not the heaviest cut");
    }, maximum_cut(g), connected_components(g));
}

auto routed(const Graph& g, bool sharing) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    return checked([&](const RouteCover& c, const std::vector<std::vector<std::uint8_t>>& reaches) -> fuzz::Verdict {
        std::multiset<Vertex> visited;
        std::size_t steps = 0;
        for (const auto& route : c.routes) {
            visited.insert_range(route);
            steps += route.size() - 1;
            for (const auto& [u, v] : std::views::zip(route, route | std::views::drop(1))) {
                if (std::ranges::none_of(g.edges(), [&](const Edge& e) { return e.from == u && e.to == v; })) {
                    return "a step is no edge";
                }
            }
        }
        if (std::set<Vertex>(visited.begin(), visited.end()).size() != n || !std::ranges::is_sorted(c.routes, {}, [](const auto& r) { return r.front(); })) {
            return "a vertex is left out";
        }
        if (sharing) {
            const bool apart = std::ranges::all_of(c.apart, [&](Vertex u) { return std::ranges::all_of(c.apart, [&](Vertex v) { return u == v || reaches[u][v] == 0; }); });
            return verdict(apart && c.apart.size() == c.routes.size(), "no proof that these are the fewest");
        }
        // Each edge that is used saves a route, if no two leave or arrive at one vertex.
        const auto fits = [&](std::size_t set) {
            std::set<Vertex> out;
            std::set<Vertex> in;
            for (EdgeId id = 0; id < g.edge_count(); ++id) {
                if (has(set, id) && (!out.insert(g.edges()[id].from).second || !in.insert(g.edges()[id].to).second)) {
                    return false;
                }
            }
            return true;
        };
        const auto best = least(g, fits, [](std::size_t set) { return -count(set); });
        return verdict(visited.size() == n && std::cmp_equal(steps, -best.value_or(0)) && c.apart.empty(), "not the fewest disjoint routes");
    }, minimum_route_cover(g, sharing ? SharedParts::vertices : SharedParts::nothing), transitive_closure(g));
}

auto cliques(const Graph& g) -> fuzz::Verdict {
    return checked([&](const Colouring& c, const Graph& missing, const VertexSubset& apart) -> fuzz::Verdict {
        const bool proper = std::ranges::none_of(missing.edges(), [&](const Edge& e) { return c.colour[e.from] == c.colour[e.to]; });
        // Vertices without edges between them are in different cliques.
        return verdict(proper && c.lower_bound == c.colours && c.colours >= apart.vertices.size() && std::set<std::size_t>(c.colour.begin(), c.colour.end()).size() == c.colours, "not a cover by cliques");
    }, minimum_clique_cover(g), complement_graph(g), maximum_independent_set(graph_operations::simple_graph(g).value_or(Graph{})));
}

// Edges from smaller to greater vertices, under other names.
auto acyclic(std::size_t most_vertices, std::size_t most_edges) -> fuzz::Domain<Graph> {
    return {.draw = [=](fuzz::Source& s) {
        const std::size_t n = 2 + s.below(most_vertices - 1);
        const std::size_t m = s.below(most_edges + 1);
        std::vector<Edge> edges;
        for (std::size_t i = 0; i < m; ++i) {
            const Vertex u = s.below(n);
            const Vertex v = s.below(n);
            if (u != v) {
                edges.push_back({std::min(u, v), std::max(u, v)});
            }
        }
        const std::uint64_t seed = s.bits();
        return fuzz::shuffled(fuzz::built(Graph::make(n, std::move(edges), Directedness::directed)), fuzz::permutation_of(n, seed), seed);
    }, .simpler = fuzz::simpler_graphs};
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto wild = fuzz::mixed(integers(-2, 9), fuzz::one_of(std::vector<std::int64_t>{std::numeric_limits<std::int64_t>::min(), kMaxTotalWeight}), 0.05);
    const auto any = fuzz::graphs({.most_vertices = 7, .most_edges = 12, .shape = GraphShape::either, .weights = wild, .fewest_vertices = 0});
    const auto flags = fuzz::one_of(std::vector<bool>{false, true});
    return fuzz::Suite("nimblecas.graph_covers", 150)
        .function("minimum_edge_cover", minimum_edge_cover, any)
        .function("minimum_route_cover", [](const Graph& g, bool sharing) { return minimum_route_cover(g, sharing ? SharedParts::vertices : SharedParts::nothing); }, any, flags)
        .function("minimum_clique_cover", [](const Graph& g, std::int64_t budget) { return minimum_clique_cover(g, static_cast<std::uint64_t>(budget)); }, any, integers(0, 99))
        .function("minimum_feedback_edges", minimum_feedback_edges, any)
        .function("maximum_cut", maximum_cut, any)
        .law("touching", touching, fuzz::graphs({.most_vertices = 6, .most_edges = 11}))
        .law("feedback", feedback, fuzz::graphs({.most_vertices = 6, .most_edges = 10, .shape = GraphShape::either, .weights = integers(0, 5)}))
        .law("feedback_directed", feedback, fuzz::graphs({.most_vertices = 5, .most_edges = 11, .shape = GraphShape::directed, .weights = integers(0, 5)}))
        .law("cut", cut, fuzz::graphs({.most_vertices = 9, .most_edges = 20, .weights = integers(-3, 6)}))
        .law("routed", routed, acyclic(8, 11), flags)
        .law("cliques", cliques, fuzz::graphs({.most_vertices = 9, .most_edges = 26}))
        .run();
}
