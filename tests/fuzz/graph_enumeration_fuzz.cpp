// Fuzz tests for nimblecas.graph_enumeration (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Lists are compared with all sets of edges: a set is a cycle if it is connected and has two edge ends at each of its
// vertices. A cycle basis is compared with the greedy choice among all cycles, circuits with a search for them.

import std;
import nimblecas.bigint;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_graphs;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_enumeration;

using namespace nimblecas;
using namespace nimblecas::graph_enumeration;
using fuzz::checked;
using fuzz::GraphShape;
using fuzz::verdict;

namespace {

auto index(std::int64_t v) -> std::size_t { return static_cast<std::size_t>(v); }
auto is_walk(const Graph& g, const GraphPath& p) -> bool {
    return p.vertices.size() == p.edges.size() + 1 && std::ranges::all_of(std::views::zip(p.edges, p.vertices, p.vertices | std::views::drop(1)), [&](const auto& step) {
        const auto [id, u, v] = step;
        const Edge& e = g.edges()[id];
        return (e.from == u && e.to == v) || (!g.is_directed() && e.from == v && e.to == u);
    });
}
auto chosen(const Graph& g, std::size_t mask) -> std::vector<EdgeId> {
    std::vector<EdgeId> out;
    for (EdgeId id = 0; id < g.edge_count(); ++id) {
        if ((mask >> id & 1U) != 0) {
            out.push_back(id);
        }
    }
    return out;
}
// Edge ends at each vertex: leaving, arriving.
auto ends_of(const Graph& g, const std::vector<EdgeId>& edges) -> std::map<Vertex, std::pair<int, int>> {
    std::map<Vertex, std::pair<int, int>> out;
    for (const EdgeId id : edges) {
        ++out[g.edges()[id].from].first;
        ++out[g.edges()[id].to].second;
    }
    return out;
}
auto is_connected(const Graph& g, const std::vector<EdgeId>& edges) -> bool {
    std::set<Vertex> seen{g.edges()[edges.front()].from};
    for (std::size_t round = 0; round < edges.size(); ++round) {
        for (const EdgeId id : edges) {
            const Edge& e = g.edges()[id];
            if (seen.contains(e.from) || seen.contains(e.to)) {
                seen.insert({e.from, e.to});
            }
        }
    }
    return seen.size() == ends_of(g, edges).size();
}
auto is_cycle(const Graph& g, const std::vector<EdgeId>& edges) -> bool {
    return !edges.empty() && is_connected(g, edges) && std::ranges::all_of(ends_of(g, edges) | std::views::values, [&](const auto& d) { return g.is_directed() ? d.first == 1 && d.second == 1 : d.first + d.second == 2; });
}
auto all_cycles(const Graph& g) -> std::set<std::vector<EdgeId>> {
    std::set<std::vector<EdgeId>> out;
    for (std::size_t mask = 1; mask < std::size_t{1} << g.edge_count(); ++mask) {
        if (auto edges = chosen(g, mask); is_cycle(g, edges)) {
            out.insert(std::move(edges));
        }
    }
    return out;
}
auto sorted(std::vector<EdgeId> edges) -> std::vector<EdgeId> {
    std::ranges::sort(edges);
    return edges;
}
// The first half of a list is what a smaller limit gives.
template <class T>
auto is_first_half(const Listing<T>& half, const Listing<T>& whole) -> bool {
    const std::size_t size = whole.items.size() / 2;
    return half.items == std::vector<T>(std::from_range, whole.items | std::views::take(size)) && half.all == (size == whole.items.size());
}

auto cycles(const Graph& g) -> fuzz::Verdict {
    const auto expected = all_cycles(g);
    return checked([&](const Listing<GraphPath>& list, const Listing<GraphPath>& half) -> fuzz::Verdict {
        std::set<std::vector<EdgeId>> found;
        std::vector<std::pair<Vertex, std::vector<EdgeId>>> order;
        for (const GraphPath& c : list.items) {
            if (!is_walk(g, c) || c.vertices.front() != c.vertices.back() || c.vertices.front() != std::ranges::min(c.vertices) || (!g.is_directed() && c.edges.front() > c.edges.back())) {
                return "not in the form that is promised";
            }
            found.insert(sorted(c.edges));
            order.emplace_back(c.vertices.front(), c.edges);
        }
        return verdict(list.all && found == expected && found.size() == list.items.size() && std::ranges::is_sorted(order) && is_first_half(half, list), "not all cycles once and in order");
    }, simple_cycles(g), simple_cycles(g, expected.size() / 2));
}

auto routes(const Graph& g, std::int64_t a, std::int64_t b) -> fuzz::Verdict {
    const Vertex from = index(a) % g.vertex_count();
    const Vertex to = index(b) % g.vertex_count();
    // A route and one more edge from its end to its beginning are a cycle.
    std::vector<Edge> edges(std::from_range, g.edges());
    edges.push_back({to, from});
    const Graph closed = fuzz::built(Graph::make(g.vertex_count(), std::move(edges), fuzz::direction_of(g)));
    std::set<std::vector<EdgeId>> expected;
    for (std::vector<EdgeId> cycle : all_cycles(closed)) {
        if (cycle.back() == g.edge_count()) {
            cycle.pop_back();
            expected.insert(std::move(cycle));
        }
    }
    return checked([&](const Listing<GraphPath>& list, const Listing<GraphPath>& half) -> fuzz::Verdict {
        std::set<std::vector<EdgeId>> found;
        for (const GraphPath& p : list.items) {
            if (!is_walk(g, p) || p.vertices.front() != from || p.vertices.back() != to) {
                return "not a route";
            }
            found.insert(sorted(p.edges));
        }
        return verdict(list.all && found == expected && found.size() == list.items.size() && std::ranges::is_sorted(list.items, {}, &GraphPath::edges) && is_first_half(half, list), "not all routes once and in order");
    }, simple_routes(g, from, to), simple_routes(g, from, to, expected.size() / 2));
}

auto forests(const Graph& g) -> fuzz::Verdict {
    return checked([&](const Components& c, const SpanningForest& best) -> fuzz::Verdict {
        std::vector<std::pair<std::int64_t, std::vector<EdgeId>>> expected;
        for (std::size_t mask = 0; mask < std::size_t{1} << g.edge_count(); ++mask) {
            auto edges = chosen(g, mask);
            std::int64_t weight = 0;
            std::vector<Edge> some;
            for (const EdgeId id : edges) {
                weight += g.edges()[id].weight;
                some.push_back(g.edges()[id]);
            }
            const bool spans = Graph::make(g.vertex_count(), std::move(some)).and_then(connected_components).transform([&](const Components& parts) { return parts.count == c.count; }).value_or(false);
            if (spans && edges.size() + c.count == g.vertex_count()) {
                expected.emplace_back(weight, std::move(edges));
            }
        }
        std::ranges::sort(expected);
        return checked([&](const Listing<SpanningForest>& list, const Listing<SpanningForest>& half) {
            const bool same = std::ranges::equal(list.items, expected, [](const SpanningForest& a, const auto& b) { return a.weight == b.first && a.edges == b.second; });
            return verdict(list.all && same && list.items.front().weight == best.weight && is_first_half(half, list), "not all forests in order");
        }, ranked_spanning_forests(g, expected.size()), ranked_spanning_forests(g, expected.size() / 2));
    }, connected_components(g), minimum_spanning_forest(g));
}

// Adds a set of edges to a basis over the numbers modulo 2; false if it depends on it.
auto extends(std::vector<std::size_t>& basis, std::size_t set) -> bool {
    for (const std::size_t b : basis) {
        set = std::min(set, set ^ b);
    }
    if (set == 0) {
        return false;
    }
    basis.push_back(set);
    std::ranges::sort(basis, std::greater{});
    return true;
}
auto mask_of(const std::vector<EdgeId>& edges) -> std::size_t {
    return std::ranges::fold_left(edges, std::size_t{0}, [](std::size_t m, EdgeId id) { return m | std::size_t{1} << id; });
}
auto bases(const Graph& g) -> fuzz::Verdict {
    // The cycles are the circuits of a matroid: taking the lightest that is independent is best.
    std::vector<std::pair<std::int64_t, std::size_t>> candidates;
    for (const auto& cycle : all_cycles(g)) {
        candidates.emplace_back(std::ranges::fold_left(cycle, std::int64_t{0}, [&](std::int64_t sum, EdgeId id) { return sum + g.edges()[id].weight; }), mask_of(cycle));
    }
    std::ranges::sort(candidates);
    std::vector<std::size_t> greedy;
    std::vector<std::int64_t> weights;
    for (const auto& [weight, set] : candidates) {
        if (extends(greedy, set)) {
            weights.push_back(weight);
        }
    }
    return checked([&](const std::vector<WeightedCycle>& basis) -> fuzz::Verdict {
        std::vector<std::size_t> own;
        for (const WeightedCycle& c : basis) {
            const std::int64_t weight = std::ranges::fold_left(c.cycle.edges, std::int64_t{0}, [&](std::int64_t sum, EdgeId id) { return sum + g.edges()[id].weight; });
            if (!is_walk(g, c.cycle) || c.cycle.vertices.front() != c.cycle.vertices.back() || !is_cycle(g, c.cycle.edges) || c.weight != weight || !extends(own, mask_of(c.cycle.edges))) {
                return "not a cycle, or one that depends on others";
            }
        }
        return verdict(std::ranges::equal(basis, weights, {}, &WeightedCycle::weight), "not the least weights");
    }, minimum_cycle_basis(g));
}

auto directed_counts(const Graph& g, std::int64_t r) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const Vertex root = index(r) % n;
    std::size_t trees = 0;
    for (std::size_t mask = 0; mask < std::size_t{1} << g.edge_count(); ++mask) {
        const auto edges = chosen(g, mask);
        if (edges.size() + 1 != n) {
            continue;
        }
        std::set<Vertex> seen{root};
        for (std::size_t round = 0; round < n; ++round) {
            for (const EdgeId id : edges) {
                if (seen.contains(g.edges()[id].from)) {
                    seen.insert(g.edges()[id].to);
                }
            }
        }
        trees += seen.size() == n ? 1 : 0;
    }
    // Circuits that begin with edge 0.
    std::size_t circuits = g.edge_count() == 0 ? 1 : 0;
    std::vector<std::uint8_t> used(g.edge_count(), 0);
    const auto walk = [&](const auto& self, Vertex at, std::size_t left) -> void {
        if (left == 0) {
            circuits += at == g.edges().front().from ? 1 : 0;
            return;
        }
        for (EdgeId id = 0; id < g.edge_count(); ++id) {
            if (used[id] == 0 && g.edges()[id].from == at) {
                used[id] = 1;
                self(self, g.edges()[id].to, left - 1);
                used[id] = 0;
            }
        }
    };
    if (g.edge_count() > 0) {
        used[0] = 1;
        walk(walk, g.edges().front().to, g.edge_count() - 1);
    }
    return checked([&](const BigInt& t, const BigInt& c) { return verdict(t == BigInt::from_u64(trees) && c == BigInt::from_u64(circuits), t == BigInt::from_u64(trees) ? "circuits" : "trees"); }, arborescence_count(g, root), euler_circuit_count(g));
}
// Directed graphs with as many edges out of each vertex as into it: closed walks put together.
auto balanced() -> fuzz::Domain<Graph> {
    return {.draw = [](fuzz::Source& s) {
        const std::size_t n = 1 + s.below(4);
        std::vector<Edge> edges;
        const std::size_t walks = 1 + s.below(3);
        for (std::size_t w = 0; w < walks; ++w) {
            const Vertex start = s.below(n);
            Vertex at = start;
            const std::size_t steps = s.below(3);
            for (std::size_t i = 0; i < steps; ++i) {
                const Vertex next = s.below(n);
                edges.push_back({at, next});
                at = next;
            }
            edges.push_back({at, start});
        }
        return fuzz::built(Graph::make(n, std::move(edges), Directedness::directed));
    }, .simpler = fuzz::simpler_graphs};
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    constexpr auto kMin = std::numeric_limits<std::int64_t>::min();
    const auto any = fuzz::graphs({.most_vertices = 6, .most_edges = 10, .shape = GraphShape::either, .weights = fuzz::mixed(integers(-2, 9), fuzz::one_of(std::vector<std::int64_t>{kMin, kMaxTotalWeight}), 0.05), .fewest_vertices = 0});
    const auto vertex = fuzz::mapped(integers(0, 6), index);
    const auto limit = fuzz::mapped(integers(0, 20), index);
    const auto small = fuzz::graphs({.most_vertices = 6, .most_edges = 10, .shape = GraphShape::either});
    return fuzz::Suite("nimblecas.graph_enumeration", 150)
        .function("simple_routes", simple_routes, any, vertex, vertex, limit)
        .function("simple_cycles", simple_cycles, any, limit)
        .function("ranked_spanning_forests", ranked_spanning_forests, any, limit)
        .function("minimum_cycle_basis", minimum_cycle_basis, any)
        .function("arborescence_count", arborescence_count, any, vertex)
        .function("euler_circuit_count", euler_circuit_count, any)
        .law("cycles", cycles, small)
        .law("routes", routes, fuzz::graphs({.most_vertices = 6, .most_edges = 9, .shape = GraphShape::either}), integers(0, 5), integers(0, 5))
        .law("forests", forests, fuzz::graphs({.most_vertices = 5, .most_edges = 9, .weights = integers(-2, 3)}))
        .law("bases", bases, fuzz::graphs({.most_vertices = 6, .most_edges = 11, .weights = integers(0, 4)}))
        .law("directed_counts", directed_counts, fuzz::graphs({.most_vertices = 4, .most_edges = 9, .shape = GraphShape::directed}), integers(0, 3))
        .law("balanced_counts", directed_counts, balanced(), integers(0, 3))
        .run();
}
