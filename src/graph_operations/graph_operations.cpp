// NimbleCAS graphs made from graphs.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_operations;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graph;
import nimblecas.graph_algorithms;

namespace nimblecas::graph_operations {
namespace {

constexpr std::size_t kMaxDense = 4096;  // vertices where all pairs are looked at

using Pair = std::pair<Vertex, Vertex>;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto way_of(const Graph& g) -> Directedness {
    return g.is_directed() ? Directedness::directed : Directedness::undirected;
}
auto pair_of(const Graph& g, Vertex u, Vertex v) -> Pair {
    return g.is_directed() || u < v ? Pair{u, v} : Pair{v, u};
}
auto same_kind(const Graph& g, const Graph& h) -> Result<void> { return require(g.is_directed() == h.is_directed()); }

// Whether every entry is below `bound` and none is there twice.
auto are_different(std::span<const std::size_t> some, std::size_t bound) -> bool {
    std::set<std::size_t> seen;
    return std::ranges::all_of(some, [&](std::size_t v) { return v < bound && seen.insert(v).second; });
}

// a * b + c, or nothing above 2^30, which is above every limit.
auto size_of(std::size_t a, std::size_t b, std::size_t c = 0) -> std::size_t {
    constexpr std::size_t kHuge = std::size_t{1} << 30;
    if (a > kHuge || b > kHuge || c > kHuge || (b != 0 && a > kHuge / b)) {
        return kHuge;
    }
    return a * b + c;
}
auto fits(std::size_t vertices, std::size_t edges) -> Result<void> {
    return require(vertices <= Graph::kMaxVertices && edges <= Graph::kMaxEdges, MathError::not_implemented);
}

// The neighbours of each vertex, ascending, without itself.
using Neighbours = std::vector<std::vector<Vertex>>;
auto neighbours(const Graph& g) -> Neighbours {
    Neighbours at(g.vertex_count());
    for (const Edge& e : g.edges()) {
        if (e.from != e.to) {
            at[e.from].push_back(e.to);
            if (!g.is_directed()) {
                at[e.to].push_back(e.from);
            }
        }
    }
    for (auto& list : at) {
        std::ranges::sort(list);
        const auto rest = std::ranges::unique(list);
        list.erase(rest.begin(), rest.end());
    }
    return at;
}

// The weight of the first edge between each pair that is joined.
using WeightedPairs = std::map<Pair, std::int64_t>;
auto pairs_of(const Graph& g) -> WeightedPairs {
    WeightedPairs out;
    for (const Edge& e : g.edges()) {
        if (e.from != e.to) {
            out.try_emplace(pair_of(g, e.from, e.to), e.weight);
        }
    }
    return out;
}
auto graph_of(std::size_t n, const WeightedPairs& pairs, Directedness d) -> Result<Graph> {
    return fits(n, pairs.size()).and_then([&] {
        std::vector<Edge> edges;
        for (const auto& [ends, weight] : pairs) {
            edges.push_back({ends.first, ends.second, weight});
        }
        return Graph::make(n, std::move(edges), d);
    });
}

// The graph on n vertices with an edge for each pair that `joined` accepts.
template <class F>
auto dense(std::size_t n, Directedness d, F joined) -> Result<Graph> {
    return require(n <= kMaxDense, MathError::not_implemented).and_then([&]() -> Result<Graph> {
        std::vector<Edge> edges;
        for (Vertex u = 0; u < n; ++u) {
            for (Vertex v = d == Directedness::directed ? 0 : u + 1; v < n; ++v) {
                if (u != v && joined(u, v)) {
                    edges.push_back({u, v});
                }
            }
            if (edges.size() > Graph::kMaxEdges) {
                return std::unexpected(MathError::not_implemented);
            }
        }
        return Graph::make(n, std::move(edges), d);
    });
}

auto joined_in(const Neighbours& at, Vertex u, Vertex v) -> bool { return std::ranges::binary_search(at[u], v); }

// The whole graph with some of its vertices and edges.
auto part_of(const Graph& g, std::vector<Vertex> vertices, std::vector<EdgeId> edges) -> Result<GraphPart> {
    std::vector<std::size_t> number(g.vertex_count(), 0);
    for (std::size_t i = 0; i < vertices.size(); ++i) {
        number[vertices[i]] = i;
    }
    std::vector<Edge> kept;
    for (const EdgeId id : edges) {
        const Edge& e = g.edges()[id];
        kept.push_back({number[e.from], number[e.to], e.weight});
    }
    return Graph::make(vertices.size(), std::move(kept), way_of(g)).transform([&](Graph part) {
        return GraphPart{.graph = std::move(part), .vertices = std::move(vertices), .edges = std::move(edges)};
    });
}

// The copies of a graph, each with the vertices moved by `offset`.
auto copy_edges(const Graph& g, std::size_t offset, std::vector<Edge>& into) -> void {
    for (const Edge& e : g.edges()) {
        into.push_back({e.from + offset, e.to + offset, e.weight});
    }
}

auto sum(std::int64_t a, std::int64_t b) -> Result<std::int64_t> {
    constexpr auto kMost = std::numeric_limits<std::int64_t>::max();
    constexpr auto kLeast = std::numeric_limits<std::int64_t>::min();
    return require(b > 0 ? a <= kMost - b : a >= kLeast - b, MathError::overflow).transform([&] { return a + b; });
}
auto add_to(std::int64_t& entry, std::int64_t value) -> Result<void> {
    return sum(entry, value).transform([&](std::int64_t total) { entry = total; });
}

}  // namespace

auto induced_subgraph(const Graph& g, std::span<const Vertex> vertices) -> Result<GraphPart> {
    return require(are_different(vertices, g.vertex_count())).and_then([&] {
        std::vector<std::uint8_t> chosen(g.vertex_count(), 0);
        for (const Vertex v : vertices) {
            chosen[v] = 1;
        }
        std::vector<EdgeId> edges;
        for (EdgeId id = 0; id < g.edge_count(); ++id) {
            if (chosen[g.edges()[id].from] != 0 && chosen[g.edges()[id].to] != 0) {
                edges.push_back(id);
            }
        }
        return part_of(g, {std::from_range, vertices}, std::move(edges));
    });
}

auto edge_subgraph(const Graph& g, std::span<const EdgeId> edges) -> Result<GraphPart> {
    return require(are_different(edges, g.edge_count())).and_then([&] {
        std::set<Vertex> ends;
        for (const EdgeId id : edges) {
            ends.insert({g.edges()[id].from, g.edges()[id].to});
        }
        return part_of(g, {std::from_range, ends}, {std::from_range, edges});
    });
}

auto without_vertices(const Graph& g, std::span<const Vertex> vertices) -> Result<GraphPart> {
    return require(are_different(vertices, g.vertex_count())).and_then([&] {
        const std::set<Vertex> gone(std::from_range, vertices);
        std::vector<Vertex> kept;
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            if (!gone.contains(v)) {
                kept.push_back(v);
            }
        }
        return induced_subgraph(g, kept);
    });
}

auto without_edges(const Graph& g, std::span<const EdgeId> edges) -> Result<GraphPart> {
    return require(are_different(edges, g.edge_count())).and_then([&] {
        const std::set<EdgeId> gone(std::from_range, edges);
        std::vector<EdgeId> kept;
        for (EdgeId id = 0; id < g.edge_count(); ++id) {
            if (!gone.contains(id)) {
                kept.push_back(id);
            }
        }
        return part_of(g, {std::from_range, std::views::iota(Vertex{0}, g.vertex_count())}, std::move(kept));
    });
}

auto neighbourhood_graph(const Graph& g, Vertex centre, std::size_t radius) -> Result<GraphPart> {
    return require(centre < g.vertex_count()).and_then([&] {
        const auto at = neighbours(g);
        std::set<Vertex> reached{centre};
        std::vector<Vertex> front{centre};
        for (std::size_t step = 0; step < radius && !front.empty(); ++step) {
            std::vector<Vertex> next;
            for (const Vertex v : front) {
                for (const Vertex w : at[v]) {
                    if (reached.insert(w).second) {
                        next.push_back(w);
                    }
                }
            }
            front = std::move(next);
        }
        return induced_subgraph(g, std::vector<Vertex>(std::from_range, reached));
    });
}

auto extended_graph(const Graph& g, std::size_t vertices, std::span<const Edge> edges) -> Result<Graph> {
    return require(vertices <= Graph::kMaxVertices, MathError::not_implemented).and_then([&] {
        std::vector<Edge> all(std::from_range, g.edges());
        all.append_range(edges);
        return Graph::make(g.vertex_count() + vertices, std::move(all), way_of(g));
    });
}

auto renamed_graph(const Graph& g, std::span<const Vertex> name) -> Result<Graph> {
    return require(name.size() == g.vertex_count() && are_different(name, g.vertex_count())).and_then([&] {
        std::vector<Edge> edges(std::from_range, g.edges());
        for (Edge& e : edges) {
            e = {name[e.from], name[e.to], e.weight};
        }
        return Graph::make(g.vertex_count(), std::move(edges), way_of(g));
    });
}

auto reversed_graph(const Graph& g) -> Result<Graph> {
    std::vector<Edge> edges(std::from_range, g.edges());
    if (g.is_directed()) {
        for (Edge& e : edges) {
            std::swap(e.from, e.to);
        }
    }
    return Graph::make(g.vertex_count(), std::move(edges), way_of(g));
}

auto undirected_graph(const Graph& g) -> Result<Graph> {
    return Graph::make(g.vertex_count(), {std::from_range, g.edges()});
}

auto directed_graph(const Graph& g) -> Result<Graph> {
    if (g.is_directed()) {
        return g;
    }
    std::vector<Edge> edges;
    for (const Edge& e : g.edges()) {
        edges.push_back(e);
        if (e.from != e.to) {
            edges.push_back({e.to, e.from, e.weight});
        }
    }
    return Graph::make(g.vertex_count(), std::move(edges), Directedness::directed);
}

auto oriented_graph(const Graph& g, std::span<const Vertex> order) -> Result<Graph> {
    return require(!g.is_directed() && order.size() == g.vertex_count() && are_different(order, g.vertex_count())).and_then([&]() -> Result<Graph> {
        std::vector<std::size_t> place(order.size(), 0);
        for (std::size_t i = 0; i < order.size(); ++i) {
            place[order[i]] = i;
        }
        std::vector<Edge> edges(std::from_range, g.edges());
        for (Edge& e : edges) {
            if (e.from == e.to) {
                return std::unexpected(MathError::domain_error);
            }
            if (place[e.from] > place[e.to]) {
                std::swap(e.from, e.to);
            }
        }
        return Graph::make(g.vertex_count(), std::move(edges), Directedness::directed);
    });
}

auto simple_graph(const Graph& g, MergedWeight weight) -> Result<Graph> {
    std::map<Pair, std::size_t> number;
    std::vector<Edge> edges;
    return try_for_each(g.edges(), [&](const Edge& e) -> Result<void> {
               if (e.from == e.to) {
                   return {};
               }
               const auto [at, fresh] = number.try_emplace(pair_of(g, e.from, e.to), edges.size());
               if (fresh) {
                   edges.push_back(e);
                   return {};
               }
               std::int64_t& kept = edges[at->second].weight;
               switch (weight) {
                   case MergedWeight::first: return {};
                   case MergedWeight::sum: return add_to(kept, e.weight);
                   case MergedWeight::least: kept = std::min(kept, e.weight); return {};
                   case MergedWeight::greatest: kept = std::max(kept, e.weight); return {};
               }
               return std::unexpected(MathError::domain_error);
           })
        .and_then([&] { return Graph::make(g.vertex_count(), std::move(edges), way_of(g)); });
}

auto graph_union(const Graph& g, const Graph& h) -> Result<Graph> {
    return same_kind(g, h).and_then([&] {
        auto pairs = pairs_of(g);
        pairs.insert_range(pairs_of(h));
        return graph_of(std::max(g.vertex_count(), h.vertex_count()), pairs, way_of(g));
    });
}
auto graph_intersection(const Graph& g, const Graph& h) -> Result<Graph> {
    return same_kind(g, h).and_then([&] {
        auto pairs = pairs_of(g);
        const auto others = pairs_of(h);
        std::erase_if(pairs, [&](const auto& p) { return !others.contains(p.first); });
        return graph_of(std::min(g.vertex_count(), h.vertex_count()), pairs, way_of(g));
    });
}
auto graph_difference(const Graph& g, const Graph& h) -> Result<Graph> {
    return same_kind(g, h).and_then([&] {
        auto pairs = pairs_of(g);
        const auto others = pairs_of(h);
        std::erase_if(pairs, [&](const auto& p) { return others.contains(p.first); });
        return graph_of(g.vertex_count(), pairs, way_of(g));
    });
}
auto graph_symmetric_difference(const Graph& g, const Graph& h) -> Result<Graph> {
    return same_kind(g, h).and_then([&] {
        const auto first = pairs_of(g);
        const auto second = pairs_of(h);
        WeightedPairs pairs;
        const auto only = [&](const WeightedPairs& one, const WeightedPairs& other) {
            for (const auto& p : one) {
                if (!other.contains(p.first)) {
                    pairs.insert(p);
                }
            }
        };
        only(first, second);
        only(second, first);
        return graph_of(std::max(g.vertex_count(), h.vertex_count()), pairs, way_of(g));
    });
}

auto disjoint_union(std::span<const Graph> graphs) -> Result<Graph> {
    if (graphs.empty()) {
        return Graph{};
    }
    std::size_t n = 0;
    std::vector<Edge> edges;
    return try_for_each(graphs, [&](const Graph& g) {
               return same_kind(g, graphs.front())
                   .and_then([&] { return fits(n + g.vertex_count(), edges.size() + g.edge_count()); })
                   .transform([&] {
                       copy_edges(g, n, edges);
                       n += g.vertex_count();
                   });
           })
        .and_then([&] { return Graph::make(n, std::move(edges), way_of(graphs.front())); });
}

auto graph_join(const Graph& g, const Graph& h) -> Result<Graph> {
    const std::size_t n = g.vertex_count();
    const std::size_t m = h.vertex_count();
    const std::size_t ways = g.is_directed() ? 2 : 1;
    return same_kind(g, h).and_then([&] { return fits(n + m, size_of(size_of(n, m), ways, g.edge_count() + h.edge_count())); }).and_then([&] {
        std::vector<Edge> edges(std::from_range, g.edges());
        copy_edges(h, n, edges);
        for (Vertex u = 0; u < n; ++u) {
            for (Vertex v = 0; v < m; ++v) {
                edges.push_back({u, n + v});
                if (g.is_directed()) {
                    edges.push_back({n + v, u});
                }
            }
        }
        return Graph::make(n + m, std::move(edges), way_of(g));
    });
}

auto corona_product(const Graph& g, const Graph& h) -> Result<Graph> {
    const std::size_t n = g.vertex_count();
    const std::size_t m = h.vertex_count();
    return same_kind(g, h).and_then([&] { return fits(size_of(n, m, n), size_of(n, m + h.edge_count(), g.edge_count())); }).and_then([&] {
        std::vector<Edge> edges(std::from_range, g.edges());
        for (Vertex v = 0; v < n; ++v) {
            const std::size_t first = n + v * m;
            copy_edges(h, first, edges);
            for (Vertex x = 0; x < m; ++x) {
                edges.push_back({v, first + x});
            }
        }
        return Graph::make(n + n * m, std::move(edges), way_of(g));
    });
}

auto rooted_product(const Graph& g, const Graph& h, Vertex root) -> Result<Graph> {
    const std::size_t n = g.vertex_count();
    const std::size_t m = h.vertex_count();
    return same_kind(g, h)
        .and_then([&] { return require(root < m); })
        .and_then([&] { return fits(size_of(n, m), size_of(n, h.edge_count(), g.edge_count())); })
        .and_then([&] {
            std::vector<Edge> edges;
            for (const Edge& e : g.edges()) {
                edges.push_back({e.from * m + root, e.to * m + root, e.weight});
            }
            for (Vertex v = 0; v < n; ++v) {
                copy_edges(h, v * m, edges);
            }
            return Graph::make(n * m, std::move(edges), way_of(g));
        });
}

auto further_product(const Graph& g, const Graph& h, FurtherProduct kind) -> Result<Graph> {
    return same_kind(g, h).and_then([&] {
        const std::size_t m = std::max<std::size_t>(h.vertex_count(), 1);
        const auto first = neighbours(g);
        const auto second = neighbours(h);
        return dense(size_of(g.vertex_count(), h.vertex_count()), way_of(g), [&](std::size_t a, std::size_t b) {
            const Vertex u = a / m;
            const Vertex v = b / m;
            const Vertex x = a % m;
            const Vertex y = b % m;
            const bool in_first = joined_in(first, u, v);
            const bool in_second = joined_in(second, x, y);
            return kind == FurtherProduct::disjunctive ? in_first || in_second
                                                       : u != v && x != y && in_first == in_second;
        });
    });
}

auto quotient_graph(const Graph& g, std::span<const std::size_t> part, bool loops) -> Result<Contraction> {
    return require(part.size() == g.vertex_count()).and_then([&] {
        Contraction c;
        std::map<std::size_t, Vertex> number;
        for (const std::size_t p : part) {
            c.image.push_back(number.try_emplace(p, number.size()).first->second);
        }
        std::vector<Edge> edges;
        for (EdgeId id = 0; id < g.edge_count(); ++id) {
            const Edge& e = g.edges()[id];
            const Edge moved{c.image[e.from], c.image[e.to], e.weight};
            if (loops || moved.from != moved.to) {
                edges.push_back(moved);
                c.edges.push_back(id);
            }
        }
        return Graph::make(number.size(), std::move(edges), way_of(g)).transform([&](Graph q) {
            c.graph = std::move(q);
            return std::move(c);
        });
    });
}

auto contracted_graph(const Graph& g, std::span<const EdgeId> edges) -> Result<Contraction> {
    return require(are_different(edges, g.edge_count()))
        .and_then([&] { return without_edges(g, edges); })
        .and_then([&](const GraphPart& rest) {
            std::vector<Edge> some;
            for (const EdgeId id : edges) {
                some.push_back(g.edges()[id]);
            }
            return Graph::make(g.vertex_count(), std::move(some))
                .and_then([](const Graph& tied) { return connected_components(tied); })
                .and_then([&](const Components& c) { return quotient_graph(rest.graph, c.label, true); })
                .transform([&](Contraction c) {
                    for (EdgeId& id : c.edges) {
                        id = rest.edges[id];
                    }
                    return c;
                });
        });
}

auto subdivided_graph(const Graph& g, std::span<const std::size_t> times) -> Result<Graph> {
    if (times.size() != g.edge_count()) {
        return std::unexpected(MathError::domain_error);
    }
    std::size_t n = g.vertex_count();
    std::vector<Edge> edges;
    for (const auto& [e, count] : std::views::zip(g.edges(), times)) {
        if (count > Graph::kMaxVertices || !fits(n + count, edges.size() + count + 1)) {
            return std::unexpected(MathError::not_implemented);
        }
        Vertex last = e.from;
        for (std::size_t i = 0; i < count; ++i) {
            edges.push_back({last, n, e.weight});
            last = n++;
        }
        edges.push_back({last, e.to, e.weight});
    }
    return Graph::make(n, std::move(edges), way_of(g));
}
auto subdivided_graph(const Graph& g, std::size_t times) -> Result<Graph> {
    return subdivided_graph(g, std::vector<std::size_t>(g.edge_count(), times));
}

auto graph_power(const Graph& g, std::size_t k) -> Result<Graph> {
    return require(k > 0).and_then([&]() -> Result<Graph> {
        const auto at = neighbours(g);
        std::vector<Edge> edges;
        std::vector<std::size_t> seen(g.vertex_count(), g.vertex_count());
        for (Vertex start = 0; start < g.vertex_count(); ++start) {
            seen[start] = start;
            std::vector<Vertex> reached{start};
            std::size_t done = 0;
            for (std::size_t step = 0; step < k && done < reached.size(); ++step) {
                for (const std::size_t end = reached.size(); done < end; ++done) {
                    const Vertex v = reached[done];
                    for (const Vertex w : at[v]) {
                        if (std::exchange(seen[w], start) != start) {
                            reached.push_back(w);
                        }
                    }
                }
            }
            std::ranges::sort(reached);
            for (const Vertex w : reached) {
                if (g.is_directed() ? w != start : w > start) {
                    edges.push_back({start, w});
                }
            }
            if (edges.size() > Graph::kMaxEdges) {
                return std::unexpected(MathError::not_implemented);
            }
        }
        return Graph::make(g.vertex_count(), std::move(edges), way_of(g));
    });
}

auto mycielskian(const Graph& g, std::size_t levels) -> Result<Graph> {
    const std::size_t n = g.vertex_count();
    return require(!g.is_directed() && levels > 0).and_then([&] {
        const auto pairs = pairs_of(g);
        const std::size_t twice = 2 * pairs.size();
        return fits(size_of(n, levels, n + 1), size_of(levels, twice, pairs.size() + n)).and_then([&] {
            WeightedPairs all;
            const std::size_t top = n * levels + n;
            for (const auto& ends : pairs | std::views::keys) {
                all.emplace(ends, 1);
                for (std::size_t level = 1; level <= levels; ++level) {
                    const std::size_t here = level * n;
                    const std::size_t below = here - n;
                    all.emplace(Pair{below + ends.first, here + ends.second}, 1);
                    all.emplace(Pair{below + ends.second, here + ends.first}, 1);
                }
            }
            for (Vertex v = top - n; v < top; ++v) {
                all.emplace(Pair{v, top}, 1);
            }
            return graph_of(top + 1, all, Directedness::undirected);
        });
    });
}

auto total_graph(const Graph& g) -> Result<Graph> {
    const std::size_t n = g.vertex_count();
    return require(!g.is_directed() && pairs_of(g).size() == g.edge_count())
        .and_then([&] { return line_graph(g); })
        .and_then([&](const Graph& lines) {
            WeightedPairs all;
            for (EdgeId id = 0; id < g.edge_count(); ++id) {
                const Edge& e = g.edges()[id];
                all.emplace(pair_of(g, e.from, e.to), 1);
                all.emplace(Pair{e.from, n + id}, 1);
                all.emplace(Pair{e.to, n + id}, 1);
            }
            for (const Edge& e : lines.edges()) {
                all.emplace(pair_of(g, n + e.from, n + e.to), 1);
            }
            return graph_of(n + g.edge_count(), all, Directedness::undirected);
        });
}

auto intersection_graph(std::span<const std::vector<std::size_t>> sets) -> Result<Graph> {
    std::map<std::size_t, std::set<Vertex>> owners;
    for (std::size_t i = 0; i < sets.size(); ++i) {
        for (const std::size_t element : sets[i]) {
            owners[element].insert(i);
        }
    }
    WeightedPairs pairs;
    for (const auto& who : owners | std::views::values) {
        for (auto u = who.begin(); u != who.end(); ++u) {
            for (auto v = std::next(u); v != who.end(); ++v) {
                pairs.emplace(Pair{*u, *v}, 1);
            }
            if (pairs.size() > Graph::kMaxEdges) {
                return std::unexpected(MathError::not_implemented);
            }
        }
    }
    return graph_of(sets.size(), pairs, Directedness::undirected);
}

auto clique_graph(const Graph& g) -> Result<Graph> {
    return maximal_cliques(g, kMaxDense).and_then([](const std::vector<std::vector<Vertex>>& all) { return intersection_graph(all); });
}

auto relation_graph(std::size_t n, const std::function<bool(Vertex, Vertex)>& related, Directedness directedness) -> Result<Graph> {
    return require(static_cast<bool>(related)).and_then([&] { return dense(n, directedness, related); });
}

auto switched_graph(const Graph& g, std::span<const Vertex> vertices) -> Result<Graph> {
    return require(!g.is_directed() && are_different(vertices, g.vertex_count())).and_then([&] {
        const auto at = neighbours(g);
        std::vector<std::uint8_t> side(g.vertex_count(), 0);
        for (const Vertex v : vertices) {
            side[v] = 1;
        }
        return dense(g.vertex_count(), Directedness::undirected, [&](Vertex u, Vertex v) { return joined_in(at, u, v) != (side[u] != side[v]); });
    });
}

auto locally_complemented_graph(const Graph& g, Vertex v) -> Result<Graph> {
    return require(!g.is_directed() && v < g.vertex_count()).and_then([&] {
        const auto at = neighbours(g);
        return dense(g.vertex_count(), Directedness::undirected, [&](Vertex a, Vertex b) { return joined_in(at, a, b) != (joined_in(at, v, a) && joined_in(at, v, b)); });
    });
}

auto adjacency_matrix(const Graph& g, EdgeValue value) -> Result<IntegerRows> {
    const std::size_t n = g.vertex_count();
    if (n > kMaxDense) {
        return std::unexpected(MathError::not_implemented);
    }
    IntegerRows rows(n, std::vector<std::int64_t>(n, 0));
    return try_for_each(g.edges(), [&](const Edge& e) {
               const std::int64_t x = value == EdgeValue::count ? 1 : e.weight;
               return add_to(rows[e.from][e.to], x).and_then([&] {
                   return g.is_directed() || e.from == e.to ? Result<void>{} : add_to(rows[e.to][e.from], x);
               });
           })
        .transform([&] { return std::move(rows); });
}

auto laplacian_matrix(const Graph& g, EdgeValue value, bool signless) -> Result<IntegerRows> {
    return adjacency_matrix(g, value).and_then([&](IntegerRows rows) {
        return try_for_each(std::views::iota(std::size_t{0}, rows.size()), [&](std::size_t v) {
                   rows[v][v] = 0;
                   return try_fold(rows[v], std::int64_t{0}, sum).and_then([&](std::int64_t degree) {
                       // The least number has no negative.
                       return require(!std::ranges::contains(rows[v], std::numeric_limits<std::int64_t>::min()), MathError::overflow).transform([&] {
                           if (!signless) {
                               std::ranges::transform(rows[v], rows[v].begin(), std::negate{});
                           }
                           rows[v][v] = degree;
                       });
                   });
               })
            .transform([&] { return std::move(rows); });
    });
}

auto incidence_matrix(const Graph& g) -> Result<IntegerRows> {
    const std::size_t n = g.vertex_count();
    return require(n <= kMaxDense && size_of(n, g.edge_count()) <= std::size_t{1} << 24U, MathError::not_implemented).transform([&] {
        IntegerRows rows(n, std::vector<std::int64_t>(g.edge_count(), 0));
        for (EdgeId id = 0; id < g.edge_count(); ++id) {
            const Edge& e = g.edges()[id];
            rows[e.from][id] += g.is_directed() ? -1 : 1;
            rows[e.to][id] += 1;
        }
        return rows;
    });
}

auto graph_from_adjacency(std::span<const std::vector<std::int64_t>> rows, Directedness directedness) -> Result<Graph> {
    const std::size_t n = rows.size();
    if (n > kMaxDense || std::ranges::any_of(rows, [n](const auto& row) { return row.size() != n; })) {
        return std::unexpected(n > kMaxDense ? MathError::not_implemented : MathError::domain_error);
    }
    std::vector<Edge> edges;
    for (Vertex u = 0; u < n; ++u) {
        for (Vertex v = 0; v < n; ++v) {
            if (directedness == Directedness::undirected && rows[u][v] != rows[v][u]) {
                return std::unexpected(MathError::domain_error);
            }
            if (edges.size() > Graph::kMaxEdges) {
                return std::unexpected(MathError::not_implemented);
            }
            if (rows[u][v] != 0 && (directedness == Directedness::directed || u <= v)) {
                edges.push_back({u, v, rows[u][v]});
            }
        }
    }
    return Graph::make(n, std::move(edges), directedness);
}

}  // namespace nimblecas::graph_operations
