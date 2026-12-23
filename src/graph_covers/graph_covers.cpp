// NimbleCAS covers of graphs, feedback edges and greatest cuts.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_covers;

import std;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_connectivity;

namespace nimblecas::graph_covers {
namespace {

using Weights = std::vector<std::vector<std::int64_t>>;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto weights_fit(const Graph& g) -> Result<void> {
    std::int64_t left = kMaxTotalWeight;
    for (const Edge& e : g.edges()) {
        if (e.weight > left || e.weight < -left) {
            return std::unexpected(MathError::overflow);
        }
        left -= std::abs(e.weight);
    }
    return {};
}
auto members_of(const Components& c) -> std::vector<std::vector<Vertex>> {
    std::vector<std::vector<Vertex>> out(c.count);
    for (Vertex v = 0; v < c.label.size(); ++v) {
        out[c.label[v]].push_back(v);
    }
    return out;
}
// The weights between the vertices of one part, by their places in it; a loop is left out.
auto weights_within(const Graph& g, const std::vector<Vertex>& part) -> Weights {
    std::vector<std::optional<std::size_t>> place(g.vertex_count());
    for (std::size_t i = 0; i < part.size(); ++i) {
        place[part[i]] = i;
    }
    Weights w(part.size(), std::vector<std::int64_t>(part.size(), 0));
    for (const Edge& e : g.edges()) {
        if (place[e.from] && place[e.to] && e.from != e.to) {
            w[*place[e.from]][*place[e.to]] += e.weight;
            if (!g.is_directed()) {
                w[*place[e.to]][*place[e.from]] += e.weight;
            }
        }
    }
    return w;
}

// Which vertices are matched to which, for the pairs (u, v) with a next vertex v after u; and the cover of Koenig.
struct Successors {
    std::vector<std::optional<Vertex>> next;
    std::vector<std::uint8_t> first;  // whether nothing comes before a vertex
    std::vector<Vertex> cover;
};
auto successors(std::size_t n, const std::vector<Edge>& pairs) -> Result<Successors> {
    std::vector<Edge> between;
    for (const Edge& e : pairs) {
        between.push_back({e.from, n + e.to});
    }
    return Graph::make(2 * n, std::move(between)).and_then([](const Graph& b) { return bipartite_matching(b); }).transform([&](BipartiteMatching m) {
        Successors s{.next = std::vector<std::optional<Vertex>>(n), .first = std::vector<std::uint8_t>(n, 1), .cover = std::move(m.cover)};
        for (const EdgeId id : m.edges) {
            s.next[pairs[id].from] = pairs[id].to;
            s.first[pairs[id].to] = 0;
        }
        return s;
    });
}

// The vertices of a shortest route after its first one.
auto way_between(const std::vector<std::vector<Vertex>>& onward, Vertex from, Vertex to) -> std::vector<Vertex> {
    std::map<Vertex, Vertex> before{{from, from}};
    std::deque<Vertex> queue{from};
    while (!queue.empty() && !before.contains(to)) {
        const Vertex v = queue.front();
        queue.pop_front();
        for (const Vertex w : onward[v]) {
            if (before.try_emplace(w, v).second) {
                queue.push_back(w);
            }
        }
    }
    std::vector<Vertex> way;
    for (Vertex v = to; v != from; v = before[v]) {
        way.push_back(v);
    }
    std::ranges::reverse(way);
    return way;
}

// The best order of vertices that all reach each other: with the least weight of edges that lead backwards. For each set, the
// best order of it alone in front, by the vertex that is last in it.
auto best_order(const Weights& w) -> std::vector<std::size_t> {
    const std::size_t k = w.size();
    std::vector<std::int64_t> cost(std::size_t{1} << k, 0);
    std::vector<std::uint8_t> last(cost.size(), 0);
    for (std::size_t set = 1; set < cost.size(); ++set) {
        cost[set] = std::numeric_limits<std::int64_t>::max();
        for (std::size_t v = 0; v < k; ++v) {
            if ((set >> v & 1U) == 0) {
                continue;
            }
            const std::size_t before = set & ~(std::size_t{1} << v);
            std::int64_t sum = cost[before];
            for (std::size_t rest = before; rest != 0; rest &= rest - 1) {
                sum += w[v][static_cast<std::size_t>(std::countr_zero(rest))];
            }
            if (sum < cost[set]) {
                cost[set] = sum;
                last[set] = static_cast<std::uint8_t>(v);
            }
        }
    }
    std::vector<std::size_t> order;
    for (std::size_t set = cost.size() - 1; set != 0;) {
        order.push_back(last[set]);
        set &= ~(std::size_t{1} << last[set]);
    }
    std::ranges::reverse(order);
    return order;
}

// The sides with the heaviest cut, as bits; vertex 0 is on side 0. All sets are visited such that one vertex changes its side
// at a time.
auto best_sides(const Weights& w) -> std::size_t {
    std::size_t sides = 0;
    std::size_t best = 0;
    std::int64_t weight = 0;
    std::int64_t heaviest = 0;
    for (std::size_t step = 1; step < std::size_t{1} << (w.size() - 1); ++step) {
        const auto v = static_cast<std::size_t>(std::countr_zero(step)) + 1;
        const std::size_t own = sides >> v & 1U;
        for (std::size_t u = 0; u < w.size(); ++u) {
            weight += (sides >> u & 1U) == own ? w[v][u] : -w[v][u];
        }
        sides ^= std::size_t{1} << v;
        if (weight > heaviest) {
            heaviest = weight;
            best = sides;
        }
    }
    return best;
}

auto choice_of(const Graph& g, std::vector<EdgeId> edges) -> EdgeChoice {
    EdgeChoice out{.edges = std::move(edges), .weight = 0};
    for (const EdgeId id : out.edges) {
        out.weight += g.edges()[id].weight;
    }
    return out;
}

}  // namespace

auto minimum_edge_cover(const Graph& g) -> Result<std::optional<std::vector<EdgeId>>> {
    // A greatest matching, and one more edge for each vertex that is left (Gallai).
    return maximum_matching(g).transform([&](const Matching& m) -> std::optional<std::vector<EdgeId>> {
        std::vector<std::uint8_t> covered(g.vertex_count(), 0);
        std::vector<EdgeId> edges = m.edges;
        const auto cover = [&](EdgeId id) {
            covered[g.edges()[id].from] = 1;
            covered[g.edges()[id].to] = 1;
        };
        std::ranges::for_each(m.edges, cover);
        for (EdgeId id = 0; id < g.edge_count(); ++id) {
            if (covered[g.edges()[id].from] == 0 || covered[g.edges()[id].to] == 0) {
                edges.push_back(id);
                cover(id);
            }
        }
        std::ranges::sort(edges);
        return std::ranges::contains(covered, std::uint8_t{0}) ? std::nullopt : std::optional{std::move(edges)};
    });
}

auto minimum_route_cover(const Graph& g, SharedParts shared) -> Result<RouteCover> {
    const std::size_t n = g.vertex_count();
    const bool sharing = shared == SharedParts::vertices;
    return require(g.is_directed())
        .and_then([&] { return require(n <= 2048, MathError::not_implemented); })
        .and_then([&] { return topological_order(g); })
        .and_then([&](const TopologicalOrder& order) { return require(order.cycle.empty()); })
        .and_then([&]() -> Result<std::vector<Edge>> {
            if (!sharing) {
                return std::vector<Edge>(std::from_range, g.edges());
            }
            return transitive_closure(g).transform([&](const auto& reaches) {
                std::vector<Edge> pairs;
                for (Vertex u = 0; u < n; ++u) {
                    for (Vertex v = 0; v < n; ++v) {
                        if (u != v && reaches[u][v] != 0) {
                            pairs.push_back({u, v});
                        }
                    }
                }
                return pairs;
            });
        })
        .and_then([&](const std::vector<Edge>& pairs) { return successors(n, pairs); })
        .transform([&](const Successors& s) {
            std::vector<std::vector<Vertex>> onward(n);
            for (const Edge& e : g.edges()) {
                onward[e.from].push_back(e.to);
            }
            RouteCover out;
            for (Vertex v = 0; v < n; ++v) {
                if (s.first[v] == 0) {
                    continue;
                }
                std::vector<Vertex> route{v};
                for (auto next = s.next[v]; next; next = s.next[*next]) {
                    route.append_range(way_between(onward, route.back(), *next));
                }
                out.routes.push_back(std::move(route));
            }
            if (sharing) {
                // The vertices of which neither copy is in the cover.
                std::vector<std::uint8_t> covered(n, 0);
                for (const Vertex v : s.cover) {
                    const Vertex own = v % n;
                    covered[own] = 1;
                }
                for (Vertex v = 0; v < n; ++v) {
                    if (covered[v] == 0) {
                        out.apart.push_back(v);
                    }
                }
            }
            return out;
        });
}

auto minimum_clique_cover(const Graph& g, std::uint64_t node_budget) -> Result<Colouring> {
    return require(!g.is_directed()).and_then([&] { return require(g.vertex_count() <= 1024, MathError::not_implemented); }).and_then([&] { return complement_graph(g); }).and_then([&](const Graph& missing) {
        return optimal_colouring(missing, node_budget);
    });
}

auto minimum_feedback_edges(const Graph& g) -> Result<EdgeChoice> {
    const auto checked = require(std::ranges::none_of(g.edges(), [](const Edge& e) { return e.weight < 0; })).and_then([&] { return weights_fit(g); });
    if (!g.is_directed()) {
        // All but a heaviest forest.
        return checked
            .and_then([&] {
                std::vector<Edge> turned(std::from_range, g.edges());
                for (Edge& e : turned) {
                    e.weight = -e.weight;
                }
                return Graph::make(g.vertex_count(), std::move(turned));
            })
            .and_then([](const Graph& h) { return minimum_spanning_forest(h); })
            .transform([&](const SpanningForest& forest) {
                std::vector<EdgeId> rest;
                for (EdgeId id = 0; id < g.edge_count(); ++id) {
                    if (!std::ranges::binary_search(forest.edges, id)) {
                        rest.push_back(id);
                    }
                }
                return choice_of(g, std::move(rest));
            });
    }
    return checked.and_then([&] { return strongly_connected_components(g); }).and_then([&](const Components& c) {
        const auto parts = members_of(c);
        return require(std::ranges::all_of(parts, [](const auto& p) { return p.size() <= 18; }), MathError::not_implemented).transform([&] {
            std::vector<std::size_t> place(g.vertex_count(), 0);
            for (const auto& part : parts) {
                for (const auto& [i, v] : std::views::enumerate(best_order(weights_within(g, part)))) {
                    place[part[v]] = static_cast<std::size_t>(i);
                }
            }
            std::vector<EdgeId> backward;
            for (EdgeId id = 0; id < g.edge_count(); ++id) {
                const Edge& e = g.edges()[id];
                if (c.label[e.from] == c.label[e.to] && place[e.from] >= place[e.to]) {
                    backward.push_back(id);
                }
            }
            return choice_of(g, std::move(backward));
        });
    });
}

auto maximum_cut(const Graph& g) -> Result<GlobalCut> {
    return require(!g.is_directed()).and_then([&] { return weights_fit(g); }).and_then([&] { return connected_components(g); }).and_then([&](const Components& c) {
        const auto parts = members_of(c);
        return require(std::ranges::all_of(parts, [](const auto& p) { return p.size() <= 24; }), MathError::not_implemented).transform([&] {
            GlobalCut cut{.weight = 0, .side = std::vector<std::uint8_t>(g.vertex_count(), 0), .edges = {}};
            for (const auto& part : parts) {
                const std::size_t sides = best_sides(weights_within(g, part));
                for (std::size_t i = 0; i < part.size(); ++i) {
                    cut.side[part[i]] = static_cast<std::uint8_t>(sides >> i & 1U);
                }
            }
            for (EdgeId id = 0; id < g.edge_count(); ++id) {
                const Edge& e = g.edges()[id];
                if (cut.side[e.from] != cut.side[e.to]) {
                    cut.edges.push_back(id);
                    cut.weight += e.weight;
                }
            }
            return cut;
        });
    });
}

}  // namespace nimblecas::graph_covers
