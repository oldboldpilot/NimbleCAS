// Fuzz domains for graphs.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fuzz_graphs;

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.graph;

namespace nimblecas::fuzz {

auto direction_of(const Graph& g) -> Directedness {
    return g.is_directed() ? Directedness::directed : Directedness::undirected;
}

auto simpler_graphs(const Graph& g) -> std::vector<Graph> {
    std::vector<Graph> out;
    const std::vector<Edge> edges(std::from_range, g.edges());
    const std::size_t n = g.vertex_count();
    const auto keep = [&](std::size_t count, std::vector<Edge> some) {
        if (auto less = Graph::make(count, std::move(some), direction_of(g))) {
            out.push_back(*std::move(less));
        }
    };
    for (std::size_t i = 0; i < edges.size(); ++i) {
        auto fewer = edges;
        fewer.erase(std::next(fewer.begin(), static_cast<std::ptrdiff_t>(i)));
        keep(n, std::move(fewer));
    }
    if (n > 1) {
        keep(n - 1, edges);
    }
    for (std::size_t i = 0; i < edges.size(); ++i) {
        if (edges[i].weight != 1) {
            auto plainer = edges;
            plainer[i].weight = 1;
            keep(n, std::move(plainer));
        }
    }
    return out;
}

auto graphs(GraphSpace space) -> Domain<Graph> {
    return {.draw =
                [space](Source& s) {
                    const std::size_t n = space.fewest_vertices + s.below(space.most_vertices - space.fewest_vertices + 1);
                    const std::size_t m = n == 0 ? 0 : s.below(space.most_edges + 1);
                    std::vector<Edge> edges;
                    std::set<std::pair<Vertex, Vertex>> seen;
                    for (std::size_t i = 0; i < m; ++i) {
                        const Vertex u = s.below(n);
                        const Vertex v = s.below(n);
                        const std::int64_t weight = space.weights.draw(s);
                        if (!space.simple || (u != v && seen.emplace(std::min(u, v), std::max(u, v)).second)) {
                            edges.push_back({u, v, weight});
                        }
                    }
                    const bool directed = space.shape == GraphShape::directed ||
                                          (space.shape == GraphShape::either && s.chance(0.5));
                    return built(Graph::make(n, std::move(edges), directed ? Directedness::directed : Directedness::undirected));
                },
            .simpler =
                [least = space.fewest_vertices](const Graph& g) {
                    auto all = simpler_graphs(g);
                    std::erase_if(all, [least](const Graph& h) { return h.vertex_count() < least; });
                    return all;
                }};
}

auto planar_graphs_of(std::size_t most_vertices) -> Domain<Graph> {
    return {.draw =
                [=](Source& s) {
                    const std::size_t n = 3 + s.below(most_vertices - 2);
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
                    const std::uint64_t seed = s.bits();
                    return shuffled(built(Graph::make(n, std::move(edges))), permutation_of(n, seed), seed);
                },
            .simpler =
                [](const Graph& g) {
                    auto all = simpler_graphs(g);
                    std::erase_if(all, [](const Graph& h) { return h.vertex_count() < 3; });
                    return all;
                }};
}

auto permutation_of(std::size_t n, std::uint64_t seed) -> std::vector<std::size_t> {
    Source s(seed);
    std::vector<std::size_t> name(std::from_range, std::views::iota(std::size_t{0}, n));
    for (std::size_t i = n; i > 1; --i) {
        std::swap(name.at(i - 1), name.at(s.below(i)));
    }
    return name;
}

auto shuffled(const Graph& g, std::span<const Vertex> name, std::uint64_t seed) -> Graph {
    Source s(seed);
    std::vector<Edge> edges;
    for (const std::size_t e : permutation_of(g.edge_count(), seed)) {
        const Edge& old = g.edges()[e];
        Edge edge{name[old.from], name[old.to], old.weight};
        if (!g.is_directed() && s.chance(0.5)) {
            std::swap(edge.from, edge.to);
        }
        edges.push_back(edge);
    }
    return built(Graph::make(g.vertex_count(), std::move(edges), direction_of(g)));
}

auto verdict(bool condition, std::string_view what) -> Verdict { return condition ? pass() : Verdict{std::string{what}}; }

auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }

}  // namespace nimblecas::fuzz
