// NimbleCAS graph algorithms: graphs made from graphs, families and random models.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_algorithms;

import std;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.rng;

namespace nimblecas {
namespace {

using namespace graph_algorithms_detail;
using Pair = std::pair<Vertex, Vertex>;

auto from_pairs(std::size_t n, const std::set<Pair>& pairs, Directedness d = Directedness::undirected)
    -> Result<Graph> {
    std::vector<Edge> edges;
    for (const auto& [u, v] : pairs) {
        edges.push_back({u, v});
    }
    return Graph::make(n, std::move(edges), d);
}
auto ordered_pair(Vertex u, Vertex v) -> Pair { return {std::min(u, v), std::max(u, v)}; }
auto below(Rng& rng, std::size_t n) -> std::size_t { return static_cast<std::size_t>(rng.next_u64() % n); }
auto probability(double p) -> bool { return p >= 0.0 && p <= 1.0; }

}  // namespace

auto complement_graph(const Graph& g) -> Result<Graph> {
    const std::size_t n = g.vertex_count();
    return require(n <= 4096, MathError::not_implemented).and_then([&] {
        const auto at = neighbours(g);
        std::vector<Edge> edges;
        for (Vertex u = 0; u < n; ++u) {
            for (Vertex v = g.is_directed() ? 0 : u + 1; v < n; ++v) {
                if (u != v && !std::ranges::binary_search(at[u], v)) {
                    edges.push_back({u, v});
                }
            }
        }
        return Graph::make(n, std::move(edges), g.is_directed() ? Directedness::directed : Directedness::undirected);
    });
}

auto line_graph(const Graph& g) -> Result<Graph> {
    const Links at = links(g);
    std::set<Pair> pairs;
    for (EdgeId e = 0; e < g.edge_count(); ++e) {
        const Edge& edge = g.edges()[e];
        const auto join = [&](Vertex end) {
            for (const Link& link : at[end]) {
                if (link.edge != e) {
                    pairs.insert(g.is_directed() ? Pair{e, link.edge} : ordered_pair(e, link.edge));
                }
            }
        };
        join(edge.to);
        if (!g.is_directed()) {
            join(edge.from);
        }
        if (pairs.size() > Graph::kMaxEdges) {
            return std::unexpected(MathError::not_implemented);
        }
    }
    return from_pairs(g.edge_count(), pairs, g.is_directed() ? Directedness::directed : Directedness::undirected);
}

auto graph_product(const Graph& g, const Graph& h, GraphProduct kind) -> Result<Graph> {
    const std::size_t m = h.vertex_count();
    return require(g.is_directed() == h.is_directed())
        .and_then([&] {
            return require(m == 0 || g.vertex_count() <= Graph::kMaxVertices / m, MathError::not_implemented);
        })
        .and_then([&]() -> Result<Graph> {
            const auto near_g = neighbours(g);
            const auto near_h = neighbours(h);
            std::vector<Edge> edges;
            const auto add = [&](Vertex u, Vertex x, Vertex v, Vertex y) {
                const Pair ends{u * m + x, v * m + y};
                if (g.is_directed() || ends.first < ends.second) {
                    edges.push_back({ends.first, ends.second});
                }
            };
            for (Vertex u = 0; u < g.vertex_count(); ++u) {
                for (Vertex x = 0; x < m; ++x) {
                    if (kind != GraphProduct::tensor) {
                        for (const Vertex y : near_h[x]) {
                            add(u, x, u, y);
                        }
                    }
                    for (const Vertex v : near_g[u]) {
                        if (kind != GraphProduct::tensor) {
                            add(u, x, v, x);
                        }
                        if (kind == GraphProduct::tensor || kind == GraphProduct::strong) {
                            for (const Vertex y : near_h[x]) {
                                add(u, x, v, y);
                            }
                        }
                        if (kind == GraphProduct::lexicographic) {
                            for (Vertex y = 0; y < m; ++y) {
                                if (y != x) {
                                    add(u, x, v, y);
                                }
                            }
                        }
                    }
                    if (edges.size() > Graph::kMaxEdges) {
                        return std::unexpected(MathError::not_implemented);
                    }
                }
            }
            return Graph::make(g.vertex_count() * m, std::move(edges),
                               g.is_directed() ? Directedness::directed : Directedness::undirected);
        });
}

auto hypercube_graph(std::size_t dimension) -> Result<Graph> {
    return require(dimension <= 16, MathError::not_implemented).and_then([&] {
        const std::size_t n = std::size_t{1} << dimension;
        std::vector<Edge> edges;
        for (Vertex v = 0; v < n; ++v) {
            for (std::size_t bit = 1; bit < n; bit *= 2) {
                if ((v & bit) == 0) {
                    edges.push_back({v, v | bit});
                }
            }
        }
        return Graph::make(n, std::move(edges));
    });
}

auto kneser_graph(std::size_t n, std::size_t k) -> Result<Graph> {
    return require(k >= 1 && k <= n)
        .and_then([&]() -> Result<std::vector<std::uint64_t>> {
            if (n > 62) {
                return std::unexpected(MathError::not_implemented);
            }
            std::vector<std::uint64_t> sets;
            for (std::uint64_t s = (std::uint64_t{1} << k) - 1; s < std::uint64_t{1} << n;) {
                sets.push_back(s);
                if (sets.size() > 4096) {
                    return std::unexpected(MathError::not_implemented);
                }
                // The next number with as many bits (Gosper).
                const std::uint64_t low = s & (0 - s);
                const std::uint64_t ripple = s + low;
                s = ripple | (((s ^ ripple) >> 2U) / low);
            }
            return sets;
        })
        .and_then([](const std::vector<std::uint64_t>& sets) {
            std::vector<Edge> edges;
            for (Vertex u = 0; u < sets.size(); ++u) {
                for (Vertex v = u + 1; v < sets.size(); ++v) {
                    if ((sets[u] & sets[v]) == 0) {
                        edges.push_back({u, v});
                    }
                }
            }
            return Graph::make(sets.size(), std::move(edges));
        });
}

auto circulant_graph(std::size_t n, std::span<const std::size_t> offsets) -> Result<Graph> {
    return require(n > 0 && std::ranges::all_of(offsets, [n](std::size_t d) { return d % n != 0; }))
        .and_then([&]() -> Result<Graph> {
            std::set<std::size_t> distances;
            for (const std::size_t d : offsets) {
                distances.insert(std::min(d % n, n - d % n));
            }
            if (n > Graph::kMaxVertices || distances.size() > Graph::kMaxEdges / n + 1) {
                return std::unexpected(MathError::not_implemented);
            }
            std::vector<Edge> edges;
            for (const std::size_t d : distances) {
                for (Vertex v = 0; v < (2 * d == n ? d : n); ++v) {
                    edges.push_back({v, (v + d) % n});
                }
            }
            return Graph::make(n, std::move(edges));
        });
}

auto tree_from_pruefer_code(std::span<const Vertex> code) -> Result<Graph> {
    const std::size_t n = code.size() + 2;
    return require(n <= Graph::kMaxVertices, MathError::not_implemented)
        .and_then([&] { return require(std::ranges::all_of(code, [n](Vertex v) { return v < n; })); })
        .and_then([&] {
            std::vector<std::size_t> times(n, 0);
            for (const Vertex v : code) {
                ++times[v];
            }
            std::set<Vertex> leaves;
            for (Vertex v = 0; v < n; ++v) {
                if (times[v] == 0) {
                    leaves.insert(v);
                }
            }
            std::vector<Edge> edges;
            for (const Vertex v : code) {
                edges.push_back({*leaves.begin(), v});
                leaves.erase(leaves.begin());
                if (--times[v] == 0) {
                    leaves.insert(v);
                }
            }
            edges.push_back({*leaves.begin(), *leaves.rbegin()});
            return Graph::make(n, std::move(edges));
        });
}

auto pruefer_code(const Graph& g) -> Result<std::vector<Vertex>> {
    const std::size_t n = g.vertex_count();
    return require(n >= 2 && g.edge_count() + 1 == n)
        .and_then([&] { return require_undirected(g); })
        .and_then([&] { return connected_components(g); })
        .and_then([&](const Components& c) { return require(c.count == 1); })
        .transform([&] {
            std::vector<std::set<Vertex>> at(n);
            for (const Edge& e : g.edges()) {
                at[e.from].insert(e.to);
                at[e.to].insert(e.from);
            }
            std::set<Vertex> leaves;
            for (Vertex v = 0; v < n; ++v) {
                if (at[v].size() == 1) {
                    leaves.insert(v);
                }
            }
            std::vector<Vertex> code;
            while (code.size() + 2 < n) {
                const Vertex leaf = *leaves.begin();
                leaves.erase(leaves.begin());
                const Vertex up = *at[leaf].begin();
                code.push_back(up);
                at[up].erase(leaf);
                if (at[up].size() == 1) {
                    leaves.insert(up);
                }
            }
            return code;
        });
}

auto erdos_renyi_graph(std::size_t n, double p, std::uint64_t seed) -> Result<Graph> {
    return require(probability(p))
        .and_then([&] { return require(n <= 8192, MathError::not_implemented); })
        .and_then([&] {
            Rng rng = Rng::seeded(seed);
            std::vector<Edge> edges;
            for (Vertex u = 0; u < n; ++u) {
                for (Vertex v = u + 1; v < n; ++v) {
                    if (rng.next_unit() < p) {
                        edges.push_back({u, v});
                    }
                }
            }
            return Graph::make(n, std::move(edges));
        });
}

auto barabasi_albert_graph(std::size_t n, std::size_t m, std::uint64_t seed) -> Result<Graph> {
    return require(m >= 1 && m < n)
        .and_then([&] {
            return require(n <= Graph::kMaxVertices && m <= Graph::kMaxEdges / n + 1, MathError::not_implemented);
        })
        .and_then([&] {
            Rng rng = Rng::seeded(seed);
            std::vector<Edge> edges;
            std::vector<Vertex> ends;  // every vertex as often as its degree
            const auto join = [&](Vertex u, Vertex v) {
                edges.push_back({u, v});
                ends.push_back(u);
                ends.push_back(v);
            };
            for (Vertex v = 1; v <= m; ++v) {
                join(0, v);
            }
            for (Vertex v = m + 1; v < n; ++v) {
                std::set<Vertex> chosen;
                while (chosen.size() < m) {
                    const std::size_t i = below(rng, ends.size());
                    chosen.insert(ends[i]);
                }
                for (const Vertex u : chosen) {
                    join(u, v);
                }
            }
            return Graph::make(n, std::move(edges));
        });
}

auto watts_strogatz_graph(std::size_t n, std::size_t k, double p, std::uint64_t seed) -> Result<Graph> {
    return require(probability(p) && k % 2 == 0 && k < n)
        .and_then([&] {
            return require(n <= Graph::kMaxVertices && k / 2 <= Graph::kMaxEdges / n + 1, MathError::not_implemented);
        })
        .and_then([&] {
            Rng rng = Rng::seeded(seed);
            std::set<Pair> pairs;
            std::vector<std::size_t> degree(n, k);
            for (std::size_t d = 1; d <= k / 2; ++d) {
                for (Vertex v = 0; v < n; ++v) {
                    pairs.insert(ordered_pair(v, (v + d) % n));
                }
            }
            for (std::size_t d = 1; d <= k / 2; ++d) {
                for (Vertex v = 0; v < n; ++v) {
                    if (rng.next_unit() >= p || degree[v] == n - 1) {
                        continue;
                    }
                    Vertex to = below(rng, n);
                    while (to == v || pairs.contains(ordered_pair(v, to))) {
                        to = below(rng, n);
                    }
                    const Vertex old = (v + d) % n;
                    pairs.erase(ordered_pair(v, old));
                    pairs.insert(ordered_pair(v, to));
                    --degree[old];
                    ++degree[to];
                }
            }
            return from_pairs(n, pairs);
        });
}

auto configuration_model(std::span<const std::size_t> degrees, std::uint64_t seed) -> Result<Graph> {
    std::vector<Vertex> ends;
    for (Vertex v = 0; v < degrees.size(); ++v) {
        if (degrees[v] > 2 * Graph::kMaxEdges - ends.size()) {
            return std::unexpected(MathError::not_implemented);
        }
        ends.insert(ends.end(), degrees[v], v);
    }
    return require(ends.size() % 2 == 0).and_then([&] {
        Rng rng = Rng::seeded(seed);
        for (std::size_t i = ends.size(); i > 1; --i) {
            const std::size_t last = i - 1;
            const std::size_t other = below(rng, i);
            std::swap(ends[last], ends[other]);
        }
        std::vector<Edge> edges;
        for (auto end = ends.begin(); end != ends.end(); std::advance(end, 2)) {
            edges.push_back({*end, *std::next(end)});
        }
        return Graph::make(degrees.size(), std::move(edges));
    });
}

auto random_regular_graph(std::size_t n, std::size_t d, std::uint64_t seed) -> Result<Graph> {
    return require(d < n && (n % 2 == 0 || d % 2 == 0))
        .and_then([&] {
            return require(n <= Graph::kMaxVertices && d <= 2 * Graph::kMaxEdges / n, MathError::not_implemented);
        })
        .and_then([&] {
            std::vector<std::size_t> offsets(d / 2);
            std::iota(offsets.begin(), offsets.end(), std::size_t{1});
            if (d % 2 == 1) {
                offsets.push_back(n / 2);
            }
            return circulant_graph(n, offsets);
        })
        .and_then([&](const Graph& start) {
            // u - v, x - y become u - y, x - v wherever that keeps the graph simple.
            Rng rng = Rng::seeded(seed);
            std::vector<Edge> edges(start.edges().begin(), start.edges().end());
            std::set<Pair> pairs;
            for (const Edge& e : edges) {
                pairs.insert(ordered_pair(e.from, e.to));
            }
            for (std::size_t i = 0; i < 20 * edges.size(); ++i) {
                const std::size_t first = below(rng, edges.size());
                const std::size_t second = below(rng, edges.size());
                Edge& a = edges[first];
                Edge& b = edges[second];
                if (rng.next_u64() % 2 == 0) {
                    std::swap(b.from, b.to);
                }
                const Pair one = ordered_pair(a.from, b.to);
                const Pair two = ordered_pair(b.from, a.to);
                if (one.first == one.second || two.first == two.second || pairs.contains(one) ||
                    pairs.contains(two)) {
                    continue;
                }
                pairs.erase(ordered_pair(a.from, a.to));
                pairs.erase(ordered_pair(b.from, b.to));
                pairs.insert(one);
                pairs.insert(two);
                std::swap(a.to, b.to);
            }
            return Graph::make(n, std::move(edges));
        });
}

}  // namespace nimblecas
