// NimbleCAS measures of networks: distances, edges, mixing, similarity.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_measures;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bitset;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_operations;

namespace nimblecas::graph_measures {
namespace {

constexpr std::size_t kMaxVertices = 4096;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}

// The graph with the lengths of its edges as weights.
auto with_lengths(const Graph& g, RouteLength by) -> Result<Graph> {
    if (g.vertex_count() > kMaxVertices) {
        return std::unexpected(MathError::not_implemented);
    }
    if (by == RouteLength::weights) {
        std::int64_t left = kMaxTotalWeight;
        for (const Edge& e : g.edges()) {
            if (e.weight <= 0 || e.weight > left) {
                return std::unexpected(e.weight <= 0 ? MathError::domain_error : MathError::overflow);
            }
            left -= e.weight;
        }
        return g;
    }
    std::vector<Edge> edges(std::from_range, g.edges());
    for (Edge& e : edges) {
        e.weight = 1;
    }
    return Graph::make(g.vertex_count(), std::move(edges), g.is_directed() ? Directedness::directed : Directedness::undirected);
}

struct Link {
    Vertex to;
    EdgeId edge;
};
using Links = std::vector<std::vector<Link>>;
auto links_of(const Graph& g) -> Links {
    Links at(g.vertex_count());
    for (EdgeId id = 0; id < g.edge_count(); ++id) {
        const Edge& e = g.edges()[id];
        if (e.from != e.to) {
            at[e.from].push_back({e.to, id});
            if (!g.is_directed()) {
                at[e.to].push_back({e.from, id});
            }
        }
    }
    return at;
}

// What is found from one vertex by Dijkstra's algorithm: the distances, the vertices in their order, how many shortest routes there
// are, and the last edges of these.
struct Reached {
    std::vector<std::optional<std::int64_t>> distance;
    std::vector<Vertex> order;
    std::vector<double> routes;
    Links before;
};
auto reach(const Graph& lengths, const Links& onward, Vertex start) -> Reached {
    const std::size_t n = onward.size();
    Reached r{.distance = std::vector<std::optional<std::int64_t>>(n), .order = {}, .routes = std::vector<double>(n, 0.0), .before = Links(n)};
    std::vector<std::uint8_t> done(n, 0);
    std::priority_queue<std::pair<std::int64_t, Vertex>, std::vector<std::pair<std::int64_t, Vertex>>, std::greater<>> queue;
    r.distance[start] = 0;
    r.routes[start] = 1.0;
    queue.emplace(0, start);
    while (!queue.empty()) {
        const auto [d, v] = queue.top();
        queue.pop();
        if (std::exchange(done[v], std::uint8_t{1}) != 0) {
            continue;
        }
        r.order.push_back(v);
        for (const Link& link : onward[v]) {
            const std::int64_t next = d + lengths.edges()[link.edge].weight;
            auto& known = r.distance[link.to];
            if (!known || next < *known) {
                known = next;
                r.routes[link.to] = 0.0;
                r.before[link.to].clear();
                queue.emplace(next, link.to);
            }
            if (next == *known) {
                r.routes[link.to] += r.routes[v];
                r.before[link.to].push_back({v, link.edge});
            }
        }
    }
    return r;
}

// The mean of 1 / distance over all ordered pairs.
auto mean_closeness(const Graph& lengths) -> double {
    const Links onward = links_of(lengths);
    const auto n = static_cast<double>(onward.size());
    double sum = 0.0;
    for (Vertex v = 0; v < onward.size(); ++v) {
        for (const auto& d : reach(lengths, onward, v).distance) {
            sum += d.value_or(0) == 0 ? 0.0 : 1.0 / static_cast<double>(*d);
        }
    }
    return n < 2.0 ? 0.0 : sum / (n * (n - 1.0));
}

// Edges that leave and that arrive; of an undirected graph all, a loop twice.
auto degrees_as_numbers(const std::vector<std::size_t>& degrees) -> std::vector<double> {
    return degrees | std::views::transform([](std::size_t d) { return static_cast<double>(d); }) | std::ranges::to<std::vector<double>>();
}

// The correlation of x and y over the edges.
auto correlation_along(const Graph& g, std::span<const double> x, std::span<const double> y) -> std::optional<double> {
    std::vector<std::pair<double, double>> pairs;
    for (const Edge& e : g.edges()) {
        pairs.emplace_back(x[e.from], y[e.to]);
        if (!g.is_directed()) {
            pairs.emplace_back(x[e.to], y[e.from]);
        }
    }
    // Scaled by the largest magnitude, so that no square overflows.
    double scale = 0.0;
    for (const auto& [a, b] : pairs) {
        scale = std::max({scale, std::abs(a), std::abs(b)});
    }
    const bool constant = std::ranges::all_of(pairs, [&](const auto& p) { return p.first == pairs.front().first; }) || std::ranges::all_of(pairs, [&](const auto& p) { return p.second == pairs.front().second; });
    if (constant) {
        return std::nullopt;
    }
    const auto count = static_cast<double>(pairs.size());
    double mean_x = 0.0;
    double mean_y = 0.0;
    for (const auto& [a, b] : pairs) {
        mean_x += a / scale / count;
        mean_y += b / scale / count;
    }
    double xx = 0.0;
    double yy = 0.0;
    double xy = 0.0;
    for (const auto& [a, b] : pairs) {
        const double dx = a / scale - mean_x;
        const double dy = b / scale - mean_y;
        xx += dx * dx;
        yy += dy * dy;
        xy += dx * dy;
    }
    // Different numbers can still be equal after rounding.
    return xx > 0.0 && yy > 0.0 ? std::optional{std::clamp(xy / std::sqrt(xx) / std::sqrt(yy), -1.0, 1.0)} : std::nullopt;
}

}  // namespace

// ---- Distances ----------------------------------------------------------------------------------------------------

auto distance_summary(const Graph& g, RouteLength by) -> Result<DistanceSummary> {
    return with_lengths(g, by).and_then([](const Graph& lengths) -> Result<DistanceSummary> {
        const Links onward = links_of(lengths);
        const std::size_t n = onward.size();
        DistanceSummary s;
        for (Vertex v = 0; v < n; ++v) {
            const Reached r = reach(lengths, onward, v);
            std::int64_t greatest = 0;
            BigInt sum;
            for (const Vertex w : r.order) {
                const std::int64_t d = r.distance[w].value_or(0);
                greatest = std::max(greatest, d);
                sum = sum.add(BigInt::from_i64(d));
            }
            s.total = s.total.add(sum);
            s.pairs += r.order.size() - 1;
            const bool all = r.order.size() == n;
            const auto status = sum.to_i64();
            if (all && !status) {
                return std::unexpected(MathError::overflow);
            }
            s.eccentricity.push_back(all ? std::optional{greatest} : std::nullopt);
            s.status.push_back(all ? std::optional{status.value_or(0)} : std::nullopt);
        }
        std::vector<std::int64_t> known;
        for (const auto& e : s.eccentricity) {
            if (e) {
                known.push_back(*e);
            }
        }
        if (!known.empty()) {
            s.radius = std::ranges::min(known);
        }
        if (n > 0 && known.size() == n) {
            s.diameter = std::ranges::max(known);
        }
        for (Vertex v = 0; v < n; ++v) {
            if (s.radius && s.eccentricity[v] == s.radius) {
                s.centre.push_back(v);
            }
            if (s.diameter && s.eccentricity[v] == s.diameter) {
                s.periphery.push_back(v);
            }
        }
        s.mean = s.pairs == 0 ? 0.0 : BigRational::from_bigint(s.total).to_double() / static_cast<double>(s.pairs);
        return s;
    });
}

auto harmonic_centrality(const Graph& g, RouteLength by) -> Result<std::vector<double>> {
    return with_lengths(g, by).transform([](const Graph& lengths) {
        const Links onward = links_of(lengths);
        std::vector<double> out;
        for (Vertex v = 0; v < onward.size(); ++v) {
            double sum = 0.0;
            for (const auto& d : reach(lengths, onward, v).distance) {
                sum += d.value_or(0) == 0 ? 0.0 : 1.0 / static_cast<double>(*d);
            }
            out.push_back(onward.size() < 2 ? 0.0 : sum / static_cast<double>(onward.size() - 1));
        }
        return out;
    });
}

auto radiality_centrality(const Graph& g, RouteLength by) -> Result<std::vector<double>> {
    return distance_summary(g, by).and_then([&](const DistanceSummary& s) {
        return require(s.diameter.has_value() || g.vertex_count() == 0).transform([&] {
            const auto others = static_cast<double>(g.vertex_count()) - 1.0;
            const auto widest = static_cast<double>(s.diameter.value_or(0));
            return s.status | std::views::transform([&](const std::optional<std::int64_t>& sum) { return others < 1.0 ? 0.0 : widest + 1.0 - static_cast<double>(sum.value_or(0)) / others; }) | std::ranges::to<std::vector<double>>();
        });
    });
}

auto efficiency(const Graph& g, RouteLength by) -> Result<Efficiency> {
    return with_lengths(g, by).and_then([](const Graph& lengths) {
        Efficiency out{.global = mean_closeness(lengths), .local = 0.0};
        const Links onward = links_of(lengths);
        return try_for_each(onward, [&](const std::vector<Link>& links) {
                   std::set<Vertex> around;
                   for (const Link& link : links) {
                       around.insert(link.to);
                   }
                   return graph_operations::induced_subgraph(lengths, std::vector<Vertex>(std::from_range, around)).transform([&](const graph_operations::GraphPart& part) {
                       out.local += mean_closeness(part.graph) / static_cast<double>(onward.size());
                   });
               })
            .transform([&] { return out; });
    });
}

// ---- Edges --------------------------------------------------------------------------------------------------------

auto edge_betweenness(const Graph& g, RouteLength by) -> Result<std::vector<double>> {
    return with_lengths(g, by).and_then([](const Graph& lengths) {
        const Links onward = links_of(lengths);
        std::vector<double> out(lengths.edge_count(), 0.0);
        for (Vertex start = 0; start < onward.size(); ++start) {
            const Reached r = reach(lengths, onward, start);
            std::vector<double> share(onward.size(), 0.0);  // of the routes from the start to what lies behind a vertex
            for (const Vertex v : r.order | std::views::reverse) {
                for (const Link& last : r.before[v]) {
                    const double part = r.routes[last.to] / r.routes[v] * (1.0 + share[v]);
                    out[last.edge] += part;
                    share[last.to] += part;
                }
            }
        }
        if (!lengths.is_directed()) {  // each pair was counted from both ends
            std::ranges::for_each(out, [](double& x) { x /= 2.0; });
        }
        // The number of routes can be too large for a double.
        return require(std::ranges::all_of(out, [](double x) { return std::isfinite(x); }), MathError::overflow).transform([&] { return std::move(out); });
    });
}

auto link_rank(const Graph& g, double damping, const PowerOptions& options) -> Result<std::vector<double>> {
    return page_rank(g, damping, options).transform([&](const std::vector<double>& rank) {
        std::vector<double> leaving(g.vertex_count(), 0.0);
        for (const Edge& e : g.edges()) {
            leaving[e.from] += static_cast<double>(e.weight);
            if (!g.is_directed() && e.from != e.to) {
                leaving[e.to] += static_cast<double>(e.weight);
            }
        }
        std::vector<double> out;
        for (const Edge& e : g.edges()) {
            const auto along = [&](Vertex v) { return leaving[v] > 0.0 ? damping * rank[v] * static_cast<double>(e.weight) / leaving[v] : 0.0; };
            out.push_back(along(e.from) + (!g.is_directed() && e.from != e.to ? along(e.to) : 0.0));
        }
        return out;
    });
}

// ---- Mixing -------------------------------------------------------------------------------------------------------------

auto assortativity(const Graph& g, std::span<const double> values) -> Result<std::optional<double>> {
    return require(values.size() == g.vertex_count() && std::ranges::all_of(values, [](double x) { return std::isfinite(x); })).transform([&] { return correlation_along(g, values, values); });
}
auto degree_assortativity(const Graph& g) -> Result<std::optional<double>> {
    const VertexDegrees degrees = vertex_degrees(g);
    return Result<std::optional<double>>{correlation_along(g, degrees_as_numbers(degrees.out), degrees_as_numbers(degrees.in))};
}
auto reciprocity(const Graph& g) -> Result<std::optional<double>> {
    return require(g.is_directed()).transform([&]() -> std::optional<double> {
        std::set<std::pair<Vertex, Vertex>> pairs;
        std::size_t all = 0;
        for (const Edge& e : g.edges()) {
            pairs.emplace(e.from, e.to);
            all += e.from != e.to ? 1 : 0;
        }
        const auto both = std::ranges::count_if(g.edges(), [&](const Edge& e) { return e.from != e.to && pairs.contains({e.to, e.from}); });
        return all == 0 ? std::nullopt : std::optional{static_cast<double>(both) / static_cast<double>(all)};
    });
}
auto mean_neighbour_degrees(const Graph& g) -> std::vector<double> {
    const auto degrees = vertex_degrees(g).out;
    std::vector<double> sum(g.vertex_count(), 0.0);
    std::vector<double> count(g.vertex_count(), 0.0);
    const auto add = [&](Vertex v, Vertex w) {
        sum[v] += static_cast<double>(degrees[w]);
        count[v] += 1.0;
    };
    for (const Edge& e : g.edges()) {
        add(e.from, e.to);
        if (!g.is_directed()) {
            add(e.to, e.from);
        }
    }
    for (auto [s, c] : std::views::zip(sum, count)) {
        s = c == 0.0 ? 0.0 : s / c;
    }
    return sum;
}
auto degree_connectivity(const Graph& g) -> std::map<std::size_t, double> {
    std::map<std::size_t, std::pair<double, double>> sums;
    for (const auto& [degree, mean] : std::views::zip(vertex_degrees(g).out, mean_neighbour_degrees(g))) {
        sums[degree].first += mean;
        sums[degree].second += 1.0;
    }
    std::map<std::size_t, double> out;
    for (const auto& [degree, sum] : sums) {
        out.emplace(degree, sum.first / sum.second);
    }
    return out;
}

// ---- Similarity -----------------------------------------------------------------------------------------------------------

auto vertex_similarity(const Graph& g, NeighbourSimilarity kind) -> Result<std::vector<std::vector<double>>> {
    const std::size_t n = g.vertex_count();
    return require(n <= kMaxVertices, MathError::not_implemented).transform([&] {
        std::vector<Bitset> near(n, Bitset(n));
        for (const Edge& e : g.edges()) {
            near[e.from].set(e.to);
            if (!g.is_directed()) {
                near[e.to].set(e.from);
            }
        }
        const auto size = near | std::views::transform([](const Bitset& b) { return static_cast<double>(b.count()); }) | std::ranges::to<std::vector<double>>();
        const auto all = static_cast<double>(n);
        const auto quotient = [](double a, double b) { return b == 0.0 ? 0.0 : a / b; };
        const auto similar = [&](Vertex u, Vertex v) {
            Bitset both = near[u];
            both.and_inplace(near[v]);
            const auto common = static_cast<double>(both.count());
            const double a = size[u];
            const double b = size[v];
            switch (kind) {
                case NeighbourSimilarity::common_neighbours: return common;
                case NeighbourSimilarity::jaccard: return quotient(common, a + b - common);
                case NeighbourSimilarity::dice: return quotient(2.0 * common, a + b);
                case NeighbourSimilarity::cosine: return quotient(common, std::sqrt(a * b));
                case NeighbourSimilarity::correlation: return quotient(all * common - a * b, std::sqrt(a * (all - a) * b * (all - b)));
                case NeighbourSimilarity::adamic_adar:
                    return std::ranges::fold_left(both.set_bits(), 0.0, [&](double sum, Vertex w) { return sum + (size[w] > 1.0 ? 1.0 / std::log(size[w]) : 0.0); });
            }
            return 0.0;
        };
        std::vector<std::vector<double>> out(n, std::vector<double>(n, 0.0));
        for (Vertex u = 0; u < n; ++u) {
            for (Vertex v = 0; v <= u; ++v) {
                out[u][v] = similar(u, v);
                out[v][u] = out[u][v];
            }
        }
        return out;
    });
}

}  // namespace nimblecas::graph_measures
