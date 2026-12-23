// NimbleCAS graph algorithms: centrality, cohesion and communities.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_algorithms;

import std;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.rng;

namespace nimblecas {
namespace {

using namespace graph_algorithms_detail;
using Scores = std::vector<double>;

auto usable(const PowerOptions& o) -> bool { return o.tolerance > 0.0 && o.iterations > 0; }

// Lengths for the measures that rest on shortest routes.
auto lengths(const Graph& g, RouteLength by) -> Result<std::vector<std::int64_t>> {
    if (by == RouteLength::hops) {
        return std::vector<std::int64_t>(g.edge_count(), 1);
    }
    return require(std::ranges::all_of(g.edges(), [](const Edge& e) { return e.weight > 0; }))
        .and_then([&] { return require_total(g); })
        .transform([&] { return weights_of(g); });
}

// One step along the arcs: what each vertex gets from those with an arc to it.
struct WeightedArcs {
    struct Arc {
        Vertex from;
        Vertex to;
        double weight;
    };
    std::size_t vertices;
    std::vector<Arc> arcs;

    explicit WeightedArcs(const Graph& g) : vertices(g.vertex_count()) {
        for (const Edge& e : g.edges()) {
            arcs.push_back({e.from, e.to, static_cast<double>(e.weight)});
            if (!g.is_directed() && e.from != e.to) {
                arcs.push_back({e.to, e.from, static_cast<double>(e.weight)});
            }
        }
    }
    [[nodiscard]] auto forward(const Scores& x) const -> Scores {
        Scores y(vertices, 0.0);
        for (const Arc& a : arcs) {
            y[a.to] += a.weight * x[a.from];
        }
        return y;
    }
    [[nodiscard]] auto backward(const Scores& x) const -> Scores {
        Scores y(vertices, 0.0);
        for (const Arc& a : arcs) {
            y[a.from] += a.weight * x[a.to];
        }
        return y;
    }
};

// Scales to sum 1; domain_error if there is nothing to scale.
auto scaled(Scores x) -> Result<Scores> {
    const double sum = std::ranges::fold_left(x, 0.0, std::plus<>{});
    if (!(sum > 0.0) || !std::isfinite(sum)) {
        return std::unexpected(MathError::domain_error);
    }
    for (double& v : x) {
        v /= sum;
    }
    return x;
}
auto apart(const Scores& a, const Scores& b) -> double {
    double sum = 0.0;
    for (const auto& [x, y] : std::views::zip(a, b)) {
        sum += std::abs(x - y);
    }
    return sum;
}

// x = step(x) until it moves by no more than the tolerance.
template <class Next>
auto iterated(Scores x, const PowerOptions& options, Next next) -> Result<Scores> {
    for (std::uint64_t i = 0; i < options.iterations; ++i) {
        Result<Scores> y = next(x);
        if (!y) {
            return y;
        }
        const double moved = apart(*y, x);
        x = *std::move(y);
        if (moved <= options.tolerance) {
            return x;
        }
    }
    return std::unexpected(MathError::not_converged);
}

// Neighbours that are also neighbours of each other, for each vertex.
auto triangles(const std::vector<std::vector<Vertex>>& at) -> std::vector<std::uint64_t> {
    std::vector<std::uint64_t> count(at.size(), 0);
    for (Vertex a = 0; a < at.size(); ++a) {
        for (const Vertex b : at[a] | std::views::filter([a](Vertex v) { return v > a; })) {
            std::vector<Vertex> common;
            std::ranges::set_intersection(at[a], at[b], std::back_inserter(common));
            for (const Vertex c : common | std::views::filter([b](Vertex v) { return v > b; })) {
                ++count[a];
                ++count[b];
                ++count[c];
            }
        }
    }
    return count;
}

// Renumbers labels by first appearance.
auto renumbered(const std::vector<std::size_t>& label) -> Components {
    Components out;
    std::map<std::size_t, std::size_t> name;
    for (const std::size_t l : label) {
        out.label.push_back(name.try_emplace(l, name.size()).first->second);
    }
    out.count = name.size();
    return out;
}

auto shuffled(std::size_t n, Rng& rng) -> std::vector<Vertex> {
    std::vector<Vertex> order(n);
    std::iota(order.begin(), order.end(), Vertex{0});
    for (std::size_t i = n; i > 1; --i) {
        const std::size_t last = i - 1;
        const auto other = static_cast<std::size_t>(rng.next_u64() % i);
        std::swap(order[last], order[other]);
    }
    return order;
}

}  // namespace

auto vertex_degrees(const Graph& g) -> VertexDegrees {
    VertexDegrees d{.out = std::vector<std::size_t>(g.vertex_count(), 0), .in = {}};
    d.in = d.out;
    for (const Edge& e : g.edges()) {
        ++d.out[e.from];
        ++d.in[e.to];
        if (!g.is_directed()) {
            ++d.out[e.to];
            ++d.in[e.from];
        }
    }
    return d;
}

auto closeness_centrality(const Graph& g, RouteLength by) -> Result<std::vector<double>> {
    return lengths(g, by).transform([&](const std::vector<std::int64_t>& length) {
        const Links inward = links(g, Way::backward);
        Scores out;
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            double sum = 0.0;
            double others = -1.0;
            for (const auto& d : spread(inward, length, v).distance) {
                if (d) {
                    sum += static_cast<double>(*d);
                    others += 1.0;
                }
            }
            const double all = static_cast<double>(g.vertex_count()) - 1.0;
            out.push_back(sum > 0.0 ? others / sum * (others / all) : 0.0);
        }
        return out;
    });
}

auto betweenness_centrality(const Graph& g, RouteLength by) -> Result<std::vector<double>> {
    return lengths(g, by).transform([&](const std::vector<std::int64_t>& length) {
        const Links onward = links(g);
        const std::size_t n = g.vertex_count();
        Scores score(n, 0.0);
        for (Vertex s = 0; s < n; ++s) {
            const auto distance = spread(onward, length, s).distance;
            std::vector<Vertex> order;
            for (Vertex v = 0; v < n; ++v) {
                if (distance[v]) {
                    order.push_back(v);
                }
            }
            std::ranges::stable_sort(order, {}, [&](Vertex v) { return *distance[v]; });
            // Lengths are positive, so routes only lead from earlier to later vertices.
            const auto shortest = [&](Vertex v, const Link& link) {
                return *distance[v] + length[link.edge] == *distance[link.to];
            };
            Scores routes(n, 0.0);
            routes[s] = 1.0;
            for (const Vertex v : order) {
                for (const Link& link : onward[v]) {
                    if (shortest(v, link)) {
                        routes[link.to] += routes[v];
                    }
                }
            }
            Scores share(n, 0.0);
            for (const Vertex v : order | std::views::reverse) {
                for (const Link& link : onward[v]) {
                    if (shortest(v, link)) {
                        share[v] += routes[v] / routes[link.to] * (1.0 + share[link.to]);
                    }
                }
                if (v != s) {
                    score[v] += g.is_directed() ? share[v] : share[v] / 2.0;
                }
            }
        }
        return score;
    });
}

auto eigenvector_centrality(const Graph& g, const PowerOptions& options) -> Result<std::vector<double>> {
    return require(usable(options) && g.edge_count() > 0)
        .and_then([&] { return require_not_negative(g); })
        .and_then([&] {
            const WeightedArcs arcs(g);
            const std::size_t n = g.vertex_count();
            // Adding x itself keeps the eigenvectors, and stops the oscillation of bipartite graphs.
            double most = 0.0;
            for (const double v : arcs.forward(Scores(n, 1.0))) {
                most = std::max(most, v);
            }
            return require(most > 0.0).and_then([&] {
                return iterated(Scores(n, 1.0 / static_cast<double>(n)), options, [&](const Scores& x) {
                    Scores y = arcs.forward(x);
                    for (auto&& [a, b] : std::views::zip(y, x)) {
                        a = a / most + b;
                    }
                    return scaled(std::move(y));
                });
            });
        });
}

auto katz_centrality(const Graph& g, double alpha, double beta, const PowerOptions& options)
    -> Result<std::vector<double>> {
    return require(usable(options) && alpha >= 0.0 && std::isfinite(alpha) && std::isfinite(beta))
        .and_then([&] { return require_not_negative(g); })
        .and_then([&] {
            const WeightedArcs arcs(g);
            return iterated(Scores(g.vertex_count(), 0.0), options, [&](const Scores& x) -> Result<Scores> {
                Scores y = arcs.forward(x);
                for (double& v : y) {
                    v = alpha * v + beta;
                    if (!std::isfinite(v)) {
                        return std::unexpected(MathError::not_converged);
                    }
                }
                return y;
            });
        });
}

auto page_rank(const Graph& g, double damping, const PowerOptions& options) -> Result<std::vector<double>> {
    return require(usable(options) && damping >= 0.0 && damping < 1.0 && g.vertex_count() > 0)
        .and_then([&] { return require_not_negative(g); })
        .and_then([&] {
            const WeightedArcs arcs(g);
            const std::size_t n = g.vertex_count();
            const Scores leaving = arcs.backward(Scores(n, 1.0));
            const double each = 1.0 / static_cast<double>(n);
            return iterated(Scores(n, each), options, [&](const Scores& x) {
                Scores given(n, 0.0);
                double stuck = 0.0;  // at vertices without a way out, from where one starts afresh
                for (Vertex v = 0; v < n; ++v) {
                    if (leaving[v] > 0.0) {
                        given[v] = x[v] / leaving[v];
                    } else {
                        stuck += x[v];
                    }
                }
                Scores y = arcs.forward(given);
                for (double& v : y) {
                    v = damping * (v + stuck * each) + (1.0 - damping) * each;
                }
                return scaled(std::move(y));
            });
        });
}

auto hubs_and_authorities(const Graph& g, const PowerOptions& options) -> Result<HubScores> {
    return require(usable(options) && g.edge_count() > 0)
        .and_then([&] { return require_not_negative(g); })
        .and_then([&] {
            const WeightedArcs arcs(g);
            const std::size_t n = g.vertex_count();
            return iterated(Scores(n, 1.0 / static_cast<double>(n)), options,
                            [&](const Scores& hub) {
                                return scaled(arcs.forward(hub)).and_then([&](const Scores& authority) {
                                    return scaled(arcs.backward(authority));
                                });
                            })
                .and_then([&](Scores hub) {
                    return scaled(arcs.forward(hub)).transform([&](Scores authority) {
                        return HubScores{.hub = std::move(hub), .authority = std::move(authority)};
                    });
                });
        });
}

auto core_numbers(const Graph& g) -> Result<std::vector<std::size_t>> {
    return require_undirected(g).transform([&] {
        const auto at = neighbours(g);
        std::vector<std::size_t> left;
        std::set<std::pair<std::size_t, Vertex>> open;
        for (Vertex v = 0; v < at.size(); ++v) {
            left.push_back(at[v].size());
            open.emplace(left[v], v);
        }
        std::vector<std::size_t> core(at.size(), 0);
        std::size_t k = 0;
        while (!open.empty()) {
            const auto [degree, v] = *open.begin();
            open.erase(open.begin());
            k = std::max(k, degree);
            core[v] = k;
            for (const Vertex w : at[v]) {
                if (open.erase({left[w], w}) != 0) {
                    --left[w];
                    open.emplace(left[w], w);
                }
            }
        }
        return core;
    });
}

auto triangle_counts(const Graph& g) -> Result<std::vector<std::uint64_t>> {
    return require_undirected(g).transform([&] { return triangles(neighbours(g)); });
}

auto clustering(const Graph& g) -> Result<Clustering> {
    return require_undirected(g).transform([&] {
        const auto at = neighbours(g);
        Clustering c;
        double closed = 0.0;
        double all = 0.0;
        for (const auto& [t, near] : std::views::zip(triangles(at), at)) {
            const double d = static_cast<double>(near.size());
            const double pairs = d * (d - 1.0) / 2.0;
            c.local.push_back(pairs > 0.0 ? static_cast<double>(t) / pairs : 0.0);
            c.average += c.local.back() / static_cast<double>(at.size());
            closed += static_cast<double>(t);
            all += pairs;
        }
        c.global = all > 0.0 ? closed / all : 0.0;
        return c;
    });
}

auto modularity(const Graph& g, std::span<const std::size_t> community) -> Result<double> {
    return require_undirected(g)
        .and_then([&] { return require(community.size() == g.vertex_count()); })
        .and_then([&] { return require_not_negative(g); })
        .and_then([&]() -> Result<double> {
            std::map<std::size_t, std::int64_t> ends;
            std::int64_t inside = 0;
            std::int64_t total = 0;
            for (const Edge& e : g.edges()) {
                total += e.weight;
                inside += community[e.from] == community[e.to] ? e.weight : 0;
                ends[community[e.from]] += e.weight;
                ends[community[e.to]] += e.weight;
            }
            if (total == 0) {
                return std::unexpected(MathError::domain_error);
            }
            double expected = 0.0;
            for (const std::int64_t s : ends | std::views::values) {
                const double share = static_cast<double>(s) / (2.0 * static_cast<double>(total));
                expected += share * share;
            }
            return static_cast<double>(inside) / static_cast<double>(total) - expected;
        });
}

auto louvain_communities(const Graph& g, std::uint64_t seed) -> Result<Components> {
    return require_undirected(g)
        .and_then([&] { return require_not_negative(g); })
        .and_then([&]() -> Result<Components> {
            Rng rng = Rng::seeded(seed);
            std::vector<std::size_t> label(g.vertex_count());
            std::iota(label.begin(), label.end(), std::size_t{0});
            // A community of the last pass is one vertex of the next, with its inner edges as loops.
            std::map<std::pair<std::size_t, std::size_t>, std::int64_t> joined;
            std::int64_t total = 0;
            for (const Edge& e : g.edges()) {
                joined[std::minmax(e.from, e.to)] += e.weight;
                total += e.weight;
            }
            const double twice = 2.0 * static_cast<double>(total);
            std::size_t n = g.vertex_count();
            while (true) {
                std::vector<std::vector<std::pair<std::size_t, std::int64_t>>> at(n);
                std::vector<std::int64_t> degree(n, 0);
                for (const auto& [ends, w] : joined) {
                    const auto [a, b] = ends;
                    degree[a] += w;
                    degree[b] += w;
                    if (a != b) {
                        at[a].emplace_back(b, w);
                        at[b].emplace_back(a, w);
                    }
                }
                std::vector<std::size_t> home(n);
                std::iota(home.begin(), home.end(), std::size_t{0});
                std::vector<std::int64_t> weight = degree;
                bool changed = false;
                for (bool moved = true; moved;) {
                    moved = false;
                    for (const Vertex v : shuffled(n, rng)) {
                        weight[home[v]] -= degree[v];
                        std::map<std::size_t, std::int64_t> towards;
                        for (const auto& [w, x] : at[v]) {
                            towards[home[w]] += x;
                        }
                        const auto gain = [&](std::size_t c) {
                            const auto found = towards.find(c);
                            const double shared =
                                found == towards.end() ? 0.0 : static_cast<double>(found->second);
                            return shared - static_cast<double>(weight[c]) * static_cast<double>(degree[v]) / twice;
                        };
                        std::size_t best = home[v];
                        // Only a real gain counts, so that rounding cannot move it for ever.
                        const double slack = 1e-10 * static_cast<double>(degree[v]);
                        for (const std::size_t c : towards | std::views::keys) {
                            if (gain(c) > gain(best) + slack) {
                                best = c;
                            }
                        }
                        weight[best] += degree[v];
                        moved = moved || best != home[v];
                        home[v] = best;
                    }
                    changed = changed || moved;
                }
                if (!changed) {
                    return renumbered(label);
                }
                const Components merged = renumbered(home);
                for (std::size_t& l : label) {
                    l = merged.label[l];
                }
                std::map<std::pair<std::size_t, std::size_t>, std::int64_t> next;
                for (const auto& [ends, w] : joined) {
                    next[std::minmax(merged.label[ends.first], merged.label[ends.second])] += w;
                }
                joined = std::move(next);
                n = merged.count;
            }
        });
}

auto label_propagation(const Graph& g, std::uint64_t seed, std::uint64_t rounds) -> Result<Components> {
    return require_undirected(g)
        .and_then([&] { return require_not_negative(g); })
        .and_then([&]() -> Result<Components> {
            Rng rng = Rng::seeded(seed);
            const Links at = links(g);
            std::vector<std::size_t> label(g.vertex_count());
            std::iota(label.begin(), label.end(), std::size_t{0});
            for (std::uint64_t round = 0; round < rounds; ++round) {
                bool stable = true;
                for (const Vertex v : shuffled(label.size(), rng)) {
                    std::map<std::size_t, std::int64_t> votes;
                    for (const Link& link : at[v]) {
                        if (link.to != v) {
                            votes[label[link.to]] += g.edges()[link.edge].weight;
                        }
                    }
                    if (votes.empty()) {
                        continue;
                    }
                    const std::int64_t most = std::ranges::max(votes | std::views::values);
                    const auto own = votes.find(label[v]);
                    if (own != votes.end() && own->second == most) {
                        continue;  // it stays where it can, or it would never end
                    }
                    std::vector<std::size_t> best;
                    for (const auto& [l, w] : votes) {
                        if (w == most) {
                            best.push_back(l);
                        }
                    }
                    const auto pick = static_cast<std::size_t>(rng.next_u64() % best.size());
                    label[v] = best[pick];
                    stable = false;
                }
                if (stable) {
                    return renumbered(label);
                }
            }
            return std::unexpected(MathError::not_converged);
        });
}

}  // namespace nimblecas
