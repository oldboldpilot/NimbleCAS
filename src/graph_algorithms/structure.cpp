// NimbleCAS graph algorithms: chordal graphs, cliques, vertex sets, matchings and tours of edges.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_algorithms;

import std;
import nimblecas.core;
import nimblecas.backtracking;
import nimblecas.graph;

namespace nimblecas {
namespace {

using namespace graph_algorithms_detail;
using VertexLists = std::vector<std::vector<Vertex>>;

auto joined(const VertexLists& at, Vertex u, Vertex v) -> bool {
    return std::ranges::binary_search(at[u], v);
}

// A chordless cycle of at least four vertices, if there is one: a vertex, two neighbours that are
// not joined, and a shortest way between them that avoids the vertex and its other neighbours.
auto find_hole(const VertexLists& at) -> std::vector<Vertex> {
    const std::size_t n = at.size();
    for (Vertex v = 0; v < n; ++v) {
        for (const Vertex from : at[v]) {
            std::vector<std::optional<Vertex>> before(n);
            std::vector<Vertex> open{from};
            before[from] = from;
            for (std::size_t i = 0; i < open.size(); ++i) {
                const Vertex u = open[i];
                for (const Vertex w : at[u]) {
                    if (before[w] || w == v) {
                        continue;
                    }
                    if (joined(at, v, w)) {
                        if (u == from) {
                            before[w] = from;  // joined to `from`: it is no end, and no way
                            continue;
                        }
                        std::vector<Vertex> hole{w};
                        for (Vertex x = u; x != from; x = *before[x]) {
                            hole.push_back(x);
                        }
                        hole.push_back(from);
                        hole.push_back(v);
                        return hole;
                    }
                    before[w] = u;
                    open.push_back(w);
                }
            }
        }
    }
    return {};
}

// Bron and Kerbosch: extend a clique by candidates; `done` holds those whose cliques are known.
class CliqueSearch {
public:
    CliqueSearch(const VertexLists& at, std::size_t limit) : at_(at), limit_(limit) {}

    // false when there are more than the limit
    [[nodiscard]] auto run() -> bool {
        std::vector<Vertex> all(at_.size());
        std::iota(all.begin(), all.end(), Vertex{0});
        return all.empty() || extend(std::move(all), {});
    }
    [[nodiscard]] auto take() -> VertexLists {
        std::ranges::sort(found_);
        return std::move(found_);
    }

private:
    [[nodiscard]] auto among(const std::vector<Vertex>& set, Vertex v) const -> std::vector<Vertex> {
        std::vector<Vertex> out;
        std::ranges::set_intersection(set, at_[v], std::back_inserter(out));
        return out;
    }
    [[nodiscard]] auto extend(std::vector<Vertex> candidates, std::vector<Vertex> done) -> bool {
        if (candidates.empty()) {
            if (done.empty()) {
                if (found_.size() == limit_) {
                    return false;
                }
                found_.push_back(clique_);
                std::ranges::sort(found_.back());
            }
            return true;
        }
        // Every maximal clique has the pivot or a vertex that is not its neighbour.
        Vertex pivot = candidates.front();
        std::size_t most = 0;
        for (const auto& set : {std::cref(candidates), std::cref(done)}) {
            for (const Vertex v : set.get()) {
                if (const std::size_t near = among(candidates, v).size(); near > most) {
                    most = near;
                    pivot = v;
                }
            }
        }
        std::vector<Vertex> branches;
        std::ranges::set_difference(candidates, at_[pivot], std::back_inserter(branches));
        for (const Vertex v : branches) {
            clique_.push_back(v);
            const bool more = extend(among(candidates, v), among(done, v));
            clique_.pop_back();
            if (!more) {
                return false;
            }
            candidates.erase(std::ranges::lower_bound(candidates, v));
            done.insert(std::ranges::lower_bound(done, v), v);
        }
        return true;
    }

    const VertexLists& at_;
    std::size_t limit_;
    std::vector<Vertex> clique_;
    VertexLists found_;
};

auto complement_of(const VertexSubset& s, std::size_t n) -> std::vector<Vertex> {
    std::vector<Vertex> rest;
    for (Vertex v = 0; v < n; ++v) {
        if (!std::ranges::binary_search(s.vertices, v)) {
            rest.push_back(v);
        }
    }
    return rest;
}

// The vertices of a cycle that avoids the removed ones; empty if there is none. Short, but not
// always the shortest.
auto cycle_without(const Links& onward, bool directed, const std::vector<std::uint8_t>& removed)
    -> std::vector<Vertex> {
    std::vector<Vertex> best;
    for (Vertex root = 0; root < onward.size(); ++root) {
        if (removed[root] != 0) {
            continue;
        }
        std::vector<std::optional<Link>> before(onward.size());
        std::vector<std::uint8_t> seen(onward.size(), 0);
        std::vector<Vertex> open{root};
        seen[root] = 1;
        bool found = false;
        for (std::size_t i = 0; i < open.size() && !found; ++i) {
            const Vertex u = open[i];
            for (const Link& link : onward[u]) {
                const bool back = !directed && before[u] && before[u]->edge == link.edge;
                if (removed[link.to] != 0 || back) {
                    continue;
                }
                if (seen[link.to] == 0) {
                    seen[link.to] = 1;
                    before[link.to] = Link{.to = u, .edge = link.edge};
                    open.push_back(link.to);
                } else if (!directed || link.to == root) {
                    // The two ways back meet at the root or before it.
                    const auto way = [&](Vertex v) {
                        std::vector<Vertex> up{v};
                        while (before[up.back()]) {
                            up.push_back(before[up.back()]->to);
                        }
                        return up;
                    };
                    std::vector<Vertex> one = way(u);
                    std::vector<Vertex> two = way(link.to);
                    Vertex meeting = root;
                    while (!one.empty() && !two.empty() && one.back() == two.back()) {
                        meeting = one.back();
                        one.pop_back();
                        two.pop_back();
                    }
                    one.push_back(meeting);
                    one.append_range(two);
                    if (best.empty() || one.size() < best.size()) {
                        best = std::move(one);
                    }
                    found = true;
                    break;
                }
            }
        }
    }
    std::ranges::sort(best);
    return best;
}

// Edges of a component by the numbers of its vertices.
struct Pairing {
    std::size_t other;
    std::int64_t weight;
    EdgeId edge;
};
constexpr std::size_t kMaxMatched = 20;

// The best matching of up to kMaxMatched vertices: for every set, the first vertex stays single
// or takes a partner from the set.
auto best_matching(const std::vector<std::vector<Pairing>>& later, bool largest) -> std::vector<EdgeId> {
    struct Best {
        std::int64_t size{};
        std::int64_t weight{};
        std::optional<EdgeId> edge;  // of the first vertex
        std::size_t rest{};
    };
    std::vector<Best> best(std::size_t{1} << later.size());
    for (std::size_t set = 1; set < best.size(); ++set) {
        const auto first = static_cast<std::size_t>(std::countr_zero(set));
        const std::size_t others = set & (set - 1);
        Best top = best[others];
        top.edge.reset();
        top.rest = others;
        for (const Pairing& p : later[first]) {
            if ((others >> p.other & 1U) == 0) {
                continue;
            }
            const std::size_t rest = others ^ (std::size_t{1} << p.other);
            const Best& below = best[rest];
            const Best with{below.size + 1, below.weight + p.weight, p.edge, rest};
            const bool better = largest && with.size != top.size ? with.size > top.size : with.weight > top.weight;
            if (better) {
                top = with;
            }
        }
        best[set] = top;
    }
    std::vector<EdgeId> edges;
    for (std::size_t set = best.size() - 1; set != 0; set = best[set].rest) {
        if (best[set].edge) {
            edges.push_back(*best[set].edge);
        }
    }
    return edges;
}

// A closed walk over all edges of g, each used once more for every time it is in `again`.
auto closed_walk(const Graph& g, const std::vector<EdgeId>& again) -> Result<GraphRoute> {
    std::vector<Edge> edges(g.edges().begin(), g.edges().end());
    for (const EdgeId e : again) {
        edges.push_back(g.edges()[e]);
    }
    return Graph::make(g.vertex_count(), std::move(edges), g.is_directed() ? Directedness::directed
                                                                          : Directedness::undirected)
        .and_then(euler_walk)
        .and_then([&](const std::optional<EulerWalk>& walk) -> Result<GraphRoute> {
            if (!walk) {
                return std::unexpected(MathError::domain_error);  // not connected
            }
            GraphRoute route{.vertices = walk->vertices, .edges = {}, .length = 0};
            for (const EdgeId e : walk->edges) {
                route.edges.push_back(e < g.edge_count() ? e : again.at(e - g.edge_count()));
                const std::int64_t w = g.edges()[route.edges.back()].weight;
                if (w > std::numeric_limits<std::int64_t>::max() - route.length) {
                    return std::unexpected(MathError::overflow);
                }
                route.length += w;
            }
            return route;
        });
}

auto undirected_postman(const Graph& g) -> Result<GraphRoute> {
    std::vector<Vertex> odd;
    const auto degree = vertex_degrees(g).out;
    for (Vertex v = 0; v < degree.size(); ++v) {
        if (degree[v] % 2 == 1) {
            odd.push_back(v);
        }
    }
    return require(odd.size() <= kMaxMatched, MathError::not_implemented).and_then([&]() -> Result<GraphRoute> {
        // Join the vertices of odd degree in pairs by the shortest routes in all.
        const Links onward = links(g);
        const auto weight = weights_of(g);
        std::vector<Reached> from;
        std::vector<std::vector<Pairing>> later(odd.size());
        for (std::size_t i = 0; i < odd.size(); ++i) {
            from.push_back(spread(onward, weight, odd[i]));
            for (std::size_t j = i + 1; j < odd.size(); ++j) {
                if (const auto d = from.back().distance[odd[j]]) {
                    later[i].push_back({.other = j, .weight = -*d, .edge = i * kMaxMatched + j});
                }
            }
        }
        std::vector<EdgeId> again;
        for (const EdgeId pair : best_matching(later, true)) {
            const std::size_t start = pair / kMaxMatched;
            const Reached& reached = from[start];
            const std::size_t end = pair % kMaxMatched;
            for (auto step = reached.before[odd[end]]; step; step = reached.before[step->to]) {
                again.push_back(step->edge);
            }
        }
        return closed_walk(g, again);
    });
}

auto directed_postman(const Graph& g) -> Result<GraphRoute> {
    // Every vertex needs as many ways out as in: repeat edges along a cheapest flow from the
    // vertices with too few ways out to those with too few ways in.
    const std::size_t n = g.vertex_count();
    const VertexDegrees degree = vertex_degrees(g);
    const auto everything = static_cast<std::int64_t>(g.edge_count());
    std::vector<Edge> edges;
    std::vector<std::int64_t> cost;
    for (const Edge& e : g.edges()) {
        edges.push_back({e.from, e.to, everything});
        cost.push_back(e.weight);
    }
    const Vertex source = n;
    const Vertex sink = n + 1;
    std::int64_t missing = 0;
    for (Vertex v = 0; v < n; ++v) {
        const auto extra = static_cast<std::int64_t>(degree.in[v]) - static_cast<std::int64_t>(degree.out[v]);
        if (extra > 0) {
            edges.push_back({source, v, extra});
            missing += extra;
        } else if (extra < 0) {
            edges.push_back({v, sink, -extra});
        }
    }
    cost.resize(edges.size(), 0);
    return Graph::make(n + 2, std::move(edges), Directedness::directed)
        .and_then([&](const Graph& net) { return min_cost_flow(net, cost, source, sink); })
        .and_then([&](const CostFlow& flow) -> Result<GraphRoute> {
            if (flow.value != missing) {
                return std::unexpected(MathError::domain_error);
            }
            std::vector<EdgeId> again;
            for (EdgeId e = 0; e < g.edge_count(); ++e) {
                if (again.size() + static_cast<std::size_t>(flow.flow[e]) > Graph::kMaxEdges) {
                    return std::unexpected(MathError::not_implemented);
                }
                again.insert(again.end(), static_cast<std::size_t>(flow.flow[e]), e);
            }
            return closed_walk(g, again);
        });
}

}  // namespace

auto chordality(const Graph& g) -> Result<Chordality> {
    return require_undirected(g).transform([&] {
        // Maximum cardinality search: always on to the vertex with the most visited neighbours.
        // Backwards, that is an elimination order if there is one.
        const std::size_t n = g.vertex_count();
        const auto at = neighbours(g);
        std::vector<std::size_t> visited(n, 0);
        std::set<std::pair<std::size_t, Vertex>> open;
        for (Vertex v = 0; v < n; ++v) {
            open.emplace(0, v);
        }
        std::vector<Vertex> order;
        std::vector<std::size_t> place(n, 0);
        while (!open.empty()) {
            const Vertex v = open.rbegin()->second;
            open.erase(std::prev(open.end()));
            place[v] = order.size();
            order.push_back(v);
            for (const Vertex w : at[v]) {
                if (open.erase({visited[w], w}) != 0) {
                    ++visited[w];
                    open.emplace(visited[w], w);
                }
            }
        }
        const bool chordal = std::ranges::all_of(order, [&](Vertex v) {
            // Of the neighbours visited before v, the last must be joined to all the others.
            std::vector<Vertex> before;
            std::ranges::copy_if(at[v], std::back_inserter(before),
                                 [&](Vertex w) { return place[w] < place[v]; });
            if (before.empty()) {
                return true;
            }
            const Vertex last = std::ranges::max(before, {}, [&](Vertex w) { return place[w]; });
            return std::ranges::all_of(before, [&](Vertex w) { return w == last || joined(at, last, w); });
        });
        if (!chordal) {
            return Chordality{.elimination = {}, .hole = find_hole(at)};
        }
        std::ranges::reverse(order);
        return Chordality{.elimination = std::move(order), .hole = {}};
    });
}

auto maximal_cliques(const Graph& g, std::size_t limit) -> Result<std::vector<std::vector<Vertex>>> {
    return require_undirected(g).and_then([&]() -> Result<VertexLists> {
        const auto at = neighbours(g);
        CliqueSearch search(at, limit);
        return search.run() ? Result<VertexLists>{search.take()} : std::unexpected(MathError::not_converged);
    });
}

auto maximum_independent_set(const Graph& g, std::uint64_t node_budget) -> Result<VertexSubset> {
    const std::size_t n = g.vertex_count();
    return require_undirected(g)
        .and_then([&] { return require(n <= 1024, MathError::not_implemented); })
        .and_then([&] {
            // A clique of the complement, among the vertices without a loop.
            std::vector<std::uint8_t> looped(n, 0);
            for (const Edge& e : g.edges()) {
                looped[e.from] = e.from == e.to ? 1 : looped[e.from];
            }
            std::vector<Vertex> free;
            for (Vertex v = 0; v < n; ++v) {
                if (looped[v] == 0) {
                    free.push_back(v);
                }
            }
            const auto at = neighbours(g);
            std::vector<Edge> edges;
            for (std::size_t i = 0; i < free.size(); ++i) {
                for (std::size_t j = i + 1; j < free.size(); ++j) {
                    if (!joined(at, free[i], free[j])) {
                        edges.push_back({i, j});
                    }
                }
            }
            return Graph::make(free.size(), std::move(edges))
                .and_then([&](const Graph& h) { return maximum_clique(h, node_budget); })
                .transform([&](const Clique& c) {
                    VertexSubset s{.vertices = {}, .bound = c.upper_bound};
                    for (const Vertex i : c.vertices) {
                        s.vertices.push_back(free[i]);
                    }
                    return s;
                });
        });
}

auto minimum_vertex_cover(const Graph& g, std::uint64_t node_budget) -> Result<VertexSubset> {
    return maximum_independent_set(g, node_budget).transform([&](const VertexSubset& s) {
        return VertexSubset{.vertices = complement_of(s, g.vertex_count()),
                            .bound = g.vertex_count() - s.bound};
    });
}

auto minimum_dominating_set(const Graph& g, std::uint64_t node_budget) -> Result<VertexSubset> {
    const std::size_t n = g.vertex_count();
    return require(n <= 4096, MathError::not_implemented)
        .and_then([&] {
            auto sets = neighbours(g);
            for (Vertex v = 0; v < n; ++v) {
                sets[v].push_back(v);
            }
            return minimum_set_cover(n, sets, std::vector<std::int64_t>(n, 1), node_budget);
        })
        .transform([&](const Optimum& best) {
            VertexSubset s{.vertices = {}, .bound = static_cast<std::size_t>(best.lower_bound.value_or(0))};
            if (best.solution) {
                s.vertices.assign_range(*best.solution | std::views::transform([](std::int64_t v) {
                    return static_cast<Vertex>(v);
                }));
            } else {  // the budget did not last to any: all vertices will do
                s.vertices.assign_range(std::views::iota(Vertex{0}, n));
            }
            return s;
        });
}

auto minimum_feedback_vertex_set(const Graph& g, std::uint64_t node_budget) -> Result<VertexSubset> {
    // Hit all cycles known with the fewest vertices; look for cycles that are left; repeat. What
    // hits some of the cycles with the fewest vertices is a lower bound for all of them.
    const std::size_t n = g.vertex_count();
    const Links onward = links(g);
    std::vector<std::vector<Vertex>> cycles;
    VertexSubset best;
    std::vector<Vertex> chosen;
    while (true) {
        std::vector<std::uint8_t> removed(n, 0);
        for (const Vertex v : chosen) {
            removed[v] = 1;
        }
        const std::size_t known = cycles.size();
        for (auto cycle = cycle_without(onward, g.is_directed(), removed); !cycle.empty();
             cycle = cycle_without(onward, g.is_directed(), removed)) {
            for (const Vertex v : cycle) {
                removed[v] = 1;
            }
            cycles.push_back(std::move(cycle));
        }
        if (cycles.size() == known) {
            best.vertices = chosen;
            return best;
        }
        // sets[v]: the cycles through v
        std::vector<std::vector<std::size_t>> sets(n);
        for (std::size_t c = 0; c < cycles.size(); ++c) {
            for (const Vertex v : cycles[c]) {
                sets[v].push_back(c);
            }
        }
        const auto hit = minimum_set_cover(cycles.size(), sets, std::vector<std::int64_t>(n, 1), node_budget);
        if (!hit) {
            return std::unexpected(hit.error());
        }
        node_budget -= std::min(node_budget, hit->nodes);
        best.bound = std::max(best.bound, static_cast<std::size_t>(hit->lower_bound.value_or(0)));
        if (hit->stop == SearchStop::budget_spent || node_budget == 0) {
            break;
        }
        chosen.assign_range(*hit->solution | std::views::transform([](std::int64_t v) {
            return static_cast<Vertex>(v);
        }));
    }
    // Without an optimum: take one vertex of each cycle that is left, and drop what is not needed.
    std::vector<std::uint8_t> removed(n, 0);
    for (auto cycle = cycle_without(onward, g.is_directed(), removed); !cycle.empty();
         cycle = cycle_without(onward, g.is_directed(), removed)) {
        const Vertex v = std::ranges::max(cycle, {}, [&](Vertex x) { return onward[x].size(); });
        removed[v] = 1;
    }
    for (Vertex v = 0; v < n; ++v) {
        if (removed[v] != 0) {
            removed[v] = 0;
            if (!cycle_without(onward, g.is_directed(), removed).empty()) {
                removed[v] = 1;
                best.vertices.push_back(v);
            }
        }
    }
    return best;
}

auto maximum_weight_matching(const Graph& g, bool largest) -> Result<WeightedMatching> {
    return require_undirected(g)
        .and_then([&] { return require_total(g); })
        .and_then([&] { return connected_components(g); })
        .and_then([&](const Components& parts) -> Result<WeightedMatching> {
            std::vector<std::size_t> size(parts.count, 0);
            std::vector<std::size_t> number(g.vertex_count(), 0);  // inside its component
            for (Vertex v = 0; v < g.vertex_count(); ++v) {
                number[v] = size[parts.label[v]]++;
            }
            if (std::ranges::any_of(size, [](std::size_t s) { return s > kMaxMatched; })) {
                return std::unexpected(MathError::not_implemented);
            }
            std::vector<std::vector<std::vector<Pairing>>> later;
            for (const std::size_t s : size) {
                later.emplace_back(s);
            }
            for (EdgeId id = 0; id < g.edge_count(); ++id) {
                const Edge& e = g.edges()[id];
                const auto [a, b] = std::minmax(number[e.from], number[e.to]);
                if (a != b) {
                    later[parts.label[e.from]][a].push_back({.other = b, .weight = e.weight, .edge = id});
                }
            }
            WeightedMatching m;
            for (const auto& component : later) {
                m.edges.append_range(best_matching(component, largest));
            }
            std::ranges::sort(m.edges);
            for (const EdgeId e : m.edges) {
                m.weight += g.edges()[e].weight;
            }
            return m;
        });
}

auto chinese_postman(const Graph& g) -> Result<GraphRoute> {
    return require_not_negative(g).and_then([&] {
        return g.is_directed() ? directed_postman(g) : undirected_postman(g);
    });
}

}  // namespace nimblecas
