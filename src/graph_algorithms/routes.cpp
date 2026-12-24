// NimbleCAS graph algorithms: routes, schedules and cycles.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_algorithms;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graph;
import nimblecas.search;

namespace nimblecas {

namespace graph_algorithms_detail {

auto links(const Graph& g, Way way) -> Links {
    Links out(g.vertex_count());
    for (EdgeId id = 0; id < g.edge_count(); ++id) {
        const Edge& e = g.edges()[id];
        const bool forth = way != Way::backward || !g.is_directed();
        const bool back = way != Way::forward || !g.is_directed();
        if (forth) {
            out[e.from].push_back({e.to, id});
        }
        if (back && !(forth && e.from == e.to)) {
            out[e.to].push_back({e.from, id});
        }
    }
    return out;
}

auto neighbours(const Graph& g, Way way) -> std::vector<std::vector<Vertex>> {
    std::vector<std::vector<Vertex>> out(g.vertex_count());
    const Links at = links(g, way);
    for (Vertex v = 0; v < out.size(); ++v) {
        for (const Link& link : at[v]) {
            if (link.to != v) {
                out[v].push_back(link.to);
            }
        }
        std::ranges::sort(out[v]);
        out[v].erase(std::ranges::unique(out[v]).begin(), out[v].end());
    }
    return out;
}

auto require(bool condition, MathError error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}

auto require_total(const Graph& g) -> Result<void> {
    std::uint64_t left = static_cast<std::uint64_t>(kMaxTotalWeight);
    for (const Edge& e : g.edges()) {
        const std::uint64_t size = e.weight < 0 ? 0 - static_cast<std::uint64_t>(e.weight)
                                                : static_cast<std::uint64_t>(e.weight);
        if (size > left) {
            return std::unexpected(MathError::overflow);
        }
        left -= size;
    }
    return {};
}
auto require_not_negative(const Graph& g) -> Result<void> {
    return require(std::ranges::all_of(g.edges(), [](const Edge& e) { return e.weight >= 0; }))
        .and_then([&] { return require_total(g); });
}
auto require_undirected(const Graph& g) -> Result<void> { return require(!g.is_directed()); }
auto require_directed(const Graph& g) -> Result<void> { return require(g.is_directed()); }

auto weights_of(const Graph& g) -> std::vector<std::int64_t> {
    return std::vector<std::int64_t>(std::from_range, g.edges() | std::views::transform(&Edge::weight));
}

auto spread(const Links& onward, std::span<const std::int64_t> weight, Vertex from,
            std::span<const std::uint8_t> barred_vertex, std::span<const std::uint8_t> barred_edge)
    -> Reached {
    Reached r{.distance = std::vector<std::optional<std::int64_t>>(onward.size()),
              .before = std::vector<std::optional<Link>>(onward.size())};
    using Entry = std::pair<std::int64_t, Vertex>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<>> open;
    r.distance[from] = 0;
    open.emplace(0, from);
    while (!open.empty()) {
        const auto [d, v] = open.top();
        open.pop();
        if (d > *r.distance[v]) {
            continue;
        }
        for (const Link& link : onward[v]) {
            if ((!barred_vertex.empty() && barred_vertex[link.to] != 0) ||
                (!barred_edge.empty() && barred_edge[link.edge] != 0)) {
                continue;
            }
            const std::int64_t next = d + weight[link.edge];
            if (!r.distance[link.to] || next < *r.distance[link.to]) {
                r.distance[link.to] = next;
                r.before[link.to] = Link{.to = v, .edge = link.edge};
                open.emplace(next, link.to);
            }
        }
    }
    return r;
}

auto hops_from(const Links& onward, Vertex from) -> std::vector<std::optional<std::size_t>> {
    std::vector<std::optional<std::size_t>> hops(onward.size());
    std::deque<Vertex> queue{from};
    hops[from] = 0;
    while (!queue.empty()) {
        const Vertex v = queue.front();
        queue.pop_front();
        for (const Link& link : onward[v]) {
            if (!hops[link.to]) {
                hops[link.to] = *hops[v] + 1;
                queue.push_back(link.to);
            }
        }
    }
    return hops;
}

}  // namespace graph_algorithms_detail

namespace {

using namespace graph_algorithms_detail;

// The route that `reached` holds to a vertex it has a distance for.
auto route_to(const Reached& reached, Vertex to) -> GraphRoute {
    GraphRoute route{.vertices = {to}, .edges = {}, .length = *reached.distance[to]};
    for (auto step = reached.before[to]; step; step = reached.before[step->to]) {
        route.vertices.push_back(step->to);
        route.edges.push_back(step->edge);
    }
    std::ranges::reverse(route.vertices);
    std::ranges::reverse(route.edges);
    return route;
}

// The graph with every undirected edge as two arcs, and a new vertex with an arc of weight 0 to
// each other vertex. `origin` maps the arcs back to edges.
struct Rooted {
    Graph graph;
    std::vector<EdgeId> origin;
};
auto rooted(const Graph& g, const std::function<std::int64_t(std::int64_t)>& weight) -> Result<Rooted> {
    std::vector<Edge> arcs;
    std::vector<EdgeId> origin;
    for (EdgeId id = 0; id < g.edge_count(); ++id) {
        const Edge& e = g.edges()[id];
        arcs.push_back({e.from, e.to, weight(e.weight)});
        origin.push_back(id);
        if (!g.is_directed()) {
            arcs.push_back({e.to, e.from, weight(e.weight)});
            origin.push_back(id);
        }
    }
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        arcs.push_back({g.vertex_count(), v, 0});
    }
    return Graph::make(g.vertex_count() + 1, std::move(arcs), Directedness::directed)
        .transform([&](Graph graph) {
            return Rooted{.graph = std::move(graph), .origin = std::move(origin)};
        });
}

auto original(const std::vector<EdgeId>& arcs, const Rooted& r) -> std::vector<EdgeId> {
    return std::vector<EdgeId>(std::from_range,
                               arcs | std::views::transform([&](EdgeId a) { return r.origin[a]; }));
}

// A topological order; domain_error for a cycle.
auto ordered(const Graph& g) -> Result<std::vector<Vertex>> {
    return topological_order(g).and_then([](TopologicalOrder t) -> Result<std::vector<Vertex>> {
        return t.cycle.empty() ? Result<std::vector<Vertex>>{std::move(t.order)}
                               : std::unexpected(MathError::domain_error);
    });
}

}  // namespace

auto shortest_route(const Graph& g, Vertex from, Vertex to,
                    const std::function<std::int64_t(Vertex)>& heuristic)
    -> Result<std::optional<GraphRoute>> {
    using Path = std::pair<std::vector<std::int64_t>, std::int64_t>;
    const Links onward = links(g);
    // The search knows vertices only, so it is given the lightest of parallel edges.
    const auto lightest = [&](Vertex a, Vertex b) {
        std::optional<EdgeId> best;
        for (const Link& link : onward[a]) {
            if (link.to == b && (!best || g.edges()[link.edge].weight < g.edges()[*best].weight)) {
                best = link.edge;
            }
        }
        return *best;  // asked only for a and b that are joined
    };
    const auto vertex = [](std::int64_t v) { return static_cast<Vertex>(v); };
    const GoalFn goal = [&](std::int64_t v) { return vertex(v) == to; };
    const SuccessorFn successors = [&](std::int64_t v) {
        std::vector<std::int64_t> next;
        for (const Link& link : onward[vertex(v)]) {
            next.push_back(static_cast<std::int64_t>(link.to));
        }
        return next;
    };
    const CostFn cost = [&](std::int64_t a, std::int64_t b) {
        return g.edges()[lightest(vertex(a), vertex(b))].weight;
    };
    return require(from < g.vertex_count() && to < g.vertex_count())
        .and_then([&] {
            const auto start = static_cast<std::int64_t>(from);
            return heuristic ? a_star(start, goal, successors, cost,
                                      [&](std::int64_t v) { return heuristic(vertex(v)); })
                             : dijkstra(start, goal, successors, cost);
        })
        .transform([&](const Path& path) {
            GraphRoute route{.length = path.second};
            for (const std::int64_t v : path.first) {
                if (!route.vertices.empty()) {
                    route.edges.push_back(lightest(route.vertices.back(), vertex(v)));
                }
                route.vertices.push_back(vertex(v));
            }
            return std::optional{std::move(route)};
        })
        .or_else([](MathError error) -> Result<std::optional<GraphRoute>> {
            // The search calls it undefined_value when no goal can be reached.
            return error == MathError::undefined_value ? Result<std::optional<GraphRoute>>{std::nullopt}
                                                       : std::unexpected(error);
        });
}

auto johnson_all_pairs(const Graph& g) -> Result<AllPairsPaths> {
    const std::size_t n = g.vertex_count();
    return require(n <= 4096, MathError::not_implemented)
        .and_then([&] { return require_total(g); })
        .and_then([&] { return rooted(g, std::identity{}); })
        .and_then([&](const Rooted& r) {
            return bellman_ford(r.graph, n).transform([&](const ShortestPaths& from_root) {
                AllPairsPaths all;
                if (!from_root.negative_cycle.empty()) {
                    all.negative_cycle = original(from_root.negative_cycle, r);
                    return all;
                }
                // With the distances from the root as potentials no arc is negative.
                const auto level = [&](Vertex v) { return *from_root.distance[v]; };
                std::vector<std::int64_t> reduced;
                for (const Edge& a : r.graph.edges()) {
                    reduced.push_back(a.from == n ? 0 : a.weight + level(a.from) - level(a.to));
                }
                const Links onward = links(r.graph);
                for (Vertex v = 0; v < n; ++v) {
                    Reached reached = spread(onward, reduced, v);
                    reached.distance.pop_back();  // the root, which nothing reaches
                    for (Vertex w = 0; w < n; ++w) {
                        if (reached.distance[w]) {
                            *reached.distance[w] += level(w) - level(v);
                        }
                    }
                    all.distance.push_back(std::move(reached.distance));
                }
                return all;
            });
        });
}

auto k_shortest_routes(const Graph& g, Vertex from, Vertex to, std::size_t count)
    -> Result<std::vector<GraphRoute>> {
    return require(from < g.vertex_count() && to < g.vertex_count())
        .and_then([&] { return require_not_negative(g); })
        .transform([&] {
            const Links onward = links(g);
            const auto weight = weights_of(g);
            std::vector<GraphRoute> found;
            // Routes that are known but not yet proved to be next.
            std::set<std::tuple<std::int64_t, std::vector<EdgeId>, std::vector<Vertex>>> waiting;
            const auto offer = [&](GraphRoute r) {
                waiting.emplace(r.length, std::move(r.edges), std::move(r.vertices));
            };
            if (const Reached first = spread(onward, weight, from); first.distance[to]) {
                offer(route_to(first, to));
            }
            while (found.size() < count && !waiting.empty()) {
                const auto next = waiting.extract(waiting.begin());
                const auto& [length, edges, vertices] = next.value();
                found.push_back({.vertices = vertices, .edges = edges, .length = length});
                const GraphRoute& last = found.back();
                // Leave the last route at each of its vertices in turn, by an edge that no known
                // route with the same beginning takes.
                std::vector<std::uint8_t> barred_vertex(g.vertex_count(), 0);
                std::int64_t spent = 0;
                for (std::size_t i = 0; i < last.edges.size(); ++i) {
                    const Vertex spur = last.vertices[i];
                    barred_vertex[spur] = 1;
                    std::vector<std::uint8_t> barred_edge(g.edge_count(), 0);
                    for (const GraphRoute& r : found) {
                        if (r.edges.size() > i &&
                            std::ranges::equal(r.edges | std::views::take(i), last.edges | std::views::take(i))) {
                            barred_edge[r.edges[i]] = 1;
                        }
                    }
                    const Reached rest = spread(onward, weight, spur, barred_vertex, barred_edge);
                    if (rest.distance[to]) {
                        const GraphRoute tail = route_to(rest, to);
                        GraphRoute whole{.vertices = {}, .edges = {}, .length = spent + tail.length};
                        whole.vertices.assign_range(last.vertices | std::views::take(i));
                        whole.vertices.append_range(tail.vertices);
                        whole.edges.assign_range(last.edges | std::views::take(i));
                        whole.edges.append_range(tail.edges);
                        offer(std::move(whole));
                    }
                    spent += weight[last.edges[i]];
                }
            }
            return found;
        });
}

auto longest_route_in_dag(const Graph& g) -> Result<GraphRoute> {
    return require(g.vertex_count() > 0)
        .and_then([&] { return require_total(g); })
        .and_then([&] { return ordered(g); })
        .transform([&](const std::vector<Vertex>& order) {
            // The best route that ends at each vertex.
            Reached best{.distance = std::vector<std::optional<std::int64_t>>(order.size(), 0),
                         .before = std::vector<std::optional<Link>>(order.size())};
            const Links onward = links(g);
            for (const Vertex v : order) {
                for (const Link& link : onward[v]) {
                    const std::int64_t length = *best.distance[v] + g.edges()[link.edge].weight;
                    if (length > *best.distance[link.to]) {
                        best.distance[link.to] = length;
                        best.before[link.to] = Link{.to = v, .edge = link.edge};
                    }
                }
            }
            const auto last = std::ranges::max_element(best.distance);
            return route_to(best, static_cast<Vertex>(std::ranges::distance(best.distance.begin(), last)));
        });
}

auto critical_path(const Graph& precedence, std::span<const std::int64_t> duration)
    -> Result<CriticalPath> {
    const std::size_t n = precedence.vertex_count();
    return require(duration.size() == n &&
                   std::ranges::all_of(duration, [](std::int64_t d) { return d >= 0; }))
        .and_then([&]() -> Result<void> {
            std::int64_t left = kMaxTotalWeight;
            for (const std::int64_t d : duration) {
                if (d > left) {
                    return std::unexpected(MathError::overflow);
                }
                left -= d;
            }
            return {};
        })
        .and_then([&] { return ordered(precedence); })
        .transform([&](const std::vector<Vertex>& order) {
            const auto onward = neighbours(precedence);
            CriticalPath plan{.earliest = std::vector<std::int64_t>(n, 0), .latest = {}, .length = 0, .path = {}};
            for (const Vertex v : order) {
                const std::int64_t end = plan.earliest[v] + duration[v];
                plan.length = std::max(plan.length, end);
                for (const Vertex w : onward[v]) {
                    plan.earliest[w] = std::max(plan.earliest[w], end);
                }
            }
            plan.latest.assign(n, 0);
            for (const Vertex v : order | std::views::reverse) {
                std::int64_t end = plan.length;
                for (const Vertex w : onward[v]) {
                    end = std::min(end, plan.latest[w]);
                }
                plan.latest[v] = end - duration[v];
            }
            // From time 0, always on to an activity that starts when the last one ends.
            std::int64_t now = 0;
            const auto next_of = [&](const auto& candidates) {
                return std::ranges::find_if(candidates, [&](Vertex v) {
                    return plan.earliest[v] == now && plan.latest[v] == now;
                });
            };
            auto at = next_of(order);
            std::optional<Vertex> current = at == order.end() ? std::nullopt : std::optional{*at};
            while (current) {
                plan.path.push_back(*current);
                now += duration[*current];
                const auto& candidates = onward[*current];
                const auto next = next_of(candidates);
                current = next == candidates.end() ? std::nullopt : std::optional{*next};
            }
            return plan;
        });
}

auto minimum_mean_cycle(const Graph& g) -> Result<std::optional<MeanCycle>> {
    const auto limit = kMaxTotalWeight / 2 / static_cast<std::int64_t>(std::max<std::size_t>(g.vertex_count(), 1));
    const auto measured = [&](std::vector<EdgeId> edges) {
        MeanCycle c{.edges = std::move(edges), .weight = 0};
        for (const EdgeId e : c.edges) {
            c.weight += g.edges()[e].weight;
        }
        return c;
    };
    return require_directed(g)
        .and_then([&] {
            return require(std::ranges::all_of(g.edges(), [&](const Edge& e) {
                               return e.weight >= -limit && e.weight <= limit;
                           }),
                           MathError::overflow);
        })
        .and_then([&] { return topological_order(g); })
        .and_then([&](const TopologicalOrder& t) -> Result<std::optional<MeanCycle>> {
            if (t.cycle.empty()) {
                return std::nullopt;
            }
            // With the current mean taken from every edge, a cycle below it is a negative cycle.
            // Each round finds a strictly smaller mean, and there are finitely many.
            MeanCycle best = measured(t.cycle);
            std::optional<Result<std::optional<MeanCycle>>> decided;
            return try_repeat([&] { return !decided; }, [&]() -> Result<void> {
                const auto k = static_cast<std::int64_t>(best.edges.size());
                return rooted(g, [&](std::int64_t w) { return w * k - best.weight; }).and_then([&](const Rooted& r) {
                        return bellman_ford(r.graph, g.vertex_count()).transform([&](const ShortestPaths& p) {
                            return original(p.negative_cycle, r);
                        });
                    }).and_then([&](const auto& better) -> Result<void> {
                    if (better.empty()) {
                        decided = best;
                        return {};
                    }
                    best = measured(better);
                    return {};
                });
            }).and_then([&]() -> Result<std::optional<MeanCycle>> { return *std::move(decided); });
        });
}

auto diameter(const Graph& g) -> Result<std::optional<Diameter>> {
    return require(g.vertex_count() > 0).transform([&]() -> std::optional<Diameter> {
        const Links onward = links(g);
        Diameter most;
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            const auto hops = hops_from(onward, v);
            for (Vertex w = 0; w < hops.size(); ++w) {
                if (!hops[w]) {
                    return std::nullopt;
                }
                if (*hops[w] > most.hops) {
                    most = {.hops = *hops[w], .from = v, .to = w};
                }
            }
        }
        return most;
    });
}

auto shortest_cycle(const Graph& g) -> Result<std::vector<EdgeId>> {
    const Links onward = links(g);
    const std::vector<std::int64_t> ones(g.edge_count(), 1);
    std::vector<EdgeId> best;
    // A shortest cycle through an edge is that edge and a shortest way back without it.
    for (EdgeId id = 0; id < g.edge_count(); ++id) {
        const Edge& e = g.edges()[id];
        std::vector<std::uint8_t> barred(g.edge_count(), 0);
        barred[id] = 1;
        const Reached back = spread(onward, ones, e.to, {}, barred);
        if (back.distance[e.from] &&
            (best.empty() || static_cast<std::size_t>(*back.distance[e.from]) + 1 < best.size())) {
            best = {id};
            best.append_range(route_to(back, e.from).edges);
        }
    }
    return best;
}

}  // namespace nimblecas
