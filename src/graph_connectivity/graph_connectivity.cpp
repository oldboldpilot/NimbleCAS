// NimbleCAS connectivity of graphs, by flows and by depth-first search.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_connectivity;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graph;
import nimblecas.graph_algorithms;

namespace nimblecas::graph_connectivity {
namespace {

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto with_unit_weights(const Graph& g) -> Result<Graph> {
    std::vector<Edge> edges(std::from_range, g.edges());
    for (Edge& e : edges) {
        e.weight = 1;
    }
    return Graph::make(g.vertex_count(), std::move(edges), g.is_directed() ? Directedness::directed : Directedness::undirected);
}

// ---- Flows ------------------------------------------------------------------------------------------------------

// A network whose maximum flow is the number of disjoint routes. If they must not share vertices, each vertex v becomes
// an arc from v to v + n that carries one unit.
struct Network {
    Graph graph;
    Vertex source;
    Vertex sink;
    std::vector<std::optional<EdgeId>> edge;  // of the graph, for each arc; none for a vertex
};
auto network_for(const Graph& g, Vertex from, Vertex to, SharedParts shared) -> Result<Network> {
    const std::size_t n = g.vertex_count();
    return require(from < n && to < n && from != to)
        .and_then([&] { return require(n <= std::size_t{1} << 18U && g.edge_count() <= std::size_t{1} << 18U, MathError::not_implemented); })
        .and_then([&] {
            std::vector<std::optional<EdgeId>> origin;
            std::vector<Edge> arcs;
            if (shared == SharedParts::vertices) {
                for (EdgeId id = 0; id < g.edge_count(); ++id) {
                    arcs.push_back({g.edges()[id].from, g.edges()[id].to});
                    origin.emplace_back(id);
                }
                return Graph::make(n, std::move(arcs), g.is_directed() ? Directedness::directed : Directedness::undirected).transform([&](Graph net) {
                    return Network{.graph = std::move(net), .source = from, .sink = to, .edge = std::move(origin)};
                });
            }
            const auto plenty = static_cast<std::int64_t>(n + g.edge_count() + 1);  // never in a smallest cut
            for (Vertex v = 0; v < n; ++v) {
                arcs.push_back({v, v + n, v == from || v == to ? plenty : 1});
                origin.emplace_back(std::nullopt);
            }
            for (EdgeId id = 0; id < g.edge_count(); ++id) {
                const Edge& e = g.edges()[id];
                const auto add = [&](Vertex u, Vertex v) {
                    if (u != v && u != to && v != from) {
                        arcs.push_back({u + n, v, u == from && v == to ? 1 : plenty});
                        origin.emplace_back(id);
                    }
                };
                add(e.from, e.to);
                if (!g.is_directed()) {
                    add(e.to, e.from);
                }
            }
            return Graph::make(2 * n, std::move(arcs), Directedness::directed).transform([&](Graph net) {
                return Network{.graph = std::move(net), .source = from + n, .sink = to, .edge = std::move(origin)};
            });
        });
}

auto cut_of(const Network& net, const MaxFlow& flow, std::size_t n) -> DisjointRoutes {
    DisjointRoutes out;
    for (const EdgeId arc : flow.cut) {
        if (net.edge[arc]) {
            out.edge_cut.push_back(*net.edge[arc]);
        } else {
            out.vertex_cut.push_back(net.graph.edges()[arc].from % n);
        }
    }
    std::ranges::sort(out.edge_cut);
    std::ranges::sort(out.vertex_cut);
    return out;
}

// Takes one unit after the other from the flow, each along a shortest way.
auto routes_of(const Network& net, const MaxFlow& flow, std::size_t n) -> std::vector<GraphPath> {
    struct Carried {
        Vertex head;
        std::size_t arc;
    };
    std::vector<std::vector<Carried>> onward(net.graph.vertex_count());
    std::vector<std::int64_t> units(net.graph.edge_count(), 0);
    for (EdgeId arc = 0; arc < net.graph.edge_count(); ++arc) {
        const Edge& e = net.graph.edges()[arc];
        units[arc] = std::abs(flow.flow[arc]);
        if (flow.flow[arc] != 0) {
            const bool along = flow.flow[arc] > 0;
            onward[along ? e.from : e.to].push_back({along ? e.to : e.from, arc});
        }
    }
    std::vector<GraphPath> routes;
    for (std::int64_t unit = 0; unit < flow.value; ++unit) {
        std::map<Vertex, std::pair<Vertex, std::size_t>> before;  // the node and the arc on the way there
        before.emplace(net.source, std::pair{net.source, std::size_t{0}});
        std::deque<Vertex> queue{net.source};
        while (!queue.empty() && !before.contains(net.sink)) {
            const Vertex v = queue.front();
            queue.pop_front();
            for (const auto& [head, arc] : onward[v]) {
                if (units[arc] > 0 && before.try_emplace(head, v, arc).second) {
                    queue.push_back(head);
                }
            }
        }
        GraphPath path;
        path.vertices.push_back(net.sink % n);
        for (Vertex v = net.sink; v != net.source;) {
            const auto [tail, arc] = before[v];
            --units[arc];
            if (net.edge[arc]) {
                path.edges.push_back(*net.edge[arc]);
                path.vertices.push_back(tail % n);
            }
            v = tail;
        }
        std::ranges::reverse(path.vertices);
        std::ranges::reverse(path.edges);
        routes.push_back(std::move(path));
    }
    return routes;
}

// ---- Depth-first search --------------------------------------------------------------------------------------------

struct Link {
    Vertex to;
    EdgeId edge;
};
struct SearchForest {
    std::vector<Vertex> preorder;
    std::vector<std::size_t> number;              // the place of each vertex in it
    std::vector<std::optional<Link>> parent;
    std::vector<std::vector<Link>> at;            // the edges at each vertex, a loop once
};
auto search_forest(const Graph& g) -> SearchForest {
    const std::size_t n = g.vertex_count();
    SearchForest f;
    f.number.assign(n, n);
    f.parent.resize(n);
    f.at.resize(n);
    for (EdgeId id = 0; id < g.edge_count(); ++id) {
        const Edge& e = g.edges()[id];
        f.at[e.from].push_back({e.to, id});
        if (e.from != e.to) {
            f.at[e.to].push_back({e.from, id});
        }
    }
    for (Vertex root = 0; root < n; ++root) {
        if (f.number[root] != n) {
            continue;
        }
        const auto visit = [&](Vertex v) {
            f.number[v] = f.preorder.size();
            f.preorder.push_back(v);
        };
        visit(root);
        std::vector<std::pair<Vertex, std::size_t>> stack{{root, 0}};
        while (!stack.empty()) {
            auto& [v, next] = stack.back();
            if (next == f.at[v].size()) {
                stack.pop_back();
                continue;
            }
            const Link link = f.at[v][next++];
            if (f.number[link.to] == n) {
                f.parent[link.to] = Link{.to = v, .edge = link.edge};
                visit(link.to);
                stack.emplace_back(link.to, 0);
            }
        }
    }
    return f;
}
// Every edge that is not in the forest closes a cycle with it: from the end that was met first over the edge and up the
// forest until a vertex that is used already (Schmidt).
auto chains_of(const SearchForest& f) -> std::vector<GraphPath> {
    std::vector<std::uint8_t> used(f.number.size(), 0);
    std::vector<GraphPath> chains;
    for (const Vertex v : f.preorder) {
        for (const Link& link : f.at[v]) {
            const bool in_forest = f.parent[link.to].transform([&](const Link& up) { return up.edge == link.edge; }).value_or(false);
            if (f.number[link.to] < f.number[v] || in_forest) {
                continue;
            }
            used[v] = 1;
            GraphPath chain{.vertices = {v, link.to}, .edges = {link.edge}};
            while (used[chain.vertices.back()] == 0) {
                const Vertex w = chain.vertices.back();
                used[w] = 1;
                const Link up = f.parent[w].value_or(Link{.to = v, .edge = link.edge});  // the root is used
                chain.vertices.push_back(up.to);
                chain.edges.push_back(up.edge);
            }
            chains.push_back(std::move(chain));
        }
    }
    return chains;
}

}  // namespace

auto disjoint_routes(const Graph& g, Vertex from, Vertex to, SharedParts shared) -> Result<DisjointRoutes> {
    return network_for(g, from, to, shared).and_then([&](const Network& net) {
        return max_flow(net.graph, net.source, net.sink).transform([&](const MaxFlow& flow) {
            DisjointRoutes out = cut_of(net, flow, g.vertex_count());
            out.routes = routes_of(net, flow, g.vertex_count());
            return out;
        });
    });
}

auto vertex_connectivity(const Graph& g) -> Result<VertexConnectivity> {
    const std::size_t n = g.vertex_count();
    return require(n > 0).and_then([&] { return require(n <= 512, MathError::not_implemented); }).and_then([&] {
        std::set<std::pair<Vertex, Vertex>> joined;
        for (const Edge& e : g.edges()) {
            joined.emplace(e.from, e.to);
            if (!g.is_directed()) {
                joined.emplace(e.to, e.from);
            }
        }
        VertexConnectivity best{.value = n - 1, .separator = std::nullopt};
        const auto look = [&](Vertex u, Vertex v) -> Result<void> {
            if (u == v || joined.contains({u, v})) {
                return {};
            }
            return network_for(g, u, v, SharedParts::nothing).and_then([&](const Network& net) {
                return max_flow(net.graph, net.source, net.sink).transform([&](const MaxFlow& flow) {
                    if (std::cmp_less(flow.value, best.value) || !best.separator) {
                        best = {.value = static_cast<std::size_t>(flow.value), .separator = cut_of(net, flow, n).vertex_cut};
                    }
                });
            });
        };
        // Of any best.value + 1 vertices one is not in a smallest separator, and that one is separated from some other
        // (Even).
        return try_while(Vertex{0}, [&](Vertex u) { return u < n && u <= best.value; }, [&](Vertex u) {
                   return try_for_each(std::views::iota(g.is_directed() ? Vertex{0} : u, n), [&](Vertex v) {
                              return look(u, v).and_then([&] { return g.is_directed() ? look(v, u) : Result<void>{}; });
                          })
                       .transform([&] { return u + 1; });
               })
            .transform([&](Vertex) { return best; });
    });
}

auto edge_connectivity(const Graph& g) -> Result<GlobalCut> {
    const std::size_t n = g.vertex_count();
    return require(n >= 2).and_then([&] { return require(n <= 2048, MathError::not_implemented); }).and_then([&] { return with_unit_weights(g); }).and_then([&](const Graph& plain) {
        if (!g.is_directed()) {
            return global_minimum_cut(plain);
        }
        // Some cut separates vertex 0 from another one, in one direction or the other.
        GlobalCut best{.weight = std::numeric_limits<std::int64_t>::max(), .side = {}, .edges = {}};
        const auto look = [&](Vertex u, Vertex v) {
            return max_flow(plain, u, v).transform([&](const MaxFlow& flow) {
                if (flow.value < best.weight) {
                    best = {.weight = flow.value, .side = flow.source_side, .edges = flow.cut};
                }
            });
        };
        return try_for_each(std::views::iota(Vertex{1}, n), [&](Vertex v) { return look(0, v).and_then([&] { return look(v, 0); }); }).transform([&] {
            std::ranges::sort(best.edges);
            return best;
        });
    });
}

auto edge_connected_components(const Graph& g, std::size_t k) -> Result<Components> {
    return require(!g.is_directed() && k > 0)
        .and_then([&] { return require(g.vertex_count() <= 2048, MathError::not_implemented); })
        .and_then([&] { return with_unit_weights(g); })
        .and_then([](const Graph& plain) { return gomory_hu_tree(plain); })
        .and_then([&](const Graph& tree) {
            std::vector<Edge> strong(std::from_range, tree.edges());
            std::erase_if(strong, [k](const Edge& e) { return std::cmp_less(e.weight, k); });
            return Graph::make(g.vertex_count(), std::move(strong));
        })
        .and_then([](const Graph& h) { return connected_components(h); });
}

auto block_forest(const Graph& g) -> Result<BlockForest> {
    return require(!g.is_directed()).transform([&] {
        const std::size_t n = g.vertex_count();
        const SearchForest f = search_forest(g);
        // The least number that is reached from below a vertex over one edge outside of the forest.
        std::vector<std::size_t> low = f.number;
        std::vector<std::vector<EdgeId>> collected(n);  // edges below each vertex, and up from it, without a block yet
        BlockForest out;
        for (const Vertex v : f.preorder | std::views::reverse) {
            for (const Link& link : f.at[v]) {
                const bool up = f.parent[v].transform([&](const Link& p) { return p.edge == link.edge; }).value_or(false);
                if (!up && f.number[link.to] < f.number[v]) {
                    low[v] = std::min(low[v], f.number[link.to]);
                    collected[v].push_back(link.edge);
                }
            }
            if (!f.parent[v]) {
                if (std::ranges::all_of(f.at[v], [v](const Link& link) { return link.to == v; })) {
                    out.blocks.push_back({.vertices = {v}, .edges = {}});
                }
                continue;
            }
            const Link up = *f.parent[v];
            collected[v].push_back(up.edge);
            if (low[v] >= f.number[up.to]) {  // up.to separates what is below v
                GraphBlock block;
                std::set<Vertex> ends;
                for (const EdgeId id : collected[v]) {
                    ends.insert({g.edges()[id].from, g.edges()[id].to});
                }
                block.vertices.assign_range(ends);
                block.edges = std::move(collected[v]);
                std::ranges::sort(block.edges);
                out.blocks.push_back(std::move(block));
            } else {
                low[up.to] = std::min(low[up.to], low[v]);
                collected[up.to].append_range(collected[v]);
            }
        }
        std::ranges::sort(out.blocks, {}, [](const GraphBlock& b) { return std::tie(b.vertices, b.edges); });
        std::vector<std::vector<std::size_t>> homes(n);
        for (std::size_t b = 0; b < out.blocks.size(); ++b) {
            for (const Vertex v : out.blocks[b].vertices) {
                homes[v].push_back(b);
            }
        }
        for (EdgeId id = 0; id < g.edge_count(); ++id) {
            if (const Edge& e = g.edges()[id]; e.from == e.to) {
                auto& edges = out.blocks[homes[e.from].front()].edges;
                edges.insert(std::ranges::lower_bound(edges, id), id);
            }
        }
        for (Vertex v = 0; v < n; ++v) {
            if (homes[v].size() > 1) {
                for (const std::size_t b : homes[v]) {
                    out.links.emplace_back(b, out.cut_vertices.size());
                }
                out.cut_vertices.push_back(v);
            }
        }
        return out;
    });
}

auto ear_decomposition(const Graph& g) -> Result<std::optional<EarDecomposition>> {
    return require(!g.is_directed()).and_then([&] { return connected_components(g); }).transform([&](const Components& c) -> std::optional<EarDecomposition> {
        EarDecomposition out{.ears = chains_of(search_forest(g)), .open = true};
        const std::size_t used = std::ranges::fold_left(out.ears, std::size_t{0}, [](std::size_t sum, const GraphPath& ear) { return sum + ear.edges.size(); });
        for (const GraphPath& ear : out.ears | std::views::drop(1)) {
            out.open = out.open && ear.vertices.front() != ear.vertices.back();
        }
        return c.count == 1 && used == g.edge_count() ? std::optional{std::move(out)} : std::nullopt;
    });
}

auto strong_orientation(const Graph& g) -> Result<std::optional<Graph>> {
    return ear_decomposition(g).and_then([&](const std::optional<EarDecomposition>& ears) -> Result<std::optional<Graph>> {
        if (!ears) {
            return std::optional<Graph>{};
        }
        // Every ear in the direction of its walk.
        std::vector<Edge> edges(std::from_range, g.edges());
        for (const GraphPath& ear : ears->ears) {
            for (const auto& [id, from, to] : std::views::zip(ear.edges, ear.vertices, ear.vertices | std::views::drop(1))) {
                edges[id].from = from;
                edges[id].to = to;
            }
        }
        return Graph::make(g.vertex_count(), std::move(edges), Directedness::directed).transform([](Graph h) { return std::optional{std::move(h)}; });
    });
}

}  // namespace nimblecas::graph_connectivity
