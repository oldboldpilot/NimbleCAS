// NimbleCAS graph algorithms: cuts, reachability and trees.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_algorithms;

import std;
import nimblecas.core;
import nimblecas.graph;

namespace nimblecas {
namespace {

using namespace graph_algorithms_detail;

auto forest(const Graph& g, std::vector<EdgeId> edges) -> SpanningForest {
    std::ranges::sort(edges);
    SpanningForest f{.edges = std::move(edges), .weight = 0};
    for (const EdgeId e : f.edges) {
        f.weight += g.edges()[e].weight;
    }
    return f;
}

// One bit for each vertex.
using Row = std::vector<std::uint64_t>;
auto mark(Row& row, Vertex v) -> void {
    const std::size_t word = v / 64;
    row[word] |= std::uint64_t{1} << (v % 64);
}
auto marked(const Row& row, Vertex v) -> bool {
    const std::size_t word = v / 64;
    return (row[word] >> (v % 64) & 1U) != 0;
}
auto join(Row& into, const Row& from) -> void {
    for (auto&& [a, b] : std::views::zip(into, from)) {
        a |= b;
    }
}

// Which vertices each one reaches, itself included.
auto closure_rows(const Graph& g) -> Result<std::vector<Row>> {
    const std::size_t n = g.vertex_count();
    const auto parts = g.is_directed() ? strongly_connected_components(g) : connected_components(g);
    return parts.transform([&](const Components& c) {
        // Components are numbered in topological order, so the later ones are finished first.
        std::vector<Row> reach(c.count, Row(n / 64 + 1, 0));
        std::vector<std::vector<Vertex>> members(c.count);
        for (Vertex v = 0; v < n; ++v) {
            members[c.label[v]].push_back(v);
        }
        const auto onward = neighbours(g);
        for (std::size_t k = c.count; k-- > 0;) {
            for (const Vertex v : members[k]) {
                mark(reach[k], v);
                for (const Vertex w : onward[v]) {
                    if (c.label[w] != k) {
                        join(reach[k], reach[c.label[w]]);
                    }
                }
            }
        }
        std::vector<Row> rows;
        for (Vertex v = 0; v < n; ++v) {
            rows.push_back(reach[c.label[v]]);
        }
        return rows;
    });
}

// An arc of a graph whose cycles have been contracted: `entry` is what it costs now, `edge` the
// original edge.
struct Entering {
    std::size_t from;
    std::size_t to;
    std::int64_t weight;
    std::size_t origin;  // index of the arc one level up; the edge id at the top
};

// The lightest arcs, by index, that give every vertex but the root one way in from it. Each
// vertex takes its lightest entering arc; a cycle of those is contracted, and an arc into it is
// charged only what it costs more than the arc of the cycle it replaces.
auto lightest_entering(std::size_t n, std::size_t root, const std::vector<Entering>& top)
    -> std::vector<std::size_t> {
    struct Level {
        std::vector<Entering> arcs;
        std::vector<std::optional<std::size_t>> best;  // the arc into each vertex
    };
    std::vector<Level> levels;
    std::vector<Entering> arcs = top;
    while (true) {
        Level level{.arcs = std::move(arcs), .best = std::vector<std::optional<std::size_t>>(n)};
        for (std::size_t i = 0; i < level.arcs.size(); ++i) {
            const Entering& a = level.arcs[i];
            auto& best = level.best[a.to];
            if (a.from != a.to && a.to != root && (!best || a.weight < level.arcs[*best].weight)) {
                best = i;
            }
        }
        // Follow the chosen arcs backwards to find their cycles.
        constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();
        std::vector<std::size_t> label(n, kNone);
        std::vector<std::size_t> visitor(n, kNone);
        std::size_t count = 0;
        for (std::size_t v = 0; v < n; ++v) {
            std::size_t at = v;
            while (at != root && visitor[at] == kNone) {
                visitor[at] = v;
                at = level.arcs[*level.best[at]].from;
            }
            if (at != root && visitor[at] == v && label[at] == kNone) {
                for (; label[at] == kNone; at = level.arcs[*level.best[at]].from) {
                    label[at] = count;
                }
                ++count;
            }
        }
        const bool acyclic = count == 0;
        std::vector<Entering> next;
        std::size_t next_root = root;
        if (!acyclic) {
            const std::size_t cycles = count;
            for (std::size_t& l : label) {
                l = l == kNone ? count++ : l;
            }
            for (std::size_t i = 0; i < level.arcs.size(); ++i) {
                const Entering& a = level.arcs[i];
                if (label[a.from] != label[a.to] && a.to != root) {
                    const std::int64_t saved =
                        label[a.to] < cycles ? level.arcs[*level.best[a.to]].weight : 0;
                    next.push_back({label[a.from], label[a.to], a.weight - saved, i});
                }
            }
            next_root = label[root];
        }
        levels.push_back(std::move(level));
        if (acyclic) {
            break;
        }
        arcs = std::move(next);
        n = count;
        root = next_root;
    }
    // Unfold: an arc chosen for a contracted cycle replaces the arc into its own head.
    std::vector<std::size_t> chosen;
    for (const auto& best : levels.back().best) {
        if (best) {
            chosen.push_back(*best);
        }
    }
    for (std::size_t depth = levels.size() - 1; depth > 0; --depth) {
        const Level& level = levels[depth];
        const Level& above = levels.at(depth - 1);
        auto best = above.best;
        for (const std::size_t i : chosen) {
            const std::size_t up = level.arcs[i].origin;
            best[above.arcs[up].to] = up;
        }
        chosen.clear();
        for (const auto& b : best) {
            if (b) {
                chosen.push_back(*b);
            }
        }
    }
    return chosen;
}

auto distinct(std::span<const Vertex> terminals) -> std::vector<Vertex> {
    std::vector<Vertex> t(terminals.begin(), terminals.end());
    std::ranges::sort(t);
    t.erase(std::ranges::unique(t).begin(), t.end());
    return t;
}
auto require_terminals(const Graph& g, std::span<const Vertex> terminals) -> Result<void> {
    return require(!terminals.empty() &&
                   std::ranges::all_of(terminals, [&](Vertex v) { return v < g.vertex_count(); }))
        .and_then([&] { return require_undirected(g); })
        .and_then([&] { return require_not_negative(g); });
}

// A lightest spanning forest of the given edges, without the branches that end in a vertex that
// is not a terminal.
auto trimmed(const Graph& g, const std::set<EdgeId>& used, std::span<const Vertex> terminals)
    -> Result<SpanningForest> {
    std::vector<Edge> kept;
    std::vector<EdgeId> origin;
    for (const EdgeId e : used) {
        kept.push_back(g.edges()[e]);
        origin.push_back(e);
    }
    return Graph::make(g.vertex_count(), std::move(kept))
        .and_then(minimum_spanning_forest)
        .transform([&](const SpanningForest& f) {
            std::set<EdgeId> tree;
            for (const EdgeId e : f.edges) {
                tree.insert(origin[e]);
            }
            std::vector<std::size_t> degree(g.vertex_count(), 0);
            for (const EdgeId e : tree) {
                ++degree[g.edges()[e].from];
                ++degree[g.edges()[e].to];
            }
            const auto idle = [&](Vertex v) {
                return degree[v] == 1 && !std::ranges::binary_search(terminals, v);
            };
            while (true) {
                const auto leaf = std::ranges::find_if(tree, [&](EdgeId e) {
                    return idle(g.edges()[e].from) || idle(g.edges()[e].to);
                });
                if (leaf == tree.end()) {
                    return forest(g, std::vector<EdgeId>(tree.begin(), tree.end()));
                }
                --degree[g.edges()[*leaf].from];
                --degree[g.edges()[*leaf].to];
                tree.erase(leaf);
            }
        });
}

}  // namespace

auto global_minimum_cut(const Graph& g) -> Result<GlobalCut> {
    const std::size_t n = g.vertex_count();
    return require(n >= 2)
        .and_then([&] { return require_undirected(g); })
        .and_then([&] { return require_not_negative(g); })
        .and_then([&] { return require(n <= 2048, MathError::not_implemented); })
        .transform([&] {
            std::vector<std::vector<std::int64_t>> joined(n, std::vector<std::int64_t>(n, 0));
            for (const Edge& e : g.edges()) {
                if (e.from != e.to) {
                    joined[e.from][e.to] += e.weight;
                    joined[e.to][e.from] += e.weight;
                }
            }
            std::vector<std::vector<Vertex>> merged(n);
            std::vector<Vertex> left(n);
            std::iota(left.begin(), left.end(), Vertex{0});
            for (const Vertex v : left) {
                merged[v] = {v};
            }
            std::optional<std::int64_t> least;
            std::vector<Vertex> side;
            while (left.size() > 1) {
                // Always add the vertex most tightly joined to those added. The last one added is
                // cut from the one before it most cheaply on its own.
                std::vector<std::int64_t> pull(n, 0);
                std::vector<Vertex> waiting = left;
                Vertex previous = waiting.front();
                Vertex last = waiting.front();
                while (!waiting.empty()) {
                    const auto tightest = std::ranges::max_element(
                        waiting, {}, [&](Vertex v) { return pull[v]; });
                    previous = last;
                    last = *tightest;
                    waiting.erase(tightest);
                    for (const Vertex v : waiting) {
                        pull[v] += joined[last][v];
                    }
                }
                if (!least || pull[last] < *least) {
                    least = pull[last];
                    side = merged[last];
                }
                merged[previous].append_range(merged[last]);
                for (const Vertex v : left) {
                    joined[previous][v] += joined[last][v];
                    joined[v][previous] = joined[previous][v];
                }
                std::erase(left, last);
            }
            GlobalCut cut{.weight = *least, .side = std::vector<std::uint8_t>(n, 0), .edges = {}};
            for (const Vertex v : side) {
                cut.side[v] = 1;
            }
            for (EdgeId id = 0; id < g.edge_count(); ++id) {
                const Edge& e = g.edges()[id];
                if (cut.side[e.from] != cut.side[e.to]) {
                    cut.edges.push_back(id);
                }
            }
            return cut;
        });
}

auto gomory_hu_tree(const Graph& g) -> Result<Graph> {
    const std::size_t n = g.vertex_count();
    return require_undirected(g)
        .and_then([&] { return require_not_negative(g); })
        .and_then([&]() -> Result<Graph> {
            std::vector<Vertex> parent(n, 0);
            std::vector<std::int64_t> flow(n, 0);
            for (Vertex v = 1; v < n; ++v) {
                const Vertex up = parent[v];
                const auto step = max_flow(g, v, up).transform([&](const MaxFlow& f) {
                    flow[v] = f.value;
                    for (Vertex w = 0; w < n; ++w) {
                        if (w != v && f.source_side[w] != 0 && parent[w] == up) {
                            parent[w] = v;
                        }
                    }
                    // The parent's own parent may lie on this side: then v goes between them.
                    if (f.source_side[parent[up]] != 0) {
                        parent[v] = parent[up];
                        parent[up] = v;
                        flow[v] = flow[up];
                        flow[up] = f.value;
                    }
                });
                if (!step) {
                    return std::unexpected(step.error());
                }
            }
            std::vector<Edge> edges;
            for (Vertex v = 1; v < n; ++v) {
                edges.push_back({v, parent[v], flow[v]});
            }
            return Graph::make(n, std::move(edges));
        });
}

auto immediate_dominators(const Graph& g, Vertex root)
    -> Result<std::vector<std::optional<Vertex>>> {
    const std::size_t n = g.vertex_count();
    return require_directed(g).and_then([&] { return require(root < n); }).transform([&] {
        const Links onward = links(g);
        const auto before = neighbours(g, Way::backward);
        // Depth-first, without recursion.
        std::vector<Vertex> finished;
        std::vector<std::size_t> rank(n, n);  // of finishing; n: not reached
        std::vector<std::uint8_t> seen(n, 0);
        std::vector<std::pair<Vertex, std::size_t>> stack{{root, 0}};
        seen[root] = 1;
        while (!stack.empty()) {
            auto& [v, next] = stack.back();
            if (next == onward[v].size()) {
                rank[v] = finished.size();
                finished.push_back(v);
                stack.pop_back();
                continue;
            }
            const Vertex w = onward[v][next].to;
            ++next;
            if (seen[w] == 0) {
                seen[w] = 1;
                stack.emplace_back(w, 0);
            }
        }
        // Cooper, Harvey and Kennedy: intersect the dominators of the predecessors until nothing
        // changes. A dominator always finishes later than what it dominates.
        std::vector<std::optional<Vertex>> above(n);
        above[root] = root;
        bool changed = true;
        while (changed) {
            changed = false;
            for (const Vertex v : finished | std::views::reverse | std::views::drop(1)) {
                std::optional<Vertex> meet;
                for (const Vertex u : before[v]) {
                    if (!above[u]) {
                        continue;  // out of reach, or not visited yet
                    }
                    if (!meet) {
                        meet = u;
                        continue;
                    }
                    Vertex a = u;
                    Vertex b = *meet;
                    while (a != b) {
                        if (rank[a] < rank[b]) {
                            a = *above[a];
                        } else {
                            b = *above[b];
                        }
                    }
                    meet = a;
                }
                if (meet != above[v]) {
                    above[v] = meet;
                    changed = true;
                }
            }
        }
        return above;
    });
}

auto transitive_closure(const Graph& g) -> Result<std::vector<std::vector<std::uint8_t>>> {
    return require(g.vertex_count() <= 8192, MathError::not_implemented)
        .and_then([&] { return closure_rows(g); })
        .transform([&](const std::vector<Row>& rows) {
            std::vector<std::vector<std::uint8_t>> out;
            for (const Row& row : rows) {
                out.emplace_back();
                for (Vertex v = 0; v < g.vertex_count(); ++v) {
                    out.back().push_back(marked(row, v) ? 1 : 0);
                }
            }
            return out;
        });
}

auto transitive_reduction(const Graph& g) -> Result<std::vector<EdgeId>> {
    return require_directed(g)
        .and_then([&] { return topological_order(g); })
        .and_then([&](const TopologicalOrder& t) { return require(t.cycle.empty()); })
        .and_then([&] { return require(g.vertex_count() <= 8192, MathError::not_implemented); })
        .and_then([&] { return closure_rows(g); })
        .transform([&](const std::vector<Row>& reach) {
            const auto onward = neighbours(g);
            std::set<std::pair<Vertex, Vertex>> taken;
            std::vector<EdgeId> kept;
            for (EdgeId id = 0; id < g.edge_count(); ++id) {
                const Edge& e = g.edges()[id];
                const bool around = std::ranges::any_of(onward[e.from], [&](Vertex w) {
                    return w != e.to && marked(reach[w], e.to);
                });
                if (!around && taken.emplace(e.from, e.to).second) {
                    kept.push_back(id);
                }
            }
            return kept;
        });
}

auto minimum_arborescence(const Graph& g, Vertex root) -> Result<std::optional<SpanningForest>> {
    return require_directed(g)
        .and_then([&] { return require(root < g.vertex_count()); })
        .and_then([&] { return require_total(g); })
        .transform([&]() -> std::optional<SpanningForest> {
            if (!std::ranges::all_of(hops_from(links(g), root), [](const auto& h) { return h.has_value(); })) {
                return std::nullopt;
            }
            std::vector<Entering> arcs;
            for (EdgeId id = 0; id < g.edge_count(); ++id) {
                const Edge& e = g.edges()[id];
                arcs.push_back({e.from, e.to, e.weight, id});
            }
            return forest(g, lightest_entering(g.vertex_count(), root, arcs));
        });
}

auto steiner_tree(const Graph& g, std::span<const Vertex> terminals)
    -> Result<std::optional<SpanningForest>> {
    const std::size_t n = g.vertex_count();
    const auto ends = distinct(terminals);
    return require_terminals(g, terminals)
        .and_then([&] { return require(ends.size() <= 12 && n <= 4096, MathError::not_implemented); })
        .and_then([&]() -> Result<std::optional<SpanningForest>> {
            // least[s][v]: the lightest tree that joins v and the terminals in s. It splits at v
            // into two smaller ones, or v hangs on an edge of a tree with the same terminals.
            struct Origin {
                std::size_t part{};  // the terminals of one half, or 0
                std::optional<Link> along;
            };
            using Entry = std::pair<std::int64_t, Vertex>;
            const Links onward = links(g);
            const std::size_t full = (std::size_t{1} << ends.size()) - 1;
            std::vector<std::vector<std::optional<std::int64_t>>> least(
                full + 1, std::vector<std::optional<std::int64_t>>(n));
            std::vector<std::vector<Origin>> origin(full + 1, std::vector<Origin>(n));
            for (std::size_t s = 1; s <= full; ++s) {
                auto& tree = least[s];
                auto& how = origin[s];
                if (std::has_single_bit(s)) {
                    tree[ends[static_cast<std::size_t>(std::countr_zero(s))]] = 0;
                }
                for (std::size_t part = (s - 1) & s; part > 0; part = (part - 1) & s) {
                    const auto& one = least[part];
                    const auto& two = least[s ^ part];
                    for (Vertex v = 0; v < n; ++v) {
                        if (one[v] && two[v] && (!tree[v] || *one[v] + *two[v] < *tree[v])) {
                            tree[v] = *one[v] + *two[v];
                            how[v] = {.part = part, .along = std::nullopt};
                        }
                    }
                }
                std::priority_queue<Entry, std::vector<Entry>, std::greater<>> open;
                for (Vertex v = 0; v < n; ++v) {
                    if (tree[v]) {
                        open.emplace(*tree[v], v);
                    }
                }
                while (!open.empty()) {
                    const auto [d, v] = open.top();
                    open.pop();
                    if (d > *tree[v]) {
                        continue;
                    }
                    for (const Link& link : onward[v]) {
                        const std::int64_t next = d + g.edges()[link.edge].weight;
                        if (!tree[link.to] || next < *tree[link.to]) {
                            tree[link.to] = next;
                            how[link.to] = {.part = 0, .along = Link{.to = v, .edge = link.edge}};
                            open.emplace(next, link.to);
                        }
                    }
                }
            }
            if (!least[full][ends.front()]) {
                return std::nullopt;
            }
            std::set<EdgeId> used;
            std::vector<std::pair<std::size_t, Vertex>> open{{full, ends.front()}};
            while (!open.empty()) {
                const auto [s, v] = open.back();
                open.pop_back();
                const Origin& how = origin[s][v];
                if (how.along) {
                    used.insert(how.along->edge);
                    open.emplace_back(s, how.along->to);
                } else if (how.part != 0) {
                    open.emplace_back(how.part, v);
                    open.emplace_back(s ^ how.part, v);
                }
            }
            // Edges of weight 0 may close a cycle.
            return trimmed(g, used, ends).transform([](SpanningForest f) { return std::optional{std::move(f)}; });
        });
}

auto approximate_steiner_tree(const Graph& g, std::span<const Vertex> terminals)
    -> Result<std::optional<SpanningForest>> {
    return require_terminals(g, terminals).and_then([&]() -> Result<std::optional<SpanningForest>> {
        const auto ends = distinct(terminals);
        const Links onward = links(g);
        const auto weight = weights_of(g);
        // Prim's algorithm on the distances between the terminals.
        struct Nearest {
            std::int64_t distance;
            std::vector<EdgeId> way;
        };
        std::set<EdgeId> used;
        std::map<Vertex, std::optional<Nearest>> waiting;
        for (const Vertex t : ends | std::views::drop(1)) {
            waiting.emplace(t, std::nullopt);
        }
        Vertex at = ends.front();
        while (!waiting.empty()) {
            const Reached reached = spread(onward, weight, at);
            for (auto& [t, nearest] : waiting) {
                if (reached.distance[t] && (!nearest || *reached.distance[t] < nearest->distance)) {
                    nearest = Nearest{.distance = *reached.distance[t], .way = {}};
                    for (auto step = reached.before[t]; step; step = reached.before[step->to]) {
                        nearest->way.push_back(step->edge);
                    }
                }
            }
            const auto next = std::ranges::min_element(waiting, {}, [](const auto& entry) {
                return entry.second ? entry.second->distance : std::numeric_limits<std::int64_t>::max();
            });
            if (!next->second) {
                return std::nullopt;
            }
            used.insert_range(next->second->way);
            at = next->first;
            waiting.erase(next);
        }
        return trimmed(g, used, ends).transform([](SpanningForest f) { return std::optional{std::move(f)}; });
    });
}

}  // namespace nimblecas
