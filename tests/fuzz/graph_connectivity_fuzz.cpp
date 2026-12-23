// Fuzz tests for nimblecas.graph_connectivity (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Routes are walked and cuts taken away, which proves both to be best; connectivities are compared with all sets of
// vertices or all sides of a cut; blocks with the edges that are on a common cycle.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_graphs;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_connectivity;
import nimblecas.graph_operations;

using namespace nimblecas;
using namespace nimblecas::graph_connectivity;
using fuzz::checked;
using fuzz::GraphShape;
using fuzz::verdict;

namespace {

auto index(std::int64_t v) -> std::size_t { return static_cast<std::size_t>(v); }

// Which vertices are reached from u without some vertices and edges.
auto reached(const Graph& g, Vertex u, std::size_t without, const std::vector<EdgeId>& cut = {}) -> std::size_t {
    std::size_t seen = std::size_t{1} << u;
    for (bool more = true; more;) {
        more = false;
        for (EdgeId id = 0; id < g.edge_count(); ++id) {
            const Edge& e = g.edges()[id];
            if (std::ranges::contains(cut, id)) {
                continue;
            }
            const auto step = [&](Vertex a, Vertex b) {
                const std::size_t bit = std::size_t{1} << b;
                if ((seen >> a & 1U) != 0 && (without & bit) == 0 && (seen & bit) == 0) {
                    seen |= bit;
                    more = true;
                }
            };
            step(e.from, e.to);
            if (!g.is_directed()) {
                step(e.to, e.from);
            }
        }
    }
    return seen;
}
auto has(std::size_t set, Vertex v) -> bool { return (set >> v & 1U) != 0; }
auto mask_of(const std::vector<Vertex>& v) -> std::size_t {
    return std::ranges::fold_left(v, std::size_t{0}, [](std::size_t m, Vertex x) { return m | std::size_t{1} << x; });
}
auto is_walk(const Graph& g, const GraphPath& p) -> bool {
    if (p.vertices.size() != p.edges.size() + 1) {
        return false;
    }
    return std::ranges::all_of(std::views::zip(p.edges, p.vertices, p.vertices | std::views::drop(1)), [&](const auto& step) {
        const auto [id, u, v] = step;
        const Edge& e = g.edges()[id];
        return (e.from == u && e.to == v) || (!g.is_directed() && e.from == v && e.to == u);
    });
}

auto menger(const Graph& g, std::int64_t a, std::int64_t b, bool strict) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const Vertex from = index(a) % n;
    const Vertex to = index(b) % n;
    const auto found = disjoint_routes(g, from, to, strict ? SharedParts::nothing : SharedParts::vertices);
    if (from == to) {
        return verdict(found == std::unexpected(MathError::domain_error), "from a vertex to itself");
    }
    return checked([&](const DisjointRoutes& r) -> fuzz::Verdict {
        std::multiset<EdgeId> edges;
        std::multiset<Vertex> inner;
        for (const GraphPath& p : r.routes) {
            const std::set<Vertex> once(std::from_range, p.vertices);
            if (!is_walk(g, p) || p.vertices.front() != from || p.vertices.back() != to || once.size() != p.vertices.size()) {
                return "not a route";
            }
            edges.insert_range(p.edges);
            inner.insert_range(p.vertices | std::views::drop(1) | std::views::take(p.vertices.size() - 2));
        }
        if (std::set<EdgeId>(edges.begin(), edges.end()).size() != edges.size() || (strict && std::set<Vertex>(inner.begin(), inner.end()).size() != inner.size())) {
            return "routes have something in common";
        }
        const bool direct = std::ranges::all_of(r.edge_cut, [&](EdgeId id) { return !strict || std::minmax(g.edges()[id].from, g.edges()[id].to) == std::minmax(from, to); });
        const std::size_t gone = mask_of(r.vertex_cut);
        if (r.vertex_cut.size() + r.edge_cut.size() != r.routes.size() || !direct || has(gone, from) || has(gone, to) || (!strict && gone != 0)) {
            return "a cut of another size or kind";
        }
        return verdict(!has(reached(g, from, gone, r.edge_cut), to), "the cut does not separate");
    }, found);
}

auto least_cuts(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const std::size_t all = (std::size_t{1} << n) - 1;
    const auto separates = [&](std::size_t gone) {
        return std::ranges::any_of(std::views::iota(Vertex{0}, n), [&](Vertex u) { return !has(gone, u) && (reached(g, u, gone) | gone) != all; });
    };
    std::optional<std::size_t> fewest;
    for (std::size_t gone = 0; gone < all; ++gone) {
        const auto count = static_cast<std::size_t>(std::popcount(gone));
        if ((!fewest || count < *fewest) && separates(gone)) {
            fewest = count;
        }
    }
    std::size_t least = g.edge_count() + 1;
    for (std::size_t side = 1; side < all; ++side) {
        const auto count = static_cast<std::size_t>(std::ranges::count_if(g.edges(), [&](const Edge& e) { return g.is_directed() ? has(side, e.from) && !has(side, e.to) : has(side, e.from) != has(side, e.to); }));
        least = std::min(least, count);
    }
    return checked([&](const VertexConnectivity& v, const GlobalCut& e) -> fuzz::Verdict {
        if (v.value != fewest.value_or(n - 1) || v.separator.has_value() != fewest.has_value() || (v.separator && (v.separator->size() != v.value || !separates(mask_of(*v.separator))))) {
            return "vertices";
        }
        std::size_t side = 0;
        for (Vertex x = 0; x < n; ++x) {
            side |= e.side[x] != 0 ? std::size_t{1} << x : 0;
        }
        const bool parted = std::ranges::any_of(std::views::iota(Vertex{0}, n), [&](Vertex u) { return has(side, u) && (reached(g, u, 0, e.edges) & ~side) != 0; });
        return verdict(std::cmp_equal(e.weight, least) && e.edges.size() == least && side != 0 && side != all && !parted, "edges");
    }, vertex_connectivity(g), edge_connectivity(g));
}

auto strongly_joined(const Graph& g, std::int64_t k) -> fuzz::Verdict {
    return checked([&](const Components& c) -> fuzz::Verdict {
        for (Vertex u = 0; u < g.vertex_count(); ++u) {
            for (Vertex v = 0; v < u; ++v) {
                const auto count = disjoint_routes(g, u, v).transform([](const DisjointRoutes& r) { return r.routes.size(); }).value_or(0);
                if ((c.label[u] == c.label[v]) != (count >= index(k))) {
                    return "together with too few routes, or apart with enough";
                }
            }
        }
        return fuzz::pass();
    }, edge_connected_components(g, index(k)));
}

auto in_blocks(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    // Two edges that are no loops are in one block if and only if they are on a common cycle: if two routes without a common
    // vertex join a new vertex on the one with a new vertex on the other.
    const auto on_a_cycle = [&](EdgeId a, EdgeId b) {
        std::vector<Edge> edges(std::from_range, g.edges());
        for (const auto& [id, middle] : {std::pair{a, n}, std::pair{b, n + 1}}) {
            const Edge old = edges[id];
            edges[id] = {old.from, middle};
            edges.push_back({middle, old.to});
        }
        return Graph::make(n + 2, std::move(edges)).and_then([&](const Graph& h) { return disjoint_routes(h, n, n + 1, SharedParts::nothing); }).transform([](const DisjointRoutes& r) { return r.routes.size() == 2; }).value_or(false);
    };
    return checked([&](const BlockForest& f, const CutStructure& cuts, const Components& parts) -> fuzz::Verdict {
        std::vector<std::optional<std::size_t>> home(g.edge_count());
        for (std::size_t b = 0; b < f.blocks.size(); ++b) {
            std::set<Vertex> ends;
            for (const EdgeId id : f.blocks[b].edges) {
                if (home[id]) {
                    return "an edge in two blocks";
                }
                home[id] = b;
                ends.insert({g.edges()[id].from, g.edges()[id].to});
            }
            if (!f.blocks[b].edges.empty() && !std::ranges::equal(ends, f.blocks[b].vertices)) {
                return "the vertices of a block";
            }
        }
        for (EdgeId a = 0; a < g.edge_count(); ++a) {
            if (!home[a]) {
                return "an edge without a block";
            }
            for (EdgeId b = 0; b < a; ++b) {
                const bool loops = g.edges()[a].from == g.edges()[a].to || g.edges()[b].from == g.edges()[b].to;
                if (!loops && (home[a] == home[b]) != on_a_cycle(a, b)) {
                    return "a common cycle";
                }
            }
        }
        std::set<Vertex> everywhere;
        for (const GraphBlock& b : f.blocks) {
            everywhere.insert_range(b.vertices);
        }
        return verdict(everywhere.size() == n && f.cut_vertices == cuts.articulation_points && f.links.size() + parts.count == f.blocks.size() + f.cut_vertices.size(), "cut vertices, or no forest");
    }, block_forest(g), cut_structure(g), connected_components(g));
}

auto eared(const Graph& g) -> fuzz::Verdict {
    return checked([&](const std::optional<EarDecomposition>& found, const std::optional<Graph>& turned, const CutStructure& cuts, const Components& parts, const BlockForest& blocks) -> fuzz::Verdict {
        const bool expected = parts.count == 1 && cuts.bridges.empty();
        if (found.has_value() != expected || turned.has_value() != expected) {
            return "there are ears exactly without bridges";
        }
        if (!found) {
            return fuzz::pass();
        }
        std::set<Vertex> before;
        std::set<EdgeId> edges;
        bool open = true;
        for (const GraphPath& ear : found->ears) {
            const std::set<Vertex> once(std::from_range, ear.vertices | std::views::drop(1));
            const bool closed = ear.vertices.front() == ear.vertices.back();
            const auto inner = ear.vertices | std::views::drop(1) | std::views::take(ear.vertices.size() - 2);
            const bool attached = before.empty() ? closed : before.contains(ear.vertices.front()) && before.contains(ear.vertices.back());
            if (!is_walk(g, ear) || once.size() + 1 != ear.vertices.size() || !attached || std::ranges::any_of(inner, [&](Vertex v) { return before.contains(v); })) {
                return "not an ear";
            }
            open = open && (before.empty() || !closed);
            before.insert_range(ear.vertices);
            edges.insert_range(ear.edges);
        }
        if (edges.size() != g.edge_count() || found->open != open || (open && !blocks.cut_vertices.empty())) {
            return "all edges, or open ears";
        }
        return checked([&](const Components& c) {
            const bool same = std::ranges::equal(turned->edges(), g.edges(), [](const Edge& a, const Edge& b) { return a.weight == b.weight && std::minmax(a.from, a.to) == std::minmax(b.from, b.to); });
            return verdict(c.count == 1 && same, "not strongly connected, or another graph");
        }, strongly_connected_components(*turned));
    }, ear_decomposition(g), strong_orientation(g), cut_structure(g), connected_components(g), block_forest(g));
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto any = fuzz::graphs({.most_vertices = 7, .most_edges = 14, .shape = GraphShape::either, .weights = integers(-9, 9), .fewest_vertices = 0});
    const auto undirected = fuzz::graphs({.most_vertices = 7, .most_edges = 13});
    const auto vertex = fuzz::mapped(integers(0, 8), index);
    const auto flags = fuzz::one_of(std::vector<bool>{false, true});
    return fuzz::Suite("nimblecas.graph_connectivity", 200)
        .function("disjoint_routes", [](const Graph& g, std::size_t a, std::size_t b, bool strict) { return disjoint_routes(g, a, b, strict ? SharedParts::nothing : SharedParts::vertices); }, any, vertex, vertex, flags)
        .function("vertex_connectivity", vertex_connectivity, any)
        .function("edge_connectivity", edge_connectivity, any)
        .function("edge_connected_components", edge_connected_components, any, vertex)
        .function("block_forest", block_forest, any)
        .function("ear_decomposition", ear_decomposition, any)
        .function("strong_orientation", strong_orientation, any)
        .law("menger", menger, fuzz::graphs({.most_vertices = 9, .most_edges = 24, .shape = GraphShape::either}), integers(0, 8), integers(0, 8), flags)
        .law("least_cuts", least_cuts, fuzz::graphs({.most_vertices = 6, .most_edges = 20, .shape = GraphShape::either, .fewest_vertices = 2}))
        .law("strongly_joined", strongly_joined, undirected, integers(1, 4))
        .law("in_blocks", in_blocks, undirected)
        .law("eared", eared, undirected)
        .law("eared_dense", eared, fuzz::graphs({.most_vertices = 6, .most_edges = 18, .fewest_vertices = 3}))
        .run();
}
