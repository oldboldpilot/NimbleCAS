// Fuzz tests for nimblecas.hypergraphs (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Everything is compared with the lists of all subsets of a few vertices or edges, and with the definitions: the kinds of
// cycles with Fagin's cycles, the symmetries with all permutations.

import std;
import nimblecas.bigint;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_graphs;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.hypergraphs;

using namespace nimblecas;
using namespace nimblecas::hypergraphs;
using fuzz::checked;
using fuzz::verdict;

namespace {

using Lists = std::vector<VertexList>;
using VertexSetList = std::vector<std::set<Vertex>>;

auto index(std::int64_t v) -> std::size_t { return static_cast<std::size_t>(v); }
auto built(const Result<Hypergraph>& h) -> Hypergraph { return h.value_or(Hypergraph{}); }

auto hypergraphs_of(std::size_t most_vertices, std::size_t most_edges, std::size_t least_size = 0) -> fuzz::Domain<Hypergraph> {
    return {.draw =
                [=](fuzz::Source& s) {
                    const std::size_t n = least_size + s.below(most_vertices - least_size + 1);
                    const std::size_t m = s.below(most_edges + 1);
                    const double density = 0.2 + 0.2 * static_cast<double>(s.below(3));
                    Lists edges;
                    for (std::size_t e = 0; e < m; ++e) {
                        VertexList list;
                        for (Vertex v = 0; v < n; ++v) {
                            if (s.chance(density)) {
                                list.push_back(v);
                            }
                        }
                        for (Vertex v = 0; list.size() < least_size; ++v) {
                            if (!std::ranges::contains(list, v)) {
                                list.push_back(v);
                            }
                        }
                        edges.push_back(std::move(list));
                    }
                    return built(Hypergraph::make(n, std::move(edges)));
                },
            .simpler =
                [least_size](const Hypergraph& h) {
                    std::vector<Hypergraph> out;
                    const Lists edges(std::from_range, h.edges());
                    for (std::size_t e = 0; e < edges.size(); ++e) {
                        Lists fewer = edges;
                        fewer.erase(std::next(fewer.begin(), static_cast<std::ptrdiff_t>(e)));
                        out.push_back(built(Hypergraph::make(h.vertex_count(), std::move(fewer))));
                        for (std::size_t i = 0; i < edges[e].size() && edges[e].size() > least_size; ++i) {
                            Lists smaller = edges;
                            smaller[e].erase(std::next(smaller[e].begin(), static_cast<std::ptrdiff_t>(i)));
                            out.push_back(built(Hypergraph::make(h.vertex_count(), std::move(smaller))));
                        }
                    }
                    if (h.vertex_count() > 0) {
                        if (const auto less = Hypergraph::make(h.vertex_count() - 1, edges)) {
                            out.push_back(built(less));
                        }
                    }
                    return out;
                }};
}

auto sets_of(const Hypergraph& h) -> VertexSetList {
    VertexSetList out;
    for (const VertexList& e : h.edges()) {
        out.emplace_back(std::from_range, e);
    }
    return out;
}
auto members(std::size_t mask) -> std::set<std::size_t> {
    std::set<std::size_t> out;
    for (std::size_t rest = mask; rest != 0; rest &= rest - 1) {
        out.insert(static_cast<std::size_t>(std::countr_zero(rest)));
    }
    return out;
}
auto common(const std::set<Vertex>& a, const std::set<Vertex>& b) -> std::size_t {
    return static_cast<std::size_t>(std::ranges::count_if(a, [&](Vertex v) { return b.contains(v); }));
}

auto blocked(const Hypergraph& h) -> fuzz::Verdict {
    const std::size_t n = h.vertex_count();
    const auto edges = sets_of(h);
    const auto meets_all = [&](std::size_t mask) { return std::ranges::all_of(edges, [&](const auto& e) { return std::ranges::any_of(e, [&](Vertex v) { return (mask >> v & 1U) != 0; }); }); };
    std::set<VertexList> minimal;
    std::size_t least = n + 1;
    for (std::size_t mask = 0; mask < std::size_t{1} << n; ++mask) {
        const auto inside = members(mask);
        if (meets_all(mask)) {
            least = std::min(least, inside.size());
            if (std::ranges::none_of(inside, [&](std::size_t v) { return meets_all(mask & ~(std::size_t{1} << v)); })) {
                minimal.emplace(std::from_range, inside);
            }
        }
    }
    std::size_t most = 0;
    for (std::size_t mask = 0; mask < std::size_t{1} << h.edge_count(); ++mask) {
        const auto some = members(mask);
        const bool apart = std::ranges::all_of(some, [&](std::size_t e) { return std::ranges::all_of(some, [&](std::size_t f) { return e == f || common(edges[e], edges[f]) == 0; }); });
        most = apart ? std::max(most, some.size()) : most;
    }
    std::set<VertexList> smallest;
    for (const auto& e : edges) {
        if (std::ranges::none_of(edges, [&](const auto& f) { return f != e && std::ranges::includes(e, f); })) {
            smallest.emplace(std::from_range, e);
        }
    }
    if (least > n && minimum_transversal(h) != std::unexpected(MathError::domain_error)) {
        return "an empty edge is met";
    }
    return checked([&](const Hypergraph& all, const Hypergraph& inner, const VertexSubset& packing, const VertexSubset& fewest) -> fuzz::Verdict {
        if (!std::ranges::equal(all.edges(), minimal) || !std::ranges::equal(inner.edges(), smallest)) {
            return "not the minimal transversals or edges";
        }
        const bool right = least > n || (fewest.vertices.size() == least && fewest.bound == least && meets_all(std::ranges::fold_left(fewest.vertices, std::size_t{0}, [](std::size_t m, Vertex v) { return m | std::size_t{1} << v; })));
        return verdict(right && packing.vertices.size() == most && packing.bound == most, "the fewest vertices or the most edges");
    }, minimal_transversals(h), minimal_edges(h), maximum_packing(h), least > n ? Result<VertexSubset>{VertexSubset{}} : minimum_transversal(h));
}

auto coloured(const Hypergraph& h, std::int64_t colours) -> fuzz::Verdict {
    const std::size_t k = index(colours);
    const std::size_t n = h.vertex_count();
    const auto proper = [&](const std::vector<std::size_t>& c) {
        return std::ranges::all_of(h.edges(), [&](const VertexList& e) { return std::ranges::any_of(e, [&](Vertex v) { return c[v] != c[e.front()]; }); });
    };
    return checked([&](const std::optional<std::vector<std::size_t>>& found) -> fuzz::Verdict {
        if (found) {
            return verdict(found->size() == n && std::ranges::all_of(*found, [k](std::size_t c) { return c < k; }) && proper(*found), "an edge has one colour");
        }
        std::size_t total = 1;
        for (std::size_t i = 0; i < n; ++i) {
            total *= k;
        }
        for (std::size_t code = 0; code < total; ++code) {
            std::vector<std::size_t> c;
            for (std::size_t rest = code, i = 0; i < n; ++i, rest /= k) {
                c.push_back(rest % k);
            }
            if (proper(c)) {
                return "there is a colouring";
            }
        }
        return fuzz::pass();
    }, hypergraph_colouring(h, k));
}

// Fagin: a sequence S_1, x_1, ..., S_m, x_m of m >= 3 different edges and different vertices with x_i in S_i and S_(i+1) is a gamma
// cycle if x_1, ..., x_(m-1) are in no other of them, and a weak beta cycle if x_m is in no other either.
auto has_cycle(const VertexSetList& edges, bool beta) -> bool {
    std::vector<std::size_t> path;
    const auto alone = [&](Vertex x, std::size_t a, std::size_t b) { return std::ranges::none_of(path, [&](std::size_t e) { return e != a && e != b && edges[e].contains(x); }); };
    const auto closes = [&]() {
        // Private vertices are different by themselves; the last one, if it may be shared, must differ from them.
        const std::size_t m = path.size();
        std::set<Vertex> used;
        for (std::size_t i = 0; i < m; ++i) {
            const std::size_t a = path[i];
            const bool last = i + 1 == m;
            const std::size_t next = last ? 0 : i + 1;
            const std::size_t b = path[next];
            const auto x = std::ranges::find_if(edges[a], [&](Vertex v) { return edges[b].contains(v) && !used.contains(v) && ((last && !beta) || alone(v, a, b)); });
            if (x == edges[a].end()) {
                return false;
            }
            used.insert(*x);
        }
        return true;
    };
    const auto extend = [&](const auto& self) -> bool {
        if (path.size() >= 3 && closes()) {
            return true;
        }
        for (std::size_t e = 0; e < edges.size(); ++e) {
            if (!std::ranges::contains(path, e)) {
                path.push_back(e);
                if (self(self)) {
                    return true;
                }
                path.pop_back();
            }
        }
        return false;
    };
    return extend(extend);
}
// Whether some tree on the edges is a join tree, by all of them.
auto has_join_tree(const VertexSetList& edges) -> bool {
    // Graham's reduction: vertices of one edge and edges inside others.
    VertexSetList left = edges;
    bool more = true;
    while (more) {
        more = false;
        for (std::size_t i = 0; i < left.size(); ++i) {
            for (const Vertex v : std::set<Vertex>(left[i])) {
                if (std::ranges::count_if(left, [&](const auto& e) { return e.contains(v); }) == 1) {
                    left[i].erase(v);
                    more = true;
                }
            }
            for (std::size_t j = 0; j < left.size(); ++j) {
                if (i != j && !left[i].empty() && std::ranges::includes(left[j], left[i])) {
                    left[i].clear();
                    more = true;
                }
            }
        }
    }
    return std::ranges::all_of(left, &std::set<Vertex>::empty);
}
auto cyclic(const Hypergraph& h) -> fuzz::Verdict {
    const auto edges = sets_of(h);
    bool every_part = true;
    for (std::size_t mask = 0; mask < std::size_t{1} << edges.size(); ++mask) {
        VertexSetList part;
        for (const std::size_t e : members(mask)) {
            part.push_back(edges[e]);
        }
        every_part = every_part && has_join_tree(part);
    }
    // Two edges with two common vertices are a cycle for Berge.
    bool forest = std::ranges::all_of(std::views::iota(std::size_t{0}, edges.size()), [&](std::size_t e) { return std::ranges::all_of(std::views::iota(std::size_t{0}, e), [&](std::size_t f) { return common(edges[e], edges[f]) < 2; }); });
    return checked([&](const Acyclicity& a, const std::vector<EdgeId>& cycle) -> fuzz::Verdict {
        forest = forest && cycle.empty();
        if (a.berge != forest) {
            return "Berge";
        }
        if (a.gamma == has_cycle(edges, false) || a.beta == has_cycle(edges, true) || a.beta != every_part) {
            return "gamma or beta";
        }
        if (a.alpha != has_join_tree(edges) || (a.berge && !a.gamma) || (a.gamma && !a.beta) || (a.beta && !a.alpha) || (!a.alpha && !a.join_tree.empty())) {
            return "alpha, or the order of the kinds";
        }
        for (Vertex v = 0; v < h.vertex_count() && a.alpha; ++v) {
            const auto with = std::ranges::count_if(edges, [&](const auto& e) { return e.contains(v); });
            const auto links = std::ranges::count_if(a.join_tree, [&](const auto& l) { return edges[l.first].contains(v) && edges[l.second].contains(v); });
            if (with > 0 && links + 1 != with) {
                return "not a join tree";
            }
        }
        std::vector<Edge> tree;
        for (const auto& [x, y] : a.join_tree) {
            tree.push_back({x, y});
        }
        return checked([&](const Components& c) { return verdict(c.count + tree.size() == edges.size(), "links with a cycle"); }, Graph::make(edges.size(), tree).and_then(connected_components));
    }, acyclicity(h), incidence_graph(h).and_then(shortest_cycle));
}

auto renamed(const Hypergraph& h, std::int64_t seed) -> fuzz::Verdict {
    const std::size_t n = h.vertex_count();
    const auto name = fuzz::permutation_of(n, index(seed));
    const auto moved = [&](const std::vector<std::size_t>& map) {
        Lists edges(std::from_range, h.edges());
        for (VertexList& e : edges) {
            for (Vertex& v : e) {
                v = map[v];
            }
            std::ranges::sort(e);
        }
        std::ranges::sort(edges);
        return edges;
    };
    std::vector<std::size_t> map(std::from_range, std::views::iota(std::size_t{0}, n));
    const Lists same = moved(map);
    std::int64_t count = 0;
    bool found = false;
    const auto form = canonical_hypergraph(h);
    const Lists target = form.transform([](const Hypergraph& f) { return Lists(std::from_range, f.edges()); }).value_or(Lists{});
    do {
        const Lists now = moved(map);
        count += now == same ? 1 : 0;
        found = found || now == target;
    } while (std::ranges::next_permutation(map).found);
    auto other = moved(name);
    std::ranges::reverse(other);
    return checked([&](const BigInt& order, const Hypergraph& a, const Hypergraph& b) -> fuzz::Verdict {
        if (order != BigInt::from_i64(count)) {
            return "the order of the group";
        }
        return verdict(a == b && found, "the form depends on the names, or is another hypergraph");
    }, hypergraph_symmetry_order(h), form, Hypergraph::make(n, std::move(other)).and_then([](const Hypergraph& x) { return canonical_hypergraph(x); }));
}

auto seen_as(const Hypergraph& h, std::int64_t mask) -> fuzz::Verdict {
    const std::size_t n = h.vertex_count();
    const auto edges = sets_of(h);
    const VertexList some(std::from_range, members(index(mask) & ((std::size_t{1} << n) - 1)));
    bool linear = true;
    std::map<std::pair<std::size_t, std::size_t>, std::int64_t> meeting;
    std::set<std::pair<Vertex, Vertex>> together;
    for (std::size_t e = 0; e < edges.size(); ++e) {
        for (std::size_t f = e + 1; f < edges.size(); ++f) {
            const std::size_t both = common(edges[e], edges[f]);
            linear = linear && both < 2;
            if (both > 0) {
                meeting[{e, f}] = static_cast<std::int64_t>(both);
            }
        }
        for (const Vertex u : edges[e]) {
            for (const Vertex v : edges[e]) {
                if (u < v) {
                    together.emplace(u, v);
                }
            }
        }
    }
    if (is_linear(h) != linear) {
        return "linear";
    }
    return checked([&](const Hypergraph& dual, const Graph& meets, const Graph& section, const Hypergraph& trace, const Components& parts) -> fuzz::Verdict {
        for (std::size_t e = 0; e < edges.size(); ++e) {
            for (Vertex v = 0; v < n; ++v) {
                if (std::ranges::contains(dual.edges()[v], e) != edges[e].contains(v)) {
                    return "the dual";
                }
            }
        }
        std::map<std::pair<std::size_t, std::size_t>, std::int64_t> found;
        for (const Edge& e : meets.edges()) {
            found[std::minmax(e.from, e.to)] = e.weight;
        }
        std::set<std::pair<Vertex, Vertex>> joined;
        for (const Edge& e : section.edges()) {
            joined.insert(std::minmax(e.from, e.to));
        }
        if (found != meeting || joined != together) {
            return "graphs of the edges or the vertices";
        }
        Lists expected;
        for (const auto& e : edges) {
            VertexList part;
            for (std::size_t i = 0; i < some.size(); ++i) {
                if (e.contains(some[i])) {
                    part.push_back(i);
                }
            }
            if (!part.empty()) {
                expected.push_back(std::move(part));
            }
        }
        if (!std::ranges::equal(trace.edges(), expected) || trace.vertex_count() != some.size()) {
            return "the trace";
        }
        return checked([&](const Components& c) { return verdict(c == parts, "components"); }, connected_components(section));
    }, dual_hypergraph(h), edge_intersection_graph(h), section_graph(h), trace_on(h, some), hypergraph_components(h));
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto any = hypergraphs_of(7, 7);
    const auto small = fuzz::mapped(integers(0, 9), index);
    const auto wild = fuzz::mapped(fuzz::mixed(integers(0, 9), fuzz::one_of(std::vector<std::int64_t>{std::numeric_limits<std::int64_t>::max(), 65536, 1000}), 0.2), index);
    const auto budget = fuzz::mapped(integers(0, 60), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto lists = fuzz::vectors_of(fuzz::mapped(integers(0, 7), index), 0, 4);
    return fuzz::Suite("nimblecas.hypergraphs", 200)
        .function("Hypergraph::make", [](std::size_t n, const Lists& e) { return Hypergraph::make(n, e); }, small, fuzz::vectors_of(lists, 0, 3))
        .function("Hypergraph::of_graph", [](const Graph& g) { return Hypergraph::of_graph(g); }, fuzz::graphs({.shape = fuzz::GraphShape::either}))
        .function("Hypergraph::to_string", [](const Hypergraph& h) { return h.to_string(); }, any)
        .function("complete_hypergraph", complete_hypergraph, wild, wild)
        .function("hypergraph_degrees", hypergraph_degrees, any)
        .function("uniform_size", uniform_size, hypergraphs_of(4, 2))
        .function("is_linear", is_linear, any)
        .function("dual_hypergraph", dual_hypergraph, any)
        .function("incidence_graph", incidence_graph, any)
        .function("section_graph", section_graph, any)
        .function("edge_intersection_graph", edge_intersection_graph, any)
        .function("trace_on", [](const Hypergraph& h, const VertexList& v) { return trace_on(h, v); }, any, lists)
        .function("minimal_edges", minimal_edges, any)
        .function("hypergraph_components", hypergraph_components, any)
        .function("minimal_transversals", minimal_transversals, any)
        .function("minimum_transversal", minimum_transversal, any, budget)
        .function("maximum_packing", maximum_packing, any, budget)
        .function("hypergraph_colouring", hypergraph_colouring, any, wild, budget)
        .function("acyclicity", acyclicity, any)
        .function("canonical_hypergraph", canonical_hypergraph, any, budget)
        .function("hypergraph_symmetry_order", hypergraph_symmetry_order, any, budget)
        .law("blocked", blocked, any)
        .law("coloured", coloured, hypergraphs_of(6, 9, 2), integers(1, 3))
        .law("cyclic", cyclic, hypergraphs_of(6, 5))
        .law("cyclic_pairs", cyclic, hypergraphs_of(6, 5, 2))
        .law("renamed", renamed, hypergraphs_of(6, 6), integers(0, 999'999))
        .law("seen_as", seen_as, any, integers(0, 127))
        .run();
}
