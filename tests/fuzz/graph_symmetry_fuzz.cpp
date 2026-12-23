// Fuzz tests for nimblecas.graph_symmetry (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Small graphs are compared with all permutations of the vertices; larger ones, most of them with many
// symmetries, with a renamed copy, which must have the same canonical form.

import std;
import nimblecas.bigint;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_graphs;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_operations;
import nimblecas.graph_symmetry;
import nimblecas.permutation_group;

using namespace nimblecas;
using namespace nimblecas::graph_symmetry;
using fuzz::GraphShape;
using fuzz::built;
using fuzz::checked;
using fuzz::verdict;

namespace {

using Vertices = std::vector<Vertex>;

auto index(std::int64_t v) -> std::size_t { return static_cast<std::size_t>(v); }

auto group_order(const Graph& g, const SymmetryOptions& options) -> Result<BigInt> {
    return automorphism_group(g, options).transform([](const permgroup::Group& group) { return group.order(); });
}

// The edges as a sorted list, under a renaming; without weights they are 1.
auto listed(const Graph& g, const Vertices& name, bool weights) -> std::vector<std::tuple<Vertex, Vertex, std::int64_t>> {
    std::vector<std::tuple<Vertex, Vertex, std::int64_t>> out;
    for (const Edge& e : g.edges()) {
        Vertex u = name[e.from];
        Vertex v = name[e.to];
        if (!g.is_directed() && u > v) {
            std::swap(u, v);
        }
        out.emplace_back(u, v, weights ? e.weight : 1);
    }
    std::ranges::sort(out);
    return out;
}
auto identity(std::size_t n) -> Vertices { return {std::from_range, std::views::iota(Vertex{0}, n)}; }

// Colours for the vertices from the bits of a number; none for 0.
auto colours_from(std::size_t n, std::int64_t bits) -> std::vector<std::size_t> {
    std::vector<std::size_t> out;
    for (std::size_t v = 0; v < n && bits != 0; ++v) {
        out.push_back(index(bits) >> v & 1U);
    }
    return out;
}
auto keeps(const std::vector<std::size_t>& a, const std::vector<std::size_t>& b, const Vertices& map) -> bool {
    return std::ranges::all_of(std::views::iota(std::size_t{0}, a.size()), [&](std::size_t v) { return a[v] == b[map[v]]; });
}

auto counted(const Graph& g, bool weights, std::int64_t bits) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const SymmetryOptions options{.weights = weights, .colours = colours_from(n, bits)};
    return checked([&](const Symmetries& s, const BigInt& order) -> fuzz::Verdict {
        const auto target = listed(g, identity(n), weights);
        const auto is_symmetry = [&](const Vertices& map) { return keeps(options.colours, options.colours, map) && listed(g, map, weights) == target; };
        if (!std::ranges::all_of(s.generators, is_symmetry)) {
            return "a generator is no automorphism";
        }
        std::int64_t count = 0;
        std::vector<Vertex> least = identity(n);
        Vertices map = identity(n);
        do {
            if (is_symmetry(map)) {
                ++count;
                for (Vertex v = 0; v < n; ++v) {
                    least[v] = std::min(least[v], map[v]);
                }
            }
        } while (std::ranges::next_permutation(map).found);
        if (s.order != BigInt::from_i64(count)) {
            return std::format("{} automorphisms and not {}", count, s.order.to_string());
        }
        if (order != s.order) {
            return "the generators give another group";
        }
        return verdict(least == s.orbit, "orbits");
    }, automorphisms(g, options), group_order(g, options));
}

auto compared(const Graph& g, const Graph& h, bool weights, std::int64_t bits) -> fuzz::Verdict {
    if (g.is_directed() != h.is_directed()) {
        return fuzz::skip();
    }
    const std::size_t n = g.vertex_count();
    const SymmetryOptions options{.weights = weights, .colours = colours_from(n, bits)};
    const auto of_h = colours_from(h.vertex_count(), bits == 0 ? 0 : bits % 5 + 1);
    const auto target = listed(h, identity(h.vertex_count()), weights);
    const auto fits = [&](const Vertices& map) { return keeps(options.colours, of_h, map) && listed(g, map, weights) == target; };
    return checked([&](const std::optional<Vertices>& found) -> fuzz::Verdict {
        if (found) {
            return verdict(found->size() == n && fits(*found), "no isomorphism");
        }
        if (h.vertex_count() != n) {
            return fuzz::pass();
        }
        Vertices map = identity(n);
        do {
            if (fits(map)) {
                return "there is an isomorphism";
            }
        } while (std::ranges::next_permutation(map).found);
        return fuzz::pass();
    }, isomorphism(g, h, options, of_h));
}

// Graphs with symmetries and with refinements that say little.
auto symmetric_graphs() -> fuzz::Domain<Graph> {
    const auto small = fuzz::graphs({.most_vertices = 4, .most_edges = 6});
    return {.draw =
                [small](fuzz::Source& s) {
                    const std::size_t n = 3 + s.below(12);
                    std::vector<std::size_t> offsets{1 + s.below(n - 1)};
                    offsets.push_back(1 + s.below(n - 1));
                    const Graph ring = built(circulant_graph(n, offsets));
                    const Graph a = small.draw(s);
                    const Graph b = small.draw(s);
                    switch (s.below(8)) {
                        case 0: return ring;
                        case 1: return built(graph_product(a, b, GraphProduct::cartesian));
                        case 2: return built(graph_product(a, b, GraphProduct::tensor));
                        case 3: return built(graph_operations::disjoint_union(std::vector<Graph>{a, b, a}));
                        case 4: return built(random_regular_graph(2 * (n / 2) + 2, 3, s.bits()));
                        case 5: {
                            // Cubic graphs side by side: refinement says nothing about them.
                            std::vector<Graph> parts;
                            for (std::size_t i = 0; i < 3; ++i) {
                                const std::size_t size = 6 + 2 * s.below(2);
                                parts.push_back(built(random_regular_graph(size, 3, s.bits())));
                            }
                            return built(graph_operations::disjoint_union(parts));
                        }
                        case 6: {
                            const Graph k4 = built(complete_graph(4));
                            const Graph rook = built(graph_product(k4, k4, GraphProduct::cartesian));
                            const std::vector<Vertex> some{s.below(16), 16 - n};
                            return built(graph_operations::switched_graph(rook, std::span(some).first(some.front() != some.back() ? 2 : 1)));
                        }
                        default: return built(graph_operations::switched_graph(ring, std::vector<Vertex>{0, 1}));
                    }
                },
            .simpler = fuzz::simpler_graphs};
}

// Strongly regular graphs, which refinement does not tell apart from each other or their vertices: the rook's graph and
// Shrikhande's, the triangular graph of eight things and what Seidel's switching makes of it (Chang's graphs among them), Paley's.
// Alone or two side by side, sometimes with a few pairs changed.
auto hard_graphs() -> fuzz::Domain<Graph> {
    const auto one = [](fuzz::Source& s, bool large) -> Graph {
        if (!large) {
            const Graph k4 = built(complete_graph(4));
            const Graph rook = built(graph_product(k4, k4, GraphProduct::cartesian));
            // Switching a diagonal of the board gives Shrikhande's graph.
            const std::vector<Vertex> diagonal{0, 5, 10, 15};
            const Graph other = built(graph_operations::switched_graph(rook, diagonal));
            return s.chance(0.5) ? rook : other;
        }
        const Graph triangular = built(line_graph(built(complete_graph(8))));
        std::vector<Vertex> some;
        const std::uint64_t kind = s.below(4);
        for (EdgeId id = 0; id < 28; ++id) {
            const Edge e = built(complete_graph(8)).edges()[id];
            const std::size_t step = e.to - e.from;
            const bool ring = step == 1 || step == 7;
            const bool pairs = step == 1 && e.from % 2 == 0;
            const bool rings = (e.to < 3) || (e.from >= 3 && (step == 1 || step == 4));
            if ((kind == 1 && ring) || (kind == 2 && pairs) || (kind == 3 && rings)) {
                some.push_back(id);
            }
        }
        return built(graph_operations::switched_graph(triangular, some));
    };
    return {.draw = [one](fuzz::Source& s) {
        const bool large = s.chance(0.5);
        const Graph first = one(s, large);
        const Graph second = one(s, large);
        Graph g = first;
        switch (s.below(4)) {
            case 0: break;
            case 1: g = built(graph_operations::graph_join(first, second)); break;
            default: g = built(graph_operations::disjoint_union(std::vector<Graph>{first, second})); break;
        }
        if (s.chance(0.3)) {
            const Vertex u = s.below(g.vertex_count());
            const Vertex v = (u + 1 + s.below(g.vertex_count() - 1)) % g.vertex_count();
            const Graph pair = built(Graph::make(g.vertex_count(), {{u, v}}));
            g = built(graph_operations::graph_symmetric_difference(g, pair));
        }
        return g;
    }, .simpler = fuzz::simpler_graphs};
}

auto renamed(const Graph& g, bool weights, std::int64_t bits, std::int64_t seed) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const auto name = fuzz::permutation_of(n, index(seed));
    const Graph h = fuzz::shuffled(g, name, index(seed));
    const SymmetryOptions options{.weights = weights, .colours = colours_from(n, bits)};
    SymmetryOptions moved = options;
    for (Vertex v = 0; v < options.colours.size(); ++v) {
        moved.colours[name[v]] = options.colours[v];
    }
    return checked([&](const CanonicalForm& a, const CanonicalForm& b, const Symmetries& s, const Symmetries& s_of_h, const BigInt& order, const std::optional<Vertices>& map_to_h) -> fuzz::Verdict {
        if (a.graph != b.graph || a.colours != b.colours) {
            return "two forms of one graph";
        }
        if (listed(g, a.name, weights) != listed(a.graph, identity(n), weights)) {
            return "the form is another graph";
        }
        if (s_of_h.order != s.order || order != s.order) {
            return "the order of the group";
        }
        // Two random graphs are hardly ever isomorphic, so the map is tested here.
        if (!map_to_h || !keeps(options.colours, moved.colours, *map_to_h) || listed(g, *map_to_h, weights) != listed(h, identity(n), weights)) {
            return "no isomorphism to the renamed graph";
        }
        const auto target = listed(g, identity(n), weights);
        return verdict(std::ranges::all_of(s.generators, [&](const Vertices& map) { return keeps(options.colours, options.colours, map) && listed(g, map, weights) == target; }), "a generator is no automorphism");
    }, canonical_form(g, options), canonical_form(h, moved), automorphisms(g, options), automorphisms(h, moved), group_order(g, options), isomorphism(g, h, options, moved.colours));
}

auto moved_about(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    using Ends = std::pair<Vertex, Vertex>;
    const auto sorted = [](Vertex u, Vertex v) { return Ends{std::min(u, v), std::max(u, v)}; };
    // All images of the first vertex, edge and arc.
    std::set<Vertex> vertices;
    std::set<Ends> arcs;
    std::set<Ends> edges;
    std::set<Ends> targets;
    for (const Edge& e : g.edges()) {
        targets.emplace(e.from, e.to);
        if (!g.is_directed()) {
            targets.emplace(e.to, e.from);
        }
    }
    const auto target = listed(g, identity(n), false);
    Vertices map = identity(n);
    do {
        if (listed(g, map, false) == target) {
            vertices.insert(map[0]);
            if (g.edge_count() > 0) {
                const Edge& e = g.edges().front();
                arcs.emplace(map[e.from], map[e.to]);
                edges.insert(sorted(map[e.from], map[e.to]));
            }
        }
    } while (std::ranges::next_permutation(map).found);
    return checked([&](const Transitivity& t, const std::vector<EdgeId>& orbits) -> fuzz::Verdict {
        if (t.vertices != (vertices.size() == n) || t.arcs != (arcs.size() == targets.size())) {
            return "vertices or arcs";
        }
        for (EdgeId id = 0; id < g.edge_count(); ++id) {
            const Edge& e = g.edges()[id];
            const bool reached = g.is_directed() ? arcs.contains({e.from, e.to}) : edges.contains(sorted(e.from, e.to));
            if (reached != (orbits[id] == 0)) {
                return "the orbit of the first edge";
            }
        }
        return verdict(t.edges == std::ranges::all_of(orbits, [](EdgeId id) { return id == 0; }) && (!t.distances || t.vertices), "edges");
    }, transitivity(g), edge_orbits(g));
}

// Multiplication from the left keeps a Cayley graph as it is.
auto regular(std::int64_t kind, std::int64_t seed) -> fuzz::Verdict {
    const auto of_kind = [kind]() -> Result<permgroup::Group> {
        switch (kind) {
            case 0: return permgroup::symmetric_group(3);
            case 1: return permgroup::dihedral_group(5);
            case 2: return permgroup::alternating_group(4);
            default: return permgroup::quaternion_group();
        }
    };
    return checked([&](const permgroup::Group& group) -> fuzz::Verdict {
        const auto step = group.random_element(index(seed));
        const auto second = group.random_element(index(seed) + 1);
        if (step.is_identity() || second.is_identity() || step == second) {
            return fuzz::skip();
        }
        const auto graph = cayley_graph(group, std::vector{step, second});
        return checked([&](const Graph& g, const std::vector<permgroup::Permutation>& elements, const Transitivity& t) {
            const auto degrees = vertex_degrees(g);
            return verdict(g.vertex_count() == elements.size() && t.vertices && std::ranges::all_of(degrees.out, [](std::size_t d) { return d == 2; }), "not regular");
        }, graph, group.elements(), graph.and_then([](const Graph& g) { return transitivity(g); }));
    }, of_kind());
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto flags = fuzz::one_of(std::vector<bool>{false, true});
    const auto any = fuzz::graphs({.most_vertices = 9, .most_edges = 16, .shape = GraphShape::either, .weights = integers(1, 2), .fewest_vertices = 0});
    const auto tiny = fuzz::graphs({.most_vertices = 6, .most_edges = 9, .shape = GraphShape::either, .weights = integers(1, 2)});
    const auto few = fuzz::graphs({.most_vertices = 4, .most_edges = 4, .shape = GraphShape::either, .weights = integers(1, 2)});
    const auto options_of = [](std::int64_t bits, bool weights, std::int64_t budget) {
        return SymmetryOptions{.weights = weights, .colours = colours_from(6, bits), .node_budget = index(budget)};
    };
    return fuzz::Suite("nimblecas.graph_symmetry", 300)
        .function("canonical_form", [=](const Graph& g, std::int64_t bits, bool w, std::int64_t budget) { return canonical_form(g, options_of(bits, w, budget)); }, any, integers(0, 3), flags, integers(0, 20))
        .function("isomorphism", [=](const Graph& g, const Graph& h, std::int64_t bits, bool w) { const auto o = options_of(bits, w, 1000); return isomorphism(g, h, o, o.colours); }, few, few, integers(0, 1), flags)
        .function("automorphisms", [=](const Graph& g, std::int64_t bits, bool w, std::int64_t budget) { return automorphisms(g, options_of(bits, w, budget)); }, any, integers(0, 3), flags, integers(0, 20))
        .function("automorphism_group", [=](const Graph& g, std::int64_t bits, bool w) { return automorphism_group(g, options_of(bits, w, 1000)).transform([](const permgroup::Group& p) { return p.order(); }); }, any, integers(0, 3), flags)
        .function("edge_orbits", [=](const Graph& g, std::int64_t bits, bool w) { return edge_orbits(g, options_of(bits, w, 1000)); }, any, integers(0, 3), flags)
        .function("transitivity", [=](const Graph& g, std::int64_t bits, bool w) { return transitivity(g, options_of(bits, w, 1000)); }, any, integers(0, 3), flags)
        .function("cayley_graph", [](std::int64_t n, std::int64_t k, std::int64_t l) {
            return permgroup::dihedral_group(index(n)).and_then([&](const permgroup::Group& d) {
                return cayley_graph(d, std::vector{d.generators().front().power(k), d.random_element(index(l))});
            });
        }, integers(1, 8), integers(-3, 3), integers(0, 30))
        .law("counted", counted, tiny, flags, integers(0, 40))
        .law("compared", compared, few, few, flags, integers(0, 15))
        .law("renamed", renamed, symmetric_graphs(), flags, fuzz::mixed(integers(0, 0), integers(1, 255), 0.3), integers(0, 999'999))
        .law("renamed_hard", renamed, hard_graphs(), fuzz::one_of(std::vector<bool>{false}), integers(0, 0), integers(0, 999'999))
        .law("renamed_directed", renamed, any, flags, integers(0, 7), integers(0, 999'999))
        .law("moved_about", moved_about, tiny)
        .law("regular", regular, integers(0, 3), integers(0, 999))
        .run();
}
