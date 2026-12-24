// Fuzz tests for nimblecas.graph_operations (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Joined pairs are compared with the definitions, by way of tables of all pairs. Contractions,
// subdivisions and products with trees at the vertices are checked by the exact number of spanning trees.

import std;
import nimblecas.bigint;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_graphs;
import nimblecas.graph;
import nimblecas.graph.spanning_trees;
import nimblecas.graph_algorithms;
import nimblecas.graph_operations;

using namespace nimblecas;
using namespace nimblecas::graph_operations;
using fuzz::GraphShape;
using fuzz::built;
using fuzz::checked;
using fuzz::verdict;

namespace {

using Vertices = std::vector<Vertex>;
using Table = std::vector<std::vector<std::uint8_t>>;

auto index(std::int64_t v) -> std::size_t { return static_cast<std::size_t>(v); }
auto indices(const std::vector<std::int64_t>& v) -> std::vector<std::size_t> {
    return {std::from_range, v | std::views::transform(index)};
}

// Which pairs of different vertices are joined.
auto table(const Graph& g) -> Table {
    Table at(g.vertex_count(), std::vector<std::uint8_t>(g.vertex_count(), 0));
    for (const Edge& e : g.edges()) {
        if (e.from != e.to) {
            at[e.from][e.to] = 1;
            if (!g.is_directed()) {
                at[e.to][e.from] = 1;
            }
        }
    }
    return at;
}
auto simple(const Result<Graph>& g) -> Result<Graph> {
    return g.and_then([](const Graph& h) { return simple_graph(h); });
}
auto edges_in(const Result<Graph>& g) -> Result<std::size_t> {
    return g.transform([](const Graph& h) { return h.edge_count(); });
}
auto is_simple(const Graph& g) -> bool { return edges_in(simple_graph(g)) == g.edge_count(); }

template <class F>
auto follows(const Result<Graph>& result, std::size_t n, F joined, std::string_view what) -> fuzz::Verdict {
    return checked([&](const Graph& g) -> fuzz::Verdict {
        if (g.vertex_count() != n || !is_simple(g)) {
            return std::format("{}: no simple graph of that size", what);
        }
        const auto at = table(g);
        for (Vertex u = 0; u < n; ++u) {
            for (Vertex v = 0; v < n; ++v) {
                if ((at[u][v] != 0) != (u != v && joined(u, v))) {
                    return std::format("{}: wrong for {} and {}", what, u, v);
                }
            }
        }
        return fuzz::pass();
    }, result);
}
auto first_of(std::initializer_list<fuzz::Verdict> all) -> fuzz::Verdict {
    const auto bad = std::ranges::find_if(all, [](const fuzz::Verdict& v) { return v.has_value(); });
    return bad == all.end() ? fuzz::pass() : *bad;
}

// Every edge of the part is the edge that it says, and no edge is missing.
auto taken(const Graph& g, const std::vector<std::int64_t>& picks) -> fuzz::Verdict {
    Vertices some;
    for (const std::size_t v : indices(picks)) {
        if (v < g.vertex_count() && !std::ranges::contains(some, v)) {
            some.push_back(v);
        }
    }
    const auto genuine = [&](const GraphPart& p) {
        for (EdgeId i = 0; i < p.graph.edge_count(); ++i) {
            const Edge& e = p.graph.edges()[i];
            if (Edge{p.vertices.at(e.from), p.vertices.at(e.to), e.weight} != g.edges()[p.edges.at(i)]) {
                return false;
            }
        }
        return p.graph.edge_count() == p.edges.size() && p.graph.is_directed() == g.is_directed();
    };
    const auto inside = std::ranges::count_if(g.edges(), [&](const Edge& e) { return std::ranges::contains(some, e.from) && std::ranges::contains(some, e.to); });
    return checked([&](const GraphPart& part, const GraphPart& rest, const GraphPart& whole) -> fuzz::Verdict {
        if (part.vertices != some || rest.vertices.size() + some.size() != g.vertex_count()) {
            return "vertices";
        }
        if (!genuine(part) || !genuine(rest) || std::cmp_not_equal(part.edges.size(), inside)) {
            return "edges between the vertices";
        }
        return checked([&](const GraphPart& less, const GraphPart& only) -> fuzz::Verdict {
            if (!genuine(less) || !genuine(only) || less.edges.size() + part.edges.size() != g.edge_count() || only.edges != part.edges) {
                return "edges taken away";
            }
            const auto back = part.edges | std::views::transform([&](EdgeId e) { return g.edges()[e]; }) | std::ranges::to<std::vector<Edge>>();
            return verdict(whole.graph == g && edges_in(extended_graph(less.graph, 0, back)) == g.edge_count(), "not the whole");
        }, without_edges(g, part.edges), edge_subgraph(g, part.edges));
    }, induced_subgraph(g, some), without_vertices(g, some), without_edges(g, {}));
}

auto sets(const Graph& g, const Graph& h) -> fuzz::Verdict {
    if (g.is_directed() != h.is_directed()) {
        return verdict(!graph_union(g, h) && !graph_intersection(g, h) && !graph_difference(g, h) && !graph_symmetric_difference(g, h) && !graph_join(g, h), "directed with undirected");
    }
    const std::size_t n = std::max(g.vertex_count(), h.vertex_count());
    auto a = table(built(extended_graph(g, n - g.vertex_count(), {})));
    auto b = table(built(extended_graph(h, n - h.vertex_count(), {})));
    const auto of = [](const Table& t, Vertex u, Vertex v) { return t[u][v] != 0; };
    return first_of({
        follows(graph_union(g, h), n, [&](Vertex u, Vertex v) { return of(a, u, v) || of(b, u, v); }, "union"),
        follows(graph_intersection(g, h), std::min(g.vertex_count(), h.vertex_count()), [&](Vertex u, Vertex v) { return of(a, u, v) && of(b, u, v); }, "intersection"),
        follows(graph_difference(g, h), g.vertex_count(), [&](Vertex u, Vertex v) { return of(a, u, v) && !of(b, u, v); }, "difference"),
        follows(graph_symmetric_difference(g, h), n, [&](Vertex u, Vertex v) { return of(a, u, v) != of(b, u, v); }, "symmetric difference"),
    });
}

auto products(const Graph& g, const Graph& h) -> fuzz::Verdict {
    if (g.is_directed() != h.is_directed()) {
        return verdict(!corona_product(g, h) && !rooted_product(g, h, 0) && !further_product(g, h, FurtherProduct::modular), "directed with undirected");
    }
    const std::size_t n = g.vertex_count();
    const std::size_t m = h.vertex_count();
    const auto a = table(g);
    const auto b = table(h);
    const auto split = [&](auto rule) {
        return [&, rule](std::size_t p, std::size_t q) { return rule(p / m, p % m, q / m, q % m); };
    };
    const std::vector<Graph> both{g, h};
    const auto joined = graph_join(g, h);
    if (edges_in(joined) != g.edge_count() + h.edge_count() + n * m * (g.is_directed() ? 2 : 1)) {
        return "the number of edges of a join";
    }
    const auto side = [&](Vertex v) { return v < n; };
    const auto in_second = [&](Vertex u, Vertex v) {
        const Vertex x = u - n;
        const Vertex y = v - n;
        return b[x][y] != 0;
    };
    return first_of({
        follows(simple(joined), n + m, [&](Vertex u, Vertex v) { return side(u) != side(v) || (side(u) ? a[u][v] != 0 : in_second(u, v)); }, "join"),
        follows(simple(disjoint_union(both)), n + m, [&](Vertex u, Vertex v) { return side(u) == side(v) && (side(u) ? a[u][v] != 0 : in_second(u, v)); }, "disjoint union"),
        follows(further_product(g, h, FurtherProduct::disjunctive), n * m, split([&](Vertex u, Vertex x, Vertex v, Vertex y) { return a[u][v] != 0 || b[x][y] != 0; }), "disjunctive product"),
        follows(further_product(g, h, FurtherProduct::modular), n * m, split([&](Vertex u, Vertex x, Vertex v, Vertex y) { return u != v && x != y && a[u][v] == b[x][y]; }), "modular product"),
        follows(simple(rooted_product(g, h, m - 1)), n * m, split([&](Vertex u, Vertex x, Vertex v, Vertex y) { return u == v ? b[x][y] != 0 : a[u][v] != 0 && x == m - 1 && y == m - 1; }), "rooted product"),
    });
}

auto power(const BigInt& base, std::size_t k) -> BigInt {
    BigInt out = BigInt::from_i64(1);
    for (std::size_t i = 0; i < k; ++i) {
        out = out.multiply(base);
    }
    return out;
}
auto number(std::size_t v) -> BigInt { return BigInt::from_i64(static_cast<std::int64_t>(v)); }

auto tree_count(const Result<Graph>& g) -> Result<BigInt> { return g.and_then(spanning_tree_count); }

// T(g) = T(g - e) + T(g / e) spanning trees; a loop is in none of them.
auto without_or_through(const Graph& g, EdgeId e, const BigInt& all) -> fuzz::Verdict {
    const std::vector<EdgeId> one{e};
    return checked([&](const GraphPart& less, const Contraction& tied) -> fuzz::Verdict {
        if (tied.graph.edge_count() + 1 != g.edge_count()) {
            return "sizes";
        }
        for (EdgeId i = 0; i < tied.graph.edge_count(); ++i) {
            const Edge& old = g.edges()[tied.edges.at(i)];
            if (tied.graph.edges()[i] != Edge{tied.image.at(old.from), tied.image.at(old.to), old.weight}) {
                return "an edge is somewhere else";
            }
        }
        return checked([&](const BigInt& without, const BigInt& through) {
            const bool loop = g.edges()[e].from == g.edges()[e].to;
            return verdict(all == (loop ? without : without.add(through)), "not the sum of deletion and contraction");
        }, spanning_tree_count(less.graph), spanning_tree_count(tied.graph));
    }, without_edges(g, one), contracted_graph(g, one));
}

auto trees(const Graph& g, const Graph& h, std::int64_t times) -> fuzz::Verdict {
    const std::size_t k = index(times) + 1;
    const std::size_t n = g.vertex_count();
    const auto fine = subdivided_graph(g, index(times));
    const auto cone = graph_join(built(Graph::make(1, {})), h);
    return checked([&](const BigInt& all, const BigInt& of_h, const BigInt& of_cone, const BigInt& of_fine, const BigInt& corona, const BigInt& rooted, const Components& parts) -> fuzz::Verdict {
        for (EdgeId e = 0; e < g.edge_count(); ++e) {
            if (const auto wrong = without_or_through(g, e, all)) {
                return wrong;
            }
        }
        // Pieces of an edge: all but one of the edges outside of a tree lose one of k pieces.
        if (edges_in(fine) != k * g.edge_count()) {
            return "pieces";
        }
        if (parts.count == 1 && of_fine != all.multiply(power(number(k), g.edge_count() + 1 - n))) {
            return "trees of a subdivision";
        }
        if (corona != all.multiply(power(of_cone, n))) {
            return "trees of a corona";
        }
        return verdict(rooted == all.multiply(power(of_h, n)), "trees of a rooted product");
    }, spanning_tree_count(g), spanning_tree_count(h), tree_count(cone), tree_count(fine), tree_count(corona_product(g, h)), tree_count(rooted_product(g, h, 0)), connected_components(g));
}

auto merged(const Graph& g, const std::vector<std::int64_t>& labels) -> fuzz::Verdict {
    const std::vector<std::size_t> part(std::from_range, indices(labels) | std::views::take(g.vertex_count()));
    const auto with_loops = quotient_graph(g, part, true);
    if (part.size() != g.vertex_count()) {
        return verdict(with_loops == std::unexpected(MathError::domain_error), "too few labels");
    }
    // The entries of the matrix are summed over the blocks. An undirected edge inside a block is there
    // twice, and once as a loop.
    const auto both_ways = [](const Graph& h) { return directed_graph(h).and_then([](const Graph& d) { return adjacency_matrix(d); }); };
    return checked([&](const Contraction& q, const Contraction& plain, const IntegerRows& whole, const IntegerRows& small) -> fuzz::Verdict {
        IntegerRows sums(small.size(), std::vector<std::int64_t>(small.size(), 0));
        for (Vertex u = 0; u < g.vertex_count(); ++u) {
            for (Vertex v = 0; v < g.vertex_count(); ++v) {
                if ((part[u] == part[v]) != (q.image[u] == q.image[v])) {
                    return "other parts";
                }
                sums[q.image[u]][q.image[v]] += whole[u][v];
            }
        }
        for (std::size_t i = 0; i < small.size(); ++i) {
            for (std::size_t j = 0; j < small.size(); ++j) {
                if (i != j && sums[i][j] != small[i][j]) {
                    return "another number of edges";
                }
            }
        }
        const auto loops = std::ranges::count_if(q.graph.edges(), [](const Edge& e) { return e.from == e.to; });
        return verdict(q.graph.edge_count() == g.edge_count() && plain.image == q.image && plain.graph.edge_count() + index(loops) == g.edge_count(), "loops");
    }, with_loops, quotient_graph(g, part), both_ways(g), with_loops.and_then([&](const Contraction& q) { return both_ways(q.graph); }));
}

auto distances(const Graph& g, std::int64_t k) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    auto near = table(g);
    for (Vertex v = 0; v < n; ++v) {
        near[v][v] = 1;
    }
    auto all = near;
    for (std::int64_t step = 1; step < k; ++step) {
        Table next = all;
        for (Vertex u = 0; u < n; ++u) {
            for (Vertex v = 0; v < n; ++v) {
                for (Vertex w = 0; w < n; ++w) {
                    if (all[u][w] != 0 && near[w][v] != 0) {
                        next[u][v] = 1;
                    }
                }
            }
        }
        all = std::move(next);
    }
    const auto within = [&](Vertex u, Vertex v) { return all[u][v] != 0; };
    for (Vertex v = 0; v < n; ++v) {
        const auto wrong = checked([&](const GraphPart& ball) {
            return verdict(std::ranges::all_of(std::views::iota(Vertex{0}, n), [&](Vertex w) { return std::ranges::contains(ball.vertices, w) == within(v, w); }), "neighbourhood");
        }, neighbourhood_graph(g, v, index(k)));
        if (wrong) {
            return wrong;
        }
    }
    return follows(graph_power(g, index(k)), n, within, "power");
}

auto coloured(const Graph& g, std::int64_t levels) -> fuzz::Verdict {
    const auto layered = mycielskian(g, index(levels));
    return checked([&](const Graph& m, const Graph& plain, const Colouring& before, const Colouring& after, const Clique& old_clique, const Clique& new_clique) -> fuzz::Verdict {
        if (m.vertex_count() != g.vertex_count() * (index(levels) + 1) + 1 || !is_simple(m)) {
            return "size";
        }
        if (m.edge_count() != plain.edge_count() * (2 * index(levels) + 1) + g.vertex_count()) {
            return "the number of edges";
        }
        if (new_clique.vertices.size() != std::max<std::size_t>(old_clique.vertices.size(), 2)) {
            return "a new clique";
        }
        // The searches are small enough to be finished.
        if (!before.chromatic_number() || !after.chromatic_number()) {
            return "no number of colours";
        }
        return verdict(after.colours == before.colours + 1 || (levels > 1 && after.colours == before.colours), "the number of colours");
    }, layered, simple_graph(g), simple(g).and_then([](const Graph& h) { return optimal_colouring(h); }), layered.and_then([](const Graph& h) { return optimal_colouring(h); }), maximum_clique(g),
       layered.and_then([](const Graph& h) { return maximum_clique(h); }));
}

auto matrices(const Graph& g) -> fuzz::Verdict {
    const auto plain_laplacian = undirected_graph(g).and_then([&](const Graph& h) { return laplacian_matrix(h, EdgeValue::count, !g.is_directed()); });
    const auto weights = adjacency_matrix(g, EdgeValue::weight);
    const auto again = weights.and_then([&](const IntegerRows& rows) { return graph_from_adjacency(rows, fuzz::direction_of(g)); }).and_then([](const Graph& h) { return adjacency_matrix(h, EdgeValue::weight); });
    return checked([&](const IntegerRows& b, const IntegerRows& l, const IntegerRows& a, const IntegerRows& back) -> fuzz::Verdict {
        for (Vertex u = 0; u < g.vertex_count(); ++u) {
            for (Vertex v = 0; v < g.vertex_count(); ++v) {
                std::int64_t sum = 0;
                std::int64_t weight = 0;
                for (EdgeId e = 0; e < g.edge_count(); ++e) {
                    const Edge& edge = g.edges()[e];
                    const bool loop = edge.from == edge.to;
                    sum += loop ? 0 : b[u][e] * b[v][e];
                    weight += (edge.from == u && edge.to == v) || (!g.is_directed() && edge.from == v && edge.to == u) ? edge.weight : 0;
                }
                if (sum != l[u][v]) {
                    return "B B^T is not the Laplacian";
                }
                if (weight != a[u][v]) {
                    return "weights";
                }
            }
        }
        return verdict(back == a, "not the same matrix again");
    }, incidence_matrix(g), plain_laplacian, weights, again);
}

auto exchanged(const Graph& g, std::int64_t mask) -> fuzz::Verdict {
    Vertices some;
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        if ((index(mask) >> v & 1U) != 0) {
            some.push_back(v);
        }
    }
    const auto a = table(g);
    const auto in = [&](Vertex v) { return std::ranges::contains(some, v); };
    const Vertex centre = index(mask) % g.vertex_count();
    const auto graphs = std::vector<std::vector<std::size_t>>(std::from_range, a | std::views::transform([](const auto& row) {
        std::vector<std::size_t> set;
        for (std::size_t i = 0; i < row.size(); ++i) {
            if (row[i] != 0) {
                set.push_back(i);
            }
        }
        return set;
    }));
    return first_of({
        follows(switched_graph(g, some), a.size(), [&](Vertex u, Vertex v) { return (a[u][v] != 0) != (in(u) != in(v)); }, "switched"),
        follows(locally_complemented_graph(g, centre), a.size(), [&](Vertex u, Vertex v) { return (a[u][v] != 0) != (a[centre][u] != 0 && a[centre][v] != 0); }, "locally complemented"),
        follows(relation_graph(a.size(), [&](Vertex u, Vertex v) { return a[u][v] != 0; }), a.size(), [&](Vertex u, Vertex v) { return a[u][v] != 0; }, "relation"),
        follows(intersection_graph(graphs), a.size(), [&](Vertex u, Vertex v) { return std::ranges::any_of(std::views::zip(a[u], a[v]), [](const auto& p) { return std::get<0>(p) != 0 && std::get<1>(p) != 0; }); }, "common neighbours"),
    });
}

auto touching(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const auto a = table(g);
    const auto ends = [&](std::size_t x) {
        if (x < n) {
            return std::set{x};
        }
        const Edge& e = g.edges().subspan(x - n).front();
        return std::set{e.from, e.to};
    };
    return checked([&](const std::vector<Vertices>& cliques) { return first_of({
        follows(total_graph(g), n + g.edge_count(), [&](std::size_t x, std::size_t y) {
            if (x < n && y < n) {
                return a[x][y] != 0;
            }
            return std::ranges::any_of(ends(x), [&](Vertex v) { return ends(y).contains(v); });
        }, "total graph"),
        follows(clique_graph(g), cliques.size(), [&](std::size_t x, std::size_t y) { return std::ranges::any_of(cliques[x], [&](Vertex v) { return std::ranges::contains(cliques[y], v); }); }, "clique graph"),
    }); }, maximal_cliques(g));
}

auto forms(const Graph& g, std::int64_t seed) -> fuzz::Verdict {
    const auto name = fuzz::permutation_of(g.vertex_count(), index(seed));
    std::vector<Vertex> back(name.size());
    for (std::size_t i = 0; i < name.size(); ++i) {
        back[name[i]] = i;
    }
    if (renamed_graph(g, name).and_then([&](const Graph& h) { return renamed_graph(h, back); }) != g || reversed_graph(g).and_then(reversed_graph) != g) {
        return "not the graph again";
    }
    const auto a = table(g);
    const auto oriented = simple(undirected_graph(g)).and_then([&](const Graph& s) { return oriented_graph(s, name); });
    return first_of({
        follows(simple(reversed_graph(g)), a.size(), [&](Vertex u, Vertex v) { return a[v][u] != 0; }, "reversed"),
        follows(simple(undirected_graph(g)), a.size(), [&](Vertex u, Vertex v) { return a[u][v] != 0 || a[v][u] != 0; }, "undirected"),
        follows(simple(directed_graph(g)), a.size(), [&](Vertex u, Vertex v) { return a[u][v] != 0; }, "directed"),
        follows(oriented, a.size(), [&](Vertex u, Vertex v) { return (a[u][v] != 0 || a[v][u] != 0) && back[u] < back[v]; }, "oriented"),
    });
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    constexpr auto kMin = std::numeric_limits<std::int64_t>::min();
    constexpr auto kMax = std::numeric_limits<std::int64_t>::max();
    const auto weights = fuzz::mixed(integers(-9, 9), fuzz::one_of(std::vector<std::int64_t>{kMin, kMax}), 0.1);
    const auto any = fuzz::graphs({.most_vertices = 6, .most_edges = 10, .shape = GraphShape::either, .weights = weights, .fewest_vertices = 0});
    const auto plain = fuzz::graphs({.most_vertices = 7, .most_edges = 12, .shape = GraphShape::either, .weights = integers(-5, 5)});
    const auto small = fuzz::graphs({.most_vertices = 4, .most_edges = 6, .shape = GraphShape::either});
    const auto undirected = fuzz::graphs({.most_vertices = 7, .most_edges = 14});
    const auto lists = fuzz::mapped(fuzz::vectors_of(integers(0, 6), 0, 6), indices);
    const auto counts = fuzz::mapped(fuzz::mixed(integers(0, 6), fuzz::one_of(std::vector<std::int64_t>{kMax, 4096, 1 << 20}), 0.1), index);
    const auto values = fuzz::one_of(std::vector<EdgeValue>{EdgeValue::count, EdgeValue::weight});
    return fuzz::Suite("nimblecas.graph_operations", 200)
        .function("induced_subgraph", [](const Graph& g, const Vertices& v) { return induced_subgraph(g, v); }, any, lists)
        .function("edge_subgraph", [](const Graph& g, const Vertices& v) { return edge_subgraph(g, v); }, any, lists)
        .function("without_vertices", [](const Graph& g, const Vertices& v) { return without_vertices(g, v); }, any, lists)
        .function("without_edges", [](const Graph& g, const Vertices& v) { return without_edges(g, v); }, any, lists)
        .function("neighbourhood_graph", neighbourhood_graph, any, counts, counts)
        .function("extended_graph", [](const Graph& g, std::size_t n, std::size_t u, std::size_t v) { return extended_graph(g, n, std::vector<Edge>{{u, v}}); }, any, counts, counts, counts)
        .function("renamed_graph", [](const Graph& g, const Vertices& v) { return renamed_graph(g, v); }, fuzz::graphs({.most_vertices = 3, .most_edges = 4}), lists)
        .function("reversed_graph", reversed_graph, any)
        .function("undirected_graph", undirected_graph, any)
        .function("directed_graph", directed_graph, any)
        .function("oriented_graph", [](const Graph& g, const Vertices& v) { return oriented_graph(g, v); }, fuzz::graphs({.most_vertices = 3, .most_edges = 2}), lists)
        .function("simple_graph", simple_graph, any, fuzz::one_of(std::vector<MergedWeight>{MergedWeight::first, MergedWeight::sum, MergedWeight::least, MergedWeight::greatest}))
        .function("graph_union", graph_union, any, any)
        .function("graph_intersection", graph_intersection, any, any)
        .function("graph_difference", graph_difference, any, any)
        .function("graph_symmetric_difference", graph_symmetric_difference, any, any)
        .function("disjoint_union", [](const std::vector<Graph>& all) { return disjoint_union(all); }, fuzz::vectors_of(any, 0, 3))
        .function("graph_join", graph_join, any, any)
        .function("corona_product", corona_product, any, any)
        .function("rooted_product", rooted_product, any, any, counts)
        .function("further_product", further_product, any, any, fuzz::one_of(std::vector<FurtherProduct>{FurtherProduct::disjunctive, FurtherProduct::modular}))
        .function("quotient_graph", [](const Graph& g, const Vertices& v, bool loops) { return quotient_graph(g, v, loops); }, any, lists, fuzz::one_of(std::vector<bool>{false, true}))
        .function("contracted_graph", [](const Graph& g, const Vertices& v) { return contracted_graph(g, v); }, any, lists)
        .function("subdivided_graph", [](const Graph& g, std::size_t k) { return subdivided_graph(g, k); }, any, counts)
        .function("graph_power", graph_power, any, counts)
        .function("mycielskian", mycielskian, any, counts)
        .function("total_graph", total_graph, any)
        .function("clique_graph", clique_graph, any)
        .function("relation_graph", [](std::size_t n, std::size_t k, bool directed) { return relation_graph(n, [k](Vertex u, Vertex v) { return (u + 2 * v) % 5 < k; }, directed ? Directedness::directed : Directedness::undirected); }, fuzz::mapped(integers(0, 9), index), counts, fuzz::one_of(std::vector<bool>{false, true}))
        .function("intersection_graph", [](const std::vector<Vertices>& all) { return intersection_graph(all); }, fuzz::vectors_of(lists, 0, 6))
        .function("switched_graph", [](const Graph& g, const Vertices& v) { return switched_graph(g, v); }, any, lists)
        .function("locally_complemented_graph", locally_complemented_graph, any, counts)
        .function("adjacency_matrix", adjacency_matrix, any, values)
        .function("laplacian_matrix", laplacian_matrix, any, values, fuzz::one_of(std::vector<bool>{false, true}))
        .function("incidence_matrix", incidence_matrix, any)
        .function("graph_from_adjacency", [](const IntegerRows& rows, bool directed) { return graph_from_adjacency(rows, directed ? Directedness::directed : Directedness::undirected); }, fuzz::vectors_of(fuzz::vectors_of(integers(0, 1), 1, 3), 0, 3), fuzz::one_of(std::vector<bool>{false, true}))
        .law("taken", taken, plain, fuzz::vectors_of(integers(0, 6), 0, 7))
        .law("sets", sets, plain, plain)
        .law("products", products, small, small)
        .law("trees", trees, fuzz::graphs({.most_vertices = 5, .most_edges = 9}), fuzz::graphs({.most_vertices = 3, .most_edges = 4}), integers(0, 3))
        .law("merged", merged, plain, fuzz::vectors_of(integers(0, 4), 6, 8))
        .law("distances", distances, plain, integers(1, 5))
        .law("coloured", coloured, fuzz::graphs({.most_vertices = 5, .most_edges = 10}), integers(1, 3))
        .law("matrices", matrices, plain)
        .law("exchanged", exchanged, undirected, integers(0, 127))
        .law("touching", touching, fuzz::graphs({.most_vertices = 7, .most_edges = 14, .simple = true}))
        .law("forms", forms, plain, integers(0, 999'999))
        .run();
}
