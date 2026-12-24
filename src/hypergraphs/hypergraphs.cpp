// NimbleCAS hypergraphs.
// @author Olumuyiwa Oluwasanmi

module nimblecas.hypergraphs;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.backtracking;
import nimblecas.bigint;
import nimblecas.boolean_functions;
import nimblecas.combinatorial_generation;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_operations;
import nimblecas.graph_symmetry;

namespace nimblecas::hypergraphs {
namespace {

using boolean::Family;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto lists(const Hypergraph& h) -> std::vector<VertexList> { return {std::from_range, h.edges()}; }

// The edges at each vertex, ascending.
auto stars(const Hypergraph& h) -> std::vector<std::vector<std::size_t>> {
    std::vector<std::vector<std::size_t>> at(h.vertex_count());
    for (std::size_t e = 0; e < h.edge_count(); ++e) {
        for (const Vertex v : h.edges()[e]) {
            at[v].push_back(e);
        }
    }
    return at;
}

auto family_of(const Hypergraph& h) -> Result<Family> { return Family::from_sets(h.vertex_count(), h.edges()); }
auto hypergraph_of(const Family& f) -> Result<Hypergraph> {
    return f.sets(std::size_t{1} << 17U).and_then([&](std::vector<VertexList> sets) { return Hypergraph::make(f.elements(), std::move(sets)); });
}

// The options for the incidence graph: one colour for the vertices and another for the edges.
auto symmetry_options(const Hypergraph& h, std::uint64_t node_budget) -> graph_symmetry::SymmetryOptions {
    std::vector<std::size_t> colours(h.vertex_count(), 0);
    colours.resize(h.vertex_count() + h.edge_count(), 1);
    return {.weights = false, .colours = std::move(colours), .node_budget = node_budget};
}

// ---- Reductions ----------------------------------------------------------------------------------------------

using IndexSet = std::set<std::size_t>;
using IndexSets = std::vector<IndexSet>;

// The vertices of each edge and the edges of each vertex.
struct Incidences {
    IndexSets edges;
    IndexSets vertices;
};
auto incidences_of(const Hypergraph& h) -> Incidences {
    Incidences out;
    for (const VertexList& e : h.edges()) {
        out.edges.emplace_back(std::from_range, e);
    }
    for (const auto& star : stars(h)) {
        out.vertices.emplace_back(std::from_range, star);
    }
    return out;
}
auto detach(IndexSets& from, IndexSets& other, std::size_t i) -> bool {
    const bool any = !from[i].empty();
    for (const std::size_t j : from[i]) {
        other[j].erase(i);
    }
    from[i].clear();
    return any;
}
auto nothing_left(const Incidences& h) -> bool { return std::ranges::all_of(h.edges, &IndexSet::empty); }

// Takes away the sets with at most one member and all but one of equal ones; says whether there were any.
auto thinned(IndexSets& some, IndexSets& other) -> bool {
    bool any = false;
    std::set<IndexSet> seen;
    for (std::size_t i = 0; i < some.size(); ++i) {
        if (some[i].size() <= 1 || !seen.insert(some[i]).second) {
            any = detach(some, other, i) || any;
        }
    }
    return any;
}
auto is_gamma_acyclic(Incidences h) -> bool {
    bool more = true;
    while (more) {
        const bool edges = thinned(h.edges, h.vertices);
        const bool vertices = thinned(h.vertices, h.edges);
        more = edges || vertices;
    }
    return nothing_left(h);
}
// A vertex whose edges contain each other in a row can go; the hypergraph is beta-acyclic if all can (Brouwer and
// Kolen).
auto is_beta_acyclic(Incidences h) -> bool {
    const auto in_a_row = [&](std::size_t v) {
        std::vector<std::size_t> at(std::from_range, h.vertices[v]);
        std::ranges::sort(at, {}, [&](std::size_t e) { return h.edges[e].size(); });
        const auto apart = [&](std::size_t a, std::size_t b) { return !std::ranges::includes(h.edges[b], h.edges[a]); };
        return std::ranges::adjacent_find(at, apart) == at.end();
    };
    bool more = true;
    while (more) {
        more = false;
        for (std::size_t v = 0; v < h.vertices.size(); ++v) {
            if (!h.vertices[v].empty() && in_a_row(v)) {
                more = detach(h.vertices, h.edges, v) || more;
            }
        }
    }
    return nothing_left(h);
}

// ---- Colours ---------------------------------------------------------------------------------------------------

// Vertices of many edges first; an edge is looked at when its last vertex gets a colour.
class ColourSearch {
public:
    ColourSearch(const Hypergraph& h, std::size_t k) : k_(k), order_(std::from_range, std::views::iota(Vertex{0}, h.vertex_count())), ending_(h.vertex_count()) {
        const auto degree = hypergraph_degrees(h);
        std::ranges::stable_sort(order_, std::greater{}, [&](Vertex v) { return degree[v]; });
        std::vector<std::size_t> place(order_.size(), 0);
        for (std::size_t i = 0; i < order_.size(); ++i) {
            place[order_[i]] = i;
        }
        for (const VertexList& e : h.edges()) {
            auto places = e | std::views::transform([&](Vertex v) { return place[v]; }) | std::ranges::to<std::vector<std::size_t>>();
            std::ranges::sort(places);
            const std::size_t last = places.back();
            places.pop_back();
            ending_[last].push_back(std::move(places));
        }
    }

    [[nodiscard]] auto is_complete(const PartialSolution& colours) const -> bool { return colours.size() == order_.size(); }
    // New colours are all alike: only the first of them is tried.
    [[nodiscard]] auto choices(const PartialSolution& colours) const -> std::vector<std::int64_t> {
        std::vector<std::int64_t> free;
        if (is_complete(colours)) {
            return free;
        }
        std::set<std::int64_t> barred;
        for (const auto& others : ending_[colours.size()]) {
            const std::int64_t first = colours[others.front()];
            if (std::ranges::all_of(others, [&](std::size_t i) { return colours[i] == first; })) {
                barred.insert(first);
            }
        }
        const std::int64_t used = colours.empty() ? 0 : std::ranges::max(colours) + 1;
        for (std::int64_t c = 0; c <= used && std::cmp_less(c, k_); ++c) {
            if (!barred.contains(c)) {
                free.push_back(c);
            }
        }
        return free;
    }
    [[nodiscard]] auto by_vertex(const PartialSolution& colours) const -> std::vector<std::size_t> {
        std::vector<std::size_t> out(order_.size(), 0);
        for (const auto& [v, c] : std::views::zip(order_, colours)) {
            out[v] = static_cast<std::size_t>(c);
        }
        return out;
    }

private:
    std::size_t k_;
    VertexList order_;
    std::vector<std::vector<std::vector<std::size_t>>> ending_;  // the places of the other vertices of such edges
};

}  // namespace

// ---- The class ------------------------------------------------------------------------------------------------

auto Hypergraph::make(std::size_t vertex_count, std::vector<VertexList> edges) -> Result<Hypergraph> {
    const std::size_t incidences = std::ranges::fold_left(edges, edges.size(), [](std::size_t sum, const VertexList& e) { return sum + e.size(); });
    return require(vertex_count <= kMaxVertices && incidences <= kMaxIncidences, MathError::not_implemented)
        .and_then([&] {
            std::ranges::for_each(edges, [](VertexList& e) { std::ranges::sort(e); });
            const auto is_set = [&](const VertexList& e) { return (e.empty() || e.back() < vertex_count) && std::ranges::adjacent_find(e) == e.end(); };
            return require(std::ranges::all_of(edges, is_set));
        })
        .transform([&] {
            Hypergraph h;
            h.vertices_ = vertex_count;
            h.edges_ = std::move(edges);
            return h;
        });
}
auto Hypergraph::of_graph(const Graph& g) -> Result<Hypergraph> {
    std::vector<VertexList> edges;
    for (const Edge& e : g.edges()) {
        edges.push_back(e.from == e.to ? VertexList{e.from} : VertexList{e.from, e.to});
    }
    return make(g.vertex_count(), std::move(edges));
}
auto Hypergraph::vertex_count() const noexcept -> std::size_t { return vertices_; }
auto Hypergraph::edge_count() const noexcept -> std::size_t { return edges_.size(); }
auto Hypergraph::edges() const noexcept -> std::span<const VertexList> { return edges_; }
auto Hypergraph::to_string() const -> std::string {
    const auto braced = [](const std::vector<std::string>& items) { return "{" + (items | std::views::join_with(std::string{", "}) | std::ranges::to<std::string>()) + "}"; };
    std::vector<std::string> sets;
    for (const VertexList& e : edges_) {
        sets.push_back(braced(e | std::views::transform([](Vertex v) { return std::to_string(v); }) | std::ranges::to<std::vector<std::string>>()));
    }
    return std::format("n={} {}", vertices_, braced(sets));
}

auto complete_hypergraph(std::size_t n, std::size_t k) -> Result<Hypergraph> {
    return require(k <= n)
        .and_then([&] { return require(n <= Hypergraph::kMaxVertices, MathError::not_implemented); })
        .and_then([&] {
            // C(n, k), by the smaller of k and n - k, as far as it matters.
            std::size_t count = 1;
            for (std::size_t i = 0; i < std::min(k, n - k) && count <= Hypergraph::kMaxIncidences; ++i) {
                count = count * (n - i) / (i + 1);
            }
            return require(count <= Hypergraph::kMaxIncidences / (k + 1), MathError::not_implemented);
        })
        .and_then([&] { return generation::combinations_of(n, k); })
        .and_then([&](const auto& subsets) {
            std::vector<VertexList> edges;
            for (const auto& s : subsets) {
                edges.emplace_back(std::from_range, s);
            }
            return Hypergraph::make(n, std::move(edges));
        });
}

// ---- Views ------------------------------------------------------------------------------------------------------

auto hypergraph_degrees(const Hypergraph& h) -> std::vector<std::size_t> {
    return stars(h) | std::views::transform([](const auto& star) { return star.size(); }) | std::ranges::to<std::vector<std::size_t>>();
}
auto uniform_size(const Hypergraph& h) -> std::optional<std::size_t> {
    const auto edges = h.edges();
    const bool uniform = !edges.empty() && std::ranges::all_of(edges, [&](const VertexList& e) { return e.size() == edges.front().size(); });
    return uniform ? std::optional{edges.front().size()} : std::nullopt;
}
auto is_linear(const Hypergraph& h) -> bool {
    // Two edges with two common vertices are a cycle of four in the incidence graph. The node of it with the
    // greatest degree reaches the opposite one twice (Chiba and Nishizeki).
    auto at = lists(h);
    for (VertexList& e : at) {
        std::ranges::for_each(e, [&](Vertex& v) { v += h.edge_count(); });
    }
    at.append_range(stars(h));
    std::vector<std::size_t> order(std::from_range, std::views::iota(std::size_t{0}, at.size()));
    std::ranges::stable_sort(order, std::greater{}, [&](std::size_t x) { return at[x].size(); });
    std::vector<std::size_t> rank(at.size(), 0);
    for (std::size_t i = 0; i < order.size(); ++i) {
        rank[order[i]] = i;
    }
    std::vector<std::size_t> reached(at.size(), at.size());
    for (const std::size_t top : order) {
        const auto later = [&](std::size_t x) { return rank[x] > rank[top]; };
        for (const std::size_t between : at[top] | std::views::filter(later)) {
            for (const std::size_t opposite : at[between] | std::views::filter(later)) {
                if (std::exchange(reached[opposite], top) == top) {
                    return false;
                }
            }
        }
    }
    return true;
}
auto dual_hypergraph(const Hypergraph& h) -> Result<Hypergraph> { return Hypergraph::make(h.edge_count(), stars(h)); }
auto incidence_graph(const Hypergraph& h) -> Result<Graph> {
    std::vector<Edge> edges;
    for (std::size_t e = 0; e < h.edge_count(); ++e) {
        for (const Vertex v : h.edges()[e]) {
            edges.push_back({v, h.vertex_count() + e});
        }
    }
    return Graph::make(h.vertex_count() + h.edge_count(), std::move(edges));
}
auto section_graph(const Hypergraph& h) -> Result<Graph> { return graph_operations::intersection_graph(stars(h)); }
auto edge_intersection_graph(const Hypergraph& h) -> Result<Graph> {
    return graph_operations::intersection_graph(lists(h)).and_then([&](const Graph& g) {
        std::vector<Edge> edges(std::from_range, g.edges());
        for (Edge& e : edges) {
            VertexList common;
            std::ranges::set_intersection(h.edges()[e.from], h.edges()[e.to], std::back_inserter(common));
            e.weight = static_cast<std::int64_t>(common.size());
        }
        return Graph::make(g.vertex_count(), std::move(edges));
    });
}
auto trace_on(const Hypergraph& h, std::span<const Vertex> set) -> Result<Hypergraph> {
    std::map<Vertex, Vertex> name;
    for (const Vertex v : set) {
        name.try_emplace(v, name.size());
    }
    return require(name.size() == set.size() && (name.empty() || name.rbegin()->first < h.vertex_count())).and_then([&] {
        std::vector<VertexList> edges;
        for (const VertexList& e : h.edges()) {
            VertexList part;
            for (const Vertex v : e) {
                if (const auto at = name.find(v); at != name.end()) {
                    part.push_back(at->second);
                }
            }
            if (!part.empty()) {
                edges.push_back(std::move(part));
            }
        }
        return Hypergraph::make(set.size(), std::move(edges));
    });
}
auto minimal_edges(const Hypergraph& h) -> Result<Hypergraph> {
    return family_of(h).and_then([](const Family& f) { return f.minimal(); }).and_then(hypergraph_of);
}
auto hypergraph_components(const Hypergraph& h) -> Result<Components> {
    return incidence_graph(h).and_then([](const Graph& g) { return connected_components(g); }).transform([&](Components c) {
        // Empty edges are components without a vertex, and come after the others.
        c.label.resize(h.vertex_count());
        c.count = c.label.empty() ? 0 : std::ranges::max(c.label) + 1;
        return c;
    });
}

// ---- Transversals, packings and colours --------------------------------------------------------------------------

auto minimal_transversals(const Hypergraph& h) -> Result<Hypergraph> {
    return family_of(h).and_then([](const Family& f) { return f.hitting_sets(); }).and_then(hypergraph_of);
}

auto minimum_transversal(const Hypergraph& h, std::uint64_t node_budget) -> Result<VertexSubset> {
    // Each vertex covers its edges.
    return require(std::ranges::none_of(h.edges(), &VertexList::empty))
        .and_then([&] { return minimum_set_cover(h.edge_count(), stars(h), std::vector<std::int64_t>(h.vertex_count(), 1), node_budget); })
        .and_then([](const Optimum& best) {
            const PartialSolution chosen = best.solution.value_or(PartialSolution{});
            return require(best.solution.has_value(), MathError::not_converged).transform([&] {
                return VertexSubset{.vertices = chosen | std::views::transform([](std::int64_t v) { return static_cast<Vertex>(v); }) | std::ranges::to<VertexList>(),
                                    .bound = static_cast<std::size_t>(best.lower_bound.value_or(0))};
            });
        });
}

auto maximum_packing(const Hypergraph& h, std::uint64_t node_budget) -> Result<VertexSubset> {
    return require(h.edge_count() <= 1024, MathError::not_implemented)
        .and_then([&] { return graph_operations::intersection_graph(lists(h)); })
        .and_then([&](const Graph& g) { return maximum_independent_set(g, node_budget); });
}

auto hypergraph_colouring(const Hypergraph& h, std::size_t k, std::uint64_t node_budget) -> Result<std::optional<std::vector<std::size_t>>> {
    using Answer = std::optional<std::vector<std::size_t>>;
    return require(h.vertex_count() <= 1024, MathError::not_implemented).and_then([&]() -> Result<Answer> {
        if (std::ranges::any_of(h.edges(), [](const VertexList& e) { return e.size() < 2; })) {
            return Answer{};
        }
        const ColourSearch search(h, k);
        const BacktrackProblem problem{.choices = [&](const PartialSolution& c) { return search.choices(c); },
                                       .accepts = [&](const PartialSolution& c) { return search.is_complete(c); }};
        return backtrack(problem, {.solutions = 1, .nodes = node_budget}).and_then([&](const Enumeration<PartialSolution>& found) {
            return require(found.count > 0 || found.stop == SearchStop::exhausted, MathError::not_converged).transform([&] {
                return found.solutions.empty() ? Answer{} : Answer{search.by_vertex(found.solutions.front())};
            });
        });
    });
}

// ---- Cycles -------------------------------------------------------------------------------------------------------

auto acyclicity(const Hypergraph& h) -> Result<Acyclicity> {
    const auto heaviest_forest = [](const Graph& g) {
        std::vector<Edge> edges(std::from_range, g.edges());
        for (Edge& e : edges) {
            e.weight = -e.weight;
        }
        return Graph::make(g.vertex_count(), std::move(edges)).and_then([](const Graph& turned) { return minimum_spanning_forest(turned); });
    };
    return require(h.vertex_count() <= 512 && h.edge_count() <= 512, MathError::not_implemented)
        .and_then([&] { return zip_results(edge_intersection_graph(h), incidence_graph(h)); })
        .and_then(unpacked([&](const Graph& common, const Graph& incidence) {
            return zip_results(heaviest_forest(common), connected_components(incidence)).transform(unpacked([&](const SpanningForest& forest, const Components& c) {
                Acyclicity a;
                a.berge = incidence.edge_count() + c.count == incidence.vertex_count();
                a.gamma = is_gamma_acyclic(incidences_of(h));
                a.beta = is_beta_acyclic(incidences_of(h));
                // A vertex of d edges is on at most d - 1 links of a forest, and on so many exactly if they connect its
                // edges (Bernstein and Goodman).
                const std::size_t most = std::ranges::fold_left(hypergraph_degrees(h), std::size_t{0}, [](std::size_t sum, std::size_t d) { return sum + (d == 0 ? 0 : d - 1); });
                a.alpha = std::cmp_equal(-forest.weight, most);
                for (const EdgeId e : forest.edges | std::views::take(a.alpha ? forest.edges.size() : 0)) {
                    a.join_tree.emplace_back(common.edges()[e].from, common.edges()[e].to);
                }
                return a;
            }));
        }));
}

// ---- Symmetry ------------------------------------------------------------------------------------------------------

auto canonical_hypergraph(const Hypergraph& h, std::uint64_t node_budget) -> Result<Hypergraph> {
    return incidence_graph(h)
        .and_then([&](const Graph& g) { return graph_symmetry::canonical_form(g, symmetry_options(h, node_budget)); })
        .and_then([&](const graph_symmetry::CanonicalForm& form) {
            // The vertices and the edges, each counted in the order of the form.
            std::vector<std::size_t> number;
            std::array<std::size_t, 2> count{};
            for (const std::size_t colour : form.colours) {
                number.push_back(count[colour]++);
            }
            std::vector<VertexList> edges(h.edge_count());
            for (const Edge& e : form.graph.edges()) {
                const auto [v, set] = form.colours[e.from] == 0 ? std::pair{e.from, e.to} : std::pair{e.to, e.from};
                edges[number[set]].push_back(number[v]);
            }
            std::ranges::for_each(edges, [](VertexList& e) { std::ranges::sort(e); });
            std::ranges::sort(edges);
            return Hypergraph::make(h.vertex_count(), std::move(edges));
        });
}

auto hypergraph_symmetry_order(const Hypergraph& h, std::uint64_t node_budget) -> Result<BigInt> {
    return incidence_graph(h)
        .and_then([&](const Graph& g) { return graph_symmetry::automorphisms(g, symmetry_options(h, node_budget)); })
        .and_then([&](const graph_symmetry::Symmetries& s) {
            // Equal edges can also be exchanged among themselves.
            std::map<VertexList, std::int64_t> times;
            BigInt exchanges = BigInt::from_i64(1);
            for (const VertexList& e : h.edges()) {
                exchanges = exchanges.multiply(BigInt::from_i64(++times[e]));
            }
            return s.order.divide(exchanges);
        });
}

}  // namespace nimblecas::hypergraphs
