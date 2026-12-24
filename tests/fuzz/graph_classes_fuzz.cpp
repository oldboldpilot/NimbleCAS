// Fuzz tests for nimblecas.graph_classes (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A model must make the graph again; where there is none, all models of a small graph are tried, or the subgraphs that are forbidden
// are looked for. Perfect graphs are tested by their definition.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.fuzz_graphs;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_classes;
import nimblecas.graph_operations;
import nimblecas.named_graphs;

using namespace nimblecas;
using namespace nimblecas::graph_classes;
using fuzz::built;
using fuzz::checked;
using fuzz::verdict;

namespace {

using Pairs = std::set<std::pair<Vertex, Vertex>>;

auto index(std::int64_t v) -> std::size_t { return static_cast<std::size_t>(v); }
// Both orders of each pair that is joined.
auto pairs_of(const Graph& g) -> Pairs {
    Pairs out;
    for (const Edge& e : g.edges()) {
        if (e.from != e.to) {
            out.insert({{e.from, e.to}, {e.to, e.from}});
        }
    }
    return out;
}
auto numbers(std::size_t n) -> std::vector<std::size_t> { return {std::from_range, std::views::iota(std::size_t{0}, n)}; }

// Graphs of all these classes, some with one pair changed, and any other ones.
auto of_a_class(std::size_t most) -> fuzz::Domain<Graph> {
    const auto any = fuzz::graphs({.most_vertices = most, .most_edges = 2 * most});
    return {.draw = [=](fuzz::Source& s) {
        const std::size_t n = 1 + s.below(most);
        const std::uint64_t seed = s.bits();
        const auto order = fuzz::permutation_of(n, seed);
        std::vector<std::pair<std::int64_t, std::int64_t>> intervals;
        std::vector<bool> joined;
        std::vector<Edge> arrows;
        for (std::size_t i = 0; i < n; ++i) {
            const auto first = static_cast<std::int64_t>(s.below(2 * n));
            const auto length = static_cast<std::int64_t>(s.below(n));
            intervals.emplace_back(first, first + length);
            joined.push_back(s.chance(0.5));
            for (std::size_t j = 0; j < i; ++j) {
                if (s.chance(0.3)) {
                    arrows.push_back({j, i});
                }
            }
        }
        Graph g = any.draw(s);
        switch (s.below(5)) {
            case 0: g = built(named_graphs::interval_graph(intervals)); break;
            case 1: g = built(named_graphs::permutation_graph(order)); break;
            case 2: g = built(named_graphs::threshold_graph(joined)); break;
            case 3:
                g = built(Graph::make(n, arrows, Directedness::directed).and_then([](const Graph& d) { return transitive_closure(d); }).and_then([n](const auto& reaches) {
                    return graph_operations::relation_graph(n, [&](Vertex u, Vertex v) { return reaches[u][v] != 0 || reaches[v][u] != 0; });
                }));
                break;
            default: break;
        }
        const std::size_t size = g.vertex_count();
        g = fuzz::shuffled(g, fuzz::permutation_of(size, seed), seed);
        if (size > 1 && s.chance(0.3)) {
            const Vertex u = s.below(size);
            const Vertex v = (u + 1 + s.below(size - 1)) % size;
            const Graph one = built(Graph::make(size, {{u, v}}));
            g = built(graph_operations::graph_symmetric_difference(g, one));
        }
        return g;
    }, .simpler = fuzz::simpler_graphs};
}

auto oriented(const Graph& g) -> fuzz::Verdict {
    const Pairs joined = pairs_of(g);
    const std::vector<std::pair<Vertex, Vertex>> once(std::from_range, joined | std::views::filter([](const auto& p) { return p.first < p.second; }));
    const auto is_transitive = [](const Pairs& arrows) {
        return std::ranges::all_of(arrows, [&](const auto& a) { return std::ranges::all_of(arrows, [&](const auto& b) { return a.second != b.first || arrows.contains({a.first, b.second}); }); });
    };
    return checked([&](const std::optional<Graph>& found) -> fuzz::Verdict {
        if (found) {
            Pairs arrows;
            for (const Edge& e : found->edges()) {
                arrows.emplace(e.from, e.to);
            }
            return verdict(found->is_directed() && arrows.size() == once.size() && found->edge_count() == once.size() && pairs_of(*found) == joined && is_transitive(arrows), "not a transitive orientation");
        }
        for (std::size_t mask = 0; mask < std::size_t{1} << once.size(); ++mask) {
            Pairs arrows;
            for (std::size_t i = 0; i < once.size(); ++i) {
                arrows.insert((mask >> i & 1U) != 0 ? once[i] : std::pair{once[i].second, once[i].first});
            }
            if (is_transitive(arrows)) {
                return "there is an orientation";
            }
        }
        return fuzz::pass();
    }, transitive_orientation(g));
}

auto permuted(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const Pairs joined = pairs_of(g);
    const auto fits = [&](const std::vector<std::size_t>& place, const std::vector<std::size_t>& second) {
        for (Vertex u = 0; u < n; ++u) {
            for (Vertex v = 0; v < u; ++v) {
                if (((place[u] < place[v]) != (second[u] < second[v])) != joined.contains({u, v})) {
                    return false;
                }
            }
        }
        return true;
    };
    return checked([&](const std::optional<PermutationModel>& m) -> fuzz::Verdict {
        if (m) {
            return checked([&](const Graph& h, const Graph& mine) { return verdict(pairs_of(h) == pairs_of(mine), "the model gives another graph"); }, named_graphs::permutation_graph(m->order), graph_operations::renamed_graph(g, m->place));
        }
        auto place = numbers(n);
        do {
            auto second = numbers(n);
            do {
                if (fits(place, second)) {
                    return "there is a model";
                }
            } while (std::ranges::next_permutation(second).found);
        } while (std::ranges::next_permutation(place).found);
        return fuzz::pass();
    }, permutation_model(g));
}

auto in_a_row(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const Pairs joined = pairs_of(g);
    return checked([&](const std::optional<std::vector<std::pair<std::int64_t, std::int64_t>>>& m) -> fuzz::Verdict {
        if (m) {
            return checked([&](const Graph& h) { return verdict(h.vertex_count() == n && pairs_of(h) == joined, "the intervals give another graph"); }, named_graphs::interval_graph(*m));
        }
        // An interval graph has at most n maximal cliques, so ends below n are enough.
        std::vector<std::pair<std::size_t, std::size_t>> chosen;
        const auto place = [&](const auto& self) -> bool {
            const Vertex v = chosen.size();
            if (v == n) {
                return true;
            }
            for (std::size_t first = 0; first < n; ++first) {
                for (std::size_t last = first; last < n; ++last) {
                    const bool fine = std::ranges::all_of(std::views::iota(Vertex{0}, v), [&](Vertex u) { return (std::max(first, chosen[u].first) <= std::min(last, chosen[u].second)) == joined.contains({u, v}); });
                    if (fine) {
                        chosen.emplace_back(first, last);
                        if (self(self)) {
                            return true;
                        }
                        chosen.pop_back();
                    }
                }
            }
            return false;
        };
        return verdict(!place(place), "there are intervals");
    }, interval_model(g));
}

auto divided(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const Pairs joined = pairs_of(g);
    const auto is_split = [&](std::size_t clique) {
        const auto in = [&](Vertex v) { return (clique >> v & 1U) != 0; };
        for (Vertex u = 0; u < n; ++u) {
            for (Vertex v = 0; v < u; ++v) {
                if (in(u) == in(v) && in(u) != joined.contains({u, v})) {
                    return false;
                }
            }
        }
        return true;
    };
    return checked([&](const std::optional<SplitModel>& m, const Clique& greatest) -> fuzz::Verdict {
        if (m) {
            const std::size_t mask = std::ranges::fold_left(m->clique, std::size_t{0}, [](std::size_t s, Vertex v) { return s | std::size_t{1} << v; });
            std::vector<Vertex> all = m->clique;
            all.append_range(m->independent);
            std::ranges::sort(all);
            return verdict(is_split(mask) && all == numbers(n) && m->clique.size() == greatest.vertices.size() && std::ranges::is_sorted(m->clique) && std::ranges::is_sorted(m->independent), "not a greatest clique and the rest");
        }
        return verdict(std::ranges::none_of(std::views::iota(std::size_t{0}, std::size_t{1} << n), is_split), "it can be split");
    }, split_model(g), maximum_clique(g));
}

auto by_threshold(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const Pairs joined = pairs_of(g);
    return checked([&](const std::optional<ThresholdModel>& m) -> fuzz::Verdict {
        if (m) {
            std::vector<std::size_t> place(n, 0);
            for (std::size_t i = 0; i < m->order.size(); ++i) {
                place[m->order[i]] = i;
            }
            return checked([&](const Graph& h, const Graph& mine) { return verdict(m->order.size() == n && (n == 0 || !m->joined.front()) && pairs_of(h) == pairs_of(mine), "the model gives another graph"); }, named_graphs::threshold_graph(m->joined), graph_operations::renamed_graph(g, place));
        }
        // Edges a b and c d without edges a c and b d are what is forbidden.
        const bool forbidden = std::ranges::any_of(joined, [&](const auto& x) {
            return std::ranges::any_of(joined, [&](const auto& y) {
                const std::set<Vertex> four{x.first, x.second, y.first, y.second};
                return four.size() == 4 && !joined.contains({x.first, y.first}) && !joined.contains({x.second, y.second});
            });
        });
        return verdict(forbidden, "nothing forbids a model");
    }, threshold_model(g));
}

auto is_hole(const Pairs& joined, const std::vector<Vertex>& hole) -> bool {
    const std::size_t k = hole.size();
    for (std::size_t i = 0; i < k; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            const bool next = i == j + 1 || (j == 0 && i + 1 == k);
            if (hole[i] == hole[j] || joined.contains({hole[i], hole[j]}) != next) {
                return false;
            }
        }
    }
    return k >= 5 && k % 2 == 1;
}
auto by_colours(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const auto numbers_of = [&](std::size_t mask) {
        std::vector<Vertex> some;
        for (Vertex v = 0; v < n; ++v) {
            if ((mask >> v & 1U) != 0) {
                some.push_back(v);
            }
        }
        return graph_operations::induced_subgraph(g, some).and_then([](const graph_operations::GraphPart& p) { return graph_operations::simple_graph(p.graph); }).and_then([](const Graph& h) { return zip_results(optimal_colouring(h), maximum_clique(h)); });
    };
    bool perfect = true;
    for (std::size_t mask = 1; mask < std::size_t{1} << n && perfect; ++mask) {
        perfect = numbers_of(mask).transform(unpacked([](const Colouring& c, const Clique& k) { return c.colours == k.vertices.size(); })).value_or(false);
    }
    return checked([&](const Perfection& p, const Graph& other, const std::optional<std::vector<Vertex>>& hole) -> fuzz::Verdict {
        if (p.perfect != perfect || (hole && !is_hole(pairs_of(g), *hole)) || (hole.has_value() != (!p.perfect && !p.in_complement))) {
            return "not perfect, or perfect";
        }
        return verdict(p.perfect ? p.hole.empty() : is_hole(pairs_of(p.in_complement ? other : g), p.hole), "not an odd hole");
    }, perfection(g), complement_graph(g), odd_hole(g));
}
// Rings with some more edges have holes.
auto rings() -> fuzz::Domain<Graph> {
    return {.draw = [](fuzz::Source& s) {
        const std::size_t n = 5 + s.below(4);
        std::vector<Edge> edges;
        for (Vertex v = 0; v < n; ++v) {
            edges.push_back({v, (v + 1) % n});
        }
        const std::size_t more = s.below(5);
        for (std::size_t i = 0; i < more; ++i) {
            const Vertex u = s.below(n);
            edges.push_back({u, s.below(n)});
        }
        const std::uint64_t seed = s.bits();
        const Graph g = fuzz::shuffled(built(Graph::make(n, std::move(edges))), fuzz::permutation_of(n, seed), seed);
        return s.chance(0.5) ? g : built(complement_graph(g));
    }, .simpler = fuzz::simpler_graphs};
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto any = fuzz::graphs({.most_vertices = 8, .most_edges = 14, .shape = fuzz::GraphShape::either, .fewest_vertices = 0});
    const auto budget = fuzz::mapped(integers(0, 80), [](std::int64_t v) { return static_cast<std::uint64_t>(index(v)); });
    return fuzz::Suite("nimblecas.graph_classes", 200)
        .function("transitive_orientation", transitive_orientation, any)
        .function("permutation_model", permutation_model, any)
        .function("interval_model", interval_model, any)
        .function("split_model", split_model, any)
        .function("threshold_model", threshold_model, any)
        .function("odd_hole", odd_hole, any, budget)
        .function("perfection", perfection, any, budget)
        .law("oriented", oriented, of_a_class(6))
        .law("permuted", permuted, of_a_class(5))
        .law("in_a_row", in_a_row, of_a_class(6))
        .law("divided", divided, of_a_class(9))
        .law("by_threshold", by_threshold, of_a_class(9))
        .law("by_colours", by_colours, of_a_class(7))
        .law("holes", by_colours, rings())
        .run();
}
