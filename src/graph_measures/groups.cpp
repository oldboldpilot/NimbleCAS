// NimbleCAS measures of networks: communities and cohesive groups.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_measures;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bitset;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_operations;

namespace nimblecas::graph_measures {
namespace {

using Groups = std::vector<std::vector<Vertex>>;
using Word = std::uint32_t;  // a set of at most 20 vertices

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}

auto bit(std::size_t i) -> Word { return Word{1} << i; }
auto members_of(Word set) -> std::vector<Vertex> {
    std::vector<Vertex> out;
    for (Word rest = set; rest != 0; rest &= rest - 1) {
        out.push_back(static_cast<Vertex>(std::countr_zero(rest)));
    }
    return out;
}
auto joined_words(const Graph& g) -> std::vector<Word> {
    std::vector<Word> near(g.vertex_count(), 0);
    for (const Edge& e : g.edges()) {
        if (e.from != e.to) {
            near[e.from] |= bit(e.to);
            near[e.to] |= bit(e.from);
        }
    }
    return near;
}

// Whether every member reaches the others over at most k edges between members.
auto is_club(const std::vector<Word>& near, Word set, std::size_t k) -> bool {
    return std::ranges::all_of(members_of(set), [&](Vertex v) {
        Word seen = bit(v);
        Word front = seen;
        for (std::size_t step = 0; step < k && front != 0; ++step) {
            Word next = 0;
            for (const Vertex w : members_of(front)) {
                next |= near[w];
            }
            front = next & set & ~seen;
            seen |= front;
        }
        return seen == set;
    });
}
auto is_plex(const std::vector<Word>& near, Word set, std::size_t k) -> bool {
    return std::ranges::all_of(members_of(set), [&](Vertex v) { return static_cast<std::size_t>(std::popcount(set & ~near[v])) <= k; });
}

// All good sets that are in no other one: `covered` marks what is inside of a good set, from the large sets down.
template <class Good>
auto greatest_sets(std::size_t n, std::size_t limit, Good good) -> Result<Groups> {
    std::vector<std::uint8_t> covered(std::size_t{1} << n, 0);
    Groups out;
    for (Word set = bit(n) - 1; set != 0; --set) {
        // The sets that contain this one are greater numbers, so all is known about them.
        const bool inside = covered[set] != 0;
        const bool own = !inside && good(set);
        if (own) {
            out.push_back(members_of(set));
            if (out.size() > limit) {
                return std::unexpected(MathError::not_converged);
            }
        }
        if (own || inside) {
            for (const Vertex v : members_of(set)) {
                covered[set & ~bit(v)] = 1;
            }
        }
    }
    std::ranges::sort(out);
    return out;
}

auto without_edge(const std::vector<Edge>& edges, EdgeId id) -> std::vector<Edge> {
    std::vector<Edge> out = edges;
    out.erase(std::next(out.begin(), static_cast<std::ptrdiff_t>(id)));
    return out;
}

// The weight of the edges between a set and the rest.
auto boundary(const Graph& g, const Bitset& set) -> std::int64_t {
    return std::ranges::fold_left(g.edges(), std::int64_t{0}, [&](std::int64_t sum, const Edge& e) { return sum + (set.test(e.from) != set.test(e.to) ? e.weight : 0); });
}

}  // namespace

auto divisive_communities(const Graph& g) -> Result<Communities> {
    struct State {
        std::vector<Edge> edges;
        std::optional<Communities> best;
        std::size_t parts{};
        bool done{};
    };
    // The division by the edges that are left, if it is a new one.
    const auto look = [&](State s) {
        return Graph::make(g.vertex_count(), s.edges).and_then([](const Graph& left) { return connected_components(left); }).and_then([&](const Components& c) -> Result<State> {
            if (std::exchange(s.parts, c.count) == c.count) {
                return s;
            }
            return modularity(g, c.label).transform([&](double value) {
                if (!s.best || value > s.best->modularity) {
                    s.best = Communities{.parts = c, .modularity = value};
                }
                return std::move(s);
            });
        });
    };
    const auto cut = [&](State s) {
        if (s.edges.empty()) {
            s.done = true;
            return Result<State>{std::move(s)};
        }
        return Graph::make(g.vertex_count(), s.edges).and_then([](const Graph& left) { return edge_betweenness(left); }).and_then([&](const std::vector<double>& between) {
            // The first of those that are the greatest but for rounding.
            const double most = std::ranges::max(between);
            const auto first = std::ranges::find_if(between, [most](double x) { return x >= most * (1.0 - 1e-12); });
            s.edges = without_edge(s.edges, static_cast<EdgeId>(std::ranges::distance(between.begin(), first)));
            return look(std::move(s));
        });
    };
    return require(!g.is_directed())
        .and_then([&] { return require(g.vertex_count() <= 4096 && g.edge_count() <= 1024, MathError::not_implemented); })
        .and_then([&] { return look({.edges = {std::from_range, g.edges()}, .best = std::nullopt, .parts = 0, .done = false}); })
        .and_then([&](State s) { return try_while(std::move(s), [](const State& x) { return !x.done; }, cut); })
        .and_then([](const State& s) { return s.best ? Result<Communities>{*s.best} : std::unexpected(MathError::domain_error); });
}

auto percolation_communities(const Graph& g, std::size_t k) -> Result<Groups> {
    return require(!g.is_directed() && k >= 2).and_then([&] { return maximal_cliques(g, 5'000); }).and_then([&](Groups cliques) {
        std::erase_if(cliques, [k](const auto& c) { return c.size() < k; });
        // Two cliques have common k-cliques that are neighbours exactly if they share k - 1 vertices.
        std::vector<Edge> near;  // enough of these pairs to connect the communities
        std::vector<std::size_t> group(std::from_range, std::views::iota(std::size_t{0}, cliques.size()));
        for (std::size_t i = 0; i < cliques.size(); ++i) {
            for (std::size_t j = 0; j < i; ++j) {
                if (group[i] == group[j]) {
                    continue;
                }
                std::vector<Vertex> common;
                std::ranges::set_intersection(cliques[i], cliques[j], std::back_inserter(common));
                if (common.size() + 1 >= k) {
                    near.push_back({j, i});
                    std::ranges::replace(group, std::size_t{group[i]}, std::size_t{group[j]});
                }
            }
        }
        return Graph::make(cliques.size(), std::move(near)).and_then([](const Graph& h) { return connected_components(h); }).transform([&](const Components& c) {
            std::vector<std::set<Vertex>> united(c.count);
            for (std::size_t i = 0; i < cliques.size(); ++i) {
                united[c.label[i]].insert_range(cliques[i]);
            }
            Groups out;
            for (const auto& set : united) {
                out.emplace_back(std::from_range, set);
            }
            std::ranges::sort(out);
            return out;
        });
    });
}

auto cohesive_groups(const Graph& g, std::size_t k, CohesiveGroup kind, std::size_t limit) -> Result<Groups> {
    const std::size_t n = g.vertex_count();
    const bool by_sets = kind == CohesiveGroup::club || kind == CohesiveGroup::plex;
    return require(!g.is_directed() && k > 0).and_then([&] { return require(n <= (by_sets ? 20 : 4096), MathError::not_implemented); }).and_then([&]() -> Result<Groups> {
        if (by_sets) {
            const auto near = joined_words(g);
            return greatest_sets(n, limit, [&](Word set) { return kind == CohesiveGroup::club ? is_club(near, set, k) : is_plex(near, set, k); });
        }
        return graph_operations::graph_power(g, k).and_then([&](const Graph& power) { return maximal_cliques(power, limit); }).and_then([&](Groups groups) -> Result<Groups> {
            if (kind == CohesiveGroup::distance_clique) {
                return groups;
            }
            return try_transform(groups, [&](const std::vector<Vertex>& group) {
                       return graph_operations::induced_subgraph(g, group).and_then([](const graph_operations::GraphPart& part) { return distance_summary(part.graph); }).transform([&](const DistanceSummary& s) {
                           return s.diameter.has_value() && std::cmp_less_equal(s.diameter.value_or(0), k);
                       });
                   })
                .transform([&](const std::vector<bool>& fine) {
                    Groups clans;
                    for (std::size_t i = 0; i < groups.size(); ++i) {
                        if (fine[i]) {
                            clans.push_back(groups[i]);
                        }
                    }
                    return clans;
                });
        });
    });
}

auto closed_groups(const Graph& g) -> Result<Groups> {
    const std::size_t n = g.vertex_count();
    // Whether every part of the set has more edges to its outside than the set: the smallest cut between a member and all that is
    // outside together with another member.
    const auto is_closed = [&](const Bitset& set) {
        const auto members = set.set_bits();
        const std::int64_t own = boundary(g, set);
        std::vector<std::pair<Vertex, Vertex>> pairs;
        for (const Vertex u : members) {
            for (const Vertex v : members) {
                if (u != v) {
                    pairs.emplace_back(u, v);
                }
            }
        }
        return try_find_first(pairs, [&](const std::pair<Vertex, Vertex>& p) {
                   // The outside becomes a part of the second member.
                   std::vector<Edge> edges;
                   for (const Edge& e : g.edges()) {
                       const auto moved = [&](Vertex x) { return set.test(x) ? x : p.second; };
                       edges.push_back({moved(e.from), moved(e.to), e.weight});
                   }
                   return Graph::make(n, std::move(edges)).and_then([&](const Graph& h) { return max_flow(h, p.first, p.second); }).transform([&](const MaxFlow& f) {
                       return f.value <= own ? std::optional{true} : std::nullopt;
                   });
               })
            .transform([](const std::optional<bool>& smaller) { return !smaller.has_value(); });
    };
    // No sum of weights can overflow.
    std::int64_t left = kMaxTotalWeight;
    const bool small = std::ranges::all_of(g.edges(), [&](const Edge& e) { return e.weight < 0 || (left = e.weight > left ? -1 : left - e.weight) >= 0; });
    return require(!g.is_directed()).and_then([&] { return require(n <= 64, MathError::not_implemented); }).and_then([&] { return require(small, MathError::overflow); }).and_then([&]() -> Result<Groups> {
        if (n < 2) {
            return Groups{};
        }
        return gomory_hu_tree(g).and_then([&](const Graph& tree) {
            // Members of such a set have more edge-disjoint routes between them than the set has edges to its outside, so it is a
            // part that stays when the light edges of the tree are taken away.
            std::set<std::int64_t> levels;
            for (const Edge& e : tree.edges()) {
                levels.insert(e.weight);
            }
            return try_transform(levels, [&](std::int64_t level) {
                       std::vector<Edge> heavy(std::from_range, tree.edges());
                       std::erase_if(heavy, [level](const Edge& e) { return e.weight < level; });
                       return Graph::make(n, std::move(heavy)).and_then([](const Graph& h) { return connected_components(h); });
                   })
                .and_then([&](const std::vector<Components>& divisions) {
                    std::set<std::vector<Vertex>> candidates;
                    for (const Components& c : divisions) {
                        Groups parts(c.count);
                        for (Vertex v = 0; v < n; ++v) {
                            parts[c.label[v]].push_back(v);
                        }
                        for (auto& part : parts) {
                            if (part.size() > 1 && part.size() < n) {
                                candidates.insert(std::move(part));
                            }
                        }
                    }
                    Groups out;
                    return try_for_each(candidates, [&](const std::vector<Vertex>& candidate) {
                               Bitset set(n);
                               for (const Vertex v : candidate) {
                                   set.set(v);
                               }
                               return is_closed(set).transform([&](bool closed) {
                                   if (closed) {
                                       out.push_back(candidate);
                                   }
                               });
                           })
                        .transform([&] { return std::move(out); });
                });
        });
    });
}

}  // namespace nimblecas::graph_measures
