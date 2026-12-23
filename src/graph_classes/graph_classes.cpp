// NimbleCAS classes of graphs.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_classes;

import std;
import nimblecas.core;
import nimblecas.bitset;
import nimblecas.graph;
import nimblecas.graph_algorithms;

namespace nimblecas::graph_classes {
namespace {

using Rows = std::vector<Bitset>;
using Places = std::vector<std::size_t>;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto fits(const Graph& g) -> Result<void> {
    return require(!g.is_directed()).and_then([&] { return require(g.vertex_count() <= 512, MathError::not_implemented); });
}
auto rows_of(const Graph& g) -> Rows {
    Rows at(g.vertex_count(), Bitset(g.vertex_count()));
    for (const Edge& e : g.edges()) {
        if (e.from != e.to) {
            at[e.from].set(e.to);
            at[e.to].set(e.from);
        }
    }
    return at;
}
auto complement_rows(const Rows& at) -> Rows {
    Rows out(at.size(), Bitset(at.size()));
    for (Vertex v = 0; v < at.size(); ++v) {
        out[v].set_all();
        out[v].andnot_inplace(at[v]);
        out[v].reset(v);
    }
    return out;
}

// ---- Transitive orientation ----------------------------------------------------------------------------------------

// The edges that leave each vertex, or nothing. An edge a -> b forces a -> c if b and c are not joined, and c -> b if a and c are
// not. Such a class of edges is directed as a whole and taken out of the graph, then the next one (Golumbic).
auto oriented_rows(const Rows& at) -> std::optional<Rows> {
    const std::size_t n = at.size();
    Rows left = at;
    Rows out(n, Bitset(n));
    for (Vertex start = 0; start < n; ++start) {
        while (left[start].any()) {
            Rows own(n, Bitset(n));
            std::vector<std::pair<Vertex, Vertex>> queue;
            const auto force = [&](Vertex a, Vertex b) {
                if (!own[a].test(b)) {
                    own[a].set(b);
                    queue.emplace_back(a, b);
                }
            };
            force(start, left[start].first_set());
            while (!queue.empty()) {
                const auto [a, b] = queue.back();
                queue.pop_back();
                if (own[b].test(a)) {
                    return std::nullopt;
                }
                Bitset only_a = left[a];
                only_a.andnot_inplace(left[b]);
                only_a.reset(b);
                Bitset only_b = left[b];
                only_b.andnot_inplace(left[a]);
                only_b.reset(a);
                for (const Vertex c : only_a.set_bits()) {
                    force(a, c);
                }
                for (const Vertex c : only_b.set_bits()) {
                    force(c, b);
                }
            }
            for (Vertex a = 0; a < n; ++a) {
                out[a].or_inplace(own[a]);
                for (const Vertex b : own[a].set_bits()) {
                    left[a].reset(b);
                    left[b].reset(a);
                }
            }
        }
    }
    return out;
}

// The places of the vertices in an order in which all edges of both lead onward. Every two vertices are joined in one of them, so a
// vertex has as many before it as edges arrive.
auto places_in(const Rows& first, const Rows& second) -> Places {
    Places place(first.size(), 0);
    const auto count = [&](const Rows& rows) {
        for (const Bitset& row : rows) {
            for (const Vertex v : row.set_bits()) {
                ++place[v];
            }
        }
    };
    count(first);
    count(second);
    return place;
}
auto turned(const Rows& rows) -> Rows {
    Rows out(rows.size(), Bitset(rows.size()));
    for (Vertex v = 0; v < rows.size(); ++v) {
        for (const Vertex w : rows[v].set_bits()) {
            out[w].set(v);
        }
    }
    return out;
}

// ---- Odd holes --------------------------------------------------------------------------------------------------------

// Extends paths without other edges, from the smallest vertex of the hole on.
class HoleSearch {
public:
    HoleSearch(const Rows& at, std::uint64_t budget) : at_(at), left_(budget) {}

    [[nodiscard]] auto run() -> Result<std::optional<std::vector<Vertex>>> {
        struct Frame {
            Bitset untried;
            Bitset barred;  // joined to an inner vertex of the path, or smaller than the start
        };
        for (Vertex start = 0; start < at_.size(); ++start) {
            Bitset small(at_.size());
            for (Vertex v = 0; v <= start; ++v) {
                small.set(v);
            }
            std::vector<Vertex> path{start};
            std::vector<Frame> stack;
            const auto push = [&](Bitset barred) {
                Bitset untried = at_[path.back()];
                untried.andnot_inplace(barred);
                stack.push_back({.untried = std::move(untried), .barred = std::move(barred)});
            };
            push(small);
            while (!stack.empty()) {
                const Vertex next = stack.back().untried.first_set();
                if (next >= at_.size()) {
                    stack.pop_back();
                    path.pop_back();
                    continue;
                }
                stack.back().untried.reset(next);
                if (left_-- == 0) {
                    return std::unexpected(MathError::not_converged);
                }
                if (path.size() >= 2 && at_[next].test(start)) {
                    // A cycle without other edges; a longer path would have this one.
                    if (path.size() >= 4 && path.size() % 2 == 0) {
                        path.push_back(next);
                        return path;
                    }
                    continue;
                }
                Bitset barred = stack.back().barred;
                if (path.size() > 1) {
                    barred.or_inplace(at_[path.back()]);
                }
                barred.set(next);
                path.push_back(next);
                push(std::move(barred));
            }
        }
        return std::optional<std::vector<Vertex>>{};
    }

private:
    const Rows& at_;
    std::uint64_t left_;
};

}  // namespace

auto transitive_orientation(const Graph& g) -> Result<std::optional<Graph>> {
    return fits(g).and_then([&]() -> Result<std::optional<Graph>> {
        const auto rows = oriented_rows(rows_of(g));
        if (!rows) {
            return std::optional<Graph>{};
        }
        std::vector<Edge> edges;
        for (Vertex v = 0; v < rows->size(); ++v) {
            for (const Vertex w : (*rows)[v].set_bits()) {
                edges.push_back({v, w});
            }
        }
        return Graph::make(g.vertex_count(), std::move(edges), Directedness::directed).transform([](Graph h) { return std::optional{std::move(h)}; });
    });
}

auto permutation_model(const Graph& g) -> Result<std::optional<PermutationModel>> {
    return fits(g).transform([&]() -> std::optional<PermutationModel> {
        const Rows at = rows_of(g);
        const auto own = oriented_rows(at);
        const auto other = own ? oriented_rows(complement_rows(at)) : std::nullopt;
        if (!own || !other) {
            return std::nullopt;
        }
        // Two orders of the vertices that differ exactly for those that are joined.
        PermutationModel m{.place = places_in(*own, *other), .order = Places(at.size(), 0)};
        const Places second = places_in(turned(*own), *other);
        for (Vertex v = 0; v < at.size(); ++v) {
            m.order[m.place[v]] = second[v];
        }
        return m;
    });
}

auto interval_model(const Graph& g) -> Result<std::optional<std::vector<std::pair<std::int64_t, std::int64_t>>>> {
    using Answer = std::optional<std::vector<std::pair<std::int64_t, std::int64_t>>>;
    return fits(g).and_then([&] { return chordality(g); }).and_then([&](const Chordality& c) -> Result<Answer> {
        const auto apart = c.hole.empty() ? oriented_rows(complement_rows(rows_of(g))) : std::nullopt;
        if (!apart) {
            return Answer{};
        }
        return maximal_cliques(g).transform([&](std::vector<std::vector<Vertex>> cliques) -> Answer {
            // Two cliques have members that are not joined, and all edges of the complement between them lead the same way.
            const auto before = [&](const std::vector<Vertex>& a, const std::vector<Vertex>& b) {
                return std::ranges::any_of(a, [&](Vertex u) { return std::ranges::any_of(b, [&](Vertex v) { return (*apart)[u].test(v); }); });
            };
            std::ranges::sort(cliques, before);
            std::vector<std::pair<std::int64_t, std::int64_t>> out(g.vertex_count(), {-1, -1});
            for (std::size_t i = 0; i < cliques.size(); ++i) {
                const auto here = static_cast<std::int64_t>(i);
                for (const Vertex v : cliques[i]) {
                    out[v] = {out[v].first < 0 ? here : out[v].first, here};
                }
            }
            return out;
        });
    });
}

auto split_model(const Graph& g) -> Result<std::optional<SplitModel>> {
    return fits(g).transform([&]() -> std::optional<SplitModel> {
        const Rows at = rows_of(g);
        const auto degree = [&](Vertex v) { return at[v].count(); };
        std::vector<Vertex> order(std::from_range, std::views::iota(Vertex{0}, at.size()));
        std::ranges::stable_sort(order, std::greater{}, degree);
        // The clique has the first vertices, as long as their degrees are large enough for one.
        std::size_t size = 0;
        while (size < order.size() && degree(order[size]) >= size) {
            ++size;
        }
        const auto sum = [&](auto part) { return std::ranges::fold_left(part, std::size_t{0}, [&](std::size_t s, Vertex v) { return s + degree(v); }); };
        if (sum(order | std::views::take(size)) != size * (std::max<std::size_t>(size, 1) - 1) + sum(order | std::views::drop(size))) {
            return std::nullopt;
        }
        SplitModel m{.clique = {std::from_range, order | std::views::take(size)}, .independent = {std::from_range, order | std::views::drop(size)}};
        std::ranges::sort(m.clique);
        std::ranges::sort(m.independent);
        return m;
    });
}

auto threshold_model(const Graph& g) -> Result<std::optional<ThresholdModel>> {
    return fits(g).transform([&]() -> std::optional<ThresholdModel> {
        // The last vertex is joined to all others or to none; without it the rest is of the same kind.
        const Rows at = rows_of(g);
        std::vector<Vertex> left(std::from_range, std::views::iota(Vertex{0}, at.size()));
        std::ranges::stable_sort(left, {}, [&](Vertex v) { return at[v].count(); });
        std::deque<Vertex> rest(std::from_range, left);
        std::size_t dominating = 0;  // so many of those taken away were joined to all that were left
        ThresholdModel m;
        while (!rest.empty()) {
            const auto degree = [&](Vertex v) { return at[v].count() - dominating; };
            const bool alone = degree(rest.front()) == 0;
            if (!alone && degree(rest.back()) + 1 != rest.size()) {
                return std::nullopt;
            }
            m.order.push_back(alone ? rest.front() : rest.back());
            m.joined.push_back(!alone);
            dominating += alone ? 0 : 1;
            alone ? rest.pop_front() : rest.pop_back();
        }
        std::ranges::reverse(m.order);
        std::ranges::reverse(m.joined);
        return m;
    });
}

auto odd_hole(const Graph& g, std::uint64_t node_budget) -> Result<std::optional<std::vector<Vertex>>> {
    return fits(g).and_then([&] {
        const Rows at = rows_of(g);
        return HoleSearch(at, node_budget).run();
    });
}

auto perfection(const Graph& g, std::uint64_t node_budget) -> Result<Perfection> {
    const auto imperfect = [](std::vector<Vertex> hole, bool in_complement) { return Perfection{.perfect = false, .hole = std::move(hole), .in_complement = in_complement}; };
    return odd_hole(g, node_budget).and_then([&](const std::optional<std::vector<Vertex>>& own) -> Result<Perfection> {
        if (own) {
            return imperfect(*own, false);
        }
        return complement_graph(g).and_then([&](const Graph& h) { return odd_hole(h, node_budget); }).transform([&](const std::optional<std::vector<Vertex>>& other) {
            return other ? imperfect(*other, true) : Perfection{.perfect = true, .hole = {}, .in_complement = false};
        });
    });
}

}  // namespace nimblecas::graph_classes
