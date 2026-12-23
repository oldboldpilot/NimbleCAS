// Fuzz tests for nimblecas.graph_widths (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Widths are compared with the best of all orders of the vertices, decompositions with their definition, written
// down again here; for larger graphs, parts and contractions have no larger width.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_graphs;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_operations;
import nimblecas.graph_widths;

using namespace nimblecas;
using namespace nimblecas::graph_widths;
using fuzz::checked;
using fuzz::GraphShape;
using fuzz::verdict;

namespace {

using Order = std::vector<Vertex>;
using Sets = std::vector<std::set<Vertex>>;

auto index(std::int64_t v) -> std::size_t { return static_cast<std::size_t>(v); }
auto near_of(const Graph& g) -> Sets {
    Sets at(g.vertex_count());
    for (const Edge& e : g.edges()) {
        if (e.from != e.to) {
            at[e.from].insert(e.to);
            at[e.to].insert(e.from);
        }
    }
    return at;
}
auto width_of_removal(Sets at, const Order& order) -> std::size_t {
    std::size_t width = 0;
    for (const Vertex v : order) {
        width = std::max(width, at[v].size());
        for (const Vertex w : at[v]) {
            at[w].insert(at[v].begin(), at[v].end());
            at[w].erase(v);
            at[w].erase(w);
        }
    }
    return width;
}
auto width_of_row(const Sets& at, const Order& order) -> std::size_t {
    std::size_t width = 0;
    for (std::size_t i = 0; i < order.size(); ++i) {
        const std::set<Vertex> behind(std::from_range, order | std::views::drop(i + 1));
        const auto open = std::ranges::count_if(order | std::views::take(i + 1), [&](Vertex v) { return std::ranges::any_of(at[v], [&](Vertex w) { return behind.contains(w); }); });
        width = std::max(width, static_cast<std::size_t>(open));
    }
    return width;
}

// The three conditions, in the words of the definition.
auto is_right(const Graph& g, const TreeDecomposition& d) -> bool {
    const auto has = [&](std::size_t bag, Vertex v) { return std::ranges::contains(d.bags[bag], v); };
    const auto connected = [&](const std::vector<std::size_t>& some) {
        std::set<std::size_t> reached;
        if (!some.empty()) {
            reached.insert(some.front());
        }
        for (std::size_t round = 0; round < some.size(); ++round) {
            for (const auto& [a, b] : d.links) {
                if (std::ranges::contains(some, a) && std::ranges::contains(some, b) && (reached.contains(a) || reached.contains(b))) {
                    reached.insert({a, b});
                }
            }
        }
        return reached.size() == some.size();
    };
    std::vector<std::size_t> all(std::from_range, std::views::iota(std::size_t{0}, d.bags.size()));
    if (!connected(all) || d.links.size() + (all.empty() ? 0 : 1) != all.size()) {
        return false;
    }
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        auto with = all;
        std::erase_if(with, [&](std::size_t bag) { return !has(bag, v); });
        if (with.empty() || !connected(with)) {
            return false;
        }
    }
    return std::ranges::all_of(g.edges(), [&](const Edge& e) { return std::ranges::any_of(all, [&](std::size_t bag) { return has(bag, e.from) && has(bag, e.to); }); });
}
auto holds_together(const Graph& g, const WidthBounds& w) -> bool {
    return w.lower <= w.upper && w.decomposition.width() == w.upper && is_right(g, w.decomposition) && is_tree_decomposition(g, w.decomposition) == true;
}

// The best order for each set in front, by way of the sets with one vertex less.
template <class Cost>
auto least_over_orders(std::size_t n, Cost cost) -> std::size_t {
    std::vector<std::size_t> best(std::size_t{1} << n, n);
    best.front() = 0;
    for (std::size_t set = 1; set < best.size(); ++set) {
        for (Vertex v = 0; v < n; ++v) {
            if ((set >> v & 1U) != 0) {
                const std::size_t before = set & ~(std::size_t{1} << v);
                best[set] = std::min(best[set], std::max(best[before], cost(before, v)));
            }
        }
    }
    return best.back();
}
auto masks_of(const Sets& at) -> std::vector<std::size_t> {
    std::vector<std::size_t> out;
    for (const auto& set : at) {
        out.push_back(std::ranges::fold_left(set, std::size_t{0}, [](std::size_t m, Vertex v) { return m | std::size_t{1} << v; }));
    }
    return out;
}
auto near_a_member(const std::vector<std::size_t>& near, std::size_t set) -> std::size_t {
    std::size_t out = 0;
    for (std::size_t rest = set; rest != 0; rest &= rest - 1) {
        out |= near[static_cast<std::size_t>(std::countr_zero(rest))];
    }
    return out;
}
// Regular graphs, for which the bounds seldom meet before the search.
auto regular_graphs(std::size_t most) -> fuzz::Domain<Graph> {
    return {.draw = [most](fuzz::Source& s) {
        const std::size_t degree = 3 + s.below(3);
        const std::size_t half = 3 + s.below(most / 2 - 2);
        return fuzz::built(random_regular_graph(2 * half, degree, s.bits()));
    }, .simpler = fuzz::simpler_graphs};
}
auto best_of_all(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const Sets at = near_of(g);
    const auto near = masks_of(at);
    // Those left that v reaches through the ones removed before it.
    const std::size_t tree = least_over_orders(n, [&](std::size_t before, Vertex v) {
        std::size_t inside = std::size_t{1} << v;
        std::size_t reached = near[v];
        for (std::size_t fresh = reached & before; fresh != 0; fresh = reached & before & ~inside) {
            inside |= fresh;
            reached |= near_a_member(near, fresh);
        }
        return static_cast<std::size_t>(std::popcount(reached & ~before & ~(std::size_t{1} << v)));
    });
    const std::size_t path = least_over_orders(n, [&](std::size_t before, Vertex v) {
        const std::size_t front = before | std::size_t{1} << v;
        std::size_t open = 0;
        for (Vertex u = 0; u < n; ++u) {
            open += (front >> u & 1U) != 0 && (near[u] & ~front) != 0 ? 1 : 0;
        }
        return open;
    });
    return checked([&](const WidthBounds& t, const WidthBounds& p) -> fuzz::Verdict {
        if (t.exact() != tree || width_of_removal(at, t.order) != tree || !holds_together(g, t)) {
            return std::format("treewidth {} and not {}", t.upper, tree);
        }
        return verdict(p.exact() == path && width_of_row(at, p.order) == path && holds_together(g, p), "pathwidth");
    }, treewidth(g), pathwidth(g));
}

// Bounds stay true with any budget, and for graphs that are too large for all orders.
auto bounded(const Graph& g, std::int64_t budget, std::int64_t pick) -> fuzz::Verdict {
    const Sets at = near_of(g);
    const auto smaller = g.edge_count() == 0 ? Result<Graph>{g} : graph_operations::contracted_graph(g, std::vector<EdgeId>{index(pick) % g.edge_count()}).transform([](const graph_operations::Contraction& c) { return c.graph; });
    return checked([&](const WidthBounds& t, const WidthBounds& few, const WidthBounds& p, const WidthBounds& few_p, const WidthBounds& minor, const Graph& tied) -> fuzz::Verdict {
        if (!holds_together(g, t) || !holds_together(g, few) || !holds_together(g, p) || !holds_together(g, few_p) || !holds_together(tied, minor)) {
            return "a decomposition is wrong";
        }
        if (width_of_removal(at, t.order) != t.upper || width_of_row(at, p.order) != p.upper) {
            return "an order has another width";
        }
        if (few.lower > t.upper || t.lower > few.upper || few_p.lower > p.upper || p.lower > few_p.upper || t.lower > p.upper) {
            return "bounds contradict each other";
        }
        return verdict(minor.lower <= t.upper, "a minor has a larger treewidth");
    }, treewidth(g), treewidth(g, index(budget)), pathwidth(g, 5000), pathwidth(g, index(budget)), smaller.and_then([](const Graph& h) { return treewidth(h); }), smaller);
}

auto recognised(const Graph& g, std::vector<std::vector<std::int64_t>> bags, std::int64_t shape) -> fuzz::Verdict {
    TreeDecomposition d;
    for (const auto& bag : bags) {
        const std::set<Vertex> set(std::from_range, bag | std::views::transform([](std::int64_t v) { return index(v); }));
        d.bags.emplace_back(std::from_range, set);
    }
    for (std::size_t i = 1; i < d.bags.size(); ++i) {
        d.links.emplace_back(index(shape) % i, i);
        shape /= 3;
    }
    const bool inside = std::ranges::all_of(d.bags, [&](const auto& bag) { return std::ranges::all_of(bag, [&](Vertex v) { return v < g.vertex_count(); }); });
    return verdict(is_tree_decomposition(g, d) == (inside && is_right(g, d)), "not as defined");
}

// A right decomposition with one thing changed.
auto nearly_right(const Graph& g, std::int64_t seed) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    return checked([&](TreeDecomposition d) -> fuzz::Verdict {
        fuzz::Source s(index(seed));
        auto& bag = d.bags[s.below(d.bags.size())];
        switch (s.below(4)) {
            case 0: bag.erase(std::next(bag.begin(), static_cast<std::ptrdiff_t>(s.below(bag.size())))); break;
            case 1:
                if (const Vertex v = s.below(n); !std::ranges::contains(bag, v)) {
                    bag.push_back(v);
                    std::ranges::sort(bag);
                }
                break;
            case 2:
                if (!d.links.empty()) {
                    d.links[s.below(d.links.size())].second = s.below(d.bags.size());
                }
                break;
            default: break;
        }
        return verdict(is_tree_decomposition(g, d) == is_right(g, d), "not as defined");
    }, decomposition_of(g, fuzz::permutation_of(n, index(seed))));
}

// A label for a new vertex, and one for each kind of the older ones by what they have among the rest.
auto labels_needed(const Sets& at) -> std::size_t {
    const auto near = masks_of(at);
    return std::max<std::size_t>(1, least_over_orders(at.size(), [&](std::size_t before, Vertex) {
        std::set<std::size_t> kinds;
        for (std::size_t rest = before; rest != 0; rest &= rest - 1) {
            kinds.insert(near[static_cast<std::size_t>(std::countr_zero(rest))] & ~before);
        }
        return kinds.size() + 1;
    }));
}
auto cliques(const Graph& g, std::int64_t pick) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const Sets at = near_of(g);
    // A path of four by definition.
    const auto joined = [&](Vertex u, Vertex v) { return at[u].contains(v); };
    const auto is_path = [&](Vertex a, Vertex b, Vertex c, Vertex d) { return joined(a, b) && joined(b, c) && joined(c, d) && !joined(a, c) && !joined(a, d) && !joined(b, d) && a != c && a != d && b != d; };
    bool any = false;
    for (std::size_t code = 0; code < n * n * n * n; ++code) {
        any = any || is_path(code % n, code / n % n, code / n / n % n, code / n / n / n);
    }
    const std::size_t best = labels_needed(at);
    const auto part = graph_operations::without_vertices(g, std::vector<Vertex>{index(pick) % n}).and_then([](const graph_operations::GraphPart& p) { return clique_width_bounds(p.graph); });
    return checked([&](const CliqueWidthBounds& b, const std::optional<std::array<Vertex, 4>>& path, const CliqueWidthBounds& smaller, const WidthBounds& tree) -> fuzz::Verdict {
        if (path.has_value() != any || (path && !is_path((*path)[0], (*path)[1], (*path)[2], (*path)[3]))) {
            return "a path of four";
        }
        if (b.lower > b.upper || b.lower > best || b.upper > n || (b.exact() == std::size_t{2}) != (!any && g.edge_count() > 0 && std::ranges::any_of(at, [](const auto& s) { return !s.empty(); }))) {
            return std::format("bounds {} and {}, {} by the best order", b.lower, b.upper, best);
        }
        if (any && b.upper < std::min(best, std::size_t{3} << (tree.upper - 1))) {
            return "an upper bound that nothing gives";
        }
        return verdict(smaller.lower <= b.upper, "a part needs more labels than the whole");
    }, clique_width_bounds(g), induced_path_of_four(g), part, treewidth(g));
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto any = fuzz::graphs({.most_vertices = 9, .most_edges = 16, .shape = GraphShape::either, .fewest_vertices = 0});
    const auto budget = fuzz::mapped(integers(0, 60), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto lists = fuzz::vectors_of(fuzz::mapped(integers(0, 3), index), 0, 4);
    return fuzz::Suite("nimblecas.graph_widths", 100)
        .function("is_tree_decomposition", [](const Graph& g, const Order& bag, std::size_t a, std::size_t b) { return is_tree_decomposition(g, {.bags = {bag, {0}}, .links = {{a, b}}}); }, any, lists, fuzz::mapped(integers(0, 2), index), fuzz::mapped(integers(0, 2), index))
        .function("decomposition_of", [](const Graph& g, const Order& order) { return decomposition_of(g, order); }, fuzz::graphs({.most_vertices = 3, .most_edges = 4, .shape = GraphShape::either, .fewest_vertices = 0}), lists)
        .function("treewidth", treewidth, any, budget)
        .function("pathwidth", pathwidth, any, budget)
        .function("clique_width_bounds", clique_width_bounds, any, budget)
        .function("induced_path_of_four", induced_path_of_four, any)
        .law("best_of_all", best_of_all, fuzz::graphs({.most_vertices = 6, .most_edges = 13}))
        .law("best_of_more", best_of_all, fuzz::graphs({.most_vertices = 11, .most_edges = 30, .fewest_vertices = 8}))
        .law("best_of_regular", best_of_all, regular_graphs(14))
        .law("bounded", bounded, fuzz::graphs({.most_vertices = 14, .most_edges = 32}), integers(0, 30), integers(0, 99))
        .law("recognised", recognised, fuzz::graphs({.most_vertices = 4, .most_edges = 4}), fuzz::vectors_of(fuzz::vectors_of(integers(0, 4), 0, 4), 0, 4), integers(0, 80))
        .law("nearly_right", nearly_right, fuzz::graphs({.most_vertices = 7, .most_edges = 10}), integers(0, 999'999))
        .law("cliques", cliques, fuzz::graphs({.most_vertices = 6, .most_edges = 11}), integers(0, 5))
        .law("cliques_of_regular", cliques, regular_graphs(11), integers(0, 5))
        .run();
}
