// Fuzz tests for nimblecas.graph_realization (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_realization;
import nimblecas.bigint;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::graph_realization;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;
using Sizes = std::vector<std::size_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto size(i64 x) -> std::size_t { return static_cast<std::size_t>(x); }
auto sizes(const Numbers& xs) -> Sizes { return xs | std::views::transform(size) | std::ranges::to<Sizes>(); }
auto degrees_of(const Graph& g) -> Sizes {
    Sizes out(g.vertex_count());
    for (const Edge& e : g.edges()) {
        ++out[e.from];
        ++out[e.to];
    }
    return out;
}
auto is_simple(const Graph& g) -> bool {
    std::set<std::pair<Vertex, Vertex>> pairs;
    return std::ranges::all_of(g.edges(), [&](const Edge& e) { return e.from < e.to && pairs.emplace(e.from, e.to).second; });
}
// The edge ij is in the graph if a digit of the number says so.
auto graph_of(std::size_t n, const Numbers& raw) -> Graph {
    std::vector<Edge> edges;
    std::size_t k = 0;
    for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = a + 1; b < n; ++b, ++k) {
            if (raw.at(k % raw.size()) % 3 != 0) {
                edges.push_back({.from = k % 2 == 0 ? a : b, .to = k % 2 == 0 ? b : a});
            }
        }
    }
    return *Graph::make(n, edges);
}

// All degrees of the graphs with up to 5 vertices, once.
auto all_degrees() -> std::set<Sizes> {
    std::set<Sizes> out;
    for (std::size_t n = 0; n <= 5; ++n) {
        const std::size_t pairs = n * (n - (n > 0 ? 1 : 0)) / 2;
        for (std::size_t mask = 0; mask >> pairs == 0; ++mask) {
            Sizes d(n);
            std::size_t k = 0;
            for (std::size_t a = 0; a < n; ++a) {
                for (std::size_t b = a + 1; b < n; ++b, ++k) {
                    d[a] += mask >> k & 1;
                    d[b] += mask >> k & 1;
                }
            }
            out.insert(d);
        }
    }
    return out;
}
auto degrees(const Numbers& raw) -> fuzz::Verdict {
    static const std::set<Sizes> known = all_degrees();
    const Sizes d = sizes(raw);
    const auto good = is_degree_sequence(d);
    const auto g = graph_with_degrees(d);
    if (d.size() <= 5 && good != known.contains(d)) {
        return "which";
    }
    return holds(good == g.has_value() && (!g || (is_simple(*g) && degrees_of(*g) == d && !g->is_directed())), "the graph");
}
auto real_degrees(i64 n, const Numbers& raw) -> fuzz::Verdict {
    const Sizes d = degrees_of(graph_of(size(n), raw));
    const auto g = graph_with_degrees(d);
    return holds(is_degree_sequence(d) == true && g.has_value() && is_simple(*g) && degrees_of(*g) == d, "degrees of a graph");
}
auto two_sides(const Numbers& left, const Numbers& right) -> fuzz::Verdict {
    const Sizes a = sizes(left);
    const Sizes b = sizes(right);
    // Which degrees the right side can get, one vertex of the left after another.
    std::set<Sizes> reached{Sizes(b.size())};
    for (const std::size_t d : a) {
        std::set<Sizes> next;
        for (const Sizes& r : reached) {
            for (std::size_t mask = 0; mask >> b.size() == 0; ++mask) {
                if (static_cast<std::size_t>(std::popcount(mask)) == d) {
                    Sizes s = r;
                    for (std::size_t j = 0; j < s.size(); ++j) {
                        s[j] += mask >> j & 1;
                    }
                    next.insert(s);
                }
            }
        }
        reached = std::move(next);
    }
    const auto g = bipartite_with_degrees(a, b);
    Sizes both = a;
    both.append_range(b);
    return holds(g.has_value() == reached.contains(b) && (!g || (is_simple(*g) && degrees_of(*g) == both && std::ranges::all_of(g->edges(), [&](const Edge& e) { return e.from < a.size() && e.to >= a.size(); }))), "bipartite");
}
auto codes(const Numbers& raw) -> fuzz::Verdict {
    Sizes code;
    for (const i64 x : raw) {
        code.push_back(size(x) % (raw.size() + 2));
    }
    const auto tree = tree_from_code(code);
    const Sizes d = degrees_of(*tree);
    for (std::size_t v = 0; v < d.size(); ++v) {
        if (d[v] != 1 + static_cast<std::size_t>(std::ranges::count(code, v))) {
            return "degrees";
        }
    }
    // By the words of the definition.
    std::vector<Edge> left(tree->edges().begin(), tree->edges().end());
    Sizes plain;
    while (left.size() > 1) {
        Sizes now(d.size());
        for (const Edge& e : left) {
            ++now[e.from];
            ++now[e.to];
        }
        const auto leaf = static_cast<std::size_t>(std::ranges::find(now, 1U) - now.begin());
        const auto e = std::ranges::find_if(left, [&](const Edge& x) { return x.from == leaf || x.to == leaf; });
        plain.push_back(e->from == leaf ? e->to : e->from);
        left.erase(e);
    }
    return holds(plain == code && tree_code(*tree) == code && is_simple(*tree) && connected_components(*tree)->count == 1, "code");
}
auto any_graph_code(i64 n, const Numbers& raw) -> fuzz::Verdict {
    std::vector<Edge> edges;
    for (std::size_t i = 0; i + 1 < raw.size() && edges.size() + 1 < size(n) + (raw[0] == 0 ? 1U : 0U); i += 2) {
        edges.push_back({.from = size(raw[i]) % size(n), .to = size(raw.at(i + 1)) % size(n)});
    }
    const auto g = Graph::make(size(n), edges);
    const bool tree = edges.size() + 1 == size(n) && connected_components(*g)->count == 1;
    const auto code = tree_code(*g);
    if (code.has_value() != tree) {
        return "which graphs are trees";
    }
    return holds(!tree || n < 2 || degrees_of(*tree_from_code(*code)) == degrees_of(*g), "tree");
}
auto count_trees(const Numbers& raw) -> fuzz::Verdict {
    const std::size_t n = raw.size();
    i64 count = n == 1 && raw[0] == 0 ? 1 : 0;
    // Through all codes.
    std::size_t codes = n < 2 ? 0 : 1;
    for (std::size_t i = 2; i < n; ++i) {
        codes *= n;
    }
    for (std::size_t c = 0; c < codes; ++c) {
        Numbers d(n, 1);
        std::size_t rest = c;
        for (std::size_t i = 2; i < n; ++i, rest /= n) {
            ++d.at(rest % n);
        }
        count += d == raw ? 1 : 0;
    }
    return holds(count_trees_with_degrees(sizes(raw)) == BigInt::from_i64(count), "number of trees");
}

auto is_proper(const Graph& g, const EdgeColouring& c) -> bool {
    std::set<std::pair<Vertex, std::size_t>> seen;
    std::set<std::size_t> names;
    for (const auto& [e, colour] : std::views::zip(g.edges(), c.colours)) {
        if (!seen.emplace(e.from, colour).second || !seen.emplace(e.to, colour).second || colour >= c.count) {
            return false;
        }
        names.insert(colour);
    }
    return c.colours.size() == g.edge_count() && names.size() == c.count;
}
auto greatest(const Graph& g) -> std::size_t { return g.vertex_count() == 0 ? 0 : std::ranges::max(degrees_of(g)); }
// Whether so many colours are enough, edge by edge.
auto enough(const Graph& g, std::size_t colours) -> bool {
    std::vector<std::size_t> busy(g.vertex_count());
    return [&](this const auto& self, std::size_t e) -> bool {
        if (e == g.edge_count()) {
            return true;
        }
        const Edge& edge = g.edges()[e];
        for (std::size_t c = 0; c < colours; ++c) {
            if (((busy[edge.from] | busy[edge.to]) >> c & 1) == 0) {
                busy[edge.from] ^= std::size_t{1} << c;
                busy[edge.to] ^= std::size_t{1} << c;
                const bool good = self(e + 1);
                busy[edge.from] ^= std::size_t{1} << c;
                busy[edge.to] ^= std::size_t{1} << c;
                if (good) {
                    return true;
                }
            }
        }
        return false;
    }(0);
}
auto colours(i64 n, const Numbers& raw) -> fuzz::Verdict {
    const Graph g = graph_of(size(n), raw);
    const auto c = edge_colouring(g);
    const std::size_t d = greatest(g);
    return holds(is_proper(g, *c) && (c->count == d || c->count == d + 1) && (c->count > d || c->is_optimal), "Vizing");
}
auto fewest(i64 n, const Numbers& raw) -> fuzz::Verdict {
    const Graph g = graph_of(size(n), raw);
    const auto c = fewest_edge_colours(g);
    const std::size_t d = greatest(g);
    const auto quick = edge_colouring(g);
    if (quick->is_optimal && quick->count != c->count) {
        return "claimed too early";
    }
    const auto stopped = fewest_edge_colours(g, 0);
    return holds(is_proper(g, *c) && c->is_optimal && c->count == (enough(g, d) ? d : d + 1) && stopped->count == quick->count, "fewest");
}
auto bipartite(i64 a, i64 b, const Numbers& raw) -> fuzz::Verdict {
    std::vector<Edge> edges;
    for (const i64 x : raw) {
        const Vertex u = size(x) % size(a);
        const Vertex v = size(a) + size(x / 7) % size(b);
        edges.push_back({.from = x % 2 == 0 ? u : v, .to = x % 2 == 0 ? v : u});
    }
    const Graph g = *Graph::make(size(a + b), edges);
    const auto c = edge_colouring(g);
    return holds(is_proper(g, *c) && c->is_optimal && c->count == greatest(g), "Koenig");
}
auto any_size(std::uint64_t a, std::uint64_t b) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(a);
    const auto k = static_cast<std::size_t>(b);
    std::size_t some = 0;
    const auto use = [&](const auto& r) { some += r.has_value() ? 1U : 0U; };
    const Sizes d(n % 5000, k);
    use(is_degree_sequence(d));
    use(graph_with_degrees(Sizes(n % 700, k)));
    use(graph_with_degrees(Sizes{n, k}));
    use(bipartite_with_degrees(Sizes(n % 700, k), Sizes(k % 700, n)));
    use(count_trees_with_degrees(d));
    use(count_trees_with_degrees(Sizes{n, k, n}));
    use(tree_from_code(d));
    use(tree_from_code(Sizes(n % 100 == 0 ? std::size_t{1} << 20 : 7, 0)));
    use(fewest_edge_colours(*complete_graph(n % 30), a));
    use(edge_colouring(*Graph::make(k % 900, k % 900 == 0 ? std::vector<Edge>{} : std::vector<Edge>(n % 2500, Edge{.from = 0, .to = k % 900 / 2}))));
    return holds(some <= 9, "never");
}

}  // namespace

auto main() -> int {
    const auto graphs = fuzz::vectors_of(fuzz::integers(0, 9), 1, 20);
    const auto any = fuzz::mapped(fuzz::mixed(fuzz::integers(0, 2000), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max()), 0.4), [](i64 x) { return static_cast<std::uint64_t>(x); });
    return fuzz::Suite("fuzz: nimblecas.graph_realization", 500)
        .function("is_degree_sequence", degrees, fuzz::vectors_of(fuzz::integers(0, 4), 0, 6))
        .function("graph_with_degrees", real_degrees, fuzz::integers(0, 12), graphs)
        .function("bipartite_with_degrees", two_sides, fuzz::vectors_of(fuzz::integers(0, 4), 0, 4), fuzz::vectors_of(fuzz::integers(0, 4), 0, 4))
        .function("tree_from_code", codes, fuzz::vectors_of(fuzz::integers(0, 99), 0, 12))
        .function("tree_code", any_graph_code, fuzz::integers(1, 6), fuzz::vectors_of(fuzz::integers(0, 9), 0, 12))
        .function("count_trees_with_degrees", count_trees, fuzz::vectors_of(fuzz::mixed(fuzz::integers(1, 2), fuzz::integers(0, 4), 0.4), 0, 5))
        .function("edge_colouring", colours, fuzz::integers(0, 14), graphs)
        .function("fewest_edge_colours", fewest, fuzz::integers(0, 6), graphs)
        .law("bipartite_colours", bipartite, fuzz::integers(1, 6), fuzz::integers(1, 6), fuzz::vectors_of(fuzz::integers(0, 999), 0, 25))
        .law("any_size", any_size, any, any)
        .run();
}
