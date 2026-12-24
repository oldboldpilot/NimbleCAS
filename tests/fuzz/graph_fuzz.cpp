// Fuzz tests for nimblecas.graph (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Every answer is checked by its certificate where it has one, and every optimum against
// exhaustive search on graphs small enough for it.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.fuzz;
import nimblecas.graph;

using namespace nimblecas;

namespace {

constexpr auto kMax = std::numeric_limits<std::int64_t>::max();
constexpr auto kMin = std::numeric_limits<std::int64_t>::min();

using Weights = fuzz::Domain<std::int64_t>;
using Longs = std::vector<std::int64_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

// --- Domains -----------------------------------------------------------------

auto rebuilt(const Graph& g, std::size_t n, std::vector<Edge> edges) -> Graph {
    return Graph::make(n, std::move(edges),
                       g.is_directed() ? Directedness::directed : Directedness::undirected).transform([&](const auto& value) -> Graph { return value; }).value_or(Graph{});
}

// Fewer edges, fewer vertices, plainer weights.
auto smaller(const Graph& g) -> std::vector<Graph> {
    std::vector<Graph> out;
    const std::vector<Edge> edges(g.edges().begin(), g.edges().end());
    for (std::size_t i = 0; i < edges.size(); ++i) {
        auto fewer = edges;
        fewer.erase(std::next(fewer.begin(), static_cast<std::ptrdiff_t>(i)));
        out.push_back(rebuilt(g, g.vertex_count(), std::move(fewer)));
    }
    const std::size_t n = g.vertex_count();
    if (n > 0 && std::ranges::none_of(edges, [&](const Edge& e) {
            return e.from == n - 1 || e.to == n - 1;
        })) {
        out.push_back(rebuilt(g, n - 1, edges));
    }
    for (std::size_t i = 0; i < edges.size(); ++i) {
        for (const std::int64_t w : {std::int64_t{0}, std::int64_t{1}, edges[i].weight / 2}) {
            if (std::abs(static_cast<double>(w)) < std::abs(static_cast<double>(edges[i].weight))) {
                auto plainer = edges;
                plainer[i].weight = w;
                out.push_back(rebuilt(g, n, std::move(plainer)));
            }
        }
    }
    return out;
}

enum class Shape : std::uint8_t { undirected, directed, either };

// Up to max_n vertices and max_m edges; loops and parallel edges happen. Half of the graphs
// are sparse or dense at random, so that trees, forests and near-complete graphs all appear.
auto graphs(std::size_t max_n, std::size_t max_m, Shape shape,
            Weights weights = fuzz::integers(1, 9), bool loops = true) -> fuzz::Domain<Graph> {
    return {.draw =
                [=](fuzz::Source& s) {
                    const std::size_t n = s.below(max_n + 1);
                    const std::size_t m = n == 0 ? 0 : s.below(max_m + 1);
                    std::vector<Edge> edges;
                    for (std::size_t i = 0; i < m; ++i) {
                        const std::size_t u = s.below(n);
                        const std::size_t v = s.below(n);
                        if (loops || u != v) {
                            edges.push_back({u, v, weights.draw(s)});
                        }
                    }
                    const bool directed =
                        shape == Shape::directed || (shape == Shape::either && s.chance(0.5));
                    return Graph::make(n, std::move(edges),
                                       directed ? Directedness::directed
                                                : Directedness::undirected).value_or(Graph{});
                },
            .simpler = smaller};
}

// Weights that sit at the ends of int64 now and then, where sums overflow.
auto wild_weights() -> Weights {
    return fuzz::mixed(fuzz::integers(-4, 9),
                       fuzz::one_of(std::vector<std::int64_t>{kMin, kMin + 1, -(kMax / 2),
                                                              kMax / 2, kMax - 1, kMax}),
                       0.15);
}

// Unions of `degree` random permutations: every vertex looks alike, so only the search itself
// can tell two of them apart.
auto regular_graphs(std::size_t n, std::size_t degree, bool directed) -> fuzz::Domain<Graph> {
    return {.draw =
                [=](fuzz::Source& s) {
                    std::vector<Edge> edges;
                    for (std::size_t k = 0; k < degree; ++k) {
                        std::vector<Vertex> image(n);
                        std::iota(image.begin(), image.end(), Vertex{0});
                        for (std::size_t i = n; i > 1; --i) {
                            std::swap(image.at(i - 1), image.at(s.below(i)));
                        }
                        for (Vertex v = 0; v < n; ++v) {
                            edges.push_back({v, image[v]});
                        }
                    }
                    return Graph::make(n, std::move(edges),
                                       directed ? Directedness::directed
                                                : Directedness::undirected).value_or(Graph{});
                }};
}

// 3-colourable by construction, with 8 to 10 vertices: large enough that the greedy colouring
// is sometimes not optimal.
auto three_colourable_graphs() -> fuzz::Domain<Graph> {
    return {.draw =
                [](fuzz::Source& s) {
                    const std::size_t n = 8 + s.below(3);
                    std::vector<std::size_t> part(n);
                    std::ranges::generate(part, [&] { return s.below(3); });
                    std::vector<Edge> edges;
                    for (Vertex u = 0; u < n; ++u) {
                        for (Vertex v = u + 1; v < n; ++v) {
                            if (part[u] != part[v] && s.chance(0.5)) {
                                edges.push_back({u, v});
                            }
                        }
                    }
                    return Graph::make(n, std::move(edges)).value_or(Graph{});
                },
            .simpler = smaller};
}

// --- Brute force -------------------------------------------------------------

auto edge(const Graph& g, EdgeId e) -> const Edge& { return g.edges()[e]; }

// reach[u][v]: there is a walk from u to v (possibly empty), skipping one edge or vertex.
auto reach(const Graph& g, bool both_ways, std::optional<EdgeId> no_edge = {},
           std::optional<Vertex> no_vertex = {}) -> std::vector<std::vector<bool>> {
    const std::size_t n = g.vertex_count();
    std::vector<std::vector<bool>> r(n, std::vector<bool>(n, false));
    for (Vertex v = 0; v < n; ++v) {
        r[v][v] = true;
    }
    for (EdgeId i = 0; i < g.edge_count(); ++i) {
        const Edge& e = edge(g, i);
        if (i == no_edge || e.from == no_vertex || e.to == no_vertex) {
            continue;
        }
        r[e.from][e.to] = true;
        if (both_ways || !g.is_directed()) {
            r[e.to][e.from] = true;
        }
    }
    for (Vertex k = 0; k < n; ++k) {
        for (Vertex i = 0; i < n; ++i) {
            for (Vertex j = 0; j < n; ++j) {
                if (r[i][k] && r[k][j]) {
                    r[i][j] = true;
                }
            }
        }
    }
    return r;
}

auto component_count(const std::vector<std::vector<bool>>& r, std::optional<Vertex> without = {})
    -> std::size_t {
    std::size_t count = 0;
    for (Vertex v = 0; v < r.size(); ++v) {
        bool first = v != without;
        for (Vertex u = 0; u < v; ++u) {
            first = first && !(u != without && r[u][v]);
        }
        count += first ? 1U : 0U;
    }
    return count;
}

// Whether the edges are a walk from `start`, and where it ends.
auto walk_end(const Graph& g, std::span<const EdgeId> walk, Vertex start)
    -> std::optional<Vertex> {
    Vertex v = start;
    for (const EdgeId id : walk) {
        const Edge& e = edge(g, id);
        if (e.from == v) {
            v = e.to;
        } else if (!g.is_directed() && e.to == v) {
            v = e.from;
        } else {
            return std::nullopt;
        }
    }
    return v;
}

auto closed_walk(const Graph& g, std::span<const EdgeId> walk) -> bool {
    return !walk.empty() && (walk_end(g, walk, edge(g, walk.front()).from) ==
                                 std::optional{edge(g, walk.front()).from} ||
                             walk_end(g, walk, edge(g, walk.front()).to) ==
                                 std::optional{edge(g, walk.front()).to});
}

auto distinct(std::vector<std::size_t> items) -> bool {
    std::ranges::sort(items);
    return std::ranges::adjacent_find(items) == items.end();
}

// Calls `visit` with every subset of the edges whose size is `size`.
template <class F>
auto for_each_subset(std::size_t count, F visit) -> void {
    for (std::uint32_t mask = 0; mask < (1U << count); ++mask) {
        std::vector<std::size_t> chosen;
        for (std::size_t i = 0; i < count; ++i) {
            if (((mask >> i) & 1U) != 0) {
                chosen.push_back(i);
            }
        }
        visit(chosen);
    }
}

// The chosen edges close no cycle.
auto is_forest(const Graph& g, std::span<const EdgeId> chosen) -> bool {
    std::vector<std::size_t> label(g.vertex_count());
    std::iota(label.begin(), label.end(), std::size_t{0});
    for (const EdgeId id : chosen) {
        const std::size_t a = label[edge(g, id).from];
        const std::size_t b = label[edge(g, id).to];
        if (a == b) {
            return false;
        }
        std::ranges::replace(label, a, b);
    }
    return true;
}

auto sum_of(const Graph& g, std::span<const EdgeId> chosen) -> BigInt {
    BigInt total;
    for (const EdgeId id : chosen) {
        total = total.add(BigInt::from_i64(edge(g, id).weight));
    }
    return total;
}

auto fits(const BigInt& v) -> bool {
    return v >= BigInt::from_i64(kMin) && v <= BigInt::from_i64(kMax);
}

// Proper colourings with at most k colours.
auto colourings(const Graph& g, std::size_t k) -> std::int64_t {
    std::vector<std::size_t> colour(g.vertex_count(), 0);
    std::int64_t count = 0;
    if (k == 0) {
        return g.vertex_count() == 0 ? 1 : 0;
    }
    for (;;) {
        count += std::ranges::all_of(g.edges(), [&](const Edge& e) {
            return colour[e.from] != colour[e.to];
        }) ? 1 : 0;
        std::size_t i = 0;
        while (i < colour.size() && ++colour[i] == k) {
            colour[i++] = 0;
        }
        if (i == colour.size()) {
            return count;
        }
    }
}

// The fewest independent sets that cover the vertices, by dynamic programming over subsets.
auto chromatic_by_subsets(const Graph& g) -> std::size_t {
    const std::size_t all = std::size_t{1} << g.vertex_count();
    std::vector<bool> independent(all, true);
    for (std::size_t mask = 0; mask < all; ++mask) {
        for (const Edge& e : g.edges()) {
            if (((mask >> e.from) & 1U) != 0 && ((mask >> e.to) & 1U) != 0) {
                independent[mask] = false;
            }
        }
    }
    std::vector<std::size_t> fewest(all, g.vertex_count());
    fewest[0] = 0;
    for (std::size_t mask = 1; mask < all; ++mask) {
        for (std::size_t part = mask; part != 0; part = (part - 1) & mask) {
            if (independent[part]) {
                fewest[mask] = std::min(fewest[mask], fewest.at(mask & ~part) + 1);
            }
        }
    }
    return fewest.back();
}

auto largest_matching(const Graph& g) -> std::size_t {
    std::vector<std::size_t> best(std::size_t{1} << g.vertex_count(), 0);
    // best[mask]: the matching number of the graph induced on mask.
    for (std::size_t mask = 1; mask < best.size(); ++mask) {
        const auto low = static_cast<std::size_t>(std::countr_zero(mask));
        const std::size_t rest = mask & (mask - 1);
        best[mask] = best[rest];
        for (const Edge& e : g.edges()) {
            const std::size_t other = e.from == low ? e.to : e.from;
            if (e.from != e.to && (e.from == low || e.to == low) && ((rest >> other) & 1U) != 0) {
                best[mask] = std::max(best[mask], 1 + best.at(rest & ~(std::size_t{1} << other)));
            }
        }
    }
    return best.back();
}

// --- Laws --------------------------------------------------------------------

auto components(const Graph& g) -> fuzz::Verdict {
    const auto c = connected_components(g);
    const auto r = reach(g, true);
    if (!c || c->count != component_count(r)) {
        return "wrong number of components";
    }
    std::size_t seen = 0;
    for (Vertex u = 0; u < g.vertex_count(); ++u) {
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            if ((c->label[u] == c->label[v]) != r[u][v]) {
                return "labels do not match reachability";
            }
        }
        if (c->label[u] > seen) {
            return "components are not numbered by their smallest vertex";
        }
        seen = std::max(seen, c->label[u] + 1);
    }
    return fuzz::pass();
}

auto strong_components(const Graph& g) -> fuzz::Verdict {
    const auto c = strongly_connected_components(g);
    if (!g.is_directed()) {
        return holds(!c && c == std::unexpected(MathError::domain_error), "accepted an undirected graph");
    }
    const auto r = reach(g, false);
    for (Vertex u = 0; u < g.vertex_count(); ++u) {
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            if ((c->label[u] == c->label[v]) != (r[u][v] && r[v][u])) {
                return "labels do not match mutual reachability";
            }
        }
        if (c->label[u] >= c->count) {
            return "label out of range";
        }
    }
    return holds(std::ranges::all_of(g.edges(), [&](const Edge& e) {
                     return c->label[e.from] <= c->label[e.to];
                 }),
                 "not numbered in topological order");
}

auto ordering(const Graph& g) -> fuzz::Verdict {
    const auto t = topological_order(g);
    if (!g.is_directed()) {
        return holds(!t, "accepted an undirected graph");
    }
    std::vector<Vertex> order(g.vertex_count());
    std::iota(order.begin(), order.end(), Vertex{0});
    std::optional<std::vector<Vertex>> smallest;
    do {
        std::vector<std::size_t> at(order.size());
        for (std::size_t i = 0; i < order.size(); ++i) {
            at[order[i]] = i;
        }
        if (std::ranges::all_of(g.edges(), [&](const Edge& e) { return at[e.from] < at[e.to]; })) {
            smallest = order;
            break;
        }
    } while (std::ranges::next_permutation(order).found);
    if (smallest) {
        return holds(t->cycle.empty() && t->order == *smallest,
                     "not the lexicographically smallest order");
    }
    std::vector<std::size_t> tails;
    for (const EdgeId id : t->cycle) {
        tails.push_back(edge(g, id).from);
    }
    return holds(t->order.empty() && closed_walk(g, t->cycle) && distinct(tails), "bad cycle");
}

auto cuts(const Graph& g) -> fuzz::Verdict {
    const auto s = cut_structure(g);
    if (g.is_directed()) {
        return holds(!s, "accepted a directed graph");
    }
    const std::size_t whole = component_count(reach(g, true));
    std::vector<EdgeId> bridges;
    for (EdgeId e = 0; e < g.edge_count(); ++e) {
        if (component_count(reach(g, true, e)) > whole) {
            bridges.push_back(e);
        }
    }
    std::vector<Vertex> points;
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        if (component_count(reach(g, true, {}, v), v) > whole) {
            points.push_back(v);
        }
    }
    return holds(s->bridges == bridges && s->articulation_points == points,
                 "differs from removing each edge and vertex");
}

auto two_sides(const Graph& g) -> fuzz::Verdict {
    const auto b = bipartition(g);
    if (g.is_directed()) {
        return holds(!b, "accepted a directed graph");
    }
    if (colourings(g, 2) > 0) {
        return holds(b->odd_cycle.empty() && b->side.size() == g.vertex_count() &&
                         std::ranges::all_of(g.edges(), [&](const Edge& e) {
                             return b->side[e.from] != b->side[e.to];
                         }),
                     "not a proper two-colouring");
    }
    std::vector<std::size_t> used(b->odd_cycle.begin(), b->odd_cycle.end());
    return holds(b->side.empty() && b->odd_cycle.size() % 2 == 1 && distinct(used) &&
                     closed_walk(g, b->odd_cycle),
                 "no odd cycle");
}

// Whether the unused edges can all be walked from v.
auto can_finish(const Graph& g, Vertex v, std::vector<bool>& used, std::size_t left) -> bool {
    if (left == 0) {
        return true;
    }
    for (EdgeId i = 0; i < g.edge_count(); ++i) {
        const std::vector<EdgeId> step{i};
        const auto next = walk_end(g, step, v);
        if (used[i] || !next) {
            continue;
        }
        used[i] = true;
        const bool done = can_finish(g, *next, used, left - 1);
        used[i] = false;
        if (done) {
            return true;
        }
    }
    return false;
}

auto eulerian(const Graph& g) -> fuzz::Verdict {
    const auto w = euler_walk(g);
    bool path = false;
    std::vector<bool> used(g.edge_count(), false);
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        path = path || can_finish(g, v, used, g.edge_count());
    }
    if (!w || w->has_value() != (path || g.edge_count() == 0)) {
        return "existence differs from exhaustive search";
    }
    if (!w->has_value() || g.edge_count() == 0) {
        return fuzz::pass();
    }
    const EulerWalk& walk = **w;
    std::vector<std::size_t> ids(walk.edges.begin(), walk.edges.end());
    if (walk.edges.size() != g.edge_count() || walk.vertices.size() != g.edge_count() + 1 ||
        !distinct(ids)) {
        return "not every edge once";
    }
    for (std::size_t i = 0; i < walk.edges.size(); ++i) {
        const std::vector<EdgeId> step{walk.edges[i]};
        if (walk_end(g, step, walk.vertices[i]) != std::optional{walk.vertices.at(i + 1)}) {
            return "vertices do not follow the edges";
        }
    }
    // A circuit exists exactly when some closed walk does: all degrees balanced.
    std::vector<std::int64_t> balance(g.vertex_count(), 0);
    for (const Edge& e : g.edges()) {
        ++balance[e.from];
        balance[e.to] += g.is_directed() ? -1 : 1;
    }
    const bool circuit = std::ranges::all_of(balance, [&](std::int64_t b) {
        return g.is_directed() ? b == 0 : b % 2 == 0;
    });
    return holds((walk.vertices.front() == walk.vertices.back()) == circuit,
                 "a path where a circuit exists");
}

auto spanning_forest(const Graph& g) -> fuzz::Verdict {
    const auto f = minimum_spanning_forest(g);
    if (g.is_directed()) {
        return holds(!f, "accepted a directed graph");
    }
    const std::size_t size = g.vertex_count() - component_count(reach(g, true));
    std::optional<BigInt> best;
    for_each_subset(g.edge_count(), [&](const std::vector<EdgeId>& chosen) {
        if (chosen.size() == size && is_forest(g, chosen)) {
            const BigInt total = sum_of(g, chosen);
            if (!best || total < *best) {
                best = total;
            }
        }
    });
    if (!f) {
        return holds(f == std::unexpected(MathError::overflow) && !fits(*best), "refused");
    }
    return holds(f->edges.size() == size && is_forest(g, f->edges) &&
                     sum_of(g, f->edges) == *best && BigInt::from_i64(f->weight) == *best,
                 "not the lightest spanning forest");
}

struct Paths {
    std::vector<std::optional<BigInt>> distance;  // over simple paths
    bool negative_cycle{};                        // some reachable cycle is negative
};

// Every simple path from `source`, and every cycle it closes.
auto simple_paths(const Graph& g, Vertex source) -> Paths {
    Paths out{.distance = std::vector<std::optional<BigInt>>(g.vertex_count())};
    std::vector<std::optional<BigInt>> on_path(g.vertex_count());
    const std::function<void(Vertex, const BigInt&)> visit = [&](Vertex v, const BigInt& d) {
        if (!out.distance[v] || d < *out.distance[v]) {
            out.distance[v] = d;
        }
        on_path[v] = d;
        for (const Edge& e : g.edges()) {
            if (e.from != v && (g.is_directed() || e.to != v)) {
                continue;
            }
            const Vertex w = e.from == v ? e.to : e.from;
            const BigInt through = d.add(BigInt::from_i64(e.weight));
            if (on_path[w]) {
                // The cycle's weight; an undirected edge walked there and back counts twice.
                out.negative_cycle = out.negative_cycle || through < *on_path[w] ||
                                     (!g.is_directed() && e.weight < 0);
            } else {
                visit(w, through);
            }
        }
        on_path[v].reset();
    };
    visit(source, BigInt{});
    return out;
}

auto shortest_paths(const Graph& g) -> fuzz::Verdict {
    if (g.vertex_count() == 0) {
        return holds(!bellman_ford(g, 0), "accepted a missing source");
    }
    const auto r = bellman_ford(g, 0);
    const auto brute = simple_paths(g, 0);
    const bool too_long = std::ranges::any_of(
        brute.distance, [](const auto& d) { return d && !fits(*d); });
    if (!r) {
        return holds(r == std::unexpected(MathError::overflow) && !brute.negative_cycle && too_long,
                     "refused");
    }
    if (brute.negative_cycle) {
        return holds(r->distance.empty() && closed_walk(g, r->negative_cycle) &&
                         sum_of(g, r->negative_cycle).is_negative() &&
                         brute.distance[edge(g, r->negative_cycle.front()).from].has_value(),
                     "no witness of the negative cycle");
    }
    if (!r->negative_cycle.empty()) {
        return "a negative cycle that does not exist";
    }
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        if (r->distance[v].has_value() != brute.distance[v].has_value() ||
            (r->distance[v] && BigInt::from_i64(*r->distance[v]) != *brute.distance[v])) {
            return "distance differs from the shortest simple path";
        }
        const auto p = r->predecessor[v];
        if (p.has_value() != (v != 0 && brute.distance[v].has_value())) {
            return "predecessor where none belongs";
        }
        if (p) {
            const Edge& e = edge(g, *p);
            const Vertex u = e.to == v ? e.from : e.to;
            if (brute.distance[u]->add(BigInt::from_i64(e.weight)) != *brute.distance[v]) {
                return "predecessor is not on a shortest path";
            }
        }
    }
    return fuzz::pass();
}

auto all_pairs(const Graph& g) -> fuzz::Verdict {
    const auto all = floyd_warshall(g);
    const std::size_t n = g.vertex_count();
    bool negative = false;
    bool too_long = false;
    std::vector<Paths> brute;
    for (Vertex v = 0; v < n; ++v) {
        brute.push_back(simple_paths(g, v));
        negative = negative || brute.back().negative_cycle;
        too_long = too_long || std::ranges::any_of(brute.back().distance, [](const auto& d) {
            return d && !fits(*d);
        });
    }
    if (!all) {
        return holds(all == std::unexpected(MathError::overflow) && !negative && too_long, "refused");
    }
    if (negative) {
        return holds(all->distance.empty() && closed_walk(g, all->negative_cycle) &&
                         sum_of(g, all->negative_cycle).is_negative(),
                     "no witness of the negative cycle");
    }
    for (Vertex u = 0; u < n; ++u) {
        for (Vertex v = 0; v < n; ++v) {
            const auto& d = all->distance[u][v];
            const auto& b = brute[u].distance[v];
            if (d.has_value() != b.has_value() || (d && BigInt::from_i64(*d) != *b)) {
                return "distance differs from the shortest simple path";
            }
        }
    }
    return holds(all->negative_cycle.empty() && all->distance.size() == n, "wrong shape");
}

// The capacity of the edges leaving the vertex set `mask`.
auto capacity_out(const Graph& g, std::uint32_t mask) -> BigInt {
    BigInt total;
    for (const Edge& e : g.edges()) {
        const bool from = ((mask >> e.from) & 1U) != 0;
        const bool to = ((mask >> e.to) & 1U) != 0;
        if (from != to && (from || !g.is_directed())) {
            total = total.add(BigInt::from_i64(e.weight));
        }
    }
    return total;
}

auto flow_and_cut(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    if (n < 2) {
        return holds(!max_flow(g, 0, 1), "accepted a missing sink");
    }
    const Vertex s = 0;
    const Vertex t = n - 1;
    const auto f = max_flow(g, s, t);
    std::optional<BigInt> least;
    for (std::uint32_t mask = 0; mask < (1U << n); ++mask) {
        if ((mask & 1U) != 0 && ((mask >> t) & 1U) == 0) {
            const BigInt c = capacity_out(g, mask);
            if (!least || c < *least) {
                least = c;
            }
        }
    }
    if (!f) {
        return holds(f == std::unexpected(MathError::overflow) && !fits(*least), "refused");
    }
    std::vector<BigInt> net(n);
    BigInt cut;
    std::uint32_t side = 0;
    for (Vertex v = 0; v < n; ++v) {
        side |= f->source_side[v] != 0 ? 1U << v : 0U;
    }
    for (EdgeId i = 0; i < g.edge_count(); ++i) {
        const Edge& e = edge(g, i);
        const std::int64_t x = f->flow[i];
        if (x > e.weight || x < (g.is_directed() ? 0 : -e.weight)) {
            return "flow outside the capacity";
        }
        net[e.from] = net[e.from].add(BigInt::from_i64(x));
        net[e.to] = net[e.to].subtract(BigInt::from_i64(x));
    }
    for (const EdgeId id : f->cut) {
        cut = cut.add(BigInt::from_i64(edge(g, id).weight));
    }
    for (Vertex v = 0; v < n; ++v) {
        const BigInt expected = v == s ? BigInt::from_i64(f->value)
                                : v == t ? BigInt::from_i64(f->value).negate()
                                         : BigInt{};
        if (net[v] != expected) {
            return "flow is not conserved";
        }
    }
    return holds((side & 1U) != 0 && ((side >> t) & 1U) == 0 && cut == capacity_out(g, side) &&
                     cut == BigInt::from_i64(f->value) && cut == *least,
                 "flow and minimum cut differ");
}

// Over every integer flow: the largest value up to the limit, then the least cost.
auto cheapest_flow(const Graph& g, const Longs& price, std::int64_t limit)
    -> std::pair<std::int64_t, std::int64_t> {
    const std::size_t t = g.vertex_count() - 1;
    std::vector<std::int64_t> flow(g.edge_count(), 0);
    std::pair<std::int64_t, std::int64_t> best{0, 0};
    for (;;) {
        std::vector<std::int64_t> net(g.vertex_count(), 0);
        std::int64_t cost = 0;
        for (EdgeId i = 0; i < g.edge_count(); ++i) {
            net[edge(g, i).from] += flow[i];
            net[edge(g, i).to] -= flow[i];
            cost += flow[i] * price[i];
        }
        bool conserved = true;
        for (Vertex v = 1; v < t; ++v) {
            conserved = conserved && net[v] == 0;
        }
        if (conserved && net[0] >= 0 && net[0] <= limit &&
            (net[0] > best.first || (net[0] == best.first && cost < best.second))) {
            best = {net[0], cost};
        }
        std::size_t i = 0;
        while (i < flow.size() && ++flow[i] > edge(g, i).weight) {
            flow[i++] = 0;
        }
        if (i == flow.size()) {
            return best;
        }
    }
}

auto cost_flow(const Graph& g, const Longs& costs, std::int64_t limit) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    if (n < 2) {
        return fuzz::skip();
    }
    Longs price(costs);
    price.resize(g.edge_count(), 0);
    const std::optional<std::int64_t> bound =
        limit < 0 ? std::nullopt : std::optional<std::int64_t>{limit};
    const auto f = min_cost_flow(g, price, 0, n - 1, bound);
    std::vector<Edge> usable;
    for (EdgeId i = 0; i < g.edge_count(); ++i) {
        if (edge(g, i).weight > 0) {
            usable.push_back({edge(g, i).from, edge(g, i).to, price[i]});
        }
    }
    const auto costly = Graph::make(n, usable, Directedness::directed);
    if (!costly) { return "make gives an error"; }
    const auto floyd_warshall_result = floyd_warshall(*costly);
    if (!floyd_warshall_result) { return "floyd_warshall gives an error"; }
    if (!floyd_warshall_result->negative_cycle.empty()) {
        return holds(!f && f == std::unexpected(MathError::not_implemented), "negative cycle accepted");
    }
    if (!f) {
        return "refused";
    }
    const auto [value, cost] = cheapest_flow(g, price, bound.value_or(kMax));
    std::int64_t paid = 0;
    std::vector<std::int64_t> net(n, 0);
    for (EdgeId i = 0; i < g.edge_count(); ++i) {
        if (f->flow[i] < 0 || f->flow[i] > edge(g, i).weight) {
            return "flow outside the capacity";
        }
        paid += f->flow[i] * price[i];
        net[edge(g, i).from] += f->flow[i];
        net[edge(g, i).to] -= f->flow[i];
    }
    for (Vertex v = 1; v + 1 < n; ++v) {
        if (net[v] != 0) {
            return "flow is not conserved";
        }
    }
    return holds(f->value == value && net[0] == value && f->cost == cost && paid == cost,
                 "not the cheapest largest flow");
}

auto proper(const Graph& g, const Colouring& c) -> bool {
    return c.colour.size() == g.vertex_count() &&
           std::ranges::all_of(c.colour, [&](std::size_t x) { return x < c.colours; }) &&
           std::ranges::all_of(g.edges(),
                               [&](const Edge& e) { return c.colour[e.from] != c.colour[e.to]; });
}

// 0 -> {1, 2} -> 3 with an edge 1 -> 2 and a direct one 0 -> 3: the cheapest path first often
// has to be undone.
auto crossed_diamond(const Longs& capacity, const Longs& price, std::int64_t limit)
    -> fuzz::Verdict {
    const std::vector<Edge> shape{{0, 1}, {0, 2}, {1, 2}, {1, 3}, {2, 3}, {0, 3}};
    std::vector<Edge> edges(shape);
    for (std::size_t i = 0; i < edges.size(); ++i) {
        edges[i].weight = capacity.at(i);
    }
    return Graph::make(4, edges, Directedness::directed).transform([&](const auto& value) -> fuzz::Verdict { return cost_flow(value, price, limit); }).value_or(fuzz::Verdict{"make gives an error"});
}

auto harder_colouring(const Graph& g) -> fuzz::Verdict {
    const std::size_t chromatic = chromatic_by_subsets(g);
    const auto c = optimal_colouring(g);
    return holds(c && proper(g, *c) && c->chromatic_number() == std::optional{chromatic},
                 std::format("chromatic number is {}", chromatic));
}

auto matching_and_cover(const Graph& g) -> fuzz::Verdict {
    const auto m = bipartite_matching(g);
    if (g.is_directed() || colourings(g, 2) == 0) {
        return holds(!m && m == std::unexpected(MathError::domain_error), "accepted a bad graph");
    }
    if (!m) {
        return "refused";
    }
    std::vector<std::size_t> ends;
    for (const EdgeId id : m->edges) {
        ends.push_back(edge(g, id).from);
        ends.push_back(edge(g, id).to);
    }
    const auto covered = [&](const Edge& e) {
        return std::ranges::contains(m->cover, e.from) || std::ranges::contains(m->cover, e.to);
    };
    return holds(distinct(ends) && std::ranges::all_of(g.edges(), covered) &&
                     m->cover.size() == m->edges.size() && m->edges.size() == largest_matching(g),
                 "matching and cover do not certify each other");
}

auto general_matching(const Graph& g) -> fuzz::Verdict {
    const auto m = maximum_matching(g);
    if (g.is_directed()) {
        return holds(!m, "accepted a directed graph");
    }
    std::vector<std::size_t> ends;
    for (const EdgeId id : m->edges) {
        ends.push_back(edge(g, id).from);
        ends.push_back(edge(g, id).to);
    }
    if (!distinct(ends) || m->edges.size() != largest_matching(g)) {
        return std::format("size {} instead of {}", m->edges.size(), largest_matching(g));
    }
    // Tutte-Berge: count the odd components left without the barrier.
    std::vector<Edge> kept;
    const auto barred = [&](Vertex v) { return std::ranges::contains(m->barrier, v); };
    for (const Edge& e : g.edges()) {
        if (!barred(e.from) && !barred(e.to)) {
            kept.push_back(e);
        }
    }
    const auto c = Graph::make(g.vertex_count(), kept).and_then([&](const auto& value) { return connected_components(value); });
    if (!c) { return "make gives an error"; }
    std::vector<std::size_t> size(c->count, 0);
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        size[c->label[v]] += barred(v) ? 0U : 1U;
    }
    const auto odd = static_cast<std::size_t>(
        std::ranges::count_if(size, [](std::size_t s) { return s % 2 == 1; }));
    return holds(2 * m->edges.size() + odd == g.vertex_count() + m->barrier.size(),
                 "the barrier does not certify the size");
}

auto assigned(const std::vector<Longs>& drawn, std::int64_t columns) -> fuzz::Verdict {
    std::vector<Longs> cost(drawn);
    for (Longs& row : cost) {
        row.resize(static_cast<std::size_t>(columns), 1);
    }
    const auto a = assignment(cost);
    const auto m = static_cast<std::size_t>(columns);
    if (cost.size() > m) {
        return holds(!a && a == std::unexpected(MathError::domain_error), "more rows than columns");
    }
    std::vector<std::size_t> order(m);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::optional<BigInt> best;
    do {
        BigInt total;
        for (std::size_t r = 0; r < cost.size(); ++r) {
            total = total.add(BigInt::from_i64(cost[r][order[r]]));
        }
        if (!best || total < *best) {
            best = total;
        }
    } while (std::ranges::next_permutation(order).found);
    if (!a) {
        return holds(a == std::unexpected(MathError::overflow) && !fits(*best), "refused");
    }
    BigInt total;
    for (std::size_t r = 0; r < cost.size(); ++r) {
        total = total.add(BigInt::from_i64(cost[r].at(a->column.at(r))));
    }
    return holds(a->column.size() == cost.size() && distinct(a->column) && total == *best &&
                     BigInt::from_i64(a->total) == *best,
                 "not the cheapest assignment");
}

auto colouring(const Graph& g, std::int64_t budget) -> fuzz::Verdict {
    const auto c = optimal_colouring(g);
    if (g.is_directed() ||
        std::ranges::any_of(g.edges(), [](const Edge& e) { return e.from == e.to; })) {
        return holds(!c, "accepted a bad graph");
    }
    std::size_t chromatic = 0;
    while (colourings(g, chromatic) == 0) {
        ++chromatic;
    }
    if (!c || !proper(g, *c) || c->chromatic_number() != std::optional{chromatic}) {
        return std::format("chromatic number is {}", chromatic);
    }
    const auto partial = optimal_colouring(g, static_cast<std::uint64_t>(budget));
    return holds(partial && proper(g, *partial) && partial->lower_bound <= chromatic &&
                     partial->colours >= chromatic,
                 "a small budget gave false bounds");
}

auto polynomial(const Graph& g) -> fuzz::Verdict {
    const auto p = chromatic_polynomial(g);
    if (g.is_directed()) {
        return holds(!p, "accepted a directed graph");
    }
    if (!p || p->size() != g.vertex_count() + 1) {
        return "wrong degree";
    }
    for (std::int64_t k = 0; k <= 4; ++k) {
        std::int64_t value = 0;
        for (const std::int64_t c : std::views::reverse(*p)) {
            value = value * k + c;
        }
        if (value != colourings(g, static_cast<std::size_t>(k))) {
            return std::format("P({}) = {} instead of {}", k, value,
                               colourings(g, static_cast<std::size_t>(k)));
        }
    }
    return fuzz::pass();
}

auto is_clique(const Graph& g, std::span<const Vertex> set) -> bool {
    return std::ranges::all_of(set, [&](Vertex u) {
        return std::ranges::all_of(set, [&](Vertex v) {
            return u == v || std::ranges::any_of(g.edges(), [&](const Edge& e) {
                       return (e.from == u && e.to == v) || (e.from == v && e.to == u);
                   });
        });
    });
}

auto cliques(const Graph& g, std::int64_t budget) -> fuzz::Verdict {
    const auto c = maximum_clique(g);
    if (g.is_directed()) {
        return holds(!c, "accepted a directed graph");
    }
    std::size_t largest = 0;
    for_each_subset(g.vertex_count(), [&](const std::vector<Vertex>& set) {
        if (set.size() > largest && is_clique(g, set)) {
            largest = set.size();
        }
    });
    if (!c || !is_clique(g, c->vertices) || c->clique_number() != std::optional{largest}) {
        return std::format("clique number is {}", largest);
    }
    const auto partial = maximum_clique(g, static_cast<std::uint64_t>(budget));
    return holds(partial && is_clique(g, partial->vertices) && partial->upper_bound >= largest &&
                     partial->vertices.size() <= largest,
                 "a small budget gave false bounds");
}

auto trees(const Graph& g) -> fuzz::Verdict {
    const auto count = spanning_tree_count(g);
    if (g.is_directed() || g.vertex_count() == 0) {
        return holds(!count, "accepted a bad graph");
    }
    std::int64_t expected = 0;
    for_each_subset(g.edge_count(), [&](const std::vector<EdgeId>& chosen) {
        expected += chosen.size() + 1 == g.vertex_count() && is_forest(g, chosen) ? 1 : 0;
    });
    return holds(count && *count == BigInt::from_i64(expected),
                 std::format("{} trees", expected));
}

auto maps_onto(const Graph& g, const Graph& h, std::span<const Vertex> m) -> bool {
    std::vector<std::pair<Vertex, Vertex>> image;
    std::vector<std::pair<Vertex, Vertex>> target;
    const auto ordered = [&](Vertex u, Vertex v) {
        return g.is_directed() ? std::pair{u, v} : std::pair{std::min(u, v), std::max(u, v)};
    };
    for (const Edge& e : g.edges()) {
        image.push_back(ordered(m[e.from], m[e.to]));
    }
    for (const Edge& e : h.edges()) {
        target.push_back(ordered(e.from, e.to));
    }
    std::ranges::sort(image);
    std::ranges::sort(target);
    return image == target;
}

// Whether some bijection maps g onto h: all of them are tried, vertex by vertex, and those that begin
// alike are left together at the first pair of vertices whose numbers of edges differ.
auto some_bijection(const Graph& g, const Graph& h) -> bool {
    const std::size_t n = g.vertex_count();
    const auto counts = [n](const Graph& graph) {
        std::vector<std::vector<int>> out(n, std::vector<int>(n, 0));
        for (const Edge& e : graph.edges()) {
            ++out[e.from][e.to];
            if (!graph.is_directed() && e.from != e.to) {
                ++out[e.to][e.from];
            }
        }
        return out;
    };
    const auto a = counts(g);
    const auto b = counts(h);
    std::vector<Vertex> image;
    const auto extend = [&](const auto& self) -> bool {
        const std::size_t v = image.size();
        if (v == n) {
            return true;
        }
        for (Vertex w = 0; w < n; ++w) {
            if (std::ranges::contains(image, w) || a[v][v] != b[w][w]) {
                continue;
            }
            const bool fits = std::ranges::all_of(std::views::iota(std::size_t{0}, v), [&](std::size_t u) {
                return a[u][v] == b[image[u]][w] && a[v][u] == b[w][image[u]];
            });
            if (fits) {
                image.push_back(w);
                if (self(self)) {
                    return true;
                }
                image.pop_back();
            }
        }
        return false;
    };
    return extend(extend);
}
auto isomorphic(const Graph& g, const Graph& h) -> fuzz::Verdict {
    const auto found = find_isomorphism(g, h);
    if (g.is_directed() != h.is_directed()) {
        return holds(!found, "compared a directed graph with an undirected one");
    }
    const bool exists = g.vertex_count() == h.vertex_count() && some_bijection(g, h);
    if (!found || found->has_value() != exists) {
        return "existence differs from trying every bijection";
    }
    return holds(!exists || maps_onto(g, h, **found), "the mapping is not an isomorphism");
}

// Two arcs exchange their heads, which keeps every degree: the hardest near miss.
auto switched(const Graph& g, std::int64_t i, std::int64_t j) -> fuzz::Verdict {
    std::vector<Edge> edges(g.edges().begin(), g.edges().end());
    if (edges.empty()) {
        return fuzz::skip();
    }
    std::swap(edges.at(static_cast<std::size_t>(i) % edges.size()).to,
              edges.at(static_cast<std::size_t>(j) % edges.size()).to);
    return isomorphic(g, rebuilt(g, g.vertex_count(), std::move(edges)));
}

// A renumbered copy must be recognised. Six-vertex pairs rarely match by chance.
auto renumbered(const Graph& g, std::int64_t seed) -> fuzz::Verdict {
    std::vector<Vertex> m(g.vertex_count());
    std::iota(m.begin(), m.end(), Vertex{0});
    std::mt19937_64 engine(static_cast<std::uint64_t>(seed));
    for (std::size_t i = m.size(); i > 1; --i) {
        std::swap(m.at(i - 1), m.at(engine() % i));
    }
    std::vector<Edge> edges;
    for (const Edge& e : g.edges()) {
        edges.push_back({m[e.from], m[e.to], e.weight});
    }
    std::ranges::reverse(edges);
    const Graph h = rebuilt(g, g.vertex_count(), std::move(edges));
    const auto found = find_isomorphism(g, h);
    return holds(found && found->has_value() && maps_onto(g, h, **found), "not recognised");
}

auto generators(std::int64_t n, std::int64_t k) -> fuzz::Verdict {
    const auto a = static_cast<std::size_t>(n);
    const auto b = static_cast<std::size_t>(k);
    const auto full = complete_graph(a);
    const auto path = path_graph(a);
    const auto cycle = cycle_graph(a);
    const auto grid = grid_graph(a, b);
    if (!full || !path || !grid || cycle.has_value() != (a >= 3)) {
        return "refused";
    }
    if (full->edge_count() != a * (a == 0 ? 0 : a - 1) / 2) {
        return "complete graph";
    }
    const auto maximum_clique_result = maximum_clique(*full);
    if (!maximum_clique_result) { return "maximum_clique gives an error"; }
    if (maximum_clique_result->vertices.size() != a) {
        return "complete graph";
    }
    if (path->edge_count() != (a == 0 ? 0 : a - 1) ||
        connected_components(*path)->count != (a == 0 ? 0U : 1U)) {
        return "path";
    }
    if (cycle && (cycle->edge_count() != a || cut_structure(*cycle).transform([](const auto& cuts) { return cuts.bridges.empty(); }) != true)) {
        return "cycle";
    }
    const std::size_t expected = a == 0 || b == 0 ? 0 : a * (b - 1) + b * (a - 1);
    return bipartition(*grid).transform([&](const auto& value) -> fuzz::Verdict { return holds(grid->vertex_count() == a * b && grid->edge_count() == expected &&
                     value.odd_cycle.empty(),
                 "grid"); }).value_or(fuzz::Verdict{"bipartition gives an error"});
}

auto value_type(const Graph& g) -> fuzz::Verdict {
    const std::vector<Edge> edges(g.edges().begin(), g.edges().end());
    const Graph same = rebuilt(g, g.vertex_count(), edges);
    return holds(same == g && same.edge_count() == edges.size() &&
                     same.to_string() == g.to_string() &&
                     g.to_string().starts_with(g.is_directed() ? "directed" : "undirected"),
                 "rebuilding changed the graph");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto any = graphs(8, 12, Shape::either, wild_weights());
    const auto plain = graphs(7, 11, Shape::undirected);
    const auto simple = graphs(7, 14, Shape::undirected, integers(1, 1), false);
    const auto mixed = graphs(7, 11, Shape::either);
    const auto size = integers(-1, 12);
    const auto costs = fuzz::vectors_of(integers(-4, 9), 0, 7);
    const auto rows = fuzz::vectors_of(
        fuzz::vectors_of(fuzz::mixed(integers(-9, 9), wild_weights(), 0.3), 0, 6), 0, 5);
    const auto longs = [](std::int64_t n) { return static_cast<std::size_t>(n); };

    return fuzz::Suite("fuzz: nimblecas.graph", 800)
        // The contract: no throw, no hang, the same answer twice.
        .function("make",
                  [longs](std::int64_t n, std::int64_t u, std::int64_t v) {
                      return Graph::make(longs(n), {{longs(u), longs(v)}});
                  },
                  fuzz::Arbitrary<std::int64_t>::make(), size, size)
        .function("complete_graph", [longs](std::int64_t n) { return complete_graph(longs(n)); },
                  fuzz::Arbitrary<std::int64_t>::make())
        .function("cycle_graph", [longs](std::int64_t n) { return cycle_graph(longs(n)); },
                  fuzz::Arbitrary<std::int64_t>::make())
        .function("path_graph", [longs](std::int64_t n) { return path_graph(longs(n)); },
                  fuzz::Arbitrary<std::int64_t>::make())
        .function("petersen_graph", [](bool) { return petersen_graph(); },
                  fuzz::Arbitrary<bool>::make())
        .function("grid_graph",
                  [longs](std::int64_t r, std::int64_t c) {
                      return grid_graph(longs(r), longs(c));
                  },
                  fuzz::Arbitrary<std::int64_t>::make(), fuzz::Arbitrary<std::int64_t>::make())
        .function("connected_components", connected_components, any)
        .function("strongly_connected_components", strongly_connected_components, any)
        .function("topological_order", topological_order, any)
        .function("cut_structure", cut_structure, any)
        .function("bipartition", bipartition, any)
        .function("euler_walk", euler_walk, any)
        .function("minimum_spanning_forest", minimum_spanning_forest, any)
        .function("bellman_ford",
                  [longs](const Graph& g, std::int64_t s) { return bellman_ford(g, longs(s)); },
                  any, size)
        .function("floyd_warshall", floyd_warshall, any)
        .function("max_flow",
                  [longs](const Graph& g, std::int64_t s, std::int64_t t) {
                      return max_flow(g, longs(s), longs(t));
                  },
                  graphs(8, 12, Shape::either, fuzz::mixed(integers(0, 9), wild_weights(), 0.3)),
                  size, size)
        .function("min_cost_flow",
                  [](const Graph& g, const Longs& price, std::int64_t limit) {
                      Longs fitted(price);
                      fitted.resize(g.edge_count(), 1);
                      return min_cost_flow(g, fitted, 0, 1, limit);
                  },
                  graphs(6, 9, Shape::either, fuzz::mixed(integers(0, 4), wild_weights(), 0.2)),
                  fuzz::vectors_of(wild_weights(), 0, 9), wild_weights())
        .function("bipartite_matching", bipartite_matching, any)
        .function("maximum_matching", maximum_matching, any)
        .function("assignment",
                  [](const std::vector<Longs>& c) {
                      return assignment(std::span<const Longs>{c});
                  },
                  rows)
        .function("optimal_colouring", [](const Graph& g) { return optimal_colouring(g); }, any)
        .function("maximum_clique", [](const Graph& g) { return maximum_clique(g); }, any)
        .function("spanning_tree_count", spanning_tree_count, any)
        .function("chromatic_polynomial", chromatic_polynomial, any)
        .function("find_isomorphism",
                  [](const Graph& g, const Graph& h) { return find_isomorphism(g, h); }, any, any)
        // The laws.
        .law("value_type", value_type, any)
        .law("generators", generators, integers(0, 12), integers(0, 6))
        .law("components", components, mixed)
        .law("strong_components", strong_components, graphs(7, 14, Shape::either))
        .law("ordering", ordering, graphs(7, 9, Shape::either))
        .law("cuts", cuts, mixed)
        .law("two_sides", two_sides, mixed)
        .law("eulerian", eulerian, graphs(5, 8, Shape::either))
        .law("spanning_forest", spanning_forest, graphs(7, 10, Shape::either, wild_weights()))
        .law("shortest_paths", shortest_paths, graphs(6, 9, Shape::either, wild_weights()))
        .law("shortest_paths_small", shortest_paths, graphs(7, 14, Shape::directed,
                                                            integers(-3, 9)))
        .law("all_pairs", all_pairs, graphs(6, 9, Shape::either, wild_weights()))
        .law("flow_and_cut", flow_and_cut,
             graphs(7, 12, Shape::either, fuzz::mixed(integers(0, 9), integers(kMax - 2, kMax),
                                                      0.1)))
        .law("flow_and_cut_dense", flow_and_cut, graphs(8, 30, Shape::either))
        .law("cost_flow", cost_flow, graphs(5, 7, Shape::directed, integers(0, 2)), costs,
             integers(-1, 5))
        .law("crossed_diamond", crossed_diamond, fuzz::vectors_of(integers(1, 2), 6, 6),
             fuzz::vectors_of(integers(0, 9), 6, 6), integers(1, 4))
        .law("matching_and_cover", matching_and_cover, graphs(10, 12, Shape::either))
        .law("general_matching", general_matching, graphs(11, 16, Shape::either))
        .law("assigned", assigned, rows, integers(0, 6))
        .law("colouring", colouring, simple, integers(0, 20))
        .law("harder_colouring", harder_colouring, three_colourable_graphs())
        .law("colouring_any", colouring, mixed, integers(0, 3))
        .law("polynomial", polynomial, simple)
        .law("cliques", cliques, graphs(8, 24, Shape::undirected), integers(0, 20))
        .law("trees", trees, plain)
        .law("isomorphic", isomorphic, graphs(5, 6, Shape::either), graphs(5, 6, Shape::either))
        .law("isomorphic_regular", isomorphic, regular_graphs(7, 2, true),
             regular_graphs(7, 2, true))
        .law("isomorphic_cubic", isomorphic, regular_graphs(6, 3, false),
             regular_graphs(6, 3, false))
        .law("switched", switched, regular_graphs(7, 2, true), integers(0, 13), integers(0, 13))
        .law("renumbered", renumbered, graphs(9, 16, Shape::either), integers(0, 1000000))
        // All vertices have one colour here, so that the search must go back on its choices.
        .law("renumbered_regular", renumbered, regular_graphs(9, 2, true), integers(0, 1000000))
        .run();
}
