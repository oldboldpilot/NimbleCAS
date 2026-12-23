// Graphs with given degrees, codes of labelled trees, colours for edges.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_realization;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.graph;

namespace nimblecas::graph_realization {

namespace {

constexpr std::size_t kMostVertices = 4096;
constexpr std::size_t kMostToSearch = 1000;
constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();
using Numbers = std::vector<std::size_t>;

// A vertex and the edges that it still needs.
struct Need {
    std::size_t degree = 0;
    Vertex vertex = 0;
    auto operator<=>(const Need&) const = default;
};
auto needs(std::span<const std::size_t> degrees, std::size_t first_name) -> std::vector<Need> {
    std::vector<Need> out;
    for (std::size_t v = 0; v < degrees.size(); ++v) {
        out.push_back({.degree = degrees[v], .vertex = first_name + v});
    }
    std::ranges::sort(out, std::greater{});
    return out;
}
// One less for the first ones; what was in order before stays so in two parts, which are merged.
auto serve(std::vector<Need>& sorted, std::size_t count) -> void {
    const auto cut = sorted.begin() + static_cast<std::ptrdiff_t>(count);
    std::for_each(sorted.begin(), cut, [](Need& n) { --n.degree; });
    std::ranges::inplace_merge(sorted, cut, std::greater{});
}
auto graph_of(std::size_t n, std::vector<Edge> edges) -> Result<Graph> {
    for (Edge& e : edges) {
        std::tie(e.from, e.to) = std::pair{std::min(e.from, e.to), std::max(e.from, e.to)};
    }
    std::ranges::sort(edges, {}, [](const Edge& e) { return std::pair{e.from, e.to}; });
    return Graph::make(n, std::move(edges));
}

}  // namespace

// ---- Degrees -----------------------------------------------------------------------------------

auto is_degree_sequence(std::span<const std::size_t> degrees) -> Result<bool> {
    const std::size_t n = degrees.size();
    if (n > kMostVertices) {
        return make_error<bool>(MathError::overflow);
    }
    if (std::ranges::any_of(degrees, [&](std::size_t d) { return d >= n; })) {
        return false;
    }
    Numbers d(degrees.begin(), degrees.end());
    std::ranges::sort(d, std::greater{});
    // The k greatest need no more than all edges among them and what the others can give them.
    std::size_t sum = 0;
    for (std::size_t k = 1; k <= n; ++k) {
        sum += d.at(k - 1);
        const std::size_t others = std::ranges::fold_left(d | std::views::drop(static_cast<std::ptrdiff_t>(k)), k * (k - 1), [&](std::size_t s, std::size_t x) { return s + std::min(x, k); });
        if (sum > others) {
            return false;
        }
    }
    return sum % 2 == 0;
}
auto graph_with_degrees(std::span<const std::size_t> degrees) -> Result<Graph> {
    return is_degree_sequence(degrees).and_then([&](bool good) {
        if (!good) {
            return make_error<Graph>(MathError::domain_error);
        }
        std::vector<Edge> edges;
        auto open = needs(degrees, 0);
        while (!open.empty() && open.front().degree > 0) {
            const Need now = open.front();
            open.erase(open.begin());
            for (const Need& other : open | std::views::take(static_cast<std::ptrdiff_t>(now.degree))) {
                edges.push_back({.from = now.vertex, .to = other.vertex});
            }
            serve(open, now.degree);  // there are enough: the degrees were checked
        }
        return graph_of(degrees.size(), std::move(edges));
    });
}
auto bipartite_with_degrees(std::span<const std::size_t> first, std::span<const std::size_t> second) -> Result<Graph> {
    if (first.size() > kMostVertices || second.size() > kMostVertices || first.size() + second.size() > kMostVertices) {
        return make_error<Graph>(MathError::overflow);
    }
    std::vector<Edge> edges;
    auto open = needs(second, first.size());
    for (const Need& now : needs(first, 0)) {
        if (now.degree > open.size() || (now.degree > 0 && open.at(now.degree - 1).degree == 0)) {
            return make_error<Graph>(MathError::domain_error);
        }
        for (const Need& other : open | std::views::take(static_cast<std::ptrdiff_t>(now.degree))) {
            edges.push_back({.from = now.vertex, .to = other.vertex});
        }
        serve(open, now.degree);
    }
    return !open.empty() && open.front().degree > 0 ? make_error<Graph>(MathError::domain_error) : graph_of(first.size() + second.size(), std::move(edges));
}

// ---- Labelled trees ----------------------------------------------------------------------------

auto tree_code(const Graph& tree) -> Result<std::vector<Vertex>> {
    const std::size_t n = tree.vertex_count();
    if (tree.is_directed() || n == 0 || tree.edge_count() != n - 1) {
        return make_error<std::vector<Vertex>>(MathError::domain_error);
    }
    // The sum of the neighbours that are left is the only one of a leaf.
    Numbers degree(n);
    Numbers sum(n);
    for (const Edge& e : tree.edges()) {
        ++degree[e.from];
        ++degree[e.to];
        sum[e.from] += e.to;
        sum[e.to] += e.from;
    }
    std::vector<Vertex> code;
    std::size_t gone = 0;
    for (std::size_t next = 0; next < n; ++next) {
        // From a leaf on, as long as the next one is a new leaf below the place that was reached.
        for (std::size_t leaf = next; leaf <= next && degree[leaf] == 1;) {
            const std::size_t other = sum[leaf];
            degree[leaf] = 0;
            ++gone;
            if (other >= n || degree[other] == 0) {
                return make_error<std::vector<Vertex>>(MathError::domain_error);  // a loop
            }
            sum[other] -= leaf;
            --degree[other];
            code.push_back(other);
            leaf = other;
        }
    }
    if (gone + 1 != n) {
        return make_error<std::vector<Vertex>>(MathError::domain_error);  // a circuit is left
    }
    code.resize(n < 2 ? 0 : n - 2);
    return code;
}
auto tree_from_code(std::span<const Vertex> code) -> Result<Graph> {
    const std::size_t n = code.size() + 2;
    if (n > Graph::kMaxVertices) {
        return make_error<Graph>(MathError::overflow);
    }
    if (std::ranges::any_of(code, [&](Vertex v) { return v >= n; })) {
        return make_error<Graph>(MathError::domain_error);
    }
    Numbers degree(n, 1);
    std::ranges::for_each(code, [&](Vertex v) { ++degree[v]; });
    std::vector<Edge> edges;
    std::size_t next = 0;  // no leaf is below it, but for the one in hand
    const auto find_leaf = [&] {
        while (degree[next] != 1) {
            ++next;
        }
        return next++;
    };
    std::size_t leaf = find_leaf();
    for (const Vertex v : code) {
        edges.push_back({.from = leaf, .to = v});
        leaf = --degree[v] == 1 && v < next ? v : find_leaf();
    }
    edges.push_back({.from = leaf, .to = n - 1});  // the greatest vertex is never the least leaf
    return graph_of(n, std::move(edges));
}
auto count_trees_with_degrees(std::span<const std::size_t> degrees) -> Result<BigInt> {
    const std::size_t n = degrees.size();
    if (n > kMostVertices) {
        return make_error<BigInt>(MathError::overflow);
    }
    const auto number = [](std::size_t x) { return BigInt::from_u64(x); };
    if (n < 2) {
        return number(n == 1 && degrees.front() == 0 ? 1 : 0);
    }
    if (std::ranges::any_of(degrees, [&](std::size_t d) { return d == 0 || d >= n; }) || std::ranges::fold_left(degrees, std::size_t{0}, std::plus{}) != 2 * (n - 1)) {
        return number(0);
    }
    // Vertex v is in the code degrees[v] - 1 times: choose its places among those that are left.
    Result<BigInt> ways = number(1);
    std::size_t places = n - 2;
    for (const std::size_t d : degrees) {
        for (std::size_t k = 1; k < d; ++k) {
            ways = ways.and_then([&](const BigInt& w) { return (w * number(places - k + 1)).divide(number(k)); });
        }
        places -= d - 1;
    }
    return ways;
}

// ---- Colours for edges -------------------------------------------------------------------------

namespace {

// For each vertex and colour the edge that has it.
class Palette {
public:
    Palette(const Graph& g, std::size_t colours) : edges_(g.edges()), at_(g.vertex_count(), Numbers(colours, kNone)), colour_(g.edge_count(), kNone) {}
    [[nodiscard]] auto colours() const -> const Numbers& { return colour_; }
    [[nodiscard]] auto edge_at(Vertex v, std::size_t colour) const -> std::size_t { return at_[v].at(colour); }
    [[nodiscard]] auto is_free(Vertex v, std::size_t colour) const -> bool { return edge_at(v, colour) == kNone; }
    [[nodiscard]] auto first_free(Vertex v) const -> std::size_t { return static_cast<std::size_t>(std::ranges::find(at_[v], kNone) - at_[v].begin()); }
    [[nodiscard]] auto other_end(std::size_t e, Vertex v) const -> Vertex { return edges_[e].from == v ? edges_[e].to : edges_[e].from; }
    auto paint(std::size_t e, std::size_t colour) -> void {
        clear(e);
        colour_[e] = colour;
        at_[edges_[e].from].at(colour) = e;
        at_[edges_[e].to].at(colour) = e;
    }
    auto clear(std::size_t e) -> void {
        if (const std::size_t old = std::exchange(colour_[e], kNone); old != kNone) {
            at_[edges_[e].from].at(old) = kNone;
            at_[edges_[e].to].at(old) = kNone;
        }
    }
    // The path of edges with the colours a, b, a, ... from a vertex on, with the colours exchanged.
    auto flip(Vertex v, std::size_t a, std::size_t b) -> void {
        std::vector<std::pair<std::size_t, std::size_t>> path;
        for (std::size_t e = edge_at(v, a); e != kNone; e = edge_at(v, a)) {
            path.emplace_back(e, b);
            v = other_end(e, v);
            std::swap(a, b);
        }
        std::ranges::for_each(path, [&](const auto& p) { clear(p.first); });
        std::ranges::for_each(path, [&](const auto& p) { paint(p.first, p.second); });
    }

private:
    std::span<const Edge> edges_;
    std::vector<Numbers> at_;
    Numbers colour_;
};

// Colours the edges around u so that edge e = uv gets one, with one colour more than the greatest degree.
auto paint_by_fan(Palette& p, std::size_t e, Vertex u, Vertex v, std::span<const Numbers> edges_of) -> void {
    // Each edge of the fan has a colour that is free at the end of the one before.
    Numbers fan{e};
    std::vector<Vertex> ends{v};
    std::set<std::size_t> used{e};
    for (bool more = true; more;) {
        more = false;
        for (const std::size_t f : edges_of[u]) {
            if (p.colours()[f] != kNone && !used.contains(f) && p.is_free(ends.back(), p.colours()[f])) {
                used.insert(f);
                fan.push_back(f);
                ends.push_back(p.other_end(f, u));
                more = true;
                break;
            }
        }
    }
    const std::size_t here = p.first_free(u);
    const std::size_t there = p.first_free(ends.back());
    p.flip(u, there, here);
    // Now `there` is free at u. The fan is good up to the first end where it is free too.
    std::size_t last = 0;
    while (!p.is_free(ends.at(last), there)) {
        ++last;
    }
    Numbers next;
    for (std::size_t i = 0; i < last; ++i) {
        const std::size_t after = fan.at(i + 1);
        next.push_back(p.colours()[after]);
    }
    next.push_back(there);
    for (std::size_t i = 0; i <= last; ++i) {
        p.clear(fan[i]);
    }
    for (std::size_t i = 0; i <= last; ++i) {
        p.paint(fan[i], next[i]);
    }
}
auto count_colours(const Numbers& colours) -> std::size_t { return colours.empty() ? 0 : std::ranges::max(colours) + 1; }

struct Shape {
    std::vector<Numbers> edges_of;
    std::size_t degree = 0;
};
auto shape_of(const Graph& g) -> Shape {
    Shape out{.edges_of = std::vector<Numbers>(g.vertex_count())};
    for (std::size_t e = 0; e < g.edge_count(); ++e) {
        out.edges_of[g.edges()[e].from].push_back(e);
        out.edges_of[g.edges()[e].to].push_back(e);
    }
    for (const Numbers& es : out.edges_of) {
        out.degree = std::max(out.degree, es.size());
    }
    return out;
}
// Of the edges without a colour the one with the fewest left, and these.
struct Tight {
    std::size_t edge = kNone;
    Numbers choices;
};
auto tightest(const Graph& g, const Palette& p, std::size_t colours, std::size_t used) -> Tight {
    Tight out;
    for (std::size_t e = 0; e < g.edge_count(); ++e) {
        if (p.colours()[e] != kNone) {
            continue;
        }
        Numbers choices;
        // All colours that are not in use yet are alike: one is enough.
        for (std::size_t c = 0; c < std::min(colours, used + 1); ++c) {
            if (p.is_free(g.edges()[e].from, c) && p.is_free(g.edges()[e].to, c)) {
                choices.push_back(c);
            }
        }
        if (out.edge == kNone || choices.size() < out.choices.size()) {
            out = {.edge = e, .choices = std::move(choices)};
        }
        if (out.choices.empty()) {
            break;
        }
    }
    return out;
}

}  // namespace

auto edge_colouring(const Graph& g) -> Result<EdgeColouring> {
    const auto edges = g.edges();
    if (g.is_directed() || std::ranges::any_of(edges, [](const Edge& e) { return e.from == e.to; })) {
        return make_error<EdgeColouring>(MathError::domain_error);
    }
    const Shape shape = shape_of(g);
    const std::size_t n = g.vertex_count();
    if (n > 0 && shape.degree + 2 > (std::size_t{1} << 24) / n) {
        return make_error<EdgeColouring>(MathError::overflow);
    }
    return bipartition(g).and_then([&](const Bipartition& parts) -> Result<EdgeColouring> {
        if (parts.odd_cycle.empty()) {
            Palette p(g, shape.degree);
            for (std::size_t e = 0; e < edges.size(); ++e) {
                // A colour that is free at one end becomes free at the other: the path from there
                // cannot come back, because each side is entered by one of the two colours only.
                const std::size_t a = p.first_free(edges[e].from);
                const std::size_t b = p.first_free(edges[e].to);
                p.flip(edges[e].to, a, b);
                p.paint(e, a);
            }
            return EdgeColouring{.colours = p.colours(), .count = count_colours(p.colours()), .is_optimal = true};
        }
        std::set<std::pair<Vertex, Vertex>> pairs;
        if (!std::ranges::all_of(edges, [&](const Edge& e) { return pairs.insert(std::minmax(e.from, e.to)).second; })) {
            return make_error<EdgeColouring>(MathError::domain_error);
        }
        Palette p(g, shape.degree + 1);
        for (std::size_t e = 0; e < edges.size(); ++e) {
            paint_by_fan(p, e, edges[e].from, edges[e].to, shape.edges_of);
        }
        EdgeColouring out{.colours = p.colours()};
        // The names without gaps: a colour may have lost all its edges.
        std::map<std::size_t, std::size_t> name;
        for (std::size_t& c : out.colours) {
            c = name.try_emplace(c, name.size()).first->second;
        }
        out.count = name.size();
        // A colour has at most n / 2 edges.
        out.is_optimal = out.count == shape.degree || edges.size() > shape.degree * (n / 2);
        return out;
    });
}
auto fewest_edge_colours(const Graph& g, std::uint64_t steps) -> Result<EdgeColouring> {
    if (steps > std::uint64_t{1} << 32) {
        return make_error<EdgeColouring>(MathError::overflow);
    }
    return edge_colouring(g).transform([&](EdgeColouring known) {
        if (known.is_optimal || g.edge_count() > kMostToSearch) {
            return known;
        }
        const std::size_t colours = known.count - 1;
        Palette p(g, colours);
        struct Level {
            Tight tight;
            std::size_t next = 0;
            std::size_t used = 0;  // colours in use before this edge
        };
        std::vector<Level> levels{{.tight = tightest(g, p, colours, 0)}};
        while (!levels.empty()) {
            Level& now = levels.back();
            if (now.tight.edge == kNone) {
                return EdgeColouring{.colours = p.colours(), .count = colours, .is_optimal = true};
            }
            p.clear(now.tight.edge);
            if (now.next == now.tight.choices.size()) {
                levels.pop_back();
                continue;
            }
            if (steps == 0) {
                return known;
            }
            --steps;
            const std::size_t c = now.tight.choices[now.next++];
            p.paint(now.tight.edge, c);
            const std::size_t used = std::max(now.used, c + 1);
            levels.push_back({.tight = tightest(g, p, colours, used), .used = used});
        }
        known.is_optimal = true;
        return known;
    });
}

}  // namespace nimblecas::graph_realization
