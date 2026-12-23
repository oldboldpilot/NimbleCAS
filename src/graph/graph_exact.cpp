// NimbleCAS graphs: colouring, cliques, spanning tree counts, the chromatic polynomial and
// isomorphism. All but the tree count are exponential in the worst case, hence the size limits
// and node budgets.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;

namespace nimblecas {
namespace {

using graph_detail::adjacency;
using graph_detail::Arc;

constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();

// The simple graph underneath: who is adjacent to whom, without loops or multiplicity.
struct Simple {
    std::vector<std::vector<std::uint8_t>> joined;
    std::vector<std::vector<Vertex>> neighbours;
};

auto simple(const Graph& g) -> Simple {
    const std::size_t n = g.vertex_count();
    Simple s{.joined = std::vector<std::vector<std::uint8_t>>(n, std::vector<std::uint8_t>(n, 0)),
             .neighbours = std::vector<std::vector<Vertex>>(n)};
    for (const Edge& e : g.edges()) {
        if (e.from != e.to && s.joined[e.from][e.to] == 0) {
            s.joined[e.from][e.to] = s.joined[e.to][e.from] = 1;
            s.neighbours[e.from].push_back(e.to);
            s.neighbours[e.to].push_back(e.from);
        }
    }
    return s;
}

// --- Colouring ---------------------------------------------------------------

// The colours in use and, for each vertex and colour, how many neighbours have it.
class Partial {
public:
    explicit Partial(const Simple& s)
        : graph_(s),
          colour_(s.neighbours.size(), kNone),
          count_(s.neighbours.size(), std::vector<std::size_t>(s.neighbours.size(), 0)),
          saturation_(s.neighbours.size(), 0) {}

    auto set(Vertex v, std::size_t c) -> void {
        colour_[v] = c;
        for (const Vertex w : graph_.neighbours[v]) {
            saturation_[w] += count_[w][c]++ == 0 ? 1 : 0;
        }
    }
    auto clear(Vertex v) -> void {
        const std::size_t c = colour_[v];
        colour_[v] = kNone;
        for (const Vertex w : graph_.neighbours[v]) {
            saturation_[w] -= --count_[w][c] == 0 ? 1 : 0;
        }
    }
    [[nodiscard]] auto free_for(Vertex v, std::size_t c) const -> bool { return count_[v][c] == 0; }
    [[nodiscard]] auto colours() const -> const std::vector<std::size_t>& { return colour_; }

    // DSATUR: the uncoloured vertex with most colours next to it, then most neighbours.
    [[nodiscard]] auto pick() const -> std::size_t {
        std::size_t best = kNone;
        for (Vertex v = 0; v < colour_.size(); ++v) {
            if (colour_[v] == kNone &&
                (best == kNone || std::pair{saturation_[v], graph_.neighbours[v].size()} >
                                      std::pair{saturation_[best],
                                                graph_.neighbours[best].size()})) {
                best = v;
            }
        }
        return best;
    }

private:
    const Simple& graph_;
    std::vector<std::size_t> colour_;
    std::vector<std::vector<std::size_t>> count_;
    std::vector<std::size_t> saturation_;
};

auto greedy_colouring(const Simple& s) -> std::vector<std::size_t> {
    Partial partial(s);
    for (std::size_t v = partial.pick(); v != kNone; v = partial.pick()) {
        std::size_t c = 0;
        while (!partial.free_for(v, c)) {
            ++c;
        }
        partial.set(v, c);
    }
    return partial.colours();
}

auto colour_count(const std::vector<std::size_t>& colour) -> std::size_t {
    return colour.empty() ? 0 : std::ranges::max(colour) + 1;
}

// A maximal clique grown from each vertex: a lower bound for the chromatic number.
auto greedy_clique(const Simple& s) -> std::size_t {
    std::size_t best = 0;
    for (Vertex v = 0; v < s.neighbours.size(); ++v) {
        std::vector<Vertex> clique{v};
        for (const Vertex w : s.neighbours[v]) {
            if (std::ranges::all_of(clique, [&](Vertex u) { return s.joined[u][w] != 0; })) {
                clique.push_back(w);
            }
        }
        best = std::max(best, clique.size());
    }
    return best;
}

// --- Cliques -----------------------------------------------------------------

// Candidates with a greedy colour number each, ascending: a clique among the candidates up to
// and including one with number k has at most k vertices.
struct Candidates {
    std::vector<std::pair<Vertex, std::size_t>> items;
};

auto colour_sort(const Simple& s, const std::vector<Vertex>& vertices) -> Candidates {
    std::vector<std::vector<Vertex>> classes;
    for (const Vertex v : vertices) {
        const auto fits = std::ranges::find_if(classes, [&](const std::vector<Vertex>& c) {
            return std::ranges::none_of(c, [&](Vertex u) { return s.joined[u][v] != 0; });
        });
        if (fits == classes.end()) {
            classes.push_back({v});
        } else {
            fits->push_back(v);
        }
    }
    Candidates out;
    std::size_t number = 0;
    for (const auto& c : classes) {
        ++number;
        for (const Vertex v : c) {
            out.items.emplace_back(v, number);
        }
    }
    return out;
}

// --- Chromatic polynomial ----------------------------------------------------

using Coefficients = std::vector<std::int64_t>;  // constant term first
using Masks = std::vector<std::uint16_t>;        // the neighbours of each vertex

// Merge v into u < v; the last vertex takes v's number.
auto contracted(Masks g, std::size_t u, std::size_t v) -> Masks {
    const std::size_t last = g.size() - 1;
    const auto bit = [](std::size_t i) { return static_cast<std::uint16_t>(1U << i); };
    g[u] = static_cast<std::uint16_t>((g[u] | g[v]) & ~(bit(u) | bit(v)));
    for (std::size_t w = 0; w < g.size(); ++w) {
        if ((g[u] & bit(w)) != 0) {
            g[w] |= bit(u);
        }
    }
    g[v] = g[last];
    g.pop_back();
    for (std::uint16_t& m : g) {
        const bool had_last = (m & bit(last)) != 0;
        m = static_cast<std::uint16_t>(m & ~(bit(v) | bit(last)));
        if (had_last && v != last) {
            m |= bit(v);
        }
    }
    return g;
}

// Deletion-contraction P(G) = P(G - e) - P(G / e) down to edgeless graphs, or, for dense
// graphs, the same identity read as P(G) = P(G + uv) + P(G / uv) up to complete ones. Each call
// removes a vertex, or moves an edge further from the middle, so the depth is at most n^2.
auto polynomial_of(const Masks& g, std::map<Masks, Coefficients>& known) -> Coefficients {
    if (const auto it = known.find(g); it != known.end()) {
        return it->second;
    }
    const std::size_t n = g.size();
    std::size_t degrees = 0;
    for (const std::uint16_t m : g) {
        degrees += static_cast<std::size_t>(std::popcount(m));
    }
    Coefficients p(n + 1, 0);
    const std::size_t pairs = n * (n - (n > 0 ? 1 : 0));
    if (degrees == 0) {
        p.back() = 1;
    } else if (degrees == pairs) {
        p.front() = 1;  // t (t - 1) ... (t - n + 1)
        for (std::size_t k = 0; k < n; ++k) {
            Coefficients next(n + 1, 0);
            for (std::size_t i = 0; i < n; ++i) {
                *std::next(next.begin(), static_cast<std::ptrdiff_t>(i) + 1) += p[i];
                next[i] -= static_cast<std::int64_t>(k) * p[i];
            }
            p = std::move(next);
        }
    } else {
        const bool dense = 2 * degrees > pairs;
        // The first edge of a sparse graph, the first missing one of a dense graph.
        std::size_t u = 0;
        std::size_t v = 0;
        for (std::size_t i = 0; i < n && v == 0; ++i) {
            for (std::size_t j = i + 1; j < n; ++j) {
                if (((g[i] >> j) & 1U) == (dense ? 0U : 1U)) {
                    u = i;
                    v = j;
                    break;
                }
            }
        }
        Masks other = g;
        other[u] = static_cast<std::uint16_t>(other[u] ^ (1U << v));
        other[v] = static_cast<std::uint16_t>(other[v] ^ (1U << u));
        p = polynomial_of(other, known);
        const Coefficients merged = polynomial_of(contracted(g, u, v), known);
        for (std::size_t i = 0; i < merged.size(); ++i) {
            p[i] += dense ? merged[i] : -merged[i];
        }
    }
    known.emplace(g, p);
    return p;
}

// --- Isomorphism -------------------------------------------------------------

using Counts = std::vector<std::vector<std::size_t>>;  // edges from i to j

auto multiplicities(const Graph& g) -> Counts {
    Counts m(g.vertex_count(), std::vector<std::size_t>(g.vertex_count(), 0));
    for (const Edge& e : g.edges()) {
        ++m[e.from][e.to];
        if (!g.is_directed() && e.from != e.to) {
            ++m[e.to][e.from];
        }
    }
    return m;
}

// Colour refinement run on both graphs together, so that equal colours are comparable: vertices
// differ if their loops, or the multiset of (colour, edges out, edges in), differ.
auto refine(const Counts& a, const Counts& b)
    -> std::pair<std::vector<std::size_t>, std::vector<std::size_t>> {
    using Signature = std::pair<std::size_t, std::vector<std::array<std::size_t, 3>>>;
    const std::size_t n = a.size();
    std::vector<std::size_t> ca(n, 0);
    std::vector<std::size_t> cb(n, 0);
    for (std::size_t round = 0; round < n; ++round) {
        std::map<Signature, std::size_t> names;
        const auto step = [&](const Counts& m, const std::vector<std::size_t>& colour) {
            std::vector<std::size_t> out(n);
            for (Vertex v = 0; v < n; ++v) {
                Signature s{colour[v], {}};
                s.second.push_back({n, m[v][v], 0});
                for (Vertex w = 0; w < n; ++w) {
                    if (w != v && (m[v][w] != 0 || m[w][v] != 0)) {
                        s.second.push_back({colour[w], m[v][w], m[w][v]});
                    }
                }
                std::ranges::sort(s.second);
                out[v] = names.try_emplace(std::move(s), names.size()).first->second;
            }
            return out;
        };
        auto next_a = step(a, ca);
        cb = step(b, cb);
        ca = std::move(next_a);
    }
    return {ca, cb};
}

}  // namespace

auto optimal_colouring(const Graph& g, std::uint64_t node_budget) -> Result<Colouring> {
    if (g.is_directed() ||
        std::ranges::any_of(g.edges(), [](const Edge& e) { return e.from == e.to; })) {
        return make_error<Colouring>(MathError::domain_error);
    }
    const std::size_t n = g.vertex_count();
    if (n > 1024) {
        return make_error<Colouring>(MathError::not_implemented);
    }
    const Simple s = simple(g);
    Colouring out{.colour = greedy_colouring(s), .colours = 0, .lower_bound = greedy_clique(s)};
    out.colours = colour_count(out.colour);
    if (out.colours == out.lower_bound) {
        return out;
    }
    // Branch and bound for a colouring with fewer than out.colours colours.
    struct Frame {
        Vertex v;
        std::size_t next;    // the next colour to try
        std::size_t in_use;  // colours used by the vertices above this frame
    };
    Partial partial(s);
    std::vector<Frame> stack{{partial.pick(), 0, 0}};
    std::uint64_t nodes = 0;
    while (!stack.empty()) {
        Frame& top = stack.back();
        if (partial.colours()[top.v] != kNone) {
            partial.clear(top.v);
        }
        // One new colour at most: the unused ones are interchangeable.
        const std::size_t end = std::min(top.in_use + 1, out.colours - 1);
        std::size_t c = top.next;
        while (c < end && !partial.free_for(top.v, c)) {
            ++c;
        }
        if (c >= end) {
            stack.pop_back();
            continue;
        }
        if (++nodes > node_budget) {
            return out;
        }
        top.next = c + 1;
        partial.set(top.v, c);
        const std::size_t in_use = std::max(top.in_use, c + 1);
        const std::size_t v = partial.pick();
        if (v != kNone) {
            stack.push_back({v, 0, in_use});
            continue;
        }
        out.colour = partial.colours();
        out.colours = in_use;
        if (out.colours == out.lower_bound) {
            return out;
        }
    }
    out.lower_bound = out.colours;  // the search space is exhausted
    return out;
}

auto maximum_clique(const Graph& g, std::uint64_t node_budget) -> Result<Clique> {
    if (g.is_directed()) {
        return make_error<Clique>(MathError::domain_error);
    }
    const std::size_t n = g.vertex_count();
    if (n > 1024) {
        return make_error<Clique>(MathError::not_implemented);
    }
    const Simple s = simple(g);
    std::vector<Vertex> all(n);
    std::iota(all.begin(), all.end(), Vertex{0});
    std::ranges::stable_sort(all, std::greater{},
                             [&](Vertex v) { return s.neighbours[v].size(); });
    std::vector<Candidates> stack{colour_sort(s, all)};
    const std::size_t root_bound = n == 0 ? 0 : stack.back().items.back().second;
    std::vector<Vertex> current;  // one vertex for each frame below the top
    Clique out{.vertices = {}, .upper_bound = root_bound};
    std::uint64_t nodes = 0;
    bool complete = true;
    while (!stack.empty()) {
        auto& items = stack.back().items;
        if (items.empty() || current.size() + items.back().second <= out.vertices.size()) {
            stack.pop_back();
            if (!current.empty()) {
                current.pop_back();
            }
            continue;
        }
        if (++nodes > node_budget) {
            complete = false;
            break;
        }
        const Vertex v = items.back().first;
        items.pop_back();
        std::vector<Vertex> next;
        for (const auto& [w, number] : items) {
            if (s.joined[v][w] != 0) {
                next.push_back(w);
            }
        }
        current.push_back(v);
        if (next.empty()) {
            if (current.size() > out.vertices.size()) {
                out.vertices = current;
            }
            current.pop_back();
        } else {
            stack.push_back(colour_sort(s, next));
        }
    }
    std::ranges::sort(out.vertices);
    if (complete) {
        out.upper_bound = out.vertices.size();
    }
    return out;
}

auto spanning_tree_count(const Graph& g) -> Result<BigInt> {
    const std::size_t n = g.vertex_count();
    if (g.is_directed() || n == 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (n > 128) {
        return make_error<BigInt>(MathError::not_implemented);
    }
    if (connected_components(g)->count > 1) {
        return BigInt{};
    }
    if (n == 1) {
        return BigInt::from_i64(1);
    }
    // The Laplacian; its determinant without the first row and column counts the trees.
    std::vector<std::vector<std::int64_t>> laplacian(n, std::vector<std::int64_t>(n, 0));
    for (const Edge& e : g.edges()) {
        if (e.from != e.to) {
            ++laplacian[e.from][e.from];
            ++laplacian[e.to][e.to];
            --laplacian[e.from][e.to];
            --laplacian[e.to][e.from];
        }
    }
    std::vector<std::vector<BigRational>> rows;
    for (const auto& row : laplacian | std::views::drop(1)) {
        auto& out = rows.emplace_back();
        for (const std::int64_t value : row | std::views::drop(1)) {
            out.push_back(BigRational::from_int(value));
        }
    }
    const auto matrix = BigMatrix::from_rows(std::move(rows));
    if (!matrix) {
        return make_error<BigInt>(matrix.error());
    }
    const auto determinant = matrix->determinant();
    if (!determinant) {
        return make_error<BigInt>(determinant.error());
    }
    return determinant->numerator();  // an integer matrix has an integer determinant
}

auto chromatic_polynomial(const Graph& g) -> Result<std::vector<std::int64_t>> {
    if (g.is_directed()) {
        return make_error<Coefficients>(MathError::domain_error);
    }
    const std::size_t n = g.vertex_count();
    if (n > 10) {
        return make_error<Coefficients>(MathError::not_implemented);
    }
    Masks masks(n, 0);
    for (const Edge& e : g.edges()) {
        if (e.from == e.to) {
            return Coefficients(n + 1, 0);
        }
        masks[e.from] = static_cast<std::uint16_t>(masks[e.from] | (1U << e.to));
        masks[e.to] = static_cast<std::uint16_t>(masks[e.to] | (1U << e.from));
    }
    std::map<Masks, Coefficients> known;
    return polynomial_of(masks, known);
}

auto find_isomorphism(const Graph& g, const Graph& h, std::uint64_t node_budget)
    -> Result<std::optional<std::vector<Vertex>>> {
    using Mapping = std::optional<std::vector<Vertex>>;
    if (g.is_directed() != h.is_directed()) {
        return make_error<Mapping>(MathError::domain_error);
    }
    const std::size_t n = g.vertex_count();
    if (n > 64 || h.vertex_count() > 64) {
        return make_error<Mapping>(MathError::not_implemented);
    }
    if (n != h.vertex_count() || g.edge_count() != h.edge_count()) {
        return Mapping{};
    }
    const Counts a = multiplicities(g);
    const Counts b = multiplicities(h);
    const auto [ca, cb] = refine(a, b);
    std::vector<std::size_t> sa = ca;
    std::vector<std::size_t> sb = cb;
    std::ranges::sort(sa);
    std::ranges::sort(sb);
    if (sa != sb) {
        return Mapping{};
    }
    // Map vertices next to already mapped ones first, rarest colour first: wrong choices then
    // fail early.
    std::vector<Vertex> order;
    std::vector<std::uint8_t> placed(n, 0);
    std::vector<std::size_t> links(n, 0);
    while (order.size() < n) {
        std::size_t best = kNone;
        const auto key = [&](Vertex v) {
            return std::pair{links[v], n - static_cast<std::size_t>(std::ranges::count(ca, ca[v]))};
        };
        for (Vertex v = 0; v < n; ++v) {
            if (placed[v] == 0 && (best == kNone || key(v) > key(best))) {
                best = v;
            }
        }
        order.push_back(best);
        placed[best] = 1;
        for (Vertex w = 0; w < n; ++w) {
            links[w] += a[best][w] != 0 || a[w][best] != 0 ? 1 : 0;
        }
    }
    std::vector<Vertex> image(n, kNone);
    std::vector<std::uint8_t> taken(n, 0);
    std::vector<Vertex> next{0};  // for each depth, the next image to try
    std::uint64_t nodes = 0;
    while (!next.empty()) {
        const std::size_t depth = next.size() - 1;
        if (depth == n) {
            return Mapping{std::move(image)};
        }
        const Vertex v = order[depth];
        if (image[v] != kNone) {
            taken[image[v]] = 0;
            image[v] = kNone;
        }
        const auto consistent = [&](Vertex w) {
            return taken[w] == 0 && ca[v] == cb[w] && a[v][v] == b[w][w] &&
                   std::ranges::all_of(order | std::views::take(depth), [&](Vertex u) {
                       return a[v][u] == b[w][image[u]] && a[u][v] == b[image[u]][w];
                   });
        };
        Vertex w = next.back();
        while (w < n && !consistent(w)) {
            ++w;
        }
        if (w == n) {
            next.pop_back();
            continue;
        }
        if (++nodes > node_budget) {
            return make_error<Mapping>(MathError::not_converged);
        }
        next.back() = w + 1;
        image[v] = w;
        taken[w] = 1;
        next.push_back(0);
    }
    return Mapping{};
}

}  // namespace nimblecas
