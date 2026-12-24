// NimbleCAS graphs: bipartite and general matching, and the assignment problem.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph;

import std;
import nimblecas.core;

namespace nimblecas {
namespace {

using graph_detail::Adjacency;
using graph_detail::adjacency;
using graph_detail::Arc;
using graph_detail::Wide;

constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();

// Edmonds' blossom algorithm. `search` grows one alternating tree with blossoms contracted to
// their base; the vertices it marks even are those an even alternating path reaches.
class Blossom {
public:
    explicit Blossom(const Adjacency& graph)
        : graph_(graph), mate_(graph.size(), kNone), up_(graph.size()), base_(graph.size()) {}

    auto solve() -> void {
        // A greedy start leaves few augmentations to search for.
        for (Vertex v = 0; v < graph_.size(); ++v) {
            for (const Arc& a : graph_[v]) {
                if (a.to != v && mate_[v] == kNone && mate_[a.to] == kNone) {
                    mate_[v] = a.to;
                    mate_[a.to] = v;
                }
            }
        }
        for (Vertex root = 0; root < graph_.size(); ++root) {
            if (mate_[root] != kNone) {
                continue;
            }
            Vertex v = search(root);
            while (v != kNone) {
                const Vertex parent = up_[v];
                const Vertex next = mate_[parent];
                mate_[v] = parent;
                mate_[parent] = v;
                v = next;
            }
        }
    }

    [[nodiscard]] auto mate(Vertex v) const -> std::size_t { return mate_[v]; }

    // The end of an augmenting path from the free vertex `root`, or kNone.
    auto search(Vertex root) -> Vertex {
        const std::size_t n = graph_.size();
        even_.assign(n, 0);
        std::ranges::fill(up_, kNone);
        std::iota(base_.begin(), base_.end(), std::size_t{0});
        even_[root] = 1;
        queue_.assign(1, root);
        for (std::size_t head = 0; head < queue_.size(); ++head) {
            const Vertex v = queue_[head];
            for (const Arc& a : graph_[v]) {
                const Vertex w = a.to;
                if (base_[v] == base_[w] || mate_[v] == w) {
                    continue;
                }
                if (w == root || (mate_[w] != kNone && up_[mate_[w]] != kNone)) {
                    contract(v, w);
                } else if (up_[w] == kNone) {
                    up_[w] = v;
                    if (mate_[w] == kNone) {
                        return w;
                    }
                    even_[mate_[w]] = 1;
                    queue_.push_back(mate_[w]);
                }
            }
        }
        return kNone;
    }

    [[nodiscard]] auto even(Vertex v) const -> bool { return even_[v] != 0; }

private:
    [[nodiscard]] auto common_base(Vertex a, Vertex b) const -> Vertex {
        std::vector<std::uint8_t> on_path(graph_.size(), 0);
        for (;;) {
            a = base_[a];
            on_path[a] = 1;
            if (mate_[a] == kNone) {
                break;
            }
            a = up_[mate_[a]];
        }
        for (;;) {
            b = base_[b];
            if (on_path[b] != 0) {
                return b;
            }
            b = up_[mate_[b]];
        }
    }

    auto mark_path(Vertex v, Vertex base, Vertex child, std::vector<std::uint8_t>& in) -> void {
        while (base_[v] != base) {
            in[base_[v]] = 1;
            in[base_[mate_[v]]] = 1;
            up_[v] = child;
            child = mate_[v];
            v = up_[mate_[v]];
        }
    }

    auto contract(Vertex v, Vertex w) -> void {
        const Vertex base = common_base(v, w);
        std::vector<std::uint8_t> in(graph_.size(), 0);
        mark_path(v, base, w, in);
        mark_path(w, base, v, in);
        for (Vertex u = 0; u < graph_.size(); ++u) {
            if (in[base_[u]] != 0) {
                base_[u] = base;
                if (even_[u] == 0) {
                    even_[u] = 1;
                    queue_.push_back(u);
                }
            }
        }
    }

    const Adjacency& graph_;
    std::vector<std::size_t> mate_;
    std::vector<std::size_t> up_;    // the vertex an odd vertex was reached from
    std::vector<std::size_t> base_;  // the base of the blossom a vertex lies in
    std::vector<std::uint8_t> even_;
    std::vector<Vertex> queue_;
};

// One edge id for each matched pair, ascending.
auto matched_edges(const Graph& g, const std::vector<std::size_t>& mate) -> std::vector<EdgeId> {
    std::vector<std::uint8_t> taken(g.vertex_count(), 0);
    std::vector<EdgeId> out;
    EdgeId id = 0;
    for (const Edge& e : g.edges()) {
        if (e.from != e.to && mate[e.from] == e.to && taken[e.from] == 0) {
            taken[e.from] = taken[e.to] = 1;
            out.push_back(id);
        }
        ++id;
    }
    return out;
}

}  // namespace

auto maximum_matching(const Graph& g) -> Result<Matching> {
    if (g.is_directed()) {
        return make_error<Matching>(MathError::domain_error);
    }
    const std::size_t n = g.vertex_count();
    if (n > 4096) {
        return make_error<Matching>(MathError::not_implemented);
    }
    const Adjacency graph = adjacency(g);
    Blossom blossom(graph);
    blossom.solve();
    // Gallai-Edmonds: the vertices some maximum matching misses are those even in the tree of a
    // free vertex, and their other neighbours attain the Tutte-Berge minimum.
    std::vector<std::uint8_t> missable(n, 0);
    std::vector<std::size_t> mate(n);
    for (Vertex v = 0; v < n; ++v) {
        mate[v] = blossom.mate(v);
    }
    for (Vertex root = 0; root < n; ++root) {
        if (mate[root] != kNone) {
            continue;
        }
        static_cast<void>(blossom.search(root));  // no augmenting path is left
        for (Vertex v = 0; v < n; ++v) {
            if (blossom.even(v)) {
                missable[v] = 1;
            }
        }
    }
    Matching out{.edges = matched_edges(g, mate), .barrier = {}};
    for (Vertex v = 0; v < n; ++v) {
        if (missable[v] == 0 &&
            std::ranges::any_of(graph[v], [&](const Arc& a) { return missable[a.to] != 0; })) {
            out.barrier.push_back(v);
        }
    }
    return out;
}

auto bipartite_matching(const Graph& g) -> Result<BipartiteMatching> {
    return bipartition(g).and_then([&](const auto& parts) -> Result<BipartiteMatching> {
        if (parts.side.size() != g.vertex_count()) {
            return make_error<BipartiteMatching>(MathError::domain_error);
        }
        const std::size_t n = g.vertex_count();
        const Adjacency graph = adjacency(g);
        std::vector<std::size_t> mate(n, kNone);
        for (Vertex v = 0; v < n; ++v) {
            for (const Arc& a : graph[v]) {
                if (mate[v] == kNone && mate[a.to] == kNone) {
                    mate[v] = a.to;
                    mate[a.to] = v;
                }
            }
        }
        // Alternating breadth-first search from a free left vertex. A right vertex seen by a failed
        // search cannot lead anywhere until the matching changes, so `seen` is kept until then.
        std::vector<std::uint8_t> seen(n, 0);
        std::vector<std::size_t> from(n, kNone);  // the left vertex that reached a right one
        std::vector<Vertex> queue;
        const auto reach = [&](Vertex root) -> Vertex {
            queue.assign(1, root);
            for (std::size_t head = 0; head < queue.size(); ++head) {
                const Vertex v = queue[head];
                for (const Arc& a : graph[v]) {
                    if (seen[a.to] != 0) {
                        continue;
                    }
                    seen[a.to] = 1;
                    from[a.to] = v;
                    if (mate[a.to] == kNone) {
                        return a.to;
                    }
                    queue.push_back(mate[a.to]);
                }
            }
            return kNone;
        };
        for (bool grew = true; grew;) {
            grew = false;
            std::ranges::fill(seen, std::uint8_t{0});
            for (Vertex root = 0; root < n; ++root) {
                if (parts.side[root] != 0 || mate[root] != kNone) {
                    continue;
                }
                Vertex w = reach(root);
                grew = grew || w != kNone;
                while (w != kNone) {
                    const Vertex v = from[w];
                    const Vertex next = mate[v];
                    mate[v] = w;
                    mate[w] = v;
                    w = next;
                }
            }
        }
        // Koenig: with Z everything reached from the free left vertices, the cover is the unreached
        // left vertices and the reached right ones. The last pass found no path, so `seen` is Z's
        // right part.
        std::vector<std::uint8_t> reached(n, 0);
        for (Vertex v = 0; v < n; ++v) {
            if (seen[v] != 0) {
                reached[v] = 1;
                reached[mate[v]] = 1;
            }
            if (parts.side[v] == 0 && mate[v] == kNone) {
                reached[v] = 1;
            }
        }
        BipartiteMatching out{.edges = matched_edges(g, mate), .cover = {}};
        for (Vertex v = 0; v < n; ++v) {
            if ((parts.side[v] == 0) != (reached[v] != 0)) {
                out.cover.push_back(v);
            }
        }
        return std::move(out);
    });
}

// Hungarian algorithm with row and column potentials, one shortest augmenting path per row.
// Column m is a dummy that holds the row being added.
auto assignment(std::span<const std::vector<std::int64_t>> cost) -> Result<Assignment> {
    const std::size_t rows = cost.size();
    const std::size_t cols = rows == 0 ? 0 : cost.front().size();
    if (std::ranges::any_of(cost, [&](const auto& row) { return row.size() != cols; }) ||
        rows > cols) {
        return make_error<Assignment>(MathError::domain_error);
    }
    if (cols > 1024) {
        return make_error<Assignment>(MathError::not_implemented);
    }
    std::vector<Wide> row_price(rows, 0);
    std::vector<Wide> col_price(cols + 1, 0);
    std::vector<std::size_t> owner(cols + 1, kNone);
    std::vector<std::size_t> way(cols + 1, cols);
    for (std::size_t row = 0; row < rows; ++row) {
        owner[cols] = row;
        std::size_t column = cols;
        std::vector<std::optional<Wide>> slack(cols);
        std::vector<std::uint8_t> used(cols + 1, 0);
        while (owner[column] != kNone) {
            used[column] = 1;
            const std::size_t i = owner[column];
            std::optional<Wide> delta;
            std::size_t next = cols;
            for (std::size_t j = 0; j < cols; ++j) {
                if (used[j] != 0) {
                    continue;
                }
                const Wide reduced = Wide{cost[i][j]} - row_price[i] - col_price[j];
                if (!slack[j] || reduced < *slack[j]) {
                    slack[j] = reduced;
                    way[j] = column;
                }
                if (!delta || *slack[j] < *delta) {
                    delta = slack[j];
                    next = j;
                }
            }
            for (std::size_t j = 0; j <= cols; ++j) {
                if (used[j] != 0) {
                    row_price[owner[j]] += *delta;
                    col_price[j] -= *delta;
                } else if (j < cols) {
                    *slack[j] -= *delta;
                }
            }
            column = next;
        }
        while (column != cols) {
            const std::size_t previous = way[column];
            owner[column] = owner[previous];
            column = previous;
        }
    }
    Assignment out{.column = std::vector<std::size_t>(rows), .total = 0};
    Wide total = 0;
    for (std::size_t j = 0; j < cols; ++j) {
        if (owner[j] != kNone) {
            out.column[owner[j]] = j;
            total += cost[owner[j]][j];
        }
    }
    return graph_detail::narrow(total).and_then([&](const auto& narrowed) -> Result<Assignment> {
        out.total = narrowed;
        return std::move(out);
    });
}

}  // namespace nimblecas
