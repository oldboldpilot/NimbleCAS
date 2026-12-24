// NimbleCAS graph algorithms: the left-right planarity test.
//
// U. Brandes, "The left-right planarity test" (2009), without recursion. A depth-first search
// makes every edge a tree edge or a back edge; the graph is planar if the back edges can be
// divided between the left and the right of the tree so that no two on one side cross.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_algorithms;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graph;

namespace nimblecas {
namespace {

using namespace graph_algorithms_detail;
using MaybeEdge = std::optional<EdgeId>;

// Back edges that must be on one side, by their return points; each points on to the next
// lower one through `next`.
struct Interval {
    MaybeEdge low;
    MaybeEdge high;
    [[nodiscard]] auto empty() const -> bool { return !low && !high; }
};
struct ConflictPair {  // the two intervals belong on different sides
    Interval left;
    Interval right;
};

class LeftRight {
public:
    // A graph without loops or parallel edges.
    explicit LeftRight(const Graph& g)
        : edges_(g.edges()), at_(links(g)), tail_(edges_.size()), head_(edges_.size()),
          oriented_(edges_.size(), 0), low_(edges_.size(), 0), low_next_(edges_.size(), 0),
          nesting_(edges_.size(), 0), next_(edges_.size()), side_(edges_.size(), 1),
          lowest_edge_(edges_.size(), 0), bottom_(edges_.size(), 0), height_(g.vertex_count()),
          parent_(g.vertex_count()), out_(g.vertex_count()) {}

    [[nodiscard]] auto is_planar() -> bool {
        const std::size_t n = at_.size();
        if (n > 2 && edges_.size() > 3 * n - 6) {
            return false;
        }
        for (Vertex v = 0; v < n; ++v) {
            if (!height_[v]) {
                height_[v] = 0;
                roots_.push_back(v);
                orient(v);
            }
        }
        sort_by_nesting();
        return std::ranges::all_of(roots_, [&](Vertex r) { return divide(r); });
    }

    // Only after is_planar() has said yes.
    [[nodiscard]] auto rotation() -> std::vector<std::vector<EdgeId>> {
        for (EdgeId e = 0; e < edges_.size(); ++e) {
            nesting_[e] *= sign(e);
        }
        sort_by_nesting();
        std::vector<std::list<EdgeId>> around(at_.size());
        // Where back edges from below enter: next to the tree edge they come up through.
        using Place = std::list<EdgeId>::iterator;
        std::vector<Place> own(edges_.size());  // each edge in the list of its tail
        for (Vertex v = 0; v < at_.size(); ++v) {
            for (const EdgeId e : out_[v]) {
                own[e] = around[v].insert(around[v].end(), e);
            }
        }
        std::vector<Place> left(at_.size());
        std::vector<Place> right(at_.size());
        for (const Vertex root : roots_) {
            walk(
                root,
                [&](EdgeId e) {
                    const Vertex w = head_[e];
                    if (is_tree(e)) {
                        around[w].push_front(e);
                        left[tail_[e]] = own[e];
                        right[tail_[e]] = own[e];
                    } else if (side_[e] == 1) {
                        around[w].insert(std::next(right[w]), e);
                    } else {
                        left[w] = around[w].insert(left[w], e);
                    }
                },
                [](EdgeId) { return true; }, [](Vertex) {});
        }
        std::vector<std::vector<EdgeId>> out;
        for (const auto& list : around) {
            out.emplace_back(list.begin(), list.end());
        }
        return out;
    }

private:
    [[nodiscard]] auto is_tree(EdgeId e) const -> bool { return parent_[head_[e]] == e; }

    // Depth first over the oriented edges. `enter` sees each edge before what lies below it, and
    // `leave` after; it may stop the walk. `finish` sees a vertex after its edges.
    template <class Enter, class Leave, class Finish>
    auto walk(Vertex root, Enter enter, Leave leave, Finish finish) -> bool {
        std::vector<std::pair<Vertex, std::size_t>> stack{{root, 0}};
        while (!stack.empty()) {
            const auto [v, i] = stack.back();
            if (i == out_[v].size()) {
                finish(v);
                stack.pop_back();
                if (!stack.empty() && !leave(*parent_[v])) {
                    return false;
                }
                continue;
            }
            ++stack.back().second;
            const EdgeId e = out_[v][i];
            enter(e);
            if (is_tree(e)) {
                stack.emplace_back(head_[e], 0);
            } else if (!leave(e)) {
                return false;
            }
        }
        return true;
    }

    auto orient(Vertex root) -> void {
        std::vector<std::pair<Vertex, std::size_t>> stack{{root, 0}};
        while (!stack.empty()) {
            const auto [v, i] = stack.back();
            if (i == at_[v].size()) {
                stack.pop_back();
                if (!stack.empty()) {
                    settle(*parent_[v]);
                }
                continue;
            }
            ++stack.back().second;
            const auto [w, e] = at_[v][i];
            if (oriented_[e] != 0) {
                continue;
            }
            oriented_[e] = 1;
            tail_[e] = v;
            head_[e] = w;
            out_[v].push_back(e);
            low_[e] = *height_[v];
            low_next_[e] = *height_[v];
            if (height_[w]) {
                low_[e] = *height_[w];
                settle(e);
            } else {
                parent_[w] = e;
                height_[w] = *height_[v] + 1;
                stack.emplace_back(w, 0);
            }
        }
    }
    // The return points of e are final: order it among its siblings and pass them on.
    auto settle(EdgeId e) -> void {
        const Vertex v = tail_[e];
        nesting_[e] = 2 * low_[e] + (low_next_[e] < *height_[v] ? 1 : 0);
        if (const MaybeEdge up = parent_[v]) {
            if (low_[e] < low_[*up]) {
                low_next_[*up] = std::min(low_[*up], low_next_[e]);
                low_[*up] = low_[e];
            } else if (low_[e] > low_[*up]) {
                low_next_[*up] = std::min(low_next_[*up], low_[e]);
            } else {
                low_next_[*up] = std::min(low_next_[*up], low_next_[e]);
            }
        }
    }
    auto sort_by_nesting() -> void {
        for (auto& list : out_) {
            std::ranges::stable_sort(list, {}, [&](EdgeId e) { return nesting_[e]; });
        }
    }

    [[nodiscard]] auto divide(Vertex root) -> bool {
        return walk(
            root,
            [&](EdgeId e) {
                bottom_[e] = pairs_.size();
                if (!is_tree(e)) {
                    lowest_edge_[e] = e;
                    pairs_.push_back({.left = {}, .right = {.low = e, .high = e}});
                }
            },
            [&](EdgeId e) {
                const Vertex v = tail_[e];
                if (low_[e] >= *height_[v]) {
                    return true;  // nothing below returns above v
                }
                const EdgeId up = *parent_[v];
                if (e == out_[v].front()) {
                    lowest_edge_[up] = lowest_edge_[e];
                    return true;
                }
                return constrain(e, up);
            },
            [&](Vertex v) {
                if (parent_[v]) {
                    leave_tree_edge(*parent_[v]);
                }
            });
    }

    [[nodiscard]] auto conflicts(const Interval& i, EdgeId e) const -> bool {
        return i.high && low_[*i.high] > low_[e];
    }
    // The back edges below e all belong on one side, and those of earlier siblings that return
    // higher than e on the other.
    [[nodiscard]] auto constrain(EdgeId e, EdgeId up) -> bool {
        ConflictPair merged;
        while (pairs_.size() > bottom_[e]) {
            ConflictPair q = pairs_.back();
            pairs_.pop_back();
            if (!q.left.empty()) {
                std::swap(q.left, q.right);
            }
            if (!q.left.empty()) {
                return false;
            }
            if (low_[*q.right.low] > low_[up]) {
                if (merged.right.empty()) {
                    merged.right.high = q.right.high;
                } else {
                    next_[*merged.right.low] = q.right.high;
                }
                merged.right.low = q.right.low;
            } else {
                next_[*q.right.low] = lowest_edge_[up];
            }
        }
        while (!pairs_.empty() && (conflicts(pairs_.back().left, e) || conflicts(pairs_.back().right, e))) {
            ConflictPair q = pairs_.back();
            pairs_.pop_back();
            if (conflicts(q.right, e)) {
                std::swap(q.left, q.right);
            }
            if (conflicts(q.right, e)) {
                return false;
            }
            if (merged.right.low) {
                next_[*merged.right.low] = q.right.high;
            }
            if (q.right.low) {
                merged.right.low = q.right.low;
            }
            if (merged.left.empty()) {
                merged.left.high = q.left.high;
            } else {
                next_[*merged.left.low] = q.left.high;
            }
            merged.left.low = q.left.low;
        }
        if (!merged.left.empty() || !merged.right.empty()) {
            pairs_.push_back(merged);
        }
        return true;
    }

    [[nodiscard]] auto lowest(const ConflictPair& p) const -> std::int64_t {
        const auto of = [&](const MaybeEdge& e) {
            return e ? low_[*e] : std::numeric_limits<std::int64_t>::max();
        };
        return std::min(of(p.left.low), of(p.right.low));
    }
    // Going up the tree edge e = (u, v): back edges that end in u constrain nothing any more.
    auto leave_tree_edge(EdgeId e) -> void {
        const Vertex u = tail_[e];
        while (!pairs_.empty() && lowest(pairs_.back()) == *height_[u]) {
            if (const MaybeEdge l = pairs_.back().left.low) {
                side_[*l] = -1;
            }
            pairs_.pop_back();
        }
        if (!pairs_.empty()) {
            ConflictPair& p = pairs_.back();
            trim(p.left, p.right, u);
            trim(p.right, p.left, u);
        }
        if (low_[e] < *height_[u]) {  // e follows the side of its highest return edge
            const MaybeEdge l = pairs_.back().left.high;
            const MaybeEdge r = pairs_.back().right.high;
            next_[e] = l && (!r || low_[*l] > low_[*r]) ? l : r;
        }
    }
    auto trim(Interval& i, const Interval& other, Vertex u) -> void {
        while (i.high && head_[*i.high] == u) {
            i.high = next_[*i.high];
        }
        if (!i.high && i.low) {
            next_[*i.low] = other.low;
            side_[*i.low] = -1;
            i.low.reset();
        }
    }

    // The side of an edge is given relative to the edge it refers to.
    [[nodiscard]] auto sign(EdgeId e) -> std::int64_t {
        std::vector<EdgeId> chain{e};
        while (next_[chain.back()]) {
            chain.push_back(*next_[chain.back()]);
        }
        std::int64_t s = 1;
        for (const EdgeId x : chain | std::views::reverse) {
            side_[x] *= s;
            s = side_[x];
            next_[x].reset();
        }
        return s;
    }

    std::span<const Edge> edges_;
    Links at_;
    std::vector<Vertex> tail_;
    std::vector<Vertex> head_;
    std::vector<std::uint8_t> oriented_;
    std::vector<std::int64_t> low_;       // the lowest height that what is below e returns to
    std::vector<std::int64_t> low_next_;  // the second lowest
    std::vector<std::int64_t> nesting_;
    std::vector<MaybeEdge> next_;
    std::vector<std::int64_t> side_;  // 1 right, -1 left
    std::vector<EdgeId> lowest_edge_;
    std::vector<std::size_t> bottom_;  // how many conflict pairs there were before e
    std::vector<std::optional<std::int64_t>> height_;
    std::vector<MaybeEdge> parent_;  // the tree edge into each vertex
    std::vector<std::vector<EdgeId>> out_;
    std::vector<Vertex> roots_;
    std::vector<ConflictPair> pairs_;
};

auto planar(std::size_t vertices, const std::vector<Edge>& edges) -> Result<bool> {
    return Graph::make(vertices, edges).transform([](const Graph& g) { return LeftRight(g).is_planar(); });
}

// From more and more of the edges, take the one that makes the graph non-planar: every set
// looked at contains all edges taken, so none of them can be left out in the end, and a minimal
// non-planar graph is a subdivision of K5 or K3,3.
auto obstruction(const Graph& simple) -> Result<std::vector<EdgeId>> {
    std::vector<EdgeId> taken;
    std::size_t rest = simple.edge_count();  // the edges below this may still be needed
    const auto with = [&](std::size_t count) {
        std::vector<Edge> edges(std::from_range, simple.edges().first(count));
        for (const EdgeId e : taken) {
            edges.push_back(simple.edges()[e]);
        }
        return planar(simple.vertex_count(), edges);
    };
    std::optional<Result<std::vector<EdgeId>>> decided;
    return try_repeat([&] { return !decided; }, [&]() -> Result<void> {
        std::size_t low = 0;
        std::size_t high = rest;  // not planar with so many
        return try_repeat([&] { return low < high; }, [&]() -> Result<void> {
            const std::size_t middle = low + (high - low) / 2;
            return with(middle).transform([&](const auto& p) { (p ? low : high) = p ? middle + 1 : middle; });
        }).and_then([&]() -> Result<void> {
            if (high == 0) {
                std::ranges::sort(taken);
                decided = taken;
                return {};
            }
            rest = high - 1;
            taken.push_back(rest);
            return {};
        });
    }).and_then([&]() -> Result<std::vector<EdgeId>> { return *std::move(decided); });
}

}  // namespace

auto planarity(const Graph& g) -> Result<Planarity> {
    // One edge for each pair of vertices; the others follow it, and loops fit anywhere.
    std::map<std::pair<Vertex, Vertex>, std::size_t> number;
    std::vector<Edge> kept;
    std::vector<std::vector<EdgeId>> same;
    for (EdgeId id = 0; id < g.edge_count(); ++id) {
        const Edge& e = g.edges()[id];
        if (e.from == e.to) {
            continue;
        }
        const auto [at, fresh] = number.try_emplace(std::minmax(e.from, e.to), kept.size());
        if (fresh) {
            kept.push_back(e);
            same.emplace_back();
        }
        same[at->second].push_back(id);
    }
    return require_undirected(g)
        .and_then([&] { return Graph::make(g.vertex_count(), kept); })
        .and_then([&](const Graph& simple) -> Result<Planarity> {
            LeftRight test(simple);
            if (!test.is_planar()) {
                return obstruction(simple).transform([&](const std::vector<EdgeId>& found) {
                    Planarity p;
                    for (const EdgeId e : found) {
                        p.kuratowski.push_back(same[e].front());
                    }
                    std::ranges::sort(p.kuratowski);
                    return p;
                });
            }
            Planarity p{.planar = true, .rotation = {}, .kuratowski = {}};
            const auto rotation = test.rotation();
            for (Vertex v = 0; v < rotation.size(); ++v) {
                p.rotation.emplace_back();
                for (const EdgeId e : rotation[v]) {
                    // Parallel edges run side by side, so the two ends see them in opposite order.
                    if (simple.edges()[e].from == v) {
                        p.rotation.back().append_range(same[e]);
                    } else {
                        p.rotation.back().append_range(same[e] | std::views::reverse);
                    }
                }
            }
            for (EdgeId id = 0; id < g.edge_count(); ++id) {
                if (const Edge& e = g.edges()[id]; e.from == e.to) {
                    p.rotation[e.from].insert(p.rotation[e.from].end(), 2, id);
                }
            }
            return p;
        });
}

}  // namespace nimblecas
