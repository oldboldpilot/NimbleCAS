// NimbleCAS graphs: the value type, generators, connectivity, Euler walks and spanning forests.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph;

import std;
import nimblecas.core;

namespace nimblecas {

namespace graph_detail {

auto adjacency(const Graph& g, bool both_ways) -> Adjacency {
    Adjacency out(g.vertex_count());
    EdgeId id = 0;
    for (const Edge& e : g.edges()) {
        out[e.from].push_back({e.to, id});
        if ((both_ways || !g.is_directed()) && e.from != e.to) {
            out[e.to].push_back({e.from, id});
        }
        ++id;
    }
    return out;
}

auto other_end(const Edge& e, Vertex v) -> Vertex { return e.from == v ? e.to : e.from; }

auto narrow(Wide v) -> Result<std::int64_t> {
    // It fits if the high half is only the sign of the low half.
    const auto value = static_cast<std::int64_t>(v.low);
    if (v.high != (value < 0 ? -1 : 0)) {
        return make_error<std::int64_t>(MathError::overflow);
    }
    return value;
}

}  // namespace graph_detail

namespace {

using graph_detail::Adjacency;
using graph_detail::adjacency;
using graph_detail::Arc;
using graph_detail::Wide;

constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();

class DisjointSets {
public:
    explicit DisjointSets(std::size_t n) : parent_(n), size_(n, 1) {
        std::iota(parent_.begin(), parent_.end(), std::size_t{0});
    }
    [[nodiscard]] auto find(std::size_t v) -> std::size_t {
        while (parent_[v] != v) {
            parent_[v] = parent_[parent_[v]];
            v = parent_[v];
        }
        return v;
    }
    // False if they were already one set.
    auto join(std::size_t a, std::size_t b) -> bool {
        a = find(a);
        b = find(b);
        if (a == b) {
            return false;
        }
        if (size_[a] < size_[b]) {
            std::swap(a, b);
        }
        parent_[b] = a;
        size_[a] += size_[b];
        return true;
    }

private:
    std::vector<std::size_t> parent_;
    std::vector<std::size_t> size_;
};

auto unit_graph(std::size_t n, std::vector<Edge> edges) -> Result<Graph> {
    return Graph::make(n, std::move(edges));
}

}  // namespace

auto Graph::make(std::size_t vertex_count, std::vector<Edge> edges, Directedness directedness)
    -> Result<Graph> {
    if (vertex_count > kMaxVertices || edges.size() > kMaxEdges) {
        return make_error<Graph>(MathError::not_implemented);
    }
    if (std::ranges::any_of(edges, [&](const Edge& e) {
            return e.from >= vertex_count || e.to >= vertex_count;
        })) {
        return make_error<Graph>(MathError::domain_error);
    }
    Graph g;
    g.vertices_ = vertex_count;
    g.edges_ = std::move(edges);
    g.directedness_ = directedness;
    return g;
}

auto Graph::to_string() const -> std::string {
    std::string out = std::format("{} n={} {{", is_directed() ? "directed" : "undirected",
                                  vertices_);
    std::string_view separator;
    for (const Edge& e : edges_) {
        out += std::format("{}{}-{}:{}", separator, e.from, e.to, e.weight);
        separator = ", ";
    }
    return out + "}";
}

auto complete_graph(std::size_t n) -> Result<Graph> {
    // 1449 vertices already give more than kMaxEdges edges.
    if (n > 1448) {
        return make_error<Graph>(MathError::not_implemented);
    }
    std::vector<Edge> edges;
    for (std::size_t u = 0; u < n; ++u) {
        for (std::size_t v = u + 1; v < n; ++v) {
            edges.push_back({u, v});
        }
    }
    return unit_graph(n, std::move(edges));
}

auto path_graph(std::size_t n) -> Result<Graph> {
    if (n > Graph::kMaxVertices) {
        return make_error<Graph>(MathError::not_implemented);
    }
    std::vector<Edge> edges;
    for (std::size_t v = 1; v < n; ++v) {
        edges.push_back({v - 1, v});
    }
    return unit_graph(n, std::move(edges));
}

auto cycle_graph(std::size_t n) -> Result<Graph> {
    if (n < 3) {
        return make_error<Graph>(MathError::domain_error);
    }
    if (n > Graph::kMaxVertices) {
        return make_error<Graph>(MathError::not_implemented);
    }
    std::vector<Edge> edges;
    for (std::size_t v = 0; v < n; ++v) {
        edges.push_back({v, (v + 1) % n});
    }
    return unit_graph(n, std::move(edges));
}

auto petersen_graph() -> Result<Graph> {
    std::vector<Edge> edges;
    for (std::size_t i = 0; i < 5; ++i) {
        edges.push_back({i, (i + 1) % 5});
        edges.push_back({i, i + 5});
        edges.push_back({i + 5, (i + 2) % 5 + 5});
    }
    return unit_graph(10, std::move(edges));
}

auto grid_graph(std::size_t rows, std::size_t cols) -> Result<Graph> {
    if (rows == 0 || cols == 0) {
        return unit_graph(0, {});
    }
    // At most two edges per vertex, so this bound keeps the edges within their limit too.
    if (rows > Graph::kMaxVertices / 2 / cols) {
        return make_error<Graph>(MathError::not_implemented);
    }
    std::vector<Edge> edges;
    for (std::size_t r = 0; r < rows; ++r) {
        for (std::size_t c = 0; c < cols; ++c) {
            const std::size_t v = r * cols + c;
            if (c + 1 < cols) {
                edges.push_back({v, v + 1});
            }
            if (r + 1 < rows) {
                edges.push_back({v, v + cols});
            }
        }
    }
    return unit_graph(rows * cols, std::move(edges));
}

auto connected_components(const Graph& g) -> Result<Components> {
    DisjointSets sets(g.vertex_count());
    for (const Edge& e : g.edges()) {
        sets.join(e.from, e.to);
    }
    Components out{.label = std::vector<std::size_t>(g.vertex_count()), .count = 0};
    std::vector<std::size_t> number(g.vertex_count(), kNone);
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        std::size_t& n = number[sets.find(v)];
        if (n == kNone) {
            n = out.count++;
        }
        out.label[v] = n;
    }
    return out;
}

// Tarjan's algorithm with an explicit call stack.
auto strongly_connected_components(const Graph& g) -> Result<Components> {
    if (!g.is_directed()) {
        return make_error<Components>(MathError::domain_error);
    }
    const Adjacency out = adjacency(g);
    const std::size_t n = g.vertex_count();
    std::vector<std::size_t> index(n, kNone);
    std::vector<std::size_t> low(n, 0);
    std::vector<std::size_t> label(n, kNone);
    std::vector<Vertex> open;
    std::vector<std::pair<Vertex, std::size_t>> calls;  // vertex, next arc
    std::size_t next_index = 0;
    std::size_t count = 0;
    const auto enter = [&](Vertex v) {
        index[v] = low[v] = next_index++;
        open.push_back(v);
        calls.emplace_back(v, 0);
    };
    for (Vertex root = 0; root < n; ++root) {
        if (index[root] != kNone) {
            continue;
        }
        enter(root);
        while (!calls.empty()) {
            const Vertex v = calls.back().first;
            const std::size_t i = calls.back().second;
            if (i < out[v].size()) {
                ++calls.back().second;
                const Vertex w = out[v][i].to;
                if (index[w] == kNone) {
                    enter(w);
                } else if (label[w] == kNone) {
                    low[v] = std::min(low[v], index[w]);
                }
                continue;
            }
            calls.pop_back();
            if (!calls.empty()) {
                std::size_t& parent_low = low[calls.back().first];
                parent_low = std::min(parent_low, low[v]);
            }
            if (low[v] == index[v]) {
                Vertex w = kNone;
                do {
                    w = open.back();
                    open.pop_back();
                    label[w] = count;
                } while (w != v);
                ++count;
            }
        }
    }
    // Tarjan closes sinks first.
    for (std::size_t& l : label) {
        l = count - 1 - l;
    }
    return Components{.label = std::move(label), .count = count};
}

auto topological_order(const Graph& g) -> Result<TopologicalOrder> {
    if (!g.is_directed()) {
        return make_error<TopologicalOrder>(MathError::domain_error);
    }
    const Adjacency out = adjacency(g);
    const std::size_t n = g.vertex_count();
    std::vector<std::size_t> incoming(n, 0);
    for (const Edge& e : g.edges()) {
        ++incoming[e.to];
    }
    std::priority_queue<Vertex, std::vector<Vertex>, std::greater<>> ready;
    for (Vertex v = 0; v < n; ++v) {
        if (incoming[v] == 0) {
            ready.push(v);
        }
    }
    TopologicalOrder result;
    while (!ready.empty()) {
        const Vertex v = ready.top();
        ready.pop();
        result.order.push_back(v);
        for (const Arc& a : out[v]) {
            if (--incoming[a.to] == 0) {
                ready.push(a.to);
            }
        }
    }
    if (result.order.size() == n) {
        return result;
    }
    // Every vertex left over has an edge from another one, so walking backwards must repeat.
    std::vector<std::size_t> entering(n, kNone);
    EdgeId id = 0;
    for (const Edge& e : g.edges()) {
        if (incoming[e.from] > 0 && incoming[e.to] > 0) {
            entering[e.to] = id;
        }
        ++id;
    }
    Vertex v = 0;
    while (incoming[v] == 0) {
        ++v;
    }
    std::vector<std::uint8_t> seen(n, 0);
    while (seen[v] == 0) {
        seen[v] = 1;
        v = g.edges()[entering[v]].from;
    }
    const Vertex start = v;
    do {
        result.cycle.push_back(entering[v]);
        v = g.edges()[entering[v]].from;
    } while (v != start);
    std::ranges::reverse(result.cycle);
    result.order.clear();
    return result;
}

// Low-link values over a depth-first forest with an explicit stack.
auto cut_structure(const Graph& g) -> Result<CutStructure> {
    if (g.is_directed()) {
        return make_error<CutStructure>(MathError::domain_error);
    }
    const Adjacency out = adjacency(g);
    const std::size_t n = g.vertex_count();
    std::vector<std::size_t> index(n, kNone);
    std::vector<std::size_t> low(n, 0);
    std::vector<std::uint8_t> articulation(n, 0);
    struct Frame {
        Vertex v;
        EdgeId from;  // the tree edge that entered v
        std::size_t next;
    };
    std::vector<Frame> calls;
    CutStructure result;
    std::size_t next_index = 0;
    const auto enter = [&](Vertex v, EdgeId from) {
        index[v] = low[v] = next_index++;
        calls.push_back({v, from, 0});
    };
    for (Vertex root = 0; root < n; ++root) {
        if (index[root] != kNone) {
            continue;
        }
        std::size_t root_children = 0;
        enter(root, kNone);
        while (!calls.empty()) {
            const Frame top = calls.back();
            if (top.next < out[top.v].size()) {
                ++calls.back().next;
                const Arc a = out[top.v][top.next];
                // Excluding the edge, not the parent vertex, keeps a parallel edge as a way back.
                if (a.edge == top.from) {
                    continue;
                }
                if (index[a.to] == kNone) {
                    enter(a.to, a.edge);
                } else {
                    low[top.v] = std::min(low[top.v], index[a.to]);
                }
                continue;
            }
            calls.pop_back();
            if (calls.empty()) {
                break;
            }
            const Vertex parent = calls.back().v;
            low[parent] = std::min(low[parent], low[top.v]);
            if (low[top.v] > index[parent]) {
                result.bridges.push_back(top.from);
            }
            if (parent == root) {
                ++root_children;
            } else if (low[top.v] >= index[parent]) {
                articulation[parent] = 1;
            }
        }
        articulation[root] = root_children > 1 ? 1 : 0;
    }
    std::ranges::sort(result.bridges);
    for (Vertex v = 0; v < n; ++v) {
        if (articulation[v] != 0) {
            result.articulation_points.push_back(v);
        }
    }
    return result;
}

auto bipartition(const Graph& g) -> Result<Bipartition> {
    if (g.is_directed()) {
        return make_error<Bipartition>(MathError::domain_error);
    }
    const Adjacency out = adjacency(g);
    const std::size_t n = g.vertex_count();
    constexpr std::uint8_t kUnset = 2;
    std::vector<std::uint8_t> side(n, kUnset);
    std::vector<std::size_t> up(n, kNone);  // tree edge towards the root
    std::vector<std::size_t> depth(n, 0);
    std::vector<Vertex> queue;
    for (Vertex root = 0; root < n; ++root) {
        if (side[root] != kUnset) {
            continue;
        }
        side[root] = 0;
        queue.assign(1, root);
        for (std::size_t head = 0; head < queue.size(); ++head) {
            const Vertex v = queue[head];
            for (const Arc& a : out[v]) {
                if (side[a.to] == kUnset) {
                    side[a.to] = side[v] == 0 ? 1 : 0;
                    up[a.to] = a.edge;
                    depth[a.to] = depth[v] + 1;
                    queue.push_back(a.to);
                } else if (side[a.to] == side[v]) {
                    // The edge and the two tree paths to the nearest common ancestor.
                    std::vector<EdgeId> left;
                    std::vector<EdgeId> right;
                    Vertex x = v;
                    Vertex y = a.to;
                    while (x != y) {
                        const bool move_x = depth[x] >= depth[y];
                        Vertex& low = move_x ? x : y;
                        (move_x ? left : right).push_back(up[low]);
                        low = graph_detail::other_end(g.edges()[up[low]], low);
                    }
                    std::ranges::reverse(left);
                    left.push_back(a.edge);
                    left.append_range(right);
                    return Bipartition{.side = {}, .odd_cycle = std::move(left)};
                }
            }
        }
    }
    return Bipartition{.side = std::move(side), .odd_cycle = {}};
}

auto euler_walk(const Graph& g) -> Result<std::optional<EulerWalk>> {
    const std::size_t n = g.vertex_count();
    if (g.edge_count() == 0) {
        return std::optional<EulerWalk>{EulerWalk{}};
    }
    // Out minus in for a directed graph, the degree otherwise.
    std::vector<std::int64_t> balance(n, 0);
    for (const Edge& e : g.edges()) {
        ++balance[e.from];
        balance[e.to] += g.is_directed() ? -1 : 1;
    }
    std::optional<Vertex> start;
    std::size_t unbalanced = 0;
    for (Vertex v = 0; v < n; ++v) {
        const std::int64_t b = balance[v];
        const bool odd = g.is_directed() ? b != 0 : b % 2 != 0;
        if (!odd) {
            continue;
        }
        ++unbalanced;
        if (g.is_directed() && (b > 1 || b < -1)) {
            return std::optional<EulerWalk>{};
        }
        if (!start && (!g.is_directed() || b == 1)) {
            start = v;
        }
    }
    if (unbalanced != 0 && unbalanced != 2) {
        return std::optional<EulerWalk>{};
    }
    if (!start) {
        start = g.edges().front().from;
        for (const Edge& e : g.edges()) {
            start = std::min(*start, g.is_directed() ? e.from : std::min(e.from, e.to));
        }
    }
    // Hierholzer: follow unused edges, and record them as the stack unwinds.
    const Adjacency out = adjacency(g);
    std::vector<std::size_t> next(n, 0);
    std::vector<std::uint8_t> used(g.edge_count(), 0);
    std::vector<std::pair<Vertex, EdgeId>> stack{{*start, kNone}};
    EulerWalk walk;
    while (!stack.empty()) {
        const Vertex v = stack.back().first;
        std::size_t& i = next[v];
        while (i < out[v].size() && used[out[v][i].edge] != 0) {
            ++i;
        }
        if (i < out[v].size()) {
            const Arc a = out[v][i];
            used[a.edge] = 1;
            stack.emplace_back(a.to, a.edge);
            continue;
        }
        walk.vertices.push_back(v);
        if (stack.back().second != kNone) {
            walk.edges.push_back(stack.back().second);
        }
        stack.pop_back();
    }
    if (walk.edges.size() != g.edge_count()) {
        return std::optional<EulerWalk>{};  // the edges are not connected
    }
    std::ranges::reverse(walk.vertices);
    std::ranges::reverse(walk.edges);
    return std::optional<EulerWalk>{std::move(walk)};
}

auto minimum_spanning_forest(const Graph& g) -> Result<SpanningForest> {
    if (g.is_directed()) {
        return make_error<SpanningForest>(MathError::domain_error);
    }
    std::vector<EdgeId> by_weight(g.edge_count());
    std::iota(by_weight.begin(), by_weight.end(), EdgeId{0});
    std::ranges::stable_sort(by_weight, {}, [&](EdgeId e) { return g.edges()[e].weight; });
    DisjointSets sets(g.vertex_count());
    SpanningForest forest;
    Wide total = 0;
    for (const EdgeId id : by_weight) {
        const Edge& e = g.edges()[id];
        if (sets.join(e.from, e.to)) {
            forest.edges.push_back(id);
            total += e.weight;
        }
    }
    const auto weight = graph_detail::narrow(total);
    if (!weight) {
        return make_error<SpanningForest>(weight.error());
    }
    forest.weight = *weight;
    std::ranges::sort(forest.edges);
    return forest;
}

}  // namespace nimblecas
