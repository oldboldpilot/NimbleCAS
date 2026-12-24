// NimbleCAS graphs: shortest paths, maximum flow and minimum-cost flow.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;

namespace nimblecas {

namespace graph_detail {

namespace {

// A cycle of the predecessor graph, as arc indices in walk order; empty if it is a forest.
auto predecessor_cycle(std::span<const WeightedArc> arcs,
                       const std::vector<std::optional<std::size_t>>& predecessor)
    -> std::vector<std::size_t> {
    const std::size_t n = predecessor.size();
    std::vector<std::size_t> visit(n, n);  // the start of the walk that first reached a vertex
    for (Vertex start = 0; start < n; ++start) {
        Vertex v = start;
        while (visit[v] == n) {
            visit[v] = start;
            if (!predecessor[v]) {
                break;
            }
            v = arcs[*predecessor[v]].from;
        }
        if (visit[v] != start || !predecessor[v]) {
            continue;
        }
        std::vector<std::size_t> cycle;
        const Vertex first = v;
        do {
            cycle.push_back(*predecessor[v]);
            v = arcs[*predecessor[v]].from;
        } while (v != first);
        std::ranges::reverse(cycle);
        return cycle;
    }
    return {};
}

}  // namespace

// Every cycle of the predecessor graph is negative, and with a negative cycle the distances fall
// without bound, so the graph must acquire one. Looking every n improvements costs O(1) each.
auto relax(std::span<const WeightedArc> arcs, std::vector<std::optional<Wide>> initial)
    -> Relaxation {
    const std::size_t n = initial.size();
    Relaxation r{.distance = std::move(initial),
                 .predecessor = std::vector<std::optional<std::size_t>>(n),
                 .negative_cycle = {}};
    std::vector<std::vector<std::size_t>> leaving(n);
    for (std::size_t i = 0; i < arcs.size(); ++i) {
        leaving[arcs[i].from].push_back(i);
    }
    std::deque<Vertex> queue;
    std::vector<std::uint8_t> queued(n, 0);
    for (Vertex v = 0; v < n; ++v) {
        if (r.distance[v]) {
            queue.push_back(v);
            queued[v] = 1;
        }
    }
    std::size_t improvements = 0;
    while (!queue.empty()) {
        const Vertex v = queue.front();
        queue.pop_front();
        queued[v] = 0;
        for (const std::size_t i : leaving[v]) {
            const WeightedArc& a = arcs[i];
            const Wide through = *r.distance[v] + a.length;
            if (r.distance[a.to] && *r.distance[a.to] <= through) {
                continue;
            }
            r.distance[a.to] = through;
            r.predecessor[a.to] = i;
            if (queued[a.to] == 0) {
                queue.push_back(a.to);
                queued[a.to] = 1;
            }
            if (++improvements >= n) {
                improvements = 0;
                r.negative_cycle = predecessor_cycle(arcs, r.predecessor);
                if (!r.negative_cycle.empty()) {
                    return r;
                }
            }
        }
    }
    return r;
}

}  // namespace graph_detail

namespace {

using graph_detail::narrow;
using graph_detail::relax;
using graph_detail::WeightedArc;
using graph_detail::Wide;

auto length_arcs(const Graph& g) -> std::vector<WeightedArc> {
    std::vector<WeightedArc> arcs;
    EdgeId id = 0;
    for (const Edge& e : g.edges()) {
        arcs.push_back({e.from, e.to, e.weight, id});
        if (!g.is_directed() && e.from != e.to) {
            arcs.push_back({e.to, e.from, e.weight, id});
        }
        ++id;
    }
    return arcs;
}

auto edge_ids(std::span<const WeightedArc> arcs, std::span<const std::size_t> indices)
    -> std::vector<EdgeId> {
    std::vector<EdgeId> out;
    for (const std::size_t i : indices) {
        out.push_back(arcs[i].edge);
    }
    return out;
}

// The residual network. Arcs come in pairs, forward and back, so an undirected edge is one pair
// with capacity both ways. Residuals reach twice an int64 capacity, hence unsigned.
struct Residual {
    Vertex to;
    std::uint64_t capacity;
};

class Network {
public:
    explicit Network(std::size_t vertices) : leaving_(vertices) {}

    auto add(Vertex from, Vertex to, std::uint64_t forward, std::uint64_t back) -> void {
        leaving_[from].push_back(arcs_.size());
        arcs_.push_back({to, forward});
        leaving_[to].push_back(arcs_.size());
        arcs_.push_back({from, back});
    }
    [[nodiscard]] auto size() const -> std::size_t { return leaving_.size(); }
    [[nodiscard]] auto leaving(Vertex v) const -> const std::vector<std::size_t>& {
        return leaving_[v];
    }
    [[nodiscard]] auto arc(std::size_t i) const -> const Residual& { return arcs_[i]; }
    [[nodiscard]] auto tail(std::size_t i) const -> Vertex { return arcs_.at(i ^ 1U).to; }
    auto push(std::size_t i, std::uint64_t amount) -> void {
        arcs_[i].capacity -= amount;
        arcs_.at(i ^ 1U).capacity += amount;
    }

    // Breadth-first distances from `source` along arcs with capacity left.
    [[nodiscard]] auto levels(Vertex source) const -> std::vector<std::size_t> {
        std::vector<std::size_t> level(size(), size());
        level[source] = 0;
        std::vector<Vertex> queue{source};
        for (std::size_t head = 0; head < queue.size(); ++head) {
            const Vertex v = queue[head];
            for (const std::size_t i : leaving_[v]) {
                const Residual& a = arcs_[i];
                if (a.capacity > 0 && level[a.to] == size()) {
                    level[a.to] = level[v] + 1;
                    queue.push_back(a.to);
                }
            }
        }
        return level;
    }

private:
    std::vector<std::vector<std::size_t>> leaving_;
    std::vector<Residual> arcs_;
};

// Dinic: blocking flows in the level graph, found with an explicit path stack. Stops once
// `limit` units are sent.
auto send_maximum(Network& net, Vertex source, Vertex sink, std::optional<Wide> limit) -> Wide {
    Wide total = 0;
    for (;;) {
        std::vector<std::size_t> level = net.levels(source);
        if (level[sink] == net.size() || (limit && total >= *limit)) {
            return total;
        }
        std::vector<std::size_t> next(net.size(), 0);
        std::vector<std::size_t> path;
        Vertex v = source;
        while (!limit || total < *limit) {
            if (v == sink) {
                std::uint64_t amount = std::numeric_limits<std::uint64_t>::max();
                for (const std::size_t i : path) {
                    amount = std::min(amount, net.arc(i).capacity);
                }
                if (limit && Wide::from_unsigned(amount) > *limit - total) {
                    amount = (*limit - total).low;
                }
                for (const std::size_t i : path) {
                    net.push(i, amount);
                }
                total += Wide::from_unsigned(amount);
                path.clear();
                v = source;
                continue;
            }
            const auto& arcs = net.leaving(v);
            std::size_t& k = next[v];
            while (k < arcs.size() && (net.arc(arcs[k]).capacity == 0 ||
                                       level[net.arc(arcs[k]).to] != level[v] + 1)) {
                ++k;
            }
            if (k < arcs.size()) {
                path.push_back(arcs[k]);
                v = net.arc(arcs[k]).to;
            } else if (path.empty()) {
                break;
            } else {
                level[v] = net.size();  // a dead end
                v = net.tail(path.back());
                path.pop_back();
            }
        }
    }
}

// Signed net flow on a pair whose forward capacity started at `capacity`.
auto carried(std::int64_t capacity, std::uint64_t residual) -> std::int64_t {
    // The difference is a flow of magnitude at most the capacity, so its low half is the value.
    return static_cast<std::int64_t>((Wide{capacity} - Wide::from_unsigned(residual)).low);
}

auto flow_arguments_ok(const Graph& g, Vertex source, Vertex sink) -> bool {
    return source < g.vertex_count() && sink < g.vertex_count() && source != sink &&
           std::ranges::all_of(g.edges(), [](const Edge& e) { return e.weight >= 0; });
}

}  // namespace

auto bellman_ford(const Graph& g, Vertex source) -> Result<ShortestPaths> {
    if (source >= g.vertex_count()) {
        return make_error<ShortestPaths>(MathError::domain_error);
    }
    const auto arcs = length_arcs(g);
    std::vector<std::optional<Wide>> initial(g.vertex_count());
    initial[source] = 0;
    const auto r = relax(arcs, std::move(initial));
    ShortestPaths out;
    if (!r.negative_cycle.empty()) {
        out.negative_cycle = edge_ids(arcs, r.negative_cycle);
        return out;
    }
    out.distance.resize(g.vertex_count());
    out.predecessor.resize(g.vertex_count());
    Vertex v = 0;
    return try_repeat([&] { return v < g.vertex_count(); }, [&]() -> Result<void> {
        return (r.distance[v] ? narrow(*r.distance[v]).transform(assign_to(out.distance[v])) : Result<void>{}).transform([&] {
            if (r.predecessor[v]) {
                out.predecessor[v] = arcs[*r.predecessor[v]].edge;
            }
            ++v;
        });
    }).and_then([&]() -> Result<ShortestPaths> { return std::move(out); });
}

auto floyd_warshall(const Graph& g) -> Result<AllPairsPaths> {
    const std::size_t n = g.vertex_count();
    if (n > 1024) {
        return make_error<AllPairsPaths>(MathError::not_implemented);
    }
    // Negative cycles are ruled out first: with one, the table's entries grow exponentially.
    const auto arcs = length_arcs(g);
    const auto check = relax(arcs, std::vector<std::optional<Wide>>(n, Wide{0}));
    AllPairsPaths out;
    if (!check.negative_cycle.empty()) {
        out.negative_cycle = edge_ids(arcs, check.negative_cycle);
        return out;
    }
    std::vector<std::vector<std::optional<Wide>>> d(n, std::vector<std::optional<Wide>>(n));
    const auto improve = [](std::optional<Wide>& entry, Wide candidate) {
        if (!entry || candidate < *entry) {
            entry = candidate;
        }
    };
    for (Vertex v = 0; v < n; ++v) {
        d[v][v] = 0;
    }
    for (const WeightedArc& a : arcs) {
        improve(d[a.from][a.to], a.length);
    }
    for (Vertex k = 0; k < n; ++k) {
        for (Vertex i = 0; i < n; ++i) {
            if (!d[i][k]) {
                continue;
            }
            for (Vertex j = 0; j < n; ++j) {
                if (d[k][j]) {
                    improve(d[i][j], *d[i][k] + *d[k][j]);
                }
            }
        }
    }
    out.distance.assign(n, std::vector<std::optional<std::int64_t>>(n));
    Vertex i = 0;
    return try_repeat([&] { return i < n; }, [&]() -> Result<void> {
        return try_for_each(std::views::iota(Vertex{0}) | std::views::take_while([&](Vertex j) { return j < n; }), [&](Vertex j) -> Result<void> {
            if (!d[i][j]) {
                return {};
            }
            return narrow(*d[i][j]).transform(assign_to(out.distance[i][j]));
        }).transform([&] { ++i; });
    }).and_then([&]() -> Result<AllPairsPaths> { return std::move(out); });
}

auto max_flow(const Graph& g, Vertex source, Vertex sink) -> Result<MaxFlow> {
    if (!flow_arguments_ok(g, source, sink)) {
        return make_error<MaxFlow>(MathError::domain_error);
    }
    Network net(g.vertex_count());
    for (const Edge& e : g.edges()) {
        const auto c = static_cast<std::uint64_t>(e.weight);
        net.add(e.from, e.to, c, g.is_directed() ? 0 : c);
    }
    return narrow(send_maximum(net, source, sink, std::nullopt)).and_then([&](const auto& value) -> Result<MaxFlow> {
        MaxFlow out{.value = value, .flow = {}, .source_side = {}, .cut = {}};
        const auto level = net.levels(source);
        for (const std::size_t l : level) {
            out.source_side.push_back(l < g.vertex_count() ? 1 : 0);
        }
        EdgeId id = 0;
        for (const Edge& e : g.edges()) {
            out.flow.push_back(carried(e.weight, net.arc(2 * id).capacity));
            const bool from_side = out.source_side[e.from] != 0;
            const bool to_side = out.source_side[e.to] != 0;
            if (from_side != to_side && (from_side || !g.is_directed())) {
                out.cut.push_back(id);
            }
            ++id;
        }
        return std::move(out);
    });
}

// Successive shortest paths: without a negative cycle at the start, augmenting along a cheapest
// path never creates one, so every intermediate flow is cheapest for its value.
auto min_cost_flow(const Graph& g, std::span<const std::int64_t> cost, Vertex source, Vertex sink,
                   std::optional<std::int64_t> limit) -> Result<CostFlow> {
    if (!g.is_directed() || !flow_arguments_ok(g, source, sink) || cost.size() != g.edge_count() ||
        (limit && *limit < 0)) {
        return make_error<CostFlow>(MathError::domain_error);
    }
    const std::size_t n = g.vertex_count();
    Network net(n);
    std::vector<Wide> price;  // per residual arc
    std::vector<WeightedArc> usable;
    EdgeId id = 0;
    for (const Edge& e : g.edges()) {
        net.add(e.from, e.to, static_cast<std::uint64_t>(e.weight), 0);
        price.push_back(cost[id]);
        price.push_back(-Wide{cost[id]});
        if (e.weight > 0) {
            usable.push_back({e.from, e.to, cost[id], id});
        }
        ++id;
    }
    if (!relax(usable, std::vector<std::optional<Wide>>(n, Wide{0})).negative_cycle.empty()) {
        return make_error<CostFlow>(MathError::not_implemented);
    }
    // Each search costs up to n times the arcs; the budget bounds their product.
    std::uint64_t budget = std::uint64_t{1} << 26;
    const std::uint64_t search_cost = n + 2 * g.edge_count();
    Wide value = 0;
    const std::optional<Wide> wanted = limit ? std::optional<Wide>{Wide{*limit}} : std::nullopt;
    while (!wanted || value < *wanted) {
        if (budget < search_cost) {
            return make_error<CostFlow>(MathError::not_converged);
        }
        budget -= search_cost;
        std::vector<WeightedArc> open;
        for (std::size_t i = 0; i < price.size(); ++i) {
            if (net.arc(i).capacity > 0) {
                open.push_back({net.tail(i), net.arc(i).to, price[i], i});
            }
        }
        std::vector<std::optional<Wide>> initial(n);
        initial[source] = 0;
        const auto r = relax(open, std::move(initial));
        if (!r.distance[sink]) {
            break;
        }
        std::vector<std::size_t> path;
        std::uint64_t amount = std::numeric_limits<std::uint64_t>::max();
        for (Vertex v = sink; v != source; v = open[*r.predecessor[v]].from) {
            const std::size_t i = open[*r.predecessor[v]].edge;
            path.push_back(i);
            amount = std::min(amount, net.arc(i).capacity);
        }
        if (wanted && Wide::from_unsigned(amount) > *wanted - value) {
            amount = (*wanted - value).low;
        }
        for (const std::size_t i : path) {
            net.push(i, amount);
        }
        value += Wide::from_unsigned(amount);
    }
    CostFlow out;
    BigInt total;  // a product of two int64 values, summed over the edges, can exceed 128 bits
    id = 0;
    for (const Edge& e : g.edges()) {
        out.flow.push_back(carried(e.weight, net.arc(2 * id).capacity));
        total = total.add(BigInt::from_i64(out.flow.back()).multiply(BigInt::from_i64(cost[id])));
        ++id;
    }
    const auto units = narrow(value);
    if (!units || total < BigInt::from_i64(std::numeric_limits<std::int64_t>::min()) ||
        total > BigInt::from_i64(std::numeric_limits<std::int64_t>::max())) {
        return make_error<CostFlow>(MathError::overflow);
    }
    out.value = *units;
    out.cost = std::stoll(total.to_string());  // in range, so it cannot throw
    return out;
}

}  // namespace nimblecas
