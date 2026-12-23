// NimbleCAS lists of parts of a graph.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_enumeration;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.bitset;
import nimblecas.graph;
import nimblecas.graph_algorithms;

namespace nimblecas::graph_enumeration {
namespace {

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto weights_fit(const Graph& g) -> Result<void> {
    std::int64_t left = kMaxTotalWeight;
    for (const Edge& e : g.edges()) {
        if (e.weight > left || e.weight < -left) {
            return std::unexpected(MathError::overflow);
        }
        left -= std::abs(e.weight);
    }
    return {};
}

struct Link {
    Vertex to;
    EdgeId edge;
};
using Links = std::vector<std::vector<Link>>;
// The edges at each vertex by their numbers; an undirected one at both ends, a loop once. `backward` takes a directed graph
// against its directions.
auto links_of(const Graph& g, bool backward = false) -> Links {
    Links at(g.vertex_count());
    for (EdgeId id = 0; id < g.edge_count(); ++id) {
        const Edge& e = g.edges()[id];
        if (!backward || !g.is_directed()) {
            at[e.from].push_back({e.to, id});
        }
        if ((backward || !g.is_directed()) && (g.is_directed() || e.from != e.to)) {
            at[e.to].push_back({e.from, id});
        }
    }
    return at;
}

// ---- Walks that never enter a dead end -----------------------------------------------------------------------------

// Lists the ways from a start to a goal over free vertices, by depth-first search. Before each step it is known which vertices
// still reach the goal, so that every branch ends in a way, but for the first edge of a cycle when it is the only one back.
class WaySearch {
public:
    explicit WaySearch(const Graph& g) : onward_(links_of(g)), back_(links_of(g, true)), taken_(g.vertex_count(), 0) {}

    auto close(Vertex v) -> void { taken_[v] = 1; }

    // `found` gets each way and says whether to go on. The goal may be the start: then the ways are cycles.
    template <class Found>
    auto run(Vertex start, Vertex goal, Found found) -> void {
        struct Frame {
            std::vector<Link> steps;
            std::size_t next{};
        };
        GraphPath way{.vertices = {start}, .edges = {}};
        taken_[start] = 1;
        std::vector<Frame> stack;
        stack.push_back({.steps = steps_from(way, goal)});
        bool more = true;
        while (more && !stack.empty()) {
            Frame& here = stack.back();
            if (here.next == here.steps.size()) {
                stack.pop_back();
                taken_[way.vertices.back()] = 0;
                way.vertices.pop_back();
                if (!way.edges.empty()) {
                    way.edges.pop_back();
                }
                continue;
            }
            const Link step = here.steps[here.next++];
            way.vertices.push_back(step.to);
            way.edges.push_back(step.edge);
            if (step.to == goal) {
                more = found(way);
                way.vertices.pop_back();
                way.edges.pop_back();
                continue;
            }
            taken_[step.to] = 1;
            stack.push_back({.steps = steps_from(way, goal)});
        }
        for (const Vertex v : way.vertices) {
            taken_[v] = 0;
        }
    }

private:
    // The steps after which the goal can still be reached over free vertices without an edge twice.
    [[nodiscard]] auto steps_from(const GraphPath& way, Vertex goal) const -> std::vector<Link> {
        const Vertex here = way.vertices.back();
        std::vector<std::uint8_t> reaches(taken_.size(), 0);
        std::vector<Vertex> queue;
        // A single edge can only be used twice at the start of a cycle, right after its first use.
        const auto used = [&](const Link& link) { return way.edges.size() == 1 && link.edge == way.edges.front(); };
        const auto look = [&](Vertex v) {
            for (const Link& link : back_[v]) {
                if (taken_[link.to] == 0 && reaches[link.to] == 0) {
                    reaches[link.to] = 1;
                    queue.push_back(link.to);
                }
            }
        };
        look(goal);
        while (!queue.empty()) {
            const Vertex v = queue.back();
            queue.pop_back();
            look(v);
        }
        std::vector<Link> steps;
        for (const Link& link : onward_[here]) {
            if (!used(link) && (link.to == goal || reaches[link.to] != 0)) {
                steps.push_back(link);
            }
        }
        return steps;
    }

    Links onward_;
    Links back_;
    std::vector<std::uint8_t> taken_;
};

template <class T>
auto collect(Listing<T>& list, std::size_t limit, T item) -> bool {
    list.all = list.items.size() < limit;
    if (list.all) {
        list.items.push_back(std::move(item));
    }
    return list.all;
}

// ---- Spanning forests ---------------------------------------------------------------------------------------------------

class Groups {
public:
    explicit Groups(std::size_t n) : up_(std::from_range, std::views::iota(std::size_t{0}, n)) {}
    [[nodiscard]] auto root(std::size_t v) -> std::size_t {
        while (up_[v] != v) {
            up_[v] = up_[up_[v]];
            v = up_[v];
        }
        return v;
    }
    auto join(std::size_t a, std::size_t b) -> bool {
        const std::size_t first = root(a);
        const std::size_t second = root(b);
        up_[first] = second;
        return first != second;
    }

private:
    std::vector<std::size_t> up_;
};

// The forests that have some edges and lack others: a part of all, with the lightest one in it.
struct ForestPart {
    SpanningForest best;
    std::vector<EdgeId> kept;
    std::vector<EdgeId> barred;
    [[nodiscard]] auto operator<=>(const ForestPart& other) const {
        return std::tie(best.weight, best.edges) <=> std::tie(other.best.weight, other.best.edges);
    }
    [[nodiscard]] auto operator==(const ForestPart& other) const -> bool { return best == other.best; }
};
auto lightest_in(const Graph& g, std::span<const EdgeId> by_weight, std::size_t size, std::vector<EdgeId> kept, std::vector<EdgeId> barred) -> std::optional<ForestPart> {
    ForestPart part{.best = {}, .kept = std::move(kept), .barred = std::move(barred)};
    Groups groups(g.vertex_count());
    const auto take = [&](EdgeId id) {
        const Edge& e = g.edges()[id];
        if (groups.join(e.from, e.to)) {
            part.best.edges.push_back(id);
            part.best.weight += e.weight;
        }
    };
    std::ranges::for_each(part.kept, take);
    for (const EdgeId id : by_weight) {
        if (!std::ranges::contains(part.barred, id)) {
            take(id);
        }
    }
    std::ranges::sort(part.best.edges);
    return part.best.edges.size() == size ? std::optional{std::move(part)} : std::nullopt;
}

// ---- Cycle basis ----------------------------------------------------------------------------------------------------------

// The shortest closed walk through a vertex with an odd number of edges in a set: a shortest way between the two copies
// of the vertex in a graph with two layers, in which these edges change the layer.
class OddCycles {
public:
    explicit OddCycles(const Graph& g) : g_(g), at_(links_of(g)) {}

    [[nodiscard]] auto lightest(const Bitset& odd) const -> WeightedCycle {
        std::optional<WeightedCycle> best;
        // One end of an edge of the set is on every such walk.
        std::set<Vertex> ends;
        for (const EdgeId id : odd.set_bits()) {
            ends.insert(g_.edges()[id].from);
        }
        for (const Vertex v : ends) {
            auto walk = through(v, odd, best ? std::optional{best->weight} : std::nullopt);
            if (walk && (!best || walk->weight < best->weight)) {
                best = std::move(walk);
            }
        }
        return best.value_or(WeightedCycle{});
    }

private:
    struct Place {
        std::int64_t distance;
        Vertex vertex;
        bool upper;
        [[nodiscard]] auto operator<=>(const Place&) const = default;
    };
    struct Before {
        Vertex vertex{};
        bool upper{};
        EdgeId edge{};
    };

    // nullopt if there is none, or none lighter than `below`.
    [[nodiscard]] auto through(Vertex start, const Bitset& odd, std::optional<std::int64_t> below) const -> std::optional<WeightedCycle> {
        const std::size_t n = at_.size();
        std::array<std::vector<std::optional<std::int64_t>>, 2> distance{std::vector<std::optional<std::int64_t>>(n), std::vector<std::optional<std::int64_t>>(n)};
        std::array<std::vector<Before>, 2> before{std::vector<Before>(n), std::vector<Before>(n)};
        std::priority_queue<Place, std::vector<Place>, std::greater<>> queue;
        distance[0][start] = 0;
        queue.push({0, start, false});
        while (!queue.empty()) {
            const Place p = queue.top();
            queue.pop();
            if (below && p.distance >= *below) {
                return std::nullopt;
            }
            if (p.vertex == start && p.upper) {
                return cycle_of(before, start, odd);
            }
            if (p.distance > distance[p.upper ? 1 : 0][p.vertex]) {
                continue;
            }
            for (const Link& link : at_[p.vertex]) {
                const bool upper = p.upper != odd.test(link.edge);
                const std::int64_t d = p.distance + g_.edges()[link.edge].weight;
                auto& known = distance[upper ? 1 : 0][link.to];
                if (!known || d < *known) {
                    known = d;
                    before[upper ? 1 : 0][link.to] = {p.vertex, p.upper, link.edge};
                    queue.push({d, link.to, upper});
                }
            }
        }
        return std::nullopt;
    }

    // The walk may meet a vertex twice, once in each layer. Cut there, one of the closed parts has an odd number of edges
    // of the set, and the other one weighs nothing.
    [[nodiscard]] auto cycle_of(const std::array<std::vector<Before>, 2>& before, Vertex start, const Bitset& odd) const -> WeightedCycle {
        GraphPath walk{.vertices = {start}, .edges = {}};
        Vertex v = start;
        bool upper = true;
        while (v != start || upper) {
            const Before b = before[upper ? 1 : 0][v];
            walk.edges.push_back(b.edge);
            walk.vertices.push_back(b.vertex);
            v = b.vertex;
            upper = b.upper;
        }
        GraphPath open{.vertices = {start}, .edges = {}};
        std::map<Vertex, std::size_t> place{{start, 0}};
        for (const auto& [edge, here] : std::views::zip(walk.edges, walk.vertices | std::views::drop(1))) {
            open.edges.push_back(edge);
            const auto met = place.find(here);
            if (met == place.end()) {
                place.emplace(here, open.vertices.size());
                open.vertices.push_back(here);
                continue;
            }
            const std::size_t cut = met->second;
            GraphPath closed{.vertices = {std::from_range, std::span(open.vertices).subspan(cut)}, .edges = {std::from_range, std::span(open.edges).subspan(cut)}};
            closed.vertices.push_back(here);
            if (std::ranges::count_if(closed.edges, [&](EdgeId id) { return odd.test(id); }) % 2 == 1) {
                WeightedCycle out{.cycle = std::move(closed), .weight = 0};
                for (const EdgeId id : out.cycle.edges) {
                    out.weight += g_.edges()[id].weight;
                }
                return out;
            }
            for (const Vertex gone : std::span(open.vertices).subspan(cut + 1)) {
                place.erase(gone);
            }
            open.vertices.resize(cut + 1);
            open.edges.resize(cut);
        }
        return {};
    }

    const Graph& g_;
    Links at_;
};

// ---- Counts --------------------------------------------------------------------------------------------------------------------

// The number that an exact determinant of whole numbers is.
auto count_of(const BigRational& x) -> BigInt { return x.numerator(); }

}  // namespace

auto simple_routes(const Graph& g, Vertex from, Vertex to, std::size_t limit) -> Result<Listing<GraphPath>> {
    return require(from < g.vertex_count() && to < g.vertex_count()).transform([&] {
        Listing<GraphPath> list;
        if (from == to) {
            collect(list, limit, GraphPath{.vertices = {from}, .edges = {}});
            return list;
        }
        WaySearch(g).run(from, to, [&](const GraphPath& way) { return collect(list, limit, way); });
        return list;
    });
}

auto simple_cycles(const Graph& g, std::size_t limit) -> Result<Listing<GraphPath>> {
    Listing<GraphPath> list;
    WaySearch search(g);
    for (Vertex v = 0; v < g.vertex_count() && list.all; ++v) {
        // Cycles with v as their smallest vertex: the smaller ones are closed.
        search.run(v, v, [&](const GraphPath& way) {
            const bool turned = !g.is_directed() && way.edges.size() > 1 && way.edges.front() > way.edges.back();
            return turned || collect(list, limit, way);
        });
        search.close(v);
    }
    return list;
}

auto ranked_spanning_forests(const Graph& g, std::size_t limit) -> Result<Listing<SpanningForest>> {
    return require(!g.is_directed())
        .and_then([&] { return require(g.edge_count() <= 4096, MathError::not_implemented); })
        .and_then([&] { return weights_fit(g); })
        .and_then([&] { return connected_components(g); })
        .transform([&](const Components& c) {
            const std::size_t size = g.vertex_count() - c.count;
            std::vector<EdgeId> by_weight(std::from_range, std::views::iota(EdgeId{0}, g.edge_count()));
            std::ranges::stable_sort(by_weight, {}, [&](EdgeId id) { return g.edges()[id].weight; });
            Listing<SpanningForest> list;
            std::set<ForestPart> parts;
            const auto add = [&](std::vector<EdgeId> kept, std::vector<EdgeId> barred) {
                if (auto part = lightest_in(g, by_weight, size, std::move(kept), std::move(barred))) {
                    parts.insert(*std::move(part));
                }
            };
            add({}, {});
            while (!parts.empty() && list.all) {
                const ForestPart part = *parts.begin();
                parts.erase(parts.begin());
                if (!collect(list, limit, part.best)) {
                    break;
                }
                // The others of the part: with the first i free edges of this one, but without the next.
                auto kept = part.kept;
                for (const EdgeId id : part.best.edges) {
                    if (!std::ranges::contains(part.kept, id)) {
                        auto barred = part.barred;
                        barred.push_back(id);
                        add(kept, std::move(barred));
                        kept.push_back(id);
                    }
                }
            }
            return list;
        });
}

auto minimum_cycle_basis(const Graph& g) -> Result<std::vector<WeightedCycle>> {
    return require(!g.is_directed() && std::ranges::none_of(g.edges(), [](const Edge& e) { return e.weight < 0; }))
        .and_then([&] { return require(g.vertex_count() <= 256 && g.edge_count() <= 1024, MathError::not_implemented); })
        .and_then([&] { return weights_fit(g); })
        .and_then([&] { return minimum_spanning_forest(g); })
        .transform([&](const SpanningForest& forest) {
            // One set for each edge outside of the forest. The next cycle has an odd number of edges in the first set, and
            // after it all later sets are made to have an even number of edges in it.
            std::vector<Bitset> sets;
            for (EdgeId id = 0; id < g.edge_count(); ++id) {
                if (!std::ranges::binary_search(forest.edges, id)) {
                    sets.emplace_back(g.edge_count()).set(id);
                }
            }
            const OddCycles search(g);
            std::vector<WeightedCycle> basis;
            for (std::size_t i = 0; i < sets.size(); ++i) {
                WeightedCycle next = search.lightest(sets[i]);
                Bitset edges(g.edge_count());
                for (const EdgeId id : next.cycle.edges) {
                    edges.set(id);
                }
                for (Bitset& later : sets | std::views::drop(i + 1)) {
                    Bitset common = later;
                    common.and_inplace(edges);
                    if (common.count() % 2 == 1) {
                        later.xor_inplace(sets[i]);
                    }
                }
                basis.push_back(std::move(next));
            }
            std::ranges::stable_sort(basis, {}, &WeightedCycle::weight);
            return basis;
        });
}

auto arborescence_count(const Graph& g, Vertex root) -> Result<BigInt> {
    const std::size_t n = g.vertex_count();
    return require(g.is_directed() && root < n)
        .and_then([&] { return require(n <= 128, MathError::not_implemented); })
        .and_then([&]() -> Result<BigInt> {
            if (n == 1) {
                return BigInt::from_i64(1);
            }
            // The edges that arrive, minus the edges between, without the root.
            std::vector<std::vector<std::int64_t>> rows(n, std::vector<std::int64_t>(n, 0));
            for (const Edge& e : g.edges()) {
                if (e.from != e.to) {
                    ++rows[e.to][e.to];
                    --rows[e.from][e.to];
                }
            }
            std::vector<std::vector<BigRational>> minor;
            for (Vertex u = 0; u < n; ++u) {
                if (u != root) {
                    auto& row = minor.emplace_back();
                    for (Vertex v = 0; v < n; ++v) {
                        if (v != root) {
                            row.push_back(BigRational::from_int(rows[u][v]));
                        }
                    }
                }
            }
            return BigMatrix::from_rows(std::move(minor)).and_then([](const BigMatrix& m) { return m.determinant(); }).transform(count_of);
        });
}

auto euler_circuit_count(const Graph& g) -> Result<BigInt> {
    // Vertices without edges do not matter.
    std::map<Vertex, std::pair<std::size_t, std::size_t>> degrees;  // out and in
    for (const Edge& e : g.edges()) {
        ++degrees[e.from].first;
        ++degrees[e.to].second;
    }
    return require(g.is_directed())
        .and_then([&] { return require(degrees.size() <= 128, MathError::not_implemented); })
        .and_then([&]() -> Result<BigInt> {
            if (degrees.empty()) {
                return BigInt::from_i64(1);
            }
            if (std::ranges::any_of(degrees | std::views::values, [](const auto& d) { return d.first != d.second; })) {
                return BigInt{};
            }
            std::map<Vertex, Vertex> name;
            BigInt orders = BigInt::from_i64(1);  // in which a circuit can leave a vertex after the first time
            for (const auto& [v, d] : degrees) {
                name.emplace(v, name.size());
                for (std::size_t k = 2; k < d.first; ++k) {
                    orders = orders.multiply(BigInt::from_u64(k));
                }
            }
            std::vector<Edge> edges;
            for (const Edge& e : g.edges()) {
                edges.push_back({name[e.from], name[e.to]});
            }
            return Graph::make(name.size(), std::move(edges), Directedness::directed).and_then([](const Graph& h) { return arborescence_count(h, 0); }).transform([&](const BigInt& trees) { return trees.multiply(orders); });
        });
}

}  // namespace nimblecas::graph_enumeration
