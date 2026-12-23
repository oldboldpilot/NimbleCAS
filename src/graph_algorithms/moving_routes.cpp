// NimbleCAS graph algorithms: D* Lite and jump point search.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_algorithms;

import std;
import nimblecas.core;
import nimblecas.graph;

namespace nimblecas {
namespace {

using namespace graph_algorithms_detail;

// Farther than any route, and a sum of three of them still fits.
constexpr std::int64_t kFar = kMaxTotalWeight + 1;
auto plus(std::int64_t a, std::int64_t b) -> std::int64_t { return std::min(a + b, kFar); }

// --- Jump point search ------------------------------------------------------------------------

constexpr std::int64_t kStraight = 10;
constexpr std::int64_t kDiagonal = 14;

struct Heading {
    std::int64_t row;
    std::int64_t column;
};
auto diagonal(Heading d) -> bool { return d.row != 0 && d.column != 0; }
auto moved(GridCell c, Heading d) -> GridCell { return {c.row + d.row, c.column + d.column}; }

class JumpSearch {
public:
    JumpSearch(std::span<const std::vector<std::uint8_t>> blocked, GridCell to) : blocked_(blocked), to_(to) {}

    [[nodiscard]] auto passable(GridCell c) const -> bool {
        if (c.row < 0 || c.column < 0 || c.row >= std::ssize(blocked_)) {
            return false;
        }
        const auto& row = blocked_[static_cast<std::size_t>(c.row)];
        return c.column < std::ssize(row) && row[static_cast<std::size_t>(c.column)] == 0;
    }

    [[nodiscard]] auto run(GridCell from) const -> std::optional<GridRoute> {
        struct Known {
            std::int64_t cost{};
            GridCell before;
        };
        std::map<GridCell, Known> known{{from, {.cost = 0, .before = from}}};
        std::set<std::tuple<std::int64_t, std::int64_t, GridCell>> open{{distance(from, to_), 0, from}};
        while (!open.empty()) {
            const auto [estimate, cost, at] = *open.begin();
            open.erase(open.begin());
            const Known here = known.at(at);
            if (at == to_) {
                return unrolled(known, from);
            }
            for (const Heading d : headings(at, here.before)) {
                const auto next = jump(at, d);
                if (!next) {
                    continue;
                }
                const std::int64_t through = cost + distance(at, *next);
                const auto [entry, fresh] = known.try_emplace(*next, Known{.cost = through, .before = at});
                if (!fresh) {
                    if (entry->second.cost <= through) {
                        continue;
                    }
                    const std::int64_t old = entry->second.cost;
                    open.erase({old + distance(*next, to_), old, *next});
                    entry->second = {.cost = through, .before = at};
                }
                open.emplace(through + distance(*next, to_), through, *next);
            }
        }
        return std::nullopt;
    }

private:
    // On an empty grid; exact between jump points, which lie on one line.
    [[nodiscard]] static auto distance(GridCell a, GridCell b) -> std::int64_t {
        const std::int64_t rows = std::max(a.row, b.row) - std::min(a.row, b.row);
        const std::int64_t columns = std::max(a.column, b.column) - std::min(a.column, b.column);
        const std::int64_t both = std::min(rows, columns);
        return kDiagonal * both + kStraight * (std::max(rows, columns) - both);
    }
    [[nodiscard]] static auto heading(GridCell a, GridCell b) -> Heading {
        const auto sign = [](std::int64_t v) { return static_cast<std::int64_t>(v > 0) - static_cast<std::int64_t>(v < 0); };
        return {sign(b.row - a.row), sign(b.column - a.column)};
    }

    // Beside a cell entered in direction d: the turns that a blocked cell forces, because no way
    // around the cell is as short.
    [[nodiscard]] auto forced(GridCell c, Heading d) const -> std::vector<Heading> {
        std::vector<Heading> out;
        const auto look = [&](Heading wall, Heading turn) {
            if (!passable(moved(c, wall)) && passable(moved(c, turn))) {
                out.push_back(turn);
            }
        };
        if (diagonal(d)) {
            look({-d.row, 0}, {-d.row, d.column});
            look({0, -d.column}, {d.row, -d.column});
        } else if (d.row == 0) {
            look({1, 0}, {1, d.column});
            look({-1, 0}, {-1, d.column});
        } else {
            look({0, 1}, {d.row, 1});
            look({0, -1}, {d.row, -1});
        }
        return out;
    }
    [[nodiscard]] auto headings(GridCell c, GridCell before) const -> std::vector<Heading> {
        if (before == c) {
            return {{0, 1}, {0, -1}, {1, 0}, {-1, 0}, {1, 1}, {1, -1}, {-1, 1}, {-1, -1}};
        }
        const Heading d = heading(before, c);
        std::vector<Heading> out = forced(c, d);
        out.push_back(d);
        if (diagonal(d)) {
            out.push_back({d.row, 0});
            out.push_back({0, d.column});
        }
        return out;
    }
    // The next cell in that direction where a shortest route may turn.
    [[nodiscard]] auto jump(GridCell c, Heading d) const -> std::optional<GridCell> {
        for (c = moved(c, d); passable(c); c = moved(c, d)) {
            if (c == to_ || !forced(c, d).empty()) {
                return c;
            }
            if (diagonal(d) && (jump(c, {d.row, 0}) || jump(c, {0, d.column}))) {
                return c;
            }
        }
        return std::nullopt;
    }
    template <class Known>
    [[nodiscard]] auto unrolled(const std::map<GridCell, Known>& known, GridCell from) const -> GridRoute {
        GridRoute route{.cells = {to_}, .length = known.at(to_).cost};
        for (GridCell at = to_; at != from;) {
            const GridCell before = known.at(at).before;
            const Heading d = heading(at, before);
            while (at != before) {
                at = moved(at, d);
                route.cells.push_back(at);
            }
        }
        std::ranges::reverse(route.cells);
        return route;
    }

    std::span<const std::vector<std::uint8_t>> blocked_;
    GridCell to_;
};

}  // namespace

// --- D* Lite ------------------------------------------------------------------------------------

auto RoutePlanner::make(const Graph& g, Vertex from, Vertex to, Bound bound) -> Result<RoutePlanner> {
    return require(from < g.vertex_count() && to < g.vertex_count() &&
                   std::ranges::all_of(g.edges(), [](const Edge& e) { return e.weight > 0; }))
        .and_then([&] { return require_total(g); })
        .transform([&] {
            RoutePlanner p;
            const std::size_t n = g.vertex_count();
            const auto listed = [&](Way way) {
                std::vector<std::vector<std::pair<Vertex, EdgeId>>> out(n);
                for (const auto& [mine, list] : std::views::zip(out, links(g, way))) {
                    for (const Link& link : list) {
                        mine.emplace_back(link.to, link.edge);
                    }
                }
                return out;
            };
            p.onward_ = listed(Way::forward);
            p.inward_ = listed(Way::backward);
            for (const Edge& e : g.edges()) {
                p.weight_.emplace_back(e.weight);
                p.tails_.push_back(g.is_directed() ? std::vector{e.from} : std::vector{e.from, e.to});
                p.total_ += e.weight;
            }
            p.from_ = from;
            p.to_ = to;
            p.bound_ = std::move(bound);
            p.cost_.assign(n, kFar);
            p.ahead_.assign(n, kFar);
            p.queued_.assign(n, std::nullopt);
            p.ahead_[to] = 0;
            p.requeue(to);
            return p;
        });
}

auto RoutePlanner::key(Vertex v) const -> Key {
    const std::int64_t least = std::min(cost_[v], ahead_[v]);
    return {least + bound(from_, v) + offset_, least};
}
auto RoutePlanner::bound(Vertex a, Vertex b) const -> std::int64_t {
    return bound_ ? std::clamp<std::int64_t>(bound_(a, b), 0, kFar) : 0;
}
auto RoutePlanner::step(EdgeId edge, Vertex next) const -> std::int64_t {
    return weight_[edge] ? plus(*weight_[edge], cost_[next]) : kFar;
}
auto RoutePlanner::look_ahead(Vertex v) -> void {
    if (v == to_) {
        return;
    }
    ahead_[v] = kFar;
    for (const auto& [next, edge] : onward_[v]) {
        ahead_[v] = std::min(ahead_[v], step(edge, next));
    }
}
// Exactly the vertices whose two values differ wait in the queue.
auto RoutePlanner::requeue(Vertex v) -> void {
    if (queued_[v]) {
        open_.erase({*queued_[v], v});
        queued_[v].reset();
    }
    if (cost_[v] != ahead_[v]) {
        queued_[v] = key(v);
        open_.emplace(*queued_[v], v);
    }
}
auto RoutePlanner::settle() -> void {
    while (!open_.empty() && (open_.begin()->first < key(from_) || ahead_[from_] != cost_[from_])) {
        const auto [old, v] = *open_.begin();
        if (old < key(v)) {  // queued before the start moved
            requeue(v);
            continue;
        }
        ++expansions_;
        if (cost_[v] > ahead_[v]) {
            cost_[v] = ahead_[v];
        } else {
            cost_[v] = kFar;
        }
        requeue(v);
        for (const auto& [before, edge] : inward_[v]) {
            look_ahead(before);
            requeue(before);
        }
    }
}

auto RoutePlanner::route() -> std::optional<GraphRoute> {
    settle();
    if (cost_[from_] >= kFar) {
        return std::nullopt;
    }
    GraphRoute r{.vertices = {from_}, .edges = {}, .length = cost_[from_]};
    while (r.vertices.back() != to_) {
        const auto& ways = onward_[r.vertices.back()];
        const auto& [next, edge] = *std::ranges::min_element(
            ways, {}, [&](const auto& way) { return step(way.second, way.first); });
        r.vertices.push_back(next);
        r.edges.push_back(edge);
    }
    return r;
}

auto RoutePlanner::set_weight(EdgeId edge, std::optional<std::int64_t> weight) -> Result<void> {
    return require(edge < weight_.size() && (!weight || *weight > 0))
        .and_then([&] {
            return require(weight.value_or(0) <= kMaxTotalWeight - (total_ - weight_[edge].value_or(0)),
                           MathError::overflow);
        })
        .transform([&] {
            total_ += weight.value_or(0) - weight_[edge].value_or(0);
            weight_[edge] = weight;
            for (const Vertex v : tails_[edge]) {
                look_ahead(v);
                requeue(v);
            }
        });
}

auto RoutePlanner::move_to(Vertex from) -> Result<void> {
    return require(from < onward_.size()).transform([&] {
        // Keys in the queue may now be too large by this much; raising the new ones instead
        // saves sorting the queue again.
        offset_ += bound(from_, from);
        from_ = from;
        if (offset_ > kMaxTotalWeight) {
            offset_ = 0;
            for (Vertex v = 0; v < onward_.size(); ++v) {
                requeue(v);
            }
        }
    });
}

auto jump_point_search(std::span<const std::vector<std::uint8_t>> blocked, GridCell from, GridCell to)
    -> Result<std::optional<GridRoute>> {
    const JumpSearch search(blocked, to);
    return require(std::ranges::all_of(blocked, [&](const auto& row) { return row.size() == blocked.front().size(); }) &&
                   search.passable(from) && search.passable(to))
        .and_then([&] {
            return require(blocked.size() <= (std::size_t{1} << 24) / blocked.front().size(),
                           MathError::not_implemented);
        })
        .transform([&] { return search.run(from); });
}

}  // namespace nimblecas
