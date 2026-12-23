// NimbleCAS backtracking: Hamiltonian paths and cycles, and the travelling salesman.
// @author Olumuyiwa Oluwasanmi

module nimblecas.backtracking;

import std;
import nimblecas.core;
import nimblecas.graph;

namespace nimblecas {
namespace {

constexpr auto kMost = std::numeric_limits<std::int64_t>::max();

// --- Hamiltonian paths ------------------------------------------------------------------

using Neighbours = std::vector<std::vector<Vertex>>;  // ascending, without loops or repeats

struct Network {
    Neighbours onward;
    Neighbours backward;
    bool directed{};
};

auto network(const Graph& g) -> Network {
    Network net{.onward = Neighbours(g.vertex_count()),
                .backward = Neighbours(g.vertex_count()),
                .directed = g.is_directed()};
    for (const Edge& e : g.edges()) {
        if (e.from != e.to) {
            net.onward[e.from].push_back(e.to);
            net.backward[e.to].push_back(e.from);
            if (!net.directed) {
                net.onward[e.to].push_back(e.from);
                net.backward[e.from].push_back(e.to);
            }
        }
    }
    for (const auto lists : {std::ref(net.onward), std::ref(net.backward)}) {
        for (auto& list : lists.get()) {
            std::ranges::sort(list);
            list.erase(std::ranges::unique(list).begin(), list.end());
        }
    }
    return net;
}

// Depth-first search for a path from a given or free start to a given or free end.
class PathSearch {
public:
    PathSearch(const Network& net, std::optional<Vertex> end, std::uint64_t budget)
        : net_(net), end_(end), budget_(budget), visited_(net.onward.size(), 0) {}

    // Closed: the last vertex must have an edge to the first.
    [[nodiscard]] auto run(std::vector<Vertex> starts, bool closed) -> HamiltonianResult {
        closed_ = closed;
        std::ranges::reverse(starts);
        std::vector<std::vector<Vertex>> waiting{std::move(starts)};  // the next one last
        HamiltonianResult result;
        while (!waiting.empty()) {
            if (waiting.back().empty()) {
                waiting.pop_back();
                if (!path_.empty()) {
                    visited_[path_.back()] = 0;
                    path_.pop_back();
                }
                continue;
            }
            if (result.nodes >= budget_) {
                result.stop = SearchStop::budget_spent;
                return result;
            }
            ++result.nodes;
            const Vertex v = waiting.back().back();
            waiting.back().pop_back();
            path_.push_back(v);
            visited_[v] = 1;
            if (path_.size() == visited_.size()) {
                if (finished()) {
                    result.order = path_;
                    return result;
                }
                waiting.emplace_back();
            } else {
                waiting.push_back(hopeless() ? std::vector<Vertex>{} : continuations());
            }
        }
        return result;
    }

private:
    // The path is complete; a wanted end is there, since it is not offered before.
    [[nodiscard]] auto finished() const -> bool {
        return !closed_ || std::ranges::binary_search(net_.onward[path_.back()], path_.front());
    }
    [[nodiscard]] auto open(Vertex v) const -> bool { return visited_[v] == 0; }

    // Fewest ways on first (Warnsdorff's rule), stored in reverse.
    [[nodiscard]] auto continuations() const -> std::vector<Vertex> {
        std::vector<std::pair<std::size_t, Vertex>> ranked;
        for (const Vertex w : net_.onward[path_.back()]) {
            const bool too_early = end_ == w && path_.size() + 1 < visited_.size();
            if (open(w) && !too_early) {
                const auto ways = std::ranges::count_if(net_.onward[w],
                                                        [&](Vertex x) { return open(x); });
                ranked.emplace_back(static_cast<std::size_t>(ways), w);
            }
        }
        std::ranges::sort(ranked, std::greater{});
        return std::vector<Vertex>(std::from_range, ranked | std::views::values);
    }

    // Whether the open vertices cannot all be visited: one is out of reach, or too many have no
    // way in, no way on, or only one neighbour left.
    [[nodiscard]] auto hopeless() const -> bool {
        const Vertex at = path_.back();
        const std::size_t left = visited_.size() - path_.size();
        std::vector<std::uint8_t> seen(visited_.size(), 0);
        std::vector<Vertex> queue{at};
        std::size_t reached = 0;
        while (!queue.empty()) {
            const Vertex v = queue.back();
            queue.pop_back();
            for (const Vertex w : net_.onward[v]) {
                if (open(w) && seen[w] == 0) {
                    seen[w] = 1;
                    ++reached;
                    queue.push_back(w);
                }
            }
        }
        if (reached < left) {
            return true;
        }
        std::size_t last_ones = 0;  // vertices that can only be the end of the path
        for (Vertex v = 0; v < visited_.size(); ++v) {
            if (!open(v)) {
                continue;
            }
            const auto usable_after = [&](Vertex w) {
                return open(w) || (closed_ && w == path_.front());
            };
            const auto ways_on = std::ranges::count_if(net_.onward[v], usable_after);
            // Undirected, one neighbour cannot be both before and after v: there are at least
            // three vertices when the path must close.
            const auto around = std::ranges::count_if(net_.onward[v], [&](Vertex w) {
                return usable_after(w) || w == at;
            });
            const bool single = !net_.directed && around < 2;
            if (ways_on == 0 || single) {
                if (closed_ || (end_ && *end_ != v)) {
                    return true;
                }
                ++last_ones;
            }
        }
        return last_ones > 1;
    }

    const Network& net_;
    std::optional<Vertex> end_;
    std::uint64_t budget_;
    bool closed_{};
    std::vector<std::uint8_t> visited_;
    std::vector<Vertex> path_;
};

// --- Travelling salesman -------------------------------------------------------------------

using Table = std::span<const std::vector<std::int64_t>>;

auto acceptable(Table cost) -> bool {
    return !cost.empty() &&
           std::ranges::all_of(cost, [&](const auto& row) { return row.size() == cost.size(); });
}

// The largest magnitude off the diagonal, without the overflow of |-2^63|.
auto largest(Table cost) -> std::uint64_t {
    std::uint64_t most = 0;
    for (std::size_t i = 0; i < cost.size(); ++i) {
        for (std::size_t j = 0; j < cost.size(); ++j) {
            if (i != j) {
                const std::int64_t c = cost[i][j];
                most = std::max(most, c < 0 ? 0 - static_cast<std::uint64_t>(c)
                                            : static_cast<std::uint64_t>(c));
            }
        }
    }
    return most;
}

auto tour_cost(Table cost, const std::vector<std::size_t>& tour) -> std::int64_t {
    if (tour.size() < 2) {
        return 0;
    }
    std::int64_t total = cost[tour.back()][tour.front()];
    for (const auto [from, to] : tour | std::views::adjacent<2>) {
        total += cost[from][to];
    }
    return total;
}

// The best of the tours that always go to the nearest city left.
auto nearest_neighbour_tour(Table cost) -> std::vector<std::size_t> {
    std::vector<std::size_t> best;
    std::int64_t best_cost = kMost;
    for (std::size_t start = 0; start < cost.size(); ++start) {
        std::vector<std::size_t> left(std::from_range, std::views::iota(std::size_t{0}, cost.size()));
        std::vector<std::size_t> tour{start};
        std::erase(left, start);
        while (!left.empty()) {
            const std::size_t next = *std::ranges::min_element(
                left, {}, [&](std::size_t j) { return cost[tour.back()][j]; });
            tour.push_back(next);
            std::erase(left, next);
        }
        if (const std::int64_t c = tour_cost(cost, tour); c < best_cost) {
            best_cost = c;
            best = std::move(tour);
        }
    }
    std::ranges::rotate(best, std::ranges::find(best, std::size_t{0}));
    return best;
}

auto ceil_div(std::int64_t a, std::int64_t b) -> std::int64_t {
    return a / b + (a % b > 0 ? 1 : 0);
}

// Lower bounds by spanning trees, after the costs were shifted by potentials.
class TreeBounds {
public:
    explicit TreeBounds(Table cost, std::int64_t known) : cost_(cost), potential_(cost.size(), 0) {
        improve(known);
    }

    [[nodiscard]] auto certificate() const -> TourCertificate {
        return {.potential = potential_, .bound = bound_};
    }

    // For a path that has reached `at` at price `spent`, with the cities `left` before city 0.
    // What is to come consists of an edge into `left`, a path through it, which is a tree, and
    // an edge back.
    [[nodiscard]] auto onward(std::int64_t spent, std::size_t at,
                              const std::vector<std::size_t>& left) const -> std::int64_t {
        if (left.empty()) {
            return spent + cost_[at][0];
        }
        std::int64_t in = kMost;
        std::int64_t out = kMost;
        std::int64_t shift = potential_[at] + potential_[0];
        for (const std::size_t j : left) {
            in = std::min(in, scaled(cost_[at][j]) + potential_[at] + potential_[j]);
            out = std::min(out, scaled(cost_[j][0]) + potential_[j] + potential_[0]);
            shift += 2 * potential_[j];
        }
        return spent + ceil_div(in + out + tree(left, [](std::size_t, std::size_t) {}) - shift,
                                TourCertificate::scale);
    }

private:
    [[nodiscard]] static auto scaled(std::int64_t c) -> std::int64_t {
        return c * TourCertificate::scale;
    }
    [[nodiscard]] auto length(std::size_t i, std::size_t j) const -> std::int64_t {
        return scaled(std::min(cost_[i][j], cost_[j][i])) + potential_[i] + potential_[j];
    }

    // The weight of a least spanning tree (Prim); `use(i, j)` hears its edges.
    template <class Use>
    [[nodiscard]] auto tree(const std::vector<std::size_t>& cities, Use use) const -> std::int64_t {
        struct Outside {
            std::size_t city;
            std::int64_t distance;
            std::size_t nearest;
        };
        std::vector<Outside> outside;
        for (const std::size_t c : cities | std::views::drop(1)) {
            outside.push_back({c, length(cities.front(), c), cities.front()});
        }
        std::int64_t weight = 0;
        while (!outside.empty()) {
            const auto next = std::ranges::min_element(outside, {}, &Outside::distance);
            const Outside taken = *next;
            *next = outside.back();
            outside.pop_back();
            weight += taken.distance;
            use(taken.nearest, taken.city);
            for (Outside& o : outside) {
                if (const std::int64_t d = length(taken.city, o.city); d < o.distance) {
                    o.distance = d;
                    o.nearest = taken.city;
                }
            }
        }
        return weight;
    }

    // Held and Karp's ascent: raise the potential of cities the tree uses too often, and lower
    // that of its leaves. Any potentials give a bound, so nothing here needs to be exact.
    auto improve(std::int64_t known) -> void {
        constexpr std::int64_t kFar = std::int64_t{1} << 50;
        const std::size_t n = cost_.size();
        const std::vector<std::size_t> cities(std::from_range, std::views::iota(std::size_t{1}, n));
        std::vector<std::int64_t> best = potential_;
        std::optional<std::int64_t> best_value;
        int halvings = 0;
        int stale = 0;
        for (int round = 0; round < 1000 && halvings < 12; ++round) {
            std::vector<std::int64_t> degree(n, 0);
            std::int64_t value = tree(cities, [&](std::size_t i, std::size_t j) {
                ++degree[i];
                ++degree[j];
            });
            std::vector<std::pair<std::int64_t, std::size_t>> at_zero;
            for (const std::size_t j : cities) {
                at_zero.emplace_back(length(0, j), j);
            }
            std::ranges::partial_sort(at_zero, std::next(at_zero.begin(), 2));
            for (const auto& [d, j] : at_zero | std::views::take(2)) {
                value += d;
                ++degree[j];
            }
            for (const std::int64_t p : potential_) {
                value -= 2 * p;
            }
            if (!best_value || value > *best_value) {
                best_value = value;
                best = potential_;
                stale = 0;
            } else if (++stale == 20) {
                stale = 0;
                ++halvings;
            }
            std::int64_t excess = 0;
            for (const std::size_t j : cities) {
                excess += (degree[j] - 2) * (degree[j] - 2);
            }
            const std::int64_t gap = scaled(known) - value;
            if (excess == 0 || gap <= 0) {
                break;  // the tree is a tour, or the known tour is proved best
            }
            const std::int64_t step = std::max<std::int64_t>(3, (2 * (gap / excess)) >> halvings);
            for (const std::size_t j : cities) {
                potential_[j] = std::clamp(potential_[j] + step * (degree[j] - 2) / 3, -kFar, kFar);
            }
        }
        potential_ = best;
        bound_ = ceil_div(*best_value, TourCertificate::scale);
    }

    Table cost_;
    std::vector<std::int64_t> potential_;
    std::int64_t bound_{};
};

}  // namespace

auto hamiltonian_path(const Graph& g, std::optional<Vertex> from, std::optional<Vertex> to,
                      std::uint64_t node_budget) -> Result<HamiltonianResult> {
    const std::size_t n = g.vertex_count();
    if (n == 0 || (from && *from >= n) || (to && *to >= n)) {
        return std::unexpected(MathError::domain_error);
    }
    if (n > 4096) {
        return std::unexpected(MathError::not_implemented);
    }
    const Network net = network(g);
    std::vector<Vertex> starts;
    for (Vertex v = 0; v < n; ++v) {
        if (from.value_or(v) == v && (n == 1 || to != v)) {
            starts.push_back(v);
        }
    }
    std::ranges::stable_sort(starts, {}, [&](Vertex v) { return net.onward[v].size(); });
    return PathSearch(net, to, node_budget).run(std::move(starts), false);
}

auto hamiltonian_cycle(const Graph& g, std::uint64_t node_budget) -> Result<HamiltonianResult> {
    const std::size_t n = g.vertex_count();
    if (n == 0) {
        return std::unexpected(MathError::domain_error);
    }
    if (n > 4096) {
        return std::unexpected(MathError::not_implemented);
    }
    if (n == 1) {
        return HamiltonianResult{.order = {0}};
    }
    if (n == 2 && !g.is_directed()) {
        const auto between = std::ranges::count_if(g.edges(), [](const Edge& e) { return e.from != e.to; });
        return between >= 2 ? HamiltonianResult{.order = {0, 1}} : HamiltonianResult{};
    }
    const Network net = network(g);
    return PathSearch(net, std::nullopt, node_budget).run({0}, true);
}

auto travelling_salesman_held_karp(Table cost) -> Result<TourResult> {
    if (!acceptable(cost)) {
        return std::unexpected(MathError::domain_error);
    }
    const std::size_t n = cost.size();
    if (n > 20) {
        return std::unexpected(MathError::not_implemented);
    }
    if (largest(cost) > static_cast<std::uint64_t>(kMost) / n) {
        return std::unexpected(MathError::overflow);
    }
    if (n == 1) {
        return TourResult{.tour = {0}};
    }
    // least[set][j]: from city 0 through the cities of the set, ending at its member j + 1.
    const std::size_t m = n - 1;
    const std::size_t sets = std::size_t{1} << m;
    std::vector<std::int64_t> table(sets * m, kMost);
    const auto row = [&](std::size_t set) { return std::span{table}.subspan(set * m, m); };
    const auto members = [m](std::size_t set) {
        return std::views::iota(std::size_t{0}, m) |
               std::views::filter([set](std::size_t j) { return ((set >> j) & 1U) != 0; });
    };
    TourResult result;
    for (std::size_t set = 1; set < sets; ++set) {
        const auto here = row(set);
        for (const std::size_t j : members(set)) {
            ++result.nodes;
            const std::size_t rest = set ^ (std::size_t{1} << j);
            const std::size_t city = j + 1;
            if (rest == 0) {
                here[j] = cost[0][city];
                continue;
            }
            const auto before = row(rest);
            for (const std::size_t i : members(rest)) {
                const auto& from = cost.subspan(i + 1).front();
                here[j] = std::min(here[j], before[i] + from[city]);
            }
        }
    }
    // Back from the end: at each step the member whose price explains the total.
    std::size_t set = sets - 1;
    std::size_t next = 0;  // the city after the one looked for
    std::vector<std::size_t> reversed;
    while (set != 0) {
        const auto here = row(set);
        const auto price = [&](std::size_t j) {
            return here[j] + cost.subspan(j + 1).front()[next];
        };
        auto choices = members(set);
        std::size_t best = *choices.begin();
        for (const std::size_t j : choices) {
            if (price(j) < price(best)) {
                best = j;
            }
        }
        if (next == 0) {
            result.cost = price(best);
        }
        next = best + 1;
        reversed.push_back(next);
        set ^= std::size_t{1} << best;
    }
    result.tour = {0};
    std::ranges::copy(reversed | std::views::reverse, std::back_inserter(result.tour));
    result.lower_bound = result.cost;
    return result;
}

auto travelling_salesman_branch_and_bound(Table cost, std::uint64_t node_budget)
    -> Result<TourResult> {
    if (!acceptable(cost)) {
        return std::unexpected(MathError::domain_error);
    }
    const std::size_t n = cost.size();
    if (n > 200 || largest(cost) > (std::uint64_t{1} << 40)) {
        return std::unexpected(MathError::not_implemented);
    }
    TourResult result{.tour = nearest_neighbour_tour(cost)};
    result.cost = result.lower_bound = tour_cost(cost, result.tour);
    if (n < 3) {
        return result;
    }
    const TreeBounds bounds(cost, result.cost);
    result.certificate = bounds.certificate();
    if (result.certificate->bound >= result.cost) {
        return result;
    }
    const auto left_after = [n](const PartialSolution& order) {
        std::vector<std::uint8_t> used(n, 0);
        used[0] = 1;
        for (const std::int64_t c : order) {
            used[static_cast<std::size_t>(c)] = 1;
        }
        std::vector<std::size_t> left;
        for (std::size_t c = 0; c < n; ++c) {
            if (used[c] == 0) {
                left.push_back(c);
            }
        }
        return left;
    };
    // The price of the path from city 0 through the order, and where it ends.
    const auto path = [&](const PartialSolution& order) {
        std::pair<std::int64_t, std::size_t> p{0, 0};
        for (const std::int64_t c : order) {
            const auto city = static_cast<std::size_t>(c);
            p = {p.first + cost[p.second][city], city};
        }
        return p;
    };
    const auto bound = [&](const PartialSolution& order) {
        if (order.empty()) {
            return bounds.certificate().bound;
        }
        const auto [spent, at] = path(order);
        return bounds.onward(spent, at, left_after(order));
    };
    const BranchProblem problem{
        .choices =
            [&](const PartialSolution& order) {
                const auto left = left_after(order);
                return std::vector<std::int64_t>(left.begin(), left.end());
            },
        .accepts = [n](const PartialSolution& order) { return order.size() + 1 == n; },
        .cost = bound,  // with nothing left it is the price of the whole tour
        .bound = bound};
    return branch_and_bound_depth_first(problem, {.nodes = node_budget, .below = result.cost})
        .transform([&](const Optimum& best) {
            if (best.solution) {
                result.tour = {0};
                std::ranges::transform(*best.solution, std::back_inserter(result.tour),
                                       [](std::int64_t c) { return static_cast<std::size_t>(c); });
                result.cost = best.cost;
            }
            result.stop = best.stop;
            result.nodes = best.nodes;
            result.lower_bound = best.stop == SearchStop::exhausted
                                     ? result.cost
                                     : std::max(result.certificate->bound,
                                                best.lower_bound.value_or(result.certificate->bound));
            return result;
        });
}

}  // namespace nimblecas
