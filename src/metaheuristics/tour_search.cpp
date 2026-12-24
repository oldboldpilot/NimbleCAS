// NimbleCAS metaheuristics for closed tours.
// @author Olumuyiwa Oluwasanmi

module nimblecas.metaheuristics;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.portable_math;
import nimblecas.rng;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas {
namespace {

using Prices = std::span<const std::vector<std::int64_t>>;
using Order = std::vector<std::size_t>;

auto check(Prices cost) -> Result<void> {
    if (cost.empty() ||
        !std::ranges::all_of(cost, [&](const auto& row) { return row.size() == cost.size(); })) {
        return std::unexpected(MathError::domain_error);
    }
    const auto limit = static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max()) / 2 / cost.size();
    for (std::size_t i = 0; i < cost.size(); ++i) {
        for (std::size_t j = 0; j < cost.size(); ++j) {
            const std::int64_t c = cost[i][j];
            if (i != j && (c < 0 ? 0 - static_cast<std::uint64_t>(c) : static_cast<std::uint64_t>(c)) > limit) {
                return std::unexpected(MathError::overflow);
            }
        }
    }
    return {};
}
auto check(Prices cost, std::span<const std::size_t> tour) -> Result<void> {
    return check(cost).and_then([&]() -> Result<void> {
        Order sorted(tour.begin(), tour.end());
        std::ranges::sort(sorted);
        return std::ranges::equal(sorted, std::views::iota(std::size_t{0}, cost.size()))
                   ? Result<void>{}
                   : std::unexpected(MathError::domain_error);
    });
}

// Staying is free: a tour of one city costs nothing.
auto price(Prices cost, std::size_t from, std::size_t to) -> std::int64_t {
    return from == to ? 0 : cost[from][to];
}
auto total(Prices cost, const Order& tour) -> std::int64_t {
    std::int64_t sum = price(cost, tour.back(), tour.front());
    for (const auto [from, to] : tour | std::views::adjacent<2>) {
        sum += price(cost, from, to);
    }
    return sum;
}

// Applies improving moves until there is none or their number is spent. `improve` changes the
// tour and returns true, or finds that no move helps.
template <class Improve>
auto improved(Prices cost, std::span<const std::size_t> start, std::uint64_t max_moves, Improve improve)
    -> TourEstimate {
    Order tour(start.begin(), start.end());
    std::uint64_t moves = 0;
    bool optimum = false;
    while (moves < max_moves && !optimum) {
        optimum = !improve(tour);
        ++moves;
    }
    std::ranges::rotate(tour, std::ranges::find(tour, start.front()));
    const std::int64_t cost_now = total(cost, tour);
    return {.tour = std::move(tour), .cost = cost_now, .local_optimum = optimum};
}

// Reverses the first stretch whose reversal helps. Those that contain the first city come last: with
// equal prices both ways, each is worth as much as the reversal of the other cities.
auto reverse_a_stretch(Prices cost, Order& tour) -> bool {
    const std::size_t n = tour.size();
    const auto city = [&](std::size_t place) { return tour.at(place % n); };
    for (const bool around : {false, true}) {
        for (std::size_t i = 1; i <= n; ++i) {
            const std::size_t end = around ? i + n - 1 : n;
            std::int64_t change = 0;  // of the edges inside the stretch, which are walked backwards
            for (std::size_t j = i + 1; j < end; ++j) {
                change += price(cost, city(j), city(j - 1)) - price(cost, city(j - 1), city(j));
                const std::int64_t ends = price(cost, city(i - 1), city(j)) + price(cost, city(i), city(j + 1)) -
                                          price(cost, city(i - 1), city(i)) - price(cost, city(j), city(j + 1));
                if ((j >= n) == around && change + ends < 0) {
                    std::ranges::rotate(tour, std::next(tour.begin(), static_cast<std::ptrdiff_t>(i % n)));
                    std::ranges::reverse(std::span{tour}.first(j - i + 1));
                    return true;
                }
            }
        }
    }
    return false;
}

// Moves the first stretch of up to three cities that is better placed elsewhere.
auto move_a_stretch(Prices cost, Order& tour) -> bool {
    const std::size_t n = tour.size();
    for (std::size_t start = 0; start < n; ++start) {
        for (std::size_t length = 1; length <= std::min<std::size_t>(3, n - 1); ++length) {
            const std::span<const std::size_t> stretch = std::span{tour}.first(length);
            const std::span<const std::size_t> rest = std::span{tour}.subspan(length);
            const std::size_t first = stretch.front();
            const std::size_t last = stretch.back();
            std::int64_t reversed = 0;
            for (const auto [a, b] : stretch | std::views::adjacent<2>) {
                reversed += price(cost, b, a) - price(cost, a, b);
            }
            const std::int64_t gap = price(cost, rest.back(), rest.front());
            const std::int64_t here = price(cost, rest.back(), first) + price(cost, last, rest.front());
            for (std::size_t k = 0; k < rest.size(); ++k) {
                const std::size_t before = rest[k];
                const bool end = k + 1 == rest.size();
                const std::size_t after = end ? rest.front() : rest.subspan(k + 1).front();
                const std::int64_t closed = gap - here - (end ? gap : price(cost, before, after));
                const std::int64_t straight = closed + price(cost, before, first) + price(cost, last, after);
                const std::int64_t turned =
                    closed + reversed + price(cost, before, last) + price(cost, first, after);
                if (std::min(straight, turned) < 0) {
                    Order moved(stretch.begin(), stretch.end());
                    if (turned < straight) {
                        std::ranges::reverse(moved);
                    }
                    Order next(std::from_range, rest.first(k + 1));
                    next.append_range(moved);
                    next.append_range(rest.subspan(k + 1));
                    tour = std::move(next);
                    return true;
                }
            }
        }
        std::ranges::rotate(tour, std::next(tour.begin()));
    }
    return false;
}

auto nearest_from(Prices cost, std::size_t from) -> Order {
    Order left(std::from_range, std::views::iota(std::size_t{0}, cost.size()));
    std::erase(left, from);
    Order tour{from};
    while (!left.empty()) {
        const std::size_t next = *std::ranges::min_element(
            left, {}, [&](std::size_t j) { return price(cost, tour.back(), j); });
        tour.push_back(next);
        std::erase(left, next);
    }
    return tour;
}

// --- Ants --------------------------------------------------------------------------------

using Weights = std::vector<std::vector<double>>;

class Colony {
public:
    Colony(Prices cost, const AntOptions& options)
        : cost_(cost), options_(options), rng_(Rng::seeded(options.seed)),
          trail_(cost.size(), std::vector<double>(cost.size(), 1.0)) {}

    [[nodiscard]] auto run() -> Result<TourEstimate> {
        Order best = nearest_from(cost_, 0);
        std::int64_t best_cost = total(cost_, best);
        return nearness().and_then([&](const Weights& near) -> Result<TourEstimate> {
            return try_for_each(std::views::iota(std::uint64_t{0}, std::max<std::uint64_t>(0, options_.rounds)), [&](std::uint64_t round) -> Result<void> {
                return attraction(near).transform([&](const auto& weights) {
                    Order winner = walk(weights);
                    for (std::size_t ant = 1; ant < options_.ants; ++ant) {
                        if (Order other = walk(weights); total(cost_, other) < total(cost_, winner)) {
                            winner = std::move(other);
                        }
                    }
                    if (const std::int64_t c = total(cost_, winner); c < best_cost) {
                        best_cost = c;
                        best = winner;
                    }
                    mark(round % 2 == 0 ? winner : best);
                });
            }).and_then([&]() -> Result<TourEstimate> { return TourEstimate{.tour = best, .cost = best_cost, .local_optimum = false}; });
        });
    }

private:
    // (1 + cost above the cheapest)^(-nearness_power)
    [[nodiscard]] auto nearness() const -> Result<Weights> {
        std::int64_t least = std::numeric_limits<std::int64_t>::max();
        for (std::size_t i = 0; i < cost_.size(); ++i) {
            for (std::size_t j = 0; j < cost_.size(); ++j) {
                least = i == j ? least : std::min(least, cost_[i][j]);
            }
        }
        return table([&](std::size_t i, std::size_t j) {
            return portable_pow(1.0 + static_cast<double>(cost_[i][j] - least), -options_.nearness_power);
        });
    }
    [[nodiscard]] auto attraction(const Weights& near) const -> Result<Weights> {
        return table([&](std::size_t i, std::size_t j) {
            return portable_pow(trail_[i][j], options_.trail_power).transform([&](double t) {
                return std::max(t * near[i][j], 1e-300);  // never quite impossible
            });
        });
    }
    template <class Entry>
    [[nodiscard]] auto table(Entry entry) const -> Result<Weights> {
        Weights out(cost_.size(), std::vector<double>(cost_.size(), 0.0));
        return try_for_each(std::views::iota(0UZ, out.size()), [&](std::size_t i) -> Result<void> {
            return try_for_each(std::views::iota(0UZ, out.size()), [&](std::size_t j) -> Result<void> {
                return i != j ? entry(i, j).transform([&](double v) { out[i][j] = v; }) : Result<void>{};
            });
        }).and_then([&]() -> Result<Weights> { return std::move(out); });
    }

    [[nodiscard]] auto walk(const Weights& weights) -> Order {
        const std::size_t from = static_cast<std::size_t>(rng_.next_u64() % cost_.size());
        Order left(std::from_range, std::views::iota(std::size_t{0}, cost_.size()));
        std::erase(left, from);
        Order tour{from};
        while (!left.empty()) {
            const std::vector<double>& row = weights[tour.back()];
            double sum = 0.0;
            for (const std::size_t j : left) {
                sum += row[j];
            }
            double mark = rng_.next_unit() * sum;
            const auto chosen = std::ranges::find_if(left, [&](std::size_t j) {
                mark -= row[j];
                return mark < 0.0;
            });
            const std::size_t next = chosen == left.end() ? left.back() : *chosen;  // rounding
            tour.push_back(next);
            std::erase(left, next);
        }
        return tour;
    }

    // Trails fade towards a floor and grow towards 1 along the given tour.
    auto mark(const Order& tour) -> void {
        const double least = 0.5 / static_cast<double>(cost_.size());
        for (auto& row : trail_) {
            for (double& t : row) {
                t = std::max(t * (1.0 - options_.evaporation), least);
            }
        }
        const auto add = [&](std::size_t i, std::size_t j) {
            trail_[i][j] = std::min(trail_[i][j] + options_.evaporation, 1.0);
        };
        const auto edge = [&](std::size_t i, std::size_t j) {
            add(i, j);
            if (cost_[i][j] == cost_[j][i]) {  // as good in the other direction
                add(j, i);
            }
        };
        for (const auto [i, j] : tour | std::views::adjacent<2>) {
            edge(i, j);
        }
        edge(tour.back(), tour.front());
    }

    Prices cost_;
    const AntOptions& options_;
    Rng rng_;
    Weights trail_;
};

auto valid(const AntOptions& o) -> bool {
    return o.ants > 0 && std::isfinite(o.trail_power) && o.trail_power >= 0.0 &&
           std::isfinite(o.nearness_power) && o.nearness_power >= 0.0 && o.evaporation > 0.0 &&
           o.evaporation <= 1.0;
}

}  // namespace

auto nearest_neighbour(Prices cost, std::size_t from) -> Result<TourEstimate> {
    return check(cost).and_then([&]() -> Result<TourEstimate> {
        if (from >= cost.size()) {
            return std::unexpected(MathError::domain_error);
        }
        Order tour = nearest_from(cost, from);
        const std::int64_t c = total(cost, tour);
        return TourEstimate{.tour = std::move(tour), .cost = c, .local_optimum = false};
    });
}

auto two_opt(Prices cost, std::span<const std::size_t> start, std::uint64_t max_moves)
    -> Result<TourEstimate> {
    return check(cost, start).transform([&] {
        return improved(cost, start, max_moves,
                        [&](Order& tour) { return reverse_a_stretch(cost, tour); });
    });
}

auto or_opt(Prices cost, std::span<const std::size_t> start, std::uint64_t max_moves)
    -> Result<TourEstimate> {
    return check(cost, start).transform([&] {
        return improved(cost, start, max_moves, [&](Order& tour) { return move_a_stretch(cost, tour); });
    });
}

auto ant_colony_tour(Prices cost, const AntOptions& options) -> Result<TourEstimate> {
    return check(cost).and_then([&]() -> Result<TourEstimate> {
        return valid(options) ? Colony(cost, options).run() : std::unexpected(MathError::domain_error);
    });
}

}  // namespace nimblecas
