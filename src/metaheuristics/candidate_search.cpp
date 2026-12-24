// NimbleCAS metaheuristics on states made of integers.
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

constexpr double kForbidden = std::numeric_limits<double>::infinity();

struct Scored {
    CandidateState state;
    double cost{kForbidden};
};

// Counts evaluations and turns a cost that is no number into an error.
class Scorer {
public:
    explicit Scorer(const CandidateCost& cost) : cost_(cost) {}

    [[nodiscard]] auto score(CandidateState state) -> Result<Scored> {
        ++evaluations_;
        const double cost = cost_(state);
        if (std::isnan(cost) || cost == -kForbidden) {
            return std::unexpected(MathError::domain_error);
        }
        return Scored{.state = std::move(state), .cost = cost};
    }
    // A point to begin with has to be allowed.
    [[nodiscard]] auto allowed(CandidateState state) -> Result<Scored> {
        return score(std::move(state)).and_then([](Scored s) -> Result<Scored> {
            return s.cost == kForbidden ? std::unexpected(MathError::domain_error)
                                        : Result<Scored>{std::move(s)};
        });
    }
    [[nodiscard]] auto result(Scored s) const -> CandidateResult {
        return {.state = std::move(s.state), .cost = s.cost, .evaluations = evaluations_};
    }

private:
    const CandidateCost& cost_;
    std::uint64_t evaluations_{};
};

auto descend(Scorer& scorer, const CandidateNeighbours& neighbours, Scored at, std::uint64_t max_steps)
    -> Result<Scored> {
    return try_find_first(std::views::iota(std::uint64_t{0}, std::max<std::uint64_t>(0, max_steps)), [&](std::uint64_t step) -> Result<std::optional<bool>> {
        std::optional<Scored> best;
        return try_for_each(neighbours(at.state), [&](CandidateState& next) -> Result<void> {
            return scorer.score(std::move(next)).transform([&](Scored s) {
                if (s.cost < (best ? best->cost : at.cost)) {
                    best = std::move(s);
                }
            });
        }).and_then([&]() -> Result<std::optional<bool>> {
            if (!best) {
                return true;
            }
            at = *std::move(best);
            return {};
        });
    }).and_then([&](const auto&) -> Result<Scored> { return at; });
}

constexpr std::uint64_t kDescent = 10'000;  // steps of one descent inside a larger search

auto pick(Rng& rng, std::size_t count) -> std::size_t {
    return static_cast<std::size_t>(rng.next_u64() % count);
}

auto is_probability(double p) -> bool { return p >= 0.0 && p <= 1.0; }

auto valid(const GeneticOptions& o) -> bool {
    return o.elite < o.population && o.tournament > 0 && is_probability(o.crossover_rate) &&
           is_probability(o.mutation_rate);
}

}  // namespace

auto simulated_annealing(const CandidateCost& cost, const CandidateMove& neighbour,
                         const CandidateState& start, const AnnealingOptions& options)
    -> Result<CandidateResult> {
    if (!cost || !neighbour || !(options.cold > 0.0 && options.cold <= options.hot) ||
        !std::isfinite(options.hot)) {
        return std::unexpected(MathError::domain_error);
    }
    Rng rng = Rng::seeded(options.seed);
    Scorer scorer(cost);
    const double steps = static_cast<double>(std::max<std::uint64_t>(options.steps, 2) - 1);
    return portable_log(options.hot).and_then([&](double log_hot) {
        return portable_log(options.cold).and_then([&](double log_cold) {
            return scorer.allowed(start).and_then([&](Scored at) -> Result<CandidateResult> {
                Scored best = at;
                return try_for_each(std::views::iota(std::uint64_t{0}, std::max<std::uint64_t>(0, options.steps)), [&](std::uint64_t i) -> Result<void> {
                    const double log_t = log_hot + (log_cold - log_hot) * (static_cast<double>(i) / steps);
                    return portable_exp(log_t)
                            .and_then([&](double t) {
                                return scorer.score(neighbour(at.state, rng)).and_then([&](Scored next) {
                                    // -infinity for a forbidden point; the bound keeps exp in range.
                                    const double drop = std::max((at.cost - next.cost) / t, -1000.0);
                                    return portable_exp(std::min(drop, 0.0)).transform([&](double p) {
                                        const bool take = next.cost < kForbidden && rng.next_unit() < p;
                                        return std::pair{take, std::move(next)};
                                    });
                                });
                            })
                            .transform([&](std::pair<bool, Scored> next) {
                                if (next.first) {
                                    at = std::move(next.second);
                                    if (at.cost < best.cost) {
                                        best = at;
                                    }
                                }
                            });
                }).and_then([&]() -> Result<CandidateResult> { return scorer.result(std::move(best)); });
            });
        });
    });
}

auto local_descent(const CandidateCost& cost, const CandidateNeighbours& neighbours,
                   const CandidateState& start, std::uint64_t max_steps) -> Result<CandidateResult> {
    if (!cost || !neighbours) {
        return std::unexpected(MathError::domain_error);
    }
    Scorer scorer(cost);
    return scorer.allowed(start)
        .and_then([&](Scored s) { return descend(scorer, neighbours, std::move(s), max_steps); })
        .transform([&](Scored s) { return scorer.result(std::move(s)); });
}

auto iterated_local_search(const CandidateCost& cost, const CandidateNeighbours& neighbours,
                           const CandidateMove& disturb, const CandidateState& start,
                           std::uint64_t rounds, std::uint64_t seed) -> Result<CandidateResult> {
    const std::array<CandidateMove, 1> shakes{disturb};
    return variable_neighbourhood_search(cost, shakes, neighbours, start, rounds, seed);
}

auto variable_neighbourhood_search(const CandidateCost& cost, std::span<const CandidateMove> shakes,
                                   const CandidateNeighbours& neighbours,
                                   const CandidateState& start, std::uint64_t rounds,
                                   std::uint64_t seed) -> Result<CandidateResult> {
    if (!cost || !neighbours || shakes.empty() ||
        !std::ranges::all_of(shakes, [](const CandidateMove& m) { return static_cast<bool>(m); })) {
        return std::unexpected(MathError::domain_error);
    }
    Rng rng = Rng::seeded(seed);
    Scorer scorer(cost);
    return scorer.allowed(start)
        .and_then([&](Scored s) { return descend(scorer, neighbours, std::move(s), kDescent); })
        .and_then([&](Scored best) -> Result<CandidateResult> {
            std::size_t k = 0;
            return try_for_each(std::views::iota(std::uint64_t{0}, std::max<std::uint64_t>(0, rounds)), [&](std::uint64_t round) -> Result<void> {
                return scorer.score(shakes[k](best.state, rng))
                        .and_then([&](Scored s) {
                            return descend(scorer, neighbours, std::move(s), kDescent);
                        })
                        .transform([&](Scored s) {
                            const bool better = s.cost < best.cost;
                            k = better ? 0 : (k + 1) % shakes.size();
                            if (better) {
                                best = std::move(s);
                            }
                        });
            }).and_then([&]() -> Result<CandidateResult> { return scorer.result(std::move(best)); });
        });
}

auto grasp(const CandidateCost& cost, const std::function<CandidateState(Rng&)>& construct,
           const CandidateNeighbours& neighbours, std::uint64_t rounds, std::uint64_t seed)
    -> Result<CandidateResult> {
    if (!cost || !construct || !neighbours || rounds == 0) {
        return std::unexpected(MathError::domain_error);
    }
    const Rng root = Rng::seeded(seed);
    Scorer scorer(cost);
    std::optional<Scored> best;
    return try_for_each(std::views::iota(std::uint64_t{0}, std::max<std::uint64_t>(0, rounds)), [&](std::uint64_t round) -> Result<void> {
        Rng rng = root.split(round);
        return scorer.allowed(construct(rng))
                .and_then([&](Scored s) { return descend(scorer, neighbours, std::move(s), kDescent); })
                .transform([&](Scored s) {
                    if (!best || s.cost < best->cost) {
                        best = std::move(s);
                    }
                });
    }).and_then([&]() -> Result<CandidateResult> {
        return scorer.result(*std::move(best));  // there was at least one round
    });
}

auto genetic_algorithm(
    const CandidateCost& cost,
    const CandidateCrossover& crossover, const CandidateMove& mutate, const CandidateState& start, const GeneticOptions& options)
    -> Result<CandidateResult> {
    if (!cost || !crossover || !mutate || !valid(options)) {
        return std::unexpected(MathError::domain_error);
    }
    Rng rng = Rng::seeded(options.seed);
    Scorer scorer(cost);
    std::vector<Scored> members;
    const auto join = [&](Result<Scored> s) {
        return std::move(s).transform([&](Scored m) { members.push_back(std::move(m)); });
    };
    auto status = join(scorer.allowed(start));
    while (status && members.size() < options.population) {
        status = join(scorer.score(mutate(start, rng)));
    }
    // The best of all is kept apart, since without an elite a generation can lose it.
    const auto best_of = [](const std::vector<Scored>& of) {
        return *std::ranges::min_element(of, {}, &Scored::cost);
    };
    if (!status) {
        return std::unexpected(status.error());
    }
    Scored best = best_of(members);
    return try_for_each(std::views::iota(std::uint64_t{0}, std::max<std::uint64_t>(0, options.generations)), [&](std::uint64_t g) -> Result<void> {
        const auto parent = [&](std::span<const Scored> pool) {
            std::size_t chosen = pick(rng, pool.size());
            for (std::size_t i = 1; i < options.tournament; ++i) {
                const std::size_t other = pick(rng, pool.size());
                chosen = pool[other].cost < pool[chosen].cost ? other : chosen;
            }
            return chosen;
        };
        std::vector<Scored> pool = std::exchange(members, {});
        std::ranges::stable_sort(pool, {}, &Scored::cost);
        std::ranges::copy(pool | std::views::take(options.elite), std::back_inserter(members));
        while (status && members.size() < options.population) {
            const std::size_t a = parent(pool);
            const std::size_t b = parent(pool);
            status = join((rng.next_unit() < options.crossover_rate
                               ? crossover(pool[a].state, pool[b].state, rng)
                               : Result<CandidateState>{pool[a].state})
                              .and_then([&](const CandidateState& child) {
                                  return scorer.score(rng.next_unit() < options.mutation_rate
                                                   ? mutate(child, rng)
                                                   : child);
                              }));
        }
        return status.transform([&] {
            if (Scored now = best_of(members); now.cost < best.cost) {
                best = std::move(now);
            }
        });
    }).and_then([&]() -> Result<CandidateResult> { return scorer.result(std::move(best)); });
}

auto uniform_crossover(const CandidateState& a, const CandidateState& b, Rng& rng)
    -> Result<CandidateState> {
    if (a.size() != b.size()) {
        return std::unexpected(MathError::domain_error);
    }
    CandidateState child = a;
    for (std::size_t i = 0; i < b.size(); ++i) {
        if (rng.next_u64() % 2 == 1) {
            child[i] = b[i];
        }
    }
    return child;
}

auto order_crossover(const CandidateState& a, const CandidateState& b, Rng& rng)
    -> Result<CandidateState> {
    CandidateState in_a = a;
    CandidateState in_b = b;
    std::ranges::sort(in_a);
    std::ranges::sort(in_b);
    if (in_a != in_b || std::ranges::adjacent_find(in_a) != in_a.end()) {
        return std::unexpected(MathError::domain_error);
    }
    if (a.empty()) {
        return a;
    }
    const std::size_t p = pick(rng, a.size());
    const std::size_t q = pick(rng, a.size());
    const auto stretch = std::span{a}.subspan(std::min(p, q), std::max(p, q) - std::min(p, q) + 1);
    const std::set<std::int64_t> taken(stretch.begin(), stretch.end());
    CandidateState child(b.size());
    std::ranges::copy(stretch, std::next(child.begin(), static_cast<std::ptrdiff_t>(std::min(p, q))));
    std::vector<std::int64_t> rest;
    std::ranges::copy_if(b, std::back_inserter(rest),
                         [&](std::int64_t v) { return !taken.contains(v); });
    const auto [_, middle] = std::ranges::copy(rest | std::views::take(std::min(p, q)), child.begin());
    std::ranges::copy(rest | std::views::drop(std::min(p, q)),
                      std::next(middle, std::ssize(stretch)));
    return child;
}

}  // namespace nimblecas
