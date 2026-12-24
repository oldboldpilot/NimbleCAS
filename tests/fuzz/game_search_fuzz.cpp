// Fuzz tests for nimblecas.game_search (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The games are random layered graphs: a few positions in each layer, so that many lines meet
// again, with turns, outcomes, moves and estimates all drawn from a hash. The references are
// plain recursions over the layers written here, without any of the module's code.

import std;
import nimblecas.core;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.game_search;
import nimblecas.rng;

using namespace nimblecas;

namespace {

using Longs = std::vector<std::int64_t>;
using Counts = std::vector<std::uint64_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

// --- Random games ----------------------------------------------------------------

struct Shape {
    std::int64_t seed{};
    std::int64_t layers{};   // the last layer is always over
    std::int64_t range{};    // outcomes in [-range, range]; 0: the ends of int64 and 0
    bool with_chance{};

    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("Shape{{{}, {}, {}, {}}}", seed, layers, range, with_chance);
    }
};

auto shapes(std::int64_t max_layers, std::int64_t max_range, bool with_chance)
    -> fuzz::Domain<Shape> {
    return {.draw =
                [=](fuzz::Source& s) {
                    const auto draw = [&](std::int64_t lo, std::int64_t hi) {
                        return lo + static_cast<std::int64_t>(
                                        s.below(static_cast<std::uint64_t>(hi - lo + 1)));
                    };
                    Shape shape{.with_chance = with_chance};
                    shape.seed = draw(0, 1'000'000);
                    shape.layers = draw(0, max_layers);
                    shape.range = draw(max_range == 1 ? 1 : 0, max_range);
                    return shape;
                },
            .simpler =
                [](const Shape& s) {
                    std::vector<Shape> out;
                    if (s.layers > 0) {
                        out.push_back(s);
                        --out.back().layers;
                    }
                    return out;
                }};
}

// A position is {layer, place}; `what` separates the questions asked about it.
auto hash(const Shape& s, const GamePosition& p, std::uint64_t what) -> std::uint64_t {
    std::uint64_t h = splitmix64(static_cast<std::uint64_t>(s.seed) ^ (what << 32U));
    h = splitmix64(h ^ static_cast<std::uint64_t>(p.front()));
    return splitmix64(h ^ static_cast<std::uint64_t>(p.back()));
}
auto number(const Shape& s, std::uint64_t h) -> std::int64_t {
    if (s.range == 0) {
        constexpr std::array<std::int64_t, 5> kEnds{std::numeric_limits<std::int64_t>::min(),
                                                    std::numeric_limits<std::int64_t>::min() + 1, 0,
                                                    std::numeric_limits<std::int64_t>::max() - 1,
                                                    std::numeric_limits<std::int64_t>::max()};
        return kEnds.at(static_cast<std::size_t>(h % kEnds.size()));
    }
    return static_cast<std::int64_t>(h % static_cast<std::uint64_t>(2 * s.range + 1)) - s.range;
}
auto turn_at(const Shape& s, const GamePosition& p) -> PlayerTurn {
    const std::uint64_t h = hash(s, p, 1) % 6;
    return s.with_chance && h < 2 ? PlayerTurn::chance
                                  : (h % 2 == 0 ? PlayerTurn::maximizer : PlayerTurn::minimizer);
}
auto outcome_at(const Shape& s, const GamePosition& p) -> std::optional<std::int64_t> {
    return p.front() >= s.layers || hash(s, p, 2) % 8 == 0 ? std::optional{number(s, hash(s, p, 3))}
                                                           : std::nullopt;
}
auto move_count(const Shape& s, const GamePosition& p) -> std::int64_t {
    return 1 + static_cast<std::int64_t>(hash(s, p, 4) % 3);
}
auto next_of(const Shape& s, const GamePosition& p, GameMove m) -> GamePosition {
    return {p.front() + 1,
            static_cast<std::int64_t>(hash(s, p, 100 + static_cast<std::uint64_t>(m)) % 5)};
}
auto estimate_at(const Shape& s, const GamePosition& p) -> std::int64_t {
    return number(s, hash(s, p, 5));
}
auto weight_at(const Shape& s, const GamePosition& p, GameMove m) -> std::int64_t {
    // Never all zero: the first outcome counts.
    return static_cast<std::int64_t>(hash(s, p, 200 + static_cast<std::uint64_t>(m)) % 4) +
           (m == 0 ? 1 : 0);
}

auto rules(const Shape& s) -> GameRules {
    return {.turn = [s](const GamePosition& p) { return turn_at(s, p); },
            .outcome = [s](const GamePosition& p) { return outcome_at(s, p); },
            .moves =
                [s](const GamePosition& p) {
                    return Longs(std::from_range, std::views::iota(std::int64_t{0}, move_count(s, p)));
                },
            .play = [s](const GamePosition& p, GameMove m) { return next_of(s, p, m); },
            .chances =
                [s](const GamePosition& p) {
                    std::vector<ChanceOutcome> out;
                    for (GameMove m = 0; m < move_count(s, p); ++m) {
                        out.push_back({m, weight_at(s, p, m)});
                    }
                    return out;
                }};
}

const GamePosition kStart{0, 0};

// Every other position at the limit is noisy.
auto is_noisy(const Shape& s, const GamePosition& p) -> bool { return hash(s, p, 6) % 2 == 0; }

auto options_for(const Shape& s, std::int64_t depth, std::int64_t noisy_depth)
    -> GameSearchOptions {
    return {.depth = static_cast<std::size_t>(depth),
            .estimate = [s](const GamePosition& p) { return estimate_at(s, p); },
            .rank = [s](const GamePosition& p,
                        GameMove m) { return static_cast<std::int64_t>(hash(s, p, 300 + static_cast<std::uint64_t>(m)) % 3); },
            .noisy = [s](const GamePosition& p) {
                return is_noisy(s, p) ? Longs(std::from_range, std::views::iota(std::int64_t{0}, move_count(s, p)))
                                      : Longs{};
            },
            .noisy_depth = static_cast<std::size_t>(noisy_depth)};
}

// The depth-limited value, by the definition.
auto reference(const Shape& s, const GamePosition& p, std::int64_t depth, std::int64_t noisy)
    -> std::int64_t {
    if (const auto outcome = outcome_at(s, p)) {
        return *outcome;
    }
    const bool stopped = depth == 0;
    if (stopped && (noisy == 0 || !is_noisy(s, p))) {
        return estimate_at(s, p);
    }
    Longs values;
    if (stopped) {
        values.push_back(estimate_at(s, p));
    }
    for (GameMove m = 0; m < move_count(s, p); ++m) {
        values.push_back(stopped ? reference(s, next_of(s, p, m), 0, noisy - 1)
                                 : reference(s, next_of(s, p, m), depth - 1, noisy));
    }
    return turn_at(s, p) == PlayerTurn::maximizer ? std::ranges::max(values)
                                                  : std::ranges::min(values);
}

// --- Laws ----------------------------------------------------------------------------

auto searches_agree(const Shape& s, std::int64_t depth, std::int64_t noisy) -> fuzz::Verdict {
    const GameRules game = rules(s);
    const auto options = options_for(s, depth, noisy);
    const std::int64_t expected = reference(s, kStart, depth, noisy);
    const auto full = minimax(game, kStart, options);
    const auto cut = alpha_beta(game, kStart, options);
    const auto scout = principal_variation_search(game, kStart, options);
    const auto deepening = iterative_deepening_search(game, kStart, options);
    if (!full || !cut || !scout || !deepening) {
        return "a search failed";
    }
    if (full->value != expected) {
        return "minimax differs from the definition";
    }
    if (cut->value != expected || scout->value != expected) {
        return std::format("alpha_beta {}, scout {}, minimax {}", cut->value, scout->value, expected);
    }
    // A proven value at a smaller depth is the value at every larger one.
    if (deepening->value != expected) {
        return std::format("deepening {}, minimax {}", deepening->value, expected);
    }
    const std::int64_t true_value = reference(s, kStart, s.layers, 0);
    for (const auto& result : {*full, *cut, *scout, *deepening}) {
        if (result.proven && result.value != true_value) {
            return "an estimate passed for a proof";
        }
    }
    if (depth >= s.layers && !(full->proven && cut->proven && scout->proven && deepening->proven)) {
        return "the end of the game was not recognized";
    }
    if (cut->nodes > full->nodes) {
        return "cutting visited more positions";
    }
    for (const auto& result : {*full, *cut, *scout}) {
        GamePosition p = kStart;
        for (const GameMove m : result.line) {
            if (outcome_at(s, p)) {
                return "the line goes on after the end";
            }
            p = next_of(s, p, m);
        }
        if (outcome_at(s, p).value_or(estimate_at(s, p)) != expected) {
            return "the line does not reach the value";
        }
    }
    if (!deepening->line.empty()) {
        const GamePosition p = next_of(s, kStart, deepening->line.front());
        const std::int64_t after = depth == 0 ? reference(s, p, 0, noisy - 1)
                                              : reference(s, p, depth - 1, noisy);
        if (after != expected) {
            return "deepening does not start with a best move";
        }
    }
    return fuzz::pass();
}

// With a small budget the deepest finished depth is reported, with its own value.
auto budget_is_honest(const Shape& s, std::int64_t budget) -> fuzz::Verdict {
    auto options = options_for(s, 8, 0);
    options.node_budget = static_cast<std::uint64_t>(budget);
    const auto r = iterative_deepening_search(rules(s), kStart, options);
    if (!r) {
        return holds(r == std::unexpected(MathError::not_converged) && budget == 0, "an unexpected error");
    }
    return holds(r->value == reference(s, kStart, static_cast<std::int64_t>(r->depth), 0),
                 "not the value at the reported depth");
}

auto proofs(const Shape& s, std::int64_t threshold) -> fuzz::Verdict {
    const std::int64_t value = reference(s, kStart, s.layers, 0);
    const auto r = proof_number_search(rules(s), kStart, threshold);
    if (!r || !r->reached) {
        return "no answer";
    }
    if (*r->reached != (value >= threshold)) {
        return "proof numbers disagree with minimax";
    }
    if (r->move) {
        const std::int64_t after = reference(s, next_of(s, kStart, *r->move), s.layers, 0);
        return holds((after >= threshold) == *r->reached, "the move gives the result away");
    }
    const bool mover_has_it =
        !outcome_at(s, kStart) && (turn_at(s, kStart) == PlayerTurn::maximizer) == *r->reached;
    return holds(!mover_has_it, "a move is missing");
}

auto expected_reference(const Shape& s, const GamePosition& p) -> BigRational {
    if (const auto outcome = outcome_at(s, p)) {
        return BigRational::from_int(*outcome);
    }
    std::vector<BigRational> values;
    BigRational sum = BigRational::from_int(0);
    std::int64_t weights = 0;
    for (GameMove m = 0; m < move_count(s, p); ++m) {
        values.push_back(expected_reference(s, next_of(s, p, m)));
        sum = sum.add(values.back().multiply(BigRational::from_int(weight_at(s, p, m))));
        weights += weight_at(s, p, m);
    }
    switch (turn_at(s, p)) {
        case PlayerTurn::maximizer: return *std::ranges::max_element(values);
        case PlayerTurn::minimizer: return *std::ranges::min_element(values);
        case PlayerTurn::chance: break;
    }
    return sum.divide(BigRational::from_int(weights)).value_or(BigRational::from_int(-987654321));
}

auto expectations(const Shape& s) -> fuzz::Verdict {
    const auto r = expectiminimax(rules(s), kStart, {.depth = 8});
    if (!r || !r->proven || !(r->value == expected_reference(s, kStart))) {
        return "not the expected value";
    }
    return holds(!r->move || expected_reference(s, next_of(s, kStart, *r->move)) == r->value,
                 "not a best move");
}

auto tree_options(const Shape& s, std::int64_t style) -> TreeSearchOptions {
    TreeSearchOptions options{.playouts = 300, .low = -s.range, .high = s.range};
    options.seed = static_cast<std::uint64_t>(s.seed);
    if (style % 2 == 1) {
        options.rave = 50.0;
    }
    if (style / 2 % 2 == 1) {
        options.widening = ProgressiveWidening{.factor = 1.0, .exponent = 0.4};
    }
    if (style / 4 % 2 == 1) {
        options.node_budget = 10;
    }
    return options;
}

auto tree_statistics(const Shape& s, std::int64_t style) -> fuzz::Verdict {
    const auto options = tree_options(s, style);
    const auto r = monte_carlo_tree_search(rules(s), kStart, options);
    if (outcome_at(s, kStart) || turn_at(s, kStart) == PlayerTurn::chance) {
        return holds(!r && r == std::unexpected(MathError::domain_error), "nothing to choose");
    }
    if (!r) {
        return "failed";
    }
    std::uint64_t visits = 0;
    std::uint64_t most = 0;
    for (const MoveStatistics& m : r->moves) {
        visits += m.visits;
        most = std::max(most, m.visits);
        if (m.value < static_cast<double>(-s.range) - 1e-9 ||
            m.value > static_cast<double>(s.range) + 1e-9) {
            return "a mean outside the outcomes";
        }
    }
    if (visits != options.playouts || r->playouts != options.playouts) {
        return "playouts were lost";
    }
    if (r->nodes > options.node_budget) {
        return "more nodes than allowed";
    }
    return holds(std::ranges::any_of(r->moves, [&](const MoveStatistics& m) {
                     return m.move == r->move && m.visits == most;
                 }),
                 "not the most visited move");
}

// On shallow trees, many playouts find a move as good as the best, and its value.
auto tree_converges(const Shape& s, std::int64_t style) -> fuzz::Verdict {
    if (outcome_at(s, kStart)) {
        return fuzz::skip();
    }
    auto options = tree_options(s, style % 2);
    options.playouts = 6000;
    const auto r = monte_carlo_tree_search(rules(s), kStart, options);
    const std::int64_t best = reference(s, kStart, s.layers, 0);
    if (!r || reference(s, next_of(s, kStart, r->move), s.layers, 0) != best) {
        return "not a best move";
    }
    const auto chosen = std::ranges::find(r->moves, r->move, &MoveStatistics::move);
    return holds(std::abs(chosen->value - static_cast<double>(best)) < 0.25, "a poor value");
}

auto arm_chances(std::int64_t arms) -> BanditArm {
    return [arms](std::size_t arm, Rng& rng) {
        return rng.next_unit() < 0.1 + 0.8 * static_cast<double>(arm) / static_cast<double>(arms) ? 1.0
                                                                                                  : 0.0;
    };
}
auto run_policy(std::int64_t policy, std::int64_t arms, std::int64_t rounds, std::int64_t seed)
    -> Result<BanditRun> {
    const auto n = static_cast<std::size_t>(arms);
    const auto t = static_cast<std::size_t>(rounds);
    const auto s = static_cast<std::uint64_t>(seed);
    switch (policy) {
        case 0: return epsilon_greedy(arm_chances(arms), n, t, 0.1, s);
        case 1: return ucb1(arm_chances(arms), n, t, 0.7, s);
        default: return thompson_sampling(arm_chances(arms), n, t, s);
    }
}
auto bandit_books(std::int64_t policy, std::int64_t arms, std::int64_t rounds, std::int64_t seed)
    -> fuzz::Verdict {
    const auto run = run_policy(policy, arms, rounds, seed);
    if (!run) {
        return "failed";
    }
    std::vector<std::uint64_t> pulls(static_cast<std::size_t>(arms), 0);
    for (const std::size_t arm : run->choices) {
        ++pulls.at(arm);
    }
    double total = 0.0;
    for (std::size_t i = 0; i < pulls.size(); ++i) {
        if (pulls[i] != run->arms[i].pulls) {
            return "the pulls are not the choices";
        }
        total += run->arms[i].mean * static_cast<double>(pulls[i]);
    }
    return holds(run->choices.size() == static_cast<std::size_t>(rounds) &&
                     std::abs(total - run->total) < 1e-6,
                 "the means do not add up to the total");
}
auto bandit_learns(std::int64_t policy, std::int64_t arms, std::int64_t seed) -> fuzz::Verdict {
    const auto run = run_policy(policy, arms, 3000, seed);
    return holds(run && std::ranges::max_element(run->arms, {}, &ArmStatistics::pulls) ==
                            std::prev(run->arms.end()),
                 "the best arm was not preferred");
}

// Subtraction game: take one of the amounts, where legal.
auto subtraction(const Longs& amounts) -> ImpartialMoves {
    return [amounts](const GamePosition& heaps) {
        std::vector<GamePosition> out;
        for (std::size_t i = 0; i < heaps.size(); ++i) {
            for (const std::int64_t a : amounts) {
                if (a <= heaps[i]) {
                    out.push_back(heaps);
                    out.back()[i] -= a;
                }
            }
        }
        return out;
    };
}
auto sum_of_games(const Longs& amounts, const Longs& heaps) -> fuzz::Verdict {
    const auto together = grundy_value(subtraction(amounts), heaps);
    Counts apart;
    for (const std::int64_t h : heaps) {
        const auto grundy_value_result = grundy_value(subtraction(amounts), {h});
        if (!grundy_value_result) { return "grundy_value gives an error"; }
        apart.push_back(*grundy_value_result);
    }
    return holds(together == nim_sum(apart), "not the nim sum of the parts");
}
auto wins(const ImpartialMoves& moves, const GamePosition& p) -> bool {
    return std::ranges::any_of(moves(p), [&](const GamePosition& q) { return !wins(moves, q); });
}
auto grundy_decides(const Longs& amounts, std::int64_t heap) -> fuzz::Verdict {
    const auto moves = subtraction(amounts);
    return grundy_value(moves, {heap}).transform([&](const auto& value) -> fuzz::Verdict { return holds((value != 0) == wins(moves, {heap}),
                 "the winner is wrong"); }).value_or(fuzz::Verdict{"grundy_value gives an error"});
}
auto nim_play(const Counts& heaps) -> fuzz::Verdict {
    const auto move = nim_winning_move(heaps);
    if (!move) {
        return holds(nim_sum(heaps) == 0, "a winning move exists");
    }
    Counts after = heaps;
    if (move->remaining >= after.at(move->heap)) {
        return "not a move";
    }
    after[move->heap] = move->remaining;
    return holds(nim_sum(after) == 0, "not a winning move");
}
auto excludant(const Counts& values) -> fuzz::Verdict {
    const std::uint64_t m = minimal_excludant(values);
    if (std::ranges::contains(values, m)) {
        return "present";
    }
    for (std::uint64_t v = 0; v < m; ++v) {
        if (!std::ranges::contains(values, v)) {
            return "not the least";
        }
    }
    return fuzz::pass();
}
auto octal_by_play(const Longs& digits, std::int64_t heap) -> fuzz::Verdict {
    const ImpartialMoves moves = [&](const GamePosition& heaps) {
        std::vector<GamePosition> out;
        for (std::size_t i = 0; i < heaps.size(); ++i) {
            for (std::int64_t k = 1; k <= std::min<std::int64_t>(heaps[i], std::ssize(digits)); ++k) {
                const std::int64_t d = digits.at(static_cast<std::size_t>(k - 1));
                const std::int64_t left = heaps[i] - k;
                GamePosition rest = heaps;
                rest.erase(std::next(rest.begin(), static_cast<std::ptrdiff_t>(i)));
                if ((d % 2 == 1 && left == 0)) {
                    out.push_back(rest);
                }
                for (std::int64_t a = 0; a < left; ++a) {
                    if (d / (a == 0 ? 2 : 4) % 2 == 1) {
                        GamePosition parts = rest;
                        if (a > 0) {
                            parts.push_back(a);
                        }
                        parts.push_back(left - a);
                        std::ranges::sort(parts);
                        out.push_back(parts);
                    }
                }
            }
        }
        return out;
    };
    std::vector<std::uint8_t> code;
    for (const std::int64_t d : digits) {
        code.push_back(static_cast<std::uint8_t>(d));
    }
    const auto values = octal_grundy_values(code, static_cast<std::size_t>(heap) + 1);
    const auto played = grundy_value(moves, heap == 0 ? GamePosition{} : GamePosition{heap});
    return holds(values && played && values->back() == *played, "the table and play disagree");
}

struct Chain {
    BigMatrix transition;
    std::vector<BigRational> reward;
    BigRational discount;
};
auto chain_of(const Longs& weights, const Longs& rewards, std::int64_t tenths) -> Chain {
    const std::size_t n = rewards.size();
    std::vector<std::vector<BigRational>> rows;
    auto w = weights.begin();
    for (std::size_t i = 0; i < n; ++i) {
        Longs row(w, std::next(w, static_cast<std::ptrdiff_t>(n)));
        std::advance(w, static_cast<std::ptrdiff_t>(n));
        ++row[i];  // so that the row is not zero
        const std::int64_t sum = std::ranges::fold_left(row, std::int64_t{0}, std::plus{});
        rows.emplace_back();
        for (const std::int64_t v : row) {
            rows.back().push_back(
                BigRational::from_int(v).divide(BigRational::from_int(sum)).value_or(BigRational::from_int(-987654321)));
        }
    }
    std::vector<BigRational> reward;
    for (const std::int64_t r : rewards) {
        reward.push_back(BigRational::from_int(r));
    }
    return {n == 0 ? BigMatrix::zero(0, 0) : BigMatrix::from_rows(std::move(rows)).value_or(BigMatrix{}),
            std::move(reward),
            BigRational::from_int(tenths).divide(BigRational::from_int(10)).value_or(BigRational::from_int(-987654321))};
}
// The definition: the best ratio over every set of states in which play goes on, by iteration.
auto gittins_by_sets(const Longs& weights, const Longs& rewards, std::int64_t tenths)
    -> fuzz::Verdict {
    const Chain c = chain_of(weights, rewards, tenths);
    const auto index = gittins_indices(c.transition, c.reward, c.discount);
    if (!index) {
        return "failed";
    }
    const std::size_t n = rewards.size();
    const double discount = static_cast<double>(tenths) / 10.0;
    std::vector<std::vector<double>> step(n, std::vector<double>(n));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            step[i][j] = discount * c.transition.at(i, j).to_double();
        }
    }
    std::vector<double> best(n, -1e300);
    for (std::uint32_t set = 0; set < (1U << n); ++set) {
        std::vector<double> gain(n, 0.0);
        std::vector<double> time(n, 0.0);
        for (int sweep = 0; sweep < 250; ++sweep) {
            std::vector<double> g(n);
            std::vector<double> s(n, 1.0);
            for (std::size_t i = 0; i < n; ++i) {
                g[i] = static_cast<double>(rewards[i]);
                for (std::size_t j = 0; j < n; ++j) {
                    if (((set >> j) & 1U) != 0) {
                        g[i] += step[i][j] * gain[j];
                        s[i] += step[i][j] * time[j];
                    }
                }
            }
            gain = g;
            time = s;
        }
        for (std::size_t i = 0; i < n; ++i) {
            best[i] = std::max(best[i], gain[i] / time[i]);
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (std::abs(index->at(i).to_double() - best[i]) > 1e-7) {
            return std::format("state {}: {} but {}", i, index->at(i).to_double(), best[i]);
        }
    }
    return fuzz::pass();
}

auto fuzzed_index(const Longs& w, const Longs& r, std::int64_t tenths)
    -> Result<std::vector<BigRational>> {
    const Chain c = chain_of(w, r, tenths);
    return gittins_indices(c.transition, c.reward, c.discount);
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::vectors_of;
    const auto seeds = integers(0, 1'000'000);
    const auto games = shapes(6, 3, false);
    const auto any_game = shapes(6, 2, true);
    const auto counts = fuzz::mapped(
        vectors_of(integers(0, 12), 0, 8),
        [](const Longs& v) { return Counts(v.begin(), v.end()); });
    const auto huge_counts = fuzz::Arbitrary<Counts>::make();
    const auto amounts = vectors_of(integers(1, 5), 0, 3);
    const auto depths = integers(0, 7);
    const auto search = [](auto method) {
        return [method](const Shape& s, std::int64_t depth, std::int64_t budget) {
            auto options = options_for(s, depth, 1);
            options.node_budget = static_cast<std::uint64_t>(budget);
            return method(rules(s), kStart, options);
        };
    };
    return fuzz::Suite("game_search_fuzz", 400)
        .function("minimax", search([](auto&&... a) { return minimax(a...); }), any_game, depths,
                  integers(0, 300))
        .function("alpha_beta", search([](auto&&... a) { return alpha_beta(a...); }), any_game,
                  depths, integers(0, 300))
        .function("principal_variation_search",
                  search([](auto&&... a) { return principal_variation_search(a...); }), any_game,
                  depths, integers(0, 300))
        .function("iterative_deepening_search",
                  search([](auto&&... a) { return iterative_deepening_search(a...); }), any_game,
                  depths, integers(0, 300))
        .function("proof_number_search",
                  [](const Shape& s, std::int64_t threshold, std::int64_t budget) {
                      return proof_number_search(rules(s), kStart, threshold,
                                                 static_cast<std::uint64_t>(budget));
                  },
                  any_game, integers(-3, 3), integers(0, 300))
        .function("expectiminimax", search([](auto&&... a) { return expectiminimax(a...); }),
                  any_game, depths, integers(0, 300))
        .function("monte_carlo_tree_search",
                  [](const Shape& s, std::int64_t style) {
                      return monte_carlo_tree_search(rules(s), kStart, tree_options(s, style));
                  },
                  any_game, integers(0, 7))
        .function("epsilon_greedy",
                  [](std::int64_t arms, std::int64_t rounds, double epsilon) {
                      return epsilon_greedy(arm_chances(arms), static_cast<std::size_t>(arms),
                                            static_cast<std::size_t>(rounds), epsilon, 1);
                  },
                  integers(0, 5), integers(0, 60), fuzz::mixed(fuzz::reals(0, 1), fuzz::any_real(), 0.3))
        .function("ucb1",
                  [](std::int64_t arms, std::int64_t rounds, double c) {
                      return ucb1(arm_chances(arms), static_cast<std::size_t>(arms),
                                  static_cast<std::size_t>(rounds), c, 1);
                  },
                  integers(0, 5), integers(0, 60), fuzz::any_real())
        .function("thompson_sampling",
                  [](std::int64_t arms, std::int64_t rounds) {
                      return thompson_sampling(arm_chances(arms), static_cast<std::size_t>(arms),
                                               static_cast<std::size_t>(rounds), 1);
                  },
                  integers(0, 5), integers(0, 60))
        .function("gittins_indices", fuzzed_index, vectors_of(integers(0, 5), 16, 16),
                  vectors_of(integers(-5, 5), 0, 4), integers(-1, 11))
        .function("minimal_excludant", [](const Counts& v) { return minimal_excludant(v); }, huge_counts)
        .function("nim_sum", [](const Counts& v) { return nim_sum(v); }, huge_counts)
        .function("grundy_value",
                  [](const Longs& amount, const Longs& heaps, std::int64_t budget) {
                      return grundy_value(subtraction(amount), heaps,
                                          static_cast<std::size_t>(budget));
                  },
                  amounts, vectors_of(integers(0, 9), 0, 3), integers(0, 200))
        .function("nim_winning_move", [](const Counts& v) { return nim_winning_move(v); }, huge_counts)
        .function("octal_grundy_values",
                  [](const std::vector<std::uint8_t>& code, std::int64_t count) {
                      return octal_grundy_values(code, static_cast<std::size_t>(count));
                  },
                  fuzz::mapped(vectors_of(integers(0, 8), 0, 4),
                               [](const Longs& v) { return std::vector<std::uint8_t>(v.begin(), v.end()); }),
                  integers(0, 40))
        .law("searches_agree", searches_agree, games, depths, integers(0, 3))
        .law("budget_is_honest", budget_is_honest, games, integers(0, 400))
        .law("proofs", proofs, games, integers(-3, 3))
        .law("expectations", expectations, any_game)
        .law("tree_statistics", tree_statistics, shapes(6, 1, true), integers(0, 7))
        .law("tree_converges", tree_converges, shapes(3, 1, false), integers(0, 1))
        .law("bandit_books", bandit_books, integers(0, 2), integers(1, 6), integers(0, 200), seeds)
        .law("bandit_learns", bandit_learns, integers(0, 2), integers(2, 3), seeds)
        .law("sum_of_games", sum_of_games, amounts, vectors_of(integers(0, 9), 0, 3))
        .law("grundy_decides", grundy_decides, amounts, integers(0, 12))
        .law("nim_play", nim_play, counts)
        .law("nim_play_huge", nim_play, huge_counts)
        .law("excludant", excludant, counts)
        .law("octal_by_play", octal_by_play, vectors_of(integers(0, 7), 0, 4), integers(0, 12))
        .law("gittins_by_sets", gittins_by_sets, vectors_of(integers(0, 5), 16, 16),
             vectors_of(integers(-5, 5), 1, 4), integers(0, 9))
        .run();
}
