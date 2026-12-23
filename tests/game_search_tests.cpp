// Known answers for nimblecas.game_search. Sources: the tic-tac-toe tree has 549946 positions
// (Knuth and Moore, An analysis of alpha-beta pruning, and folklore); connect-four on 4 x 4 is a
// draw (J. Tromp's table of small boards); OEIS A002186 (Kayles) and A002187 (Dawson's Kayles);
// the Grundy table of Wythoff's game in Winning Ways; the optimal rolling of one, two or three
// dice, 7/2, 17/4 and 14/3 (a textbook stopping problem); and hand derivations.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.game_search;
import nimblecas.rng;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Moves = std::vector<GameMove>;
using Values = std::vector<std::uint64_t>;

template <class T>
auto refused(const Result<T>& r, MathError error) -> bool {
    return !r && r.error() == error;
}

// k in a row on a board; with gravity a move names a column. 1 is the maximizer.
auto row_game(std::int64_t width, std::int64_t height, std::int64_t need, bool gravity)
    -> GameRules {
    const auto at = [=](const GamePosition& p, std::int64_t x, std::int64_t y) -> std::int64_t {
        return x < 0 || x >= width || y < 0 || y >= height
                   ? 0
                   : p.at(static_cast<std::size_t>(y * width + x));
    };
    const auto stones = [](const GamePosition& p) {
        return std::ranges::count_if(p, [](std::int64_t c) { return c != 0; });
    };
    return {.turn =
                [=](const GamePosition& p) {
                    return stones(p) % 2 == 0 ? PlayerTurn::maximizer : PlayerTurn::minimizer;
                },
            .outcome = [=](const GamePosition& p) -> std::optional<std::int64_t> {
                constexpr std::array<std::pair<std::int64_t, std::int64_t>, 4> kDirections{
                    {{1, 0}, {0, 1}, {1, 1}, {1, -1}}};
                for (std::int64_t y = 0; y < height; ++y) {
                    for (std::int64_t x = 0; x < width; ++x) {
                        for (const auto& [dx, dy] : kDirections) {
                            const std::int64_t c = at(p, x, y);
                            std::int64_t k = 1;
                            while (c != 0 && k < need && at(p, x + k * dx, y + k * dy) == c) {
                                ++k;
                            }
                            if (c != 0 && k == need) {
                                return c;
                            }
                        }
                    }
                }
                return stones(p) == width * height ? std::optional<std::int64_t>{0} : std::nullopt;
            },
            .moves =
                [=](const GamePosition& p) {
                    Moves moves;
                    const std::int64_t cells = gravity ? width : width * height;
                    for (std::int64_t m = 0; m < cells; ++m) {
                        if (gravity ? at(p, m, height - 1) == 0 : at(p, m % width, m / width) == 0) {
                            moves.push_back(m);
                        }
                    }
                    return moves;
                },
            .play =
                [=](const GamePosition& p, GameMove m) {
                    std::int64_t cell = m;
                    while (gravity && p.at(static_cast<std::size_t>(cell)) != 0) {
                        cell += width;
                    }
                    GamePosition next = p;
                    next.at(static_cast<std::size_t>(cell)) = stones(p) % 2 == 0 ? 1 : -1;
                    return next;
                }};
}

auto tic_tac_toe(TestContext& t) -> void {
    const GameRules game = row_game(3, 3, 3, false);
    const GamePosition empty(9, 0);
    const auto full = minimax(game, empty).value();
    t.expect_eq(full.value, 0, "a draw");
    t.expect(full.proven, "proven");
    t.expect_eq(full.nodes, 549'946U, "every position of the tree");
    t.expect_eq(full.line.size(), 9U, "best play fills the board");
    const auto cut = alpha_beta(game, empty).value();
    const auto scout = principal_variation_search(game, empty).value();
    const auto deepening = iterative_deepening_search(game, empty).value();
    t.expect(cut.value == 0 && scout.value == 0 && deepening.value == 0, "a draw for all");
    t.expect(cut.nodes < full.nodes / 10 && deepening.nodes < full.nodes / 10, "fewer positions");
    t.expect(deepening.proven, "proven by deepening");

    const auto draw = proof_number_search(game, empty, 0).value();
    t.expect(draw.reached == true && draw.move && draw.proof == 0, "the first player can draw");
    t.expect(proof_number_search(game, empty, 1)->reached == false, "but cannot win");
    t.expect(!proof_number_search(game, empty, 1, 100)->reached, "a spent budget is no answer");

    // X on 0 and 1, O on 3 and 4: 2 wins at once.
    const GamePosition winning{1, 1, 0, -1, -1, 0, 0, 0, 0};
    t.expect_eq(alpha_beta(game, winning)->line, Moves{2}, "take the win");
    t.expect_eq(proof_number_search(game, winning, 1)->move, std::optional<GameMove>{2},
                "the winning move");
    // X on 0 and 1, O on 4: O must answer 2.
    const GamePosition threat{1, 1, 0, 0, -1, 0, 0, 0, 0};
    t.expect_eq(alpha_beta(game, threat)->line.front(), 2, "block");
    t.expect_eq(monte_carlo_tree_search(game, winning)->move, 2, "Monte Carlo takes the win");
    t.expect_eq(monte_carlo_tree_search(game, threat)->move, 2, "Monte Carlo blocks");
    t.expect_eq(monte_carlo_tree_search(game, threat, {.rave = 300.0})->move, 2, "with RAVE");
    t.expect_eq(monte_carlo_tree_search(game, threat,
                                        {.widening = ProgressiveWidening{.factor = 2.0}})
                    ->move,
                2, "with progressive widening");
}

auto connect(TestContext& t) -> void {
    const auto rank = [](const GamePosition&, GameMove m) { return -std::abs(2 * m - 3); };
    const auto four =
        iterative_deepening_search(row_game(4, 4, 4, true), GamePosition(16, 0), {.rank = rank});
    t.expect(four && four->value == 0 && four->proven, "4 x 4 connect-four is a draw");
    // Three in a row on 4 x 4: the first player wins.
    const auto three =
        iterative_deepening_search(row_game(4, 4, 3, true), GamePosition(16, 0), {.rank = rank});
    t.expect(three && three->value == 1 && three->proven, "three in a row on 4 x 4 is a win");
}

// A chain 0 -> 1 -> 2 ... whose estimate is wrong at the first depth limit.
auto limits(TestContext& t) -> void {
    const GameRules chain{
        .turn = [](const GamePosition&) { return PlayerTurn::maximizer; },
        .outcome = [](const GamePosition& p) -> std::optional<std::int64_t> {
            return p.front() == 6 ? std::optional<std::int64_t>{60} : std::nullopt;
        },
        .moves = [](const GamePosition&) { return Moves{1}; },
        .play = [](const GamePosition& p, GameMove m) { return GamePosition{p.front() + m}; }};
    const auto estimate = [](const GamePosition& p) { return p.front(); };
    t.expect(refused(minimax(chain, {0}, {.depth = 5}), MathError::not_converged), "no estimate");
    const auto shallow = minimax(chain, {0}, {.depth = 5, .estimate = estimate}).value();
    t.expect(shallow.value == 5 && !shallow.proven, "an estimate is not proven");
    t.expect(minimax(chain, {0}, {.depth = 6, .estimate = estimate})->proven, "the end is");
    // The search may go on, but never has to: standing on 5 is worth 5, the end is worth 60.
    const auto noisy = [](const GamePosition& p) { return p.front() >= 5 ? Moves{1} : Moves{}; };
    const auto quiet =
        alpha_beta(chain, {0}, {.depth = 5, .estimate = estimate, .noisy = noisy}).value();
    t.expect(quiet.value == 60 && quiet.line == Moves(6, 1), "quiescence sees the end");
    t.expect(iterative_deepening_search(chain, {0}, {.node_budget = 7, .estimate = estimate})
                     ->depth == 2,
             "1 + 2 + 3 positions, and the next depth does not fit");
    t.expect(refused(minimax(chain, {0}, {.depth = 161}), MathError::not_implemented), "too deep");
    t.expect(minimax(chain, {-150}, {.depth = 160})->value == 60, "156 plies");
    t.expect(refused(minimax({}, {0}), MathError::domain_error), "no rules");
    GameRules stuck = chain;
    stuck.moves = [](const GamePosition&) { return Moves{}; };
    t.expect(refused(alpha_beta(stuck, {0}), MathError::domain_error), "no move, no outcome");
    t.expect(refused(monte_carlo_tree_search(chain, {0}), MathError::domain_error),
             "an outcome outside [-1, 1]");
    t.expect(refused(monte_carlo_tree_search(chain, {0}, {.playout_depth = 2}),
                     MathError::not_converged),
             "a playout without end");
}

// Position {rolls left, last roll}: stop with the last roll, or roll again.
auto dice(TestContext& t) -> void {
    const GameRules game{
        .turn = [](const GamePosition& p) {
            return p.back() == 0 ? PlayerTurn::chance : PlayerTurn::maximizer;
        },
        .outcome = [](const GamePosition& p) -> std::optional<std::int64_t> {
            return p.back() != 0 && p.front() <= 0 ? std::optional{p.back()} : std::nullopt;
        },
        .moves = [](const GamePosition&) { return Moves{0, 1}; },  // stop, roll
        .play = [](const GamePosition& p, GameMove m) -> GamePosition {
            if (p.back() == 0) {
                return {p.front() - 1, m};
            }
            return m == 0 ? GamePosition{0, p.back()} : GamePosition{p.front(), 0};
        },
        .chances = [](const GamePosition&) {
            std::vector<ChanceOutcome> faces;
            for (std::int64_t face = 1; face <= 6; ++face) {
                faces.push_back({face, 1});
            }
            return faces;
        }};
    const auto value = [&](std::int64_t rolls) { return expectiminimax(game, {rolls, 0}).value(); };
    t.expect_eq(value(1).value.to_string(), std::string{"7/2"}, "one die");
    t.expect_eq(value(2).value.to_string(), std::string{"17/4"}, "two dice");
    t.expect_eq(value(3).value.to_string(), std::string{"14/3"}, "three dice");
    t.expect(value(3).proven && !value(3).move, "chance moves first");
    t.expect_eq(expectiminimax(game, {1, 3})->move, std::optional<GameMove>{1}, "roll on a 3");
    t.expect_eq(expectiminimax(game, {1, 4})->move, std::optional<GameMove>{0}, "stop on a 4");
    const TreeSearchOptions options{.playouts = 20'000, .low = 1, .high = 6};
    const auto roll = monte_carlo_tree_search(game, {1, 3}, options).value();
    t.expect(roll.move == 1 && std::abs(roll.moves.at(1).value - 3.5) < 0.1, "Monte Carlo rolls");
    t.expect_eq(monte_carlo_tree_search(game, {1, 4}, options)->move, 0, "and stops");
    t.expect(refused(minimax(game, {1, 0}), MathError::domain_error), "minimax takes no chance");
}

auto impartial(TestContext& t) -> void {
    t.expect_eq(minimal_excludant(Values{0, 1, 3, 1}), 2U, "mex");
    t.expect_eq(nim_sum(Values{3, 5, 7}), 1U, "3 ^ 5 ^ 7");
    t.expect_eq(nim_winning_move(Values{3, 4, 5}), std::optional{NimMove{0, 1}}, "3 4 5");
    t.expect(!nim_winning_move(Values{1, 2, 3}), "1 2 3 is lost");
    const std::array<std::uint8_t, 2> kayles{7, 7};
    t.expect_eq(octal_grundy_values(kayles, 20).value(),
                Values{0, 1, 2, 3, 1, 4, 3, 2, 1, 4, 2, 6, 4, 1, 2, 7, 1, 4, 3, 2}, "Kayles");
    const std::array<std::uint8_t, 2> dawson{0, 7};
    t.expect_eq(octal_grundy_values(dawson, 20).value(),
                Values{0, 0, 1, 1, 2, 0, 3, 1, 1, 0, 3, 3, 2, 2, 4, 0, 5, 2, 2, 3},
                "Dawson's Kayles");
    t.expect(refused(octal_grundy_values(std::array<std::uint8_t, 1>{8}, 3),
                     MathError::domain_error),
             "not octal");

    const ImpartialMoves wythoff = [](const GamePosition& p) {
        std::vector<GamePosition> next;
        for (std::int64_t k = 1; k <= p.front(); ++k) {
            next.push_back({p.front() - k, p.back()});
        }
        for (std::int64_t k = 1; k <= p.back(); ++k) {
            next.push_back({p.front(), p.back() - k});
        }
        for (std::int64_t k = 1; k <= std::min(p.front(), p.back()); ++k) {
            next.push_back({p.front() - k, p.back() - k});
        }
        return next;
    };
    const std::vector<Values> table{{0, 1, 2, 3, 4}, {1, 2, 0, 4, 5}, {2, 0, 1, 5, 3}, {3, 4, 5, 6, 2}};
    for (std::int64_t a = 0; a < 4; ++a) {
        for (std::int64_t b = 0; b < 5; ++b) {
            t.expect(grundy_value(wythoff, {a, b}) ==
                         table.at(static_cast<std::size_t>(a)).at(static_cast<std::size_t>(b)),
                     "Wythoff");
        }
    }
    t.expect(refused(grundy_value(wythoff, {9, 9}, 10), MathError::not_converged), "budget");
    const ImpartialMoves circle = [](const GamePosition& p) {
        return std::vector<GamePosition>{{(p.front() + 1) % 3}};
    };
    t.expect(refused(grundy_value(circle, {0}), MathError::domain_error), "play returns");
}

auto bandits(TestContext& t) -> void {
    const BanditArm coins = [](std::size_t arm, Rng& rng) {
        return rng.next_unit() < 0.2 + 0.2 * static_cast<double>(arm) ? 1.0 : 0.0;
    };
    const auto favours_last = [&](const Result<BanditRun>& run, std::string_view what) {
        t.expect(run && run->arms.at(3).pulls > 1500 && run->choices.size() == 2000, what);
    };
    favours_last(epsilon_greedy(coins, 4, 2000, 0.1, 5), "epsilon-greedy");
    favours_last(ucb1(coins, 4, 2000, 0.5, 5), "UCB1");
    favours_last(thompson_sampling(coins, 4, 2000, 5), "Thompson sampling");
    t.expect(refused(ucb1(coins, 0, 5, 1.0, 1), MathError::domain_error), "no arms");
    t.expect(refused(ucb1([](std::size_t, Rng&) { return 2.0; }, 1, 5, 1.0, 1),
                     MathError::domain_error),
             "a reward of 2");
}

auto gittins(TestContext& t) -> void {
    const auto q = [](std::int64_t v) { return BigRational::from_int(v); };
    const auto half = BigRational::from_string("1/2").value();
    // State 0 pays nothing and leads to state 1, which pays 1 for ever. By hand, with discount
    // 1/2: index 1, and (0 + 1/2 * 2) / (1 + 1/2 * 2) = 1/2.
    const auto growing = BigMatrix::from_rows({{q(0), q(1)}, {q(0), q(1)}}).value();
    const std::vector<BigRational> pays{q(0), q(1)};
    t.expect_eq(gittins_indices(growing, pays, half).value(), std::vector{half, q(1)}, "waiting");
    // Reversed roles: state 0 pays 1 once and is worth stopping after.
    const std::vector<BigRational> once{q(1), q(0)};
    t.expect_eq(gittins_indices(growing, once, half).value(), std::vector{q(1), q(0)}, "once");
    t.expect(refused(gittins_indices(growing, pays, q(1)), MathError::domain_error), "discount 1");
}

}  // namespace

auto main() -> int {
    return TestSuite("game_search")
        .test("tic_tac_toe", tic_tac_toe)
        .test("connect", connect)
        .test("limits", limits)
        .test("dice", dice)
        .test("impartial", impartial)
        .test("bandits", bandits)
        .test("gittins", gittins)
        .run();
}
