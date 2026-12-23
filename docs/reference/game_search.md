# `nimblecas.game_search` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/game_search/game_search.cppm`, `game_search.cpp`, `game_impartial.cpp`, `game_montecarlo.cpp`

Search in games. The module gives exact and depth-limited play for two players and for chance,
Monte Carlo tree search, multi-armed bandit policies, and the Sprague-Grundy theory of impartial
games. The library is `nimblecas_game_search`.

```cpp
import nimblecas.game_search;
```

Depends on [`bigmatrix`](bigmatrix.md), [`bigrational`](bigrational.md) and [`rng`](rng.md).

## A game

- `GameRules` holds the callables: `turn` (maximizer, minimizer or chance), `outcome` (the value of a finished game, or nothing while it goes on), `moves`, `play`, and `chances` for games with chance positions.
- A `GamePosition` is a vector of `int64` values in any encoding. Two equal vectors are the same position.
- Every value is seen from the maximizer's side. The players may move in any order, so passes and double moves need nothing special.
- The callables must be pure and must not throw.
- The randomized searches take a seed, and give the same answer on every platform.

## Limits

- `depth + noisy_depth` is at most 160.
- `monte_carlo_tree_search` and the bandit policies estimate. They prove nothing: the best move is found only in the limit of many playouts.
- `proof_number_search` keeps its whole tree in memory. Above 2^24 nodes of budget it is `not_implemented`.
- `gittins_indices` takes at most 32 states. `octal_grundy_values` takes at most 20000 heaps. The bandit policies take at most 2^24 rounds and 2^20 arms.
- Sprague-Grundy values are for normal play, where whoever cannot move loses.

## Types

| Name | Meaning |
| :--- | :--- |
| `GameMove` | A move, as an `int64` name chosen by the rules. |
| `GamePosition` | A position, as a vector of `int64`. |
| `PlayerTurn` | `maximizer`, `minimizer` or `chance`. |
| `ChanceOutcome` | A `move` and its `weight` (relative frequency, not negative; default 1). |
| `GameRules` | The callables described under A game. |
| `GameSearchOptions` | `depth` (default 64 plies), `node_budget` (default 10,000,000), `estimate` (the value of an unfinished position at the depth limit), `rank` (moves with a greater rank are tried first), `noisy` (the moves still tried at the depth limit, for up to `noisy_depth` plies, default 8). Without an estimate, reaching the depth limit is `not_converged`. |
| `GameValue` | `value`, `line` (best play for both sides), `proven` (true when no estimate was used), `depth` and `nodes` (positions visited). |
| `GameProof` | `reached` (true or false; nothing when the budget was spent), `move` (a move that keeps the proven result, if any), and the `proof` and `disproof` counts of leaves still to be won. |
| `ExpectedGameValue` | `value` (an exact `BigRational`), `move` (a best move; nothing when the start is over or chance moves), `proven` and `nodes`. |
| `ProgressiveWidening` | `factor` (default 1) and `exponent` (default 0.5): a position visited n times considers its first ceil(factor n^exponent) moves, at least one. |
| `TreeSearchOptions` | `playouts` (default 10,000), `node_budget` (default 1,000,000), `exploration` (default sqrt 2), `low` and `high` (outcomes lie in this range and are scaled to [0, 1]), `seed`, `playout_depth` (default 1000), `estimate`, `policy` (the move of a playout; uniform when absent), `rave` (the RAVE constant k), and `widening`. |
| `MoveStatistics` | `move`, `visits` and `value` (mean outcome, in the units of the outcomes). |
| `TreeSearchResult` | `move` (the most visited, then the better mean, then the first), `moves` (the moves at the start, in order), `playouts` and `nodes`. |
| `BanditArm` | A function from an arm number and a generator to a reward in [0, 1]. |
| `ArmStatistics` | `pulls` and `mean`. |
| `BanditRun` | `arms` (statistics for each arm), `choices` (the arm of each round) and `total` (the sum of rewards). |
| `ImpartialMoves` | A function from a position to the list of positions it can move to. |
| `NimMove` | `heap` and `remaining` (what the move leaves in that heap). |

## API

### Exact and depth-limited play

| Function | Parameters and result |
| :--- | :--- |
| `minimax(game, start, options)` | The value of `start` by exhaustive search, with a line of best play. No chance positions. |
| `alpha_beta(game, start, options)` | The same value, with cutoffs. |
| `principal_variation_search(game, start, options)` | The same value. Later moves are only asked whether they are better, and searched again if they are. |
| `iterative_deepening_search(game, start, options)` | Searches to depth 1, 2, ... up to `options.depth`, with a table of positions already met. It stops early once the value is proven. If the budget runs out, the last completed depth is the answer. |
| `proof_number_search(game, start, threshold, node_budget)` | Whether the maximizer can force an outcome of at least `threshold`: `reached` is true, false, or nothing when the budget was spent. |
| `expectiminimax(game, start, options)` | The exact expected value under best play, with chance positions. The weights of a chance position must not be negative and must not all be zero. `rank` and `noisy` are not used. |

### Monte Carlo tree search

| Function | Parameters and result |
| :--- | :--- |
| `monte_carlo_tree_search(game, start, options)` | UCT. One player, two players and chance are all allowed. The start must be a player's position. Returns the `TreeSearchResult`. |

### Bandits

| Function | Parameters and result |
| :--- | :--- |
| `epsilon_greedy(pull, arms, rounds, epsilon, seed)` | Every arm is pulled once, then the best mean so far is pulled, or with probability `epsilon` a random arm. |
| `ucb1(pull, arms, rounds, exploration, seed)` | Every arm is pulled once, then the arm with the largest mean + exploration sqrt(ln t / pulls). |
| `thompson_sampling(pull, arms, rounds, seed)` | The arm with the largest draw from its Beta posterior, from a uniform prior. A reward strictly between 0 and 1 counts as a success with that probability. |
| `gittins_indices(transition, reward, discount)` | The exact Gittins index of each state of a Markov chain with rewards. The discount is at least 0 and below 1. |

### Impartial games

| Function | Parameters and result |
| :--- | :--- |
| `minimal_excludant(values)` | The least non-negative integer not in `values`. |
| `nim_sum(values)` | The exclusive or of `values`. It is the Grundy value of a sum of games. |
| `grundy_value(moves, start, position_budget)` | The Sprague-Grundy value of a position. The player to move wins if and only if it is not 0. |
| `nim_winning_move(heaps)` | A winning move in Nim, or nothing when every move loses. |
| `octal_grundy_values(digits, count)` | The Grundy values of heaps 0 to count - 1 in the octal game 0.d1 d2 d3 ... Digit d_k says which numbers of heaps may be left after taking k counters: bit 1 for leaving none, bit 2 for leaving one heap, bit 4 for leaving two heaps. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A missing callable; a position that is neither over nor has a move; a chance position where none is allowed; chance weights that are negative or all zero; an outcome outside `[low, high]`; a reward outside [0, 1]; a parameter that is negative or not finite; rows of the transition that are not probabilities; an impartial game that can return to a position; a digit above 7 in `octal_grundy_values`. |
| `not_converged` | A budget or the depth limit was spent before there was an answer; `grundy_value` on more than `position_budget` positions. |
| `not_implemented` | Beyond a limit above. |

## Example

This is from the test `tic_tac_toe` in `tests/game_search_tests.cpp`, where `row_game(3, 3, 3, false)`
is tic-tac-toe on a 3 by 3 board.

```cpp
const GameRules game = row_game(3, 3, 3, false);
const GamePosition empty(9, 0);
minimax(game, empty)->value;   // 0 (a draw); the tree has 549946 positions
```

In the position below the maximizer has marks on squares 0 and 1, and the minimizer has one on square 4. Square 2 completes the maximizer's row, and Monte Carlo search chooses it:

```cpp
const GamePosition threat{1, 1, 0, 0, -1, 0, 0, 0, 0};
monte_carlo_tree_search(game, threat)->move;   // 2 (the test block also checks alpha_beta, which gives 2 first)
```

## See also

- [`search`](search.md), for problems with one agent
- [`rng`](rng.md), [`portable_math`](portable_math.md)
- [Documentation hub](../Index.md)
