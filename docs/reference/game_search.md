# nimblecas.game_search

**Author:** Olumuyiwa Oluwasanmi

Search in games: exact and depth-limited play for two players and chance, Monte Carlo tree search,
multi-armed bandits, and the Sprague-Grundy theory of impartial games. Library:
`nimblecas_game_search`.

## A game

`GameRules` holds the callables: `turn` (maximizer, minimizer or chance), `outcome` (the value of a
finished game, or `nullopt`), `moves`, `play`, and `chances` for games with chance positions. A
`GamePosition` is a vector of `int64` in any encoding; two equal vectors are the same position. All
values are seen from the maximizer's side, and the players may move in any order. The callables
must be pure and must not throw.

## API

| Name | Result |
| :--- | :--- |
| `minimax` | The value by exhaustive search, with a line of best play. |
| `alpha_beta` | The same value with cutoffs. |
| `principal_variation_search` | The same value, asking of later moves only whether they are better. |
| `iterative_deepening_search` | Depth 1, 2, ... with a table of positions. A spent budget gives the last completed depth. |
| `proof_number_search` | Whether the maximizer can force at least a threshold: yes, no, or `nullopt` when the budget is spent. |
| `expectiminimax` | The exact expected value (`BigRational`) with chance positions. |
| `monte_carlo_tree_search` | UCT: the most visited move, with visits and mean outcome of each move. |
| `epsilon_greedy`, `ucb1`, `thompson_sampling` | A run of a bandit policy: pulls, means, choices, total. |
| `gittins_indices` | The exact Gittins index of each state of a finite Markov reward chain. |
| `grundy_value` | The Grundy value of a position of an impartial game. |
| `octal_grundy_values` | The Grundy values of the heaps of an octal game. |
| `nim_sum`, `minimal_excludant`, `nim_winning_move` | The arithmetic of Nim. |

`GameSearchOptions` sets the depth, the node budget, the estimate at the depth limit, the move
order (`rank`) and quiescence (`noisy`, `noisy_depth`). `GameValue::proven` says that no estimate
was used, so the value is the value of the game. Without an estimate, a line that reaches the depth
limit makes the search `not_converged`.

`TreeSearchOptions` sets the playouts, the size of the tree, the exploration constant (default
`sqrt(2)`, on outcomes scaled to `[0, 1]` by `low` and `high`), the seed, the playout policy, RAVE
and progressive widening. One player, two players and chance are all allowed.

## Limits

- `depth + noisy_depth` is at most 160, because the search is recursive.
- `monte_carlo_tree_search` and the bandits estimate; they prove nothing. The best move is found
  only in the limit of many playouts.
- `proof_number_search` keeps a tree, not a graph: a game in which play can return to a position
  may never be settled, and then the budget runs out.
- `gittins_indices` takes at most 32 states, `octal_grundy_values` at most 20000 heaps, a bandit at
  most 2^24 rounds and 2^20 arms.
- Sprague-Grundy values are for normal play, where whoever cannot move loses.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A missing callable; a position that is neither over nor has a move; a chance position where none is allowed; chance weights that are negative or all zero; an outcome outside `[low, high]`; a reward outside `[0, 1]`; a parameter out of range; rows that are not probabilities; an impartial game with a cycle. |
| `not_converged` | A budget or the depth limit was spent before there was an answer. |
| `not_implemented` | Beyond a limit above. |

## Example

From `tests/game_search_tests.cpp`, where `row_game(3, 3, 3, false)` is tic-tac-toe:

```cpp
const GameRules game = row_game(3, 3, 3, false);
const GamePosition empty(9, 0);
minimax(game, empty)->value;                       // 0, after 549946 positions
proof_number_search(game, empty, 1)->reached;      // false: the first player cannot force a win
const GamePosition threat{1, 1, 0, 0, -1, 0, 0, 0, 0};
monte_carlo_tree_search(game, threat)->move;       // 2: block
```

## See also

- [`nimblecas.search`](search.md), for problems with one agent
- [`nimblecas.rng`](rng.md) and [`nimblecas.portable_math`](portable_math.md)
- [Documentation hub](../Index.md)
