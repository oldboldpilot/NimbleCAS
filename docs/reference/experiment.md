# `nimblecas.experiment` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/experiment/experiment.cppm` and `experiment.cpp`

Experimental design and power. The module builds factorial and fractional factorial designs, Latin
squares, balanced incomplete block designs, response surface designs and D-optimal designs. It also
gives power and sample size for t tests, one-way ANOVA and tests of two proportions.

```cpp
import nimblecas.experiment;
```

Depends on [`statbase`](statbase.md), [`rng`](rng.md) and [`special`](special.md).

## Conventions

- A design is a matrix with one row per run and one column per factor.
- A factorial factor's levels are numbered from 0. The first factor changes fastest across the rows.
- Fractional factorial entries are -1 and 1. A "word" is a set of factors stored as bits: factor i is bit i.
- `alpha` is the significance level, strictly between 0 and 1.
- A power or sample size is for a test of the stated kind. For a one-sided test the rejection is in the direction of positive effects.

## Limits

- IEEE double arithmetic. Each function returns a result or a `MathError`.
- `fractional_factorial`: 1 to 16 base factors, at most 12 generators, and at most 31 factors in total.
- `balanced_incomplete_blocks`: 2 <= `k` < `v` <= 16. The search is bounded. `lambda` need not be the smallest possible, and all `k`-subsets is the last resort.
- `central_composite`: 2 to 12 factors, and at most 1000 center points.
- `box_behnken`: 3, 4 or 5 factors (other counts give `not_implemented`), and at most 1000 center points.
- `d_optimal`: at most 2000 candidate rows, 30 model columns, 500 runs, and at least as many runs as columns.
- `d_optimal` returns a local maximum of det(X'X) from its random restarts, not necessarily the global one. It returns `undefined_value` when the best design it finds is numerically singular (the condition number of the column-scaled X'X is above 1e9).
- `latin_square` is a cyclic square whose rows, columns and symbols are permuted by the seed. It is not uniform over all Latin squares.
- `noncentral_t_cdf`: 1 <= `df` <= 1e8 and |`noncentrality`| <= 1e4. It integrates numerically; when the step count it needs reaches 2,000,000 it gives `not_implemented`.
- `noncentral_f_cdf`: 0 < `df1` and `df2` <= 1e8, and 0 <= `noncentrality` <= 1e5.
- `power_t_test`: 2 <= `n` per group <= 10,000,000.
- `power_two_proportions` uses a two-sided normal approximation.
- The sample size functions search for the smallest n, and they stop at the same limit as the power functions.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `DesignWord` | `factors` (a bit set of factors) and `sign` (1 or -1). |
| `FractionalFactorial` | `design` (entries -1 and 1: the base factors first, then one column per generator), `defining_relation` (all 2^p - 1 words equal to the identity) and `resolution` (the length of the shortest word; 0 for a full factorial). |
| `SquareDesign` | A square of symbols, as a vector of rows. |
| `BlockDesign` | `blocks` (each a list of treatments), `replications` (r) and `lambda` (the number of blocks holding any given pair). |
| `OptimalDesign` | `runs` (rows of the candidate matrix, repeats allowed) and `log_determinant` (of X'X). |
| `TDesign` | `one_sample` or `two_sample`. |

### Factorial and fractional designs

| Function | Result |
| :--- | :--- |
| `full_factorial(levels)` | Every combination of level indices, given the number of levels of each factor. |
| `fractional_factorial(base_factors, generators)` | A 2^(k-p) design. The first `base_factors` columns are the base factors. Generator j is a `DesignWord` of base factors (at least two, or one to repeat a column) whose product, times its sign, sets the added factor. |
| `effect_aliases(design, effect)` | The effects confounded with `effect`, with that effect left out. |

### Latin squares and incomplete blocks

| Function | Result |
| :--- | :--- |
| `latin_square(order, seed)` | A Latin square of `order` symbols, from the seed. |
| `balanced_incomplete_blocks(v, k)` | A balanced incomplete block design of `v` treatments in blocks of `k`. The small values of lambda are tried in turn. The search uses rotationally symmetric designs first, then an exhaustive search within a budget. |

### Response surface designs

| Function | Result |
| :--- | :--- |
| `central_composite(factors, center_points, alpha)` | Factorial corners, then 2 k axial points at distance `alpha`, then the center points. With no `alpha` the default is rotatable, 2^(k/4). |
| `box_behnken(factors, center_points)` | The Box-Behnken design, for every pair of factors, plus the center points. |

### Optimal designs

| Function | Result |
| :--- | :--- |
| `d_optimal(candidates, runs, seed, restarts)` | The `runs` rows of `candidates` (a model matrix) that maximize det(X'X), chosen by Fedorov exchange. `restarts` defaults to 10. |

### Noncentral distributions

| Function | Result |
| :--- | :--- |
| `noncentral_t_cdf(t, df, noncentrality)` | The distribution function of the noncentral t at `t`: the mean over the mixing variable u = sqrt(chi-square / df) of Phi(t u - noncentrality). The integral is a trapezoid rule in log u. |
| `noncentral_f_cdf(f, df1, df2, noncentrality)` | The distribution function of the noncentral F at `f`. |

### Power and sample size

| Function | Result |
| :--- | :--- |
| `power_t_test(effect, n, alpha, design, two_sided)` | The power of a t test with `n` per group. `effect` is the mean difference divided by the standard deviation. `two_sided` defaults to true. |
| `power_anova(effect, groups, n, alpha)` | The power of a balanced one-way ANOVA with `n` per group. `effect` is Cohen's f: the standard deviation of the group means divided by the within-group standard deviation. |
| `power_two_proportions(p1, p2, n, alpha)` | The power of a test of two independent proportions with `n` per group, by a two-sided normal approximation. |
| `sample_size_t_test(effect, alpha, power, design, two_sided)` | The smallest `n` per group that reaches `power`. |
| `sample_size_anova(effect, groups, alpha, power)` | The smallest `n` per group that reaches `power`. |
| `sample_size_two_proportions(p1, p2, alpha, power)` | The smallest `n` per group that reaches `power`. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A bad size, parameter or generator; a value outside the limits above; `alpha` not in (0, 1). |
| `undefined_value` | No such design among the candidates; a `d_optimal` design that is numerically singular; a target power that cannot be reached. |
| `not_implemented` | A size for which no construction is provided (for example `box_behnken` with more than 5 factors); a noncentral t integral that needs too many steps. |
| `not_converged` | A search or series ran out. |

## Example

This is the test `blocks_and_surfaces` and the test `power` in `tests/experiment_tests.cpp`.

```cpp
const auto fano = balanced_incomplete_blocks(7, 3).value();
// fano.blocks.size() is 7, fano.replications is 3 and fano.lambda is 1.
const auto p = power_t_test(0.5, 64, 0.05, TDesign::two_sample).value();
// p is 0.8014595579287103.
```

## See also

- [`statbase`](statbase.md), [`rng`](rng.md), [`special`](special.md), [`distributions`](distributions.md)
- [Documentation hub](../Index.md)
