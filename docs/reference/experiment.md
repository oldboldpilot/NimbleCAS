# `nimblecas.experiment` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/experiment/experiment.cppm` and `experiment.cpp`

Experimental design and power: factorial and fractional factorial designs, Latin squares,
balanced incomplete blocks, response surface designs, D-optimal exchange, noncentral t and F
distributions, and power and sample size for t, ANOVA and two-proportion tests.

```cpp
import nimblecas.experiment;
```

Depends on [`statbase`](statbase.md), [`rng`](rng.md) and [`special`](special.md).

## Limits

- IEEE double arithmetic. Each function returns a result or a `MathError`.
- `noncentral_t_cdf` takes 1 <= `df` <= 1e8 and |`noncentrality`| <= 1e4. It is computed in
  double by quadrature: a trapezoid rule over the logarithm of the chi-square mixing variable. The
  relative error was below 1e-10 against mpmath and Student's distribution, also for a real `df`
  and in the lower tail. The upper tail is the lower one of -`t` with the opposite `noncentrality`.
- `noncentral_f_cdf` takes 0 < `df1`, `df2` <= 1e8 and 0 <= `noncentrality` <= 1e5. It is computed
  in double as a Poisson(`noncentrality` / 2) mixture of incomplete beta functions, summed until
  the remaining terms cannot change the total.
  Its upper tail, 1 less the result, has absolute accuracy only.
- `d_optimal` returns a local maximum of det(X'X) from its random restarts, not necessarily the
  global maximum.
- `d_optimal` returns `undefined_value` when the best design it finds is numerically singular
  (condition number of the column-scaled X'X above 1e9).
- `balanced_incomplete_blocks` takes 2 <= `k` < `v` <= 16 and uses a bounded search; `lambda`
  need not be minimal, and all `k`-subsets is the last resort.
- `box_behnken` supports 3, 4 or 5 factors.
- `latin_square` is a cyclic square permuted by the seed; it is not uniform over all Latin squares.
- `power_two_proportions` uses a two-sided normal approximation.
- `power_t_test` takes 2 <= `n` per group <= 10,000,000.

## API

| Name | Result |
| :--- | :--- |
| `full_factorial` | Every combination of level indices, one row per run. |
| `fractional_factorial` | A 2^(k-p) design with its defining relation and resolution. |
| `effect_aliases` | The effects confounded with a given effect. |
| `latin_square` | A Latin square of a given order from a seed. |
| `balanced_incomplete_blocks` | A balanced incomplete block design of v treatments in blocks of k. |
| `central_composite` | Factorial corners, axial points and center points. Default alpha is rotatable, 2^(k/4). |
| `box_behnken` | Box-Behnken design for 3, 4 or 5 factors. |
| `d_optimal` | D-optimal runs chosen by Fedorov exchange from candidate rows. |
| `noncentral_t_cdf` | Noncentral t distribution function. |
| `noncentral_f_cdf` | Noncentral F distribution function. |
| `power_t_test` | Power of a one- or two-sample t test. |
| `power_anova` | Power of a balanced one-way ANOVA, from Cohen's f. |
| `power_two_proportions` | Power of a test for two independent proportions. |
| `sample_size_t_test` | Smallest n per group reaching a given power. |
| `sample_size_anova` | Smallest n per group reaching a given power. |
| `sample_size_two_proportions` | Smallest n per group reaching a given power. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A bad size, parameter or generator. |
| `undefined_value` | No such design among the candidates, or a target that cannot be reached. |
| `not_implemented` | A size for which no construction is provided. |
| `not_converged` | A search or series ran out. |

## Example

```cpp
const auto fano = balanced_incomplete_blocks(7, 3).value();
// 7 blocks, replications 3, lambda 1
const auto p = power_t_test(0.5, 64, 0.05, TDesign::two_sample).value();  // 0.80146
```

## See also

- [`statbase`](statbase.md), [`rng`](rng.md), [`special`](special.md)
- [Documentation hub](../Index.md)
