# nimblecas.random_tests

Classical random number generators for study, their theory, and statistical tests of random
sequences. Namespace `nimblecas::random_tests`. Source: Knuth, *The Art of Computer Programming*,
volume 2, chapter 3.

The generators are old and weak on purpose, so that the tests have faults to find. For simulations
use [`nimblecas.rng`](rng.md).

## Generators

| Name | Purpose |
| :--- | :--- |
| `Generator` | The concept: `next()` gives a number from 0 to `range() - 1`. |
| `take`, `take_units` | Some numbers; the same divided by the range, in [0, 1). |
| `LinearCongruential` | x to (a x + c) mod m, for m up to 2^63; `skip` jumps ahead. |
| `LaggedFibonacci` | Two lags with sum, difference, product or exclusive or, modulo 2^bits. |
| `SubtractWithBorrow` | Marsaglia and Zaman. |
| `CombinedCongruential` | The difference of two congruential generators. |
| `Shuffled` | Any generator through the table of Bays and Durham; `make(source, entries)`. |

## Theory

| Name | Purpose |
| :--- | :--- |
| `has_full_period` | The theorem of Hull and Dobell. |
| `potency` | The least s with (a - 1)^s = 0 modulo m. |
| `spectral_test` | The exact shortest dual vector in dimensions 2 to 10, and the figure of merit. |

## Tests

Each returns the statistic, its degrees of freedom and the p-value.

| Name | What is counted |
| :--- | :--- |
| `pearson_test` | Any counts against any probabilities. |
| `frequency_test`, `serial_test` | Single digits; groups of digits. |
| `gap_test`, `poker_test`, `coupon_collector_test` | Waiting times; different digits in a group; digits until all have come. |
| `permutation_test`, `maximum_test` | The order of t values; the greatest of them. |
| `separate_runs_test`, `runs_test` | Ascending runs, independent ones or all with their covariances. |
| `collision_test`, `birthday_spacings_test` | Repeated values; repeated spacings. |
| `serial_correlation` | The circular correlation at a lag. |

`poker_probabilities`, `coupon_probabilities` and `collision_probabilities` give the exact
distributions behind three of them.

## Limits

- The p-values of the tests with chi-squared statistics are approximations. They are refused, with
  `domain_error`, if fewer than 5 values are expected in a cell.
- `birthday_spacings_test` uses the Poisson approximation, `serial_correlation` the normal one.
- `collision_test` is exact but for rounding, up to 2^22 values.
- No test proves that a sequence is random.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Parameters or values outside the ranges stated; too few values. |
| `undefined_value` | `serial_correlation` of equal values. |
| `overflow` | More than 2^27 numbers or table entries; more than 2^22 values in `collision_test`; probabilities that take more than 2^28 steps; differences in `serial_correlation` that do not fit. |

## Example

```cpp
// RANDU: every three successive numbers lie on one of 15 planes.
const auto m = BigInt::from_i64(2147483648);
const auto values = spectral_test(m, BigInt::from_i64(65539), 3);
// values->at(1).nu_squared is 118, across the vector (9, -6, 1)
```

## See also

- [`nimblecas.rng`](rng.md), [`nimblecas.hyptest`](hyptest.md), [`nimblecas.diophantine`](diophantine.md)
- [Documentation hub](../Index.md)
