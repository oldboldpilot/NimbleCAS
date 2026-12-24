# nimblecas.random_tests

**Author:** Olumuyiwa Oluwasanmi

Source: `src/random_tests/random_tests.cppm` and `random_tests.cpp`

Classical random number generators for study, their theory, and the statistical tests of random
sequences. Namespace `nimblecas::random_tests`. The methods follow Knuth, *The Art of Computer
Programming*, volume 2, chapter 3.

```cpp
import nimblecas.random_tests;
```

The generators here are old and weak on purpose, so that the tests have faults to find. For
simulations use [`rng`](rng.md).

No test proves a sequence random. A p-value near 0 speaks against randomness. A p-value near 1 of a
chi-squared test says the sequence is more even than chance allows.

## Limits

- `take`, `take_units` and `Shuffled::make`: at most 2^27 numbers or entries (`kMostNumbers`).
- `collision_test` and `collision_probabilities`: at most 2^22 values.
- `poker_probabilities`, `coupon_probabilities` and similar exact probabilities: overflow above 2^28 steps.
- `LinearCongruential`: modulus m from 2 to 2^63.
- `spectral_test`: dimensions 2 to 10.
- `permutation_test`: at most 8 values.
- `runs_test`: at least 4000 values.
- `pearson_test` and the other chi-squared tests: every expected count must be at least 5.

## Types

| Name | Meaning |
| :--- | :--- |
| `Generator` | A concept: `next()` returns a number from 0 to `range()` - 1, and `range()` gives the range. |
| `LinearCongruential` | The state after each step, with `range()` (the modulus) and `state()`. |
| `LaggedOperation` | `add`, `subtract`, `multiply` or `exclusive_or`: how the two lagged values combine. |
| `LaggedFibonacci` | A generator x[n] = x[n - long] op x[n - short] modulo 2^bits. |
| `SubtractWithBorrow` | A generator x[n] = x[n - short] - x[n - long] - borrow, modulo `b`. |
| `CombinedCongruential` | The difference of two congruential generators, with the greater range. |
| `Shuffled<G>` | A generator G passed through a table of `entries` values. |
| `SpectralValue` | For one dimension: `dimension`, `nu_squared` (1 / nu is the greatest distance between parallel planes that hold all the points), `shortest` (the vector across the points) and `merit`. |
| `TestResult` | `statistic`, `degrees` (of freedom, for chi-squared statistics) and `p_value` (the probability of a value at least as great). |
| `CollisionResult` | `collisions` (the number seen), and `at_most` and `at_least` (the exact probabilities of so many or fewer, and of so many or more). |
| `CorrelationResult` | `coefficient`, `z` (its deviation from its mean, -1 / (n - 1)) and `p_value` (of both sides, by the normal distribution). |

## API

### Generators

| Function | Takes and returns |
| :--- | :--- |
| `take(g, count)` | `count` numbers from the generator. Overflow above 2^27. |
| `take_units(g, count)` | The same numbers divided by the range, so in [0, 1). |
| `LinearCongruential::make(m, a, c, x)` | The generator x to (a x + c) mod m. Domain error unless 2 <= m <= 2^63 and a, c and x are below m. |
| `skip(steps)` | Moves the state on by `steps` steps in time O(lg steps). |
| `LaggedFibonacci::make(op, short_lag, bits, first)` | A generator with the given operation, short lag, bit count and the first values. `first` holds the values before the first output, oldest first; its count is the long lag. Domain error unless 0 < short < long, 1 <= bits <= 63, and all values fit. For `multiply`, all values must be odd, or at least one must be. |
| `SubtractWithBorrow::make(b, short_lag, first, borrow)` | The generator with modulus `b`, the short lag, the first values (as above) and the starting borrow. Domain error unless 2 <= b <= 2^63 and all values are below `b`. |
| `CombinedCongruential(first, second)` | The difference of two congruential generators modulo the greater range (L'Ecuyer). Its period is the least common multiple of theirs, or a divisor of it. |
| `Shuffled<G>::make(source, entries)` | The generator `source` with a table of `entries` values (Bays and Durham): the last output chooses the next table entry. Domain error for 0 entries. |

### Theory

| Function | Takes and returns |
| :--- | :--- |
| `has_full_period(m, a, c)` | Whether x to (a x + c) mod m runs through all m values, by the theorem of Hull and Dobell. Domain error for m = 0. |
| `potency(m, a)` | The least s with (a - 1)^s = 0 modulo m, if there is one. Small values mean a weak generator. |
| `spectral_test(m, a, most)` | The exact spectral test for dimensions 2 to `most` (at most 10): a `SpectralValue` for each dimension. Domain error unless m > 1 and 2 <= `most` <= 10. |

### Empirical tests

Each test returns a `TestResult` unless the table says otherwise. Digits are numbers below `d`.
Units are numbers in [0, 1). A value that does not fit the stated range is a domain error. Leftover
values at the end of a list are not used.

| Function | Takes and counts |
| :--- | :--- |
| `pearson_test(counts, probabilities)` | Counts in cells against expected probabilities. The lists have the same length, at least 2; probabilities are positive and sum to 1. |
| `frequency_test(digits, d)` | How often each digit below `d` occurs. Each should be equally frequent. |
| `serial_test(digits, d, k)` | How often each group of `k` digits (2 by default) occurs, without overlaps. |
| `gap_test(units, low, high, most)` | The numbers of values between visits to [low, high). Gaps of length `most` or more count together. |
| `poker_test(digits, d, k)` | How often a group of `k` digits has each number of different digits. Rare cases are put together with their neighbours. |
| `coupon_collector_test(digits, d, most)` | The number of digits until all `d` have come. Lengths of `most` or more count together. |
| `permutation_test(units, t)` | The order of `t` values, where all `t`! orders are equally likely. Equal values are a domain error. |
| `separate_runs_test(units, most)` | The lengths of ascending runs. The value after each run is thrown away, which makes the runs independent. Lengths of `most` (6 by default) or more count together. |
| `runs_test(units)` | The lengths of all ascending runs, with the covariances of their numbers (3.3.2G). |
| `maximum_test(units, t, cells)` | The greatest of each group of `t` values, as a power that should be uniform, in `cells` equal cells. |
| `collision_test(cells, m)` | A `CollisionResult`: how often a value has come before, for values below `m`. |
| `birthday_spacings_test(days, m)` | Sorted values on a circle of `m` days: how often two spacings are equal. The p-value is of a Poisson distribution with mean n^3 / 4m. The approximation is good when m is large and the mean small. |
| `serial_correlation(values, lag)` | A `CorrelationResult`: the circular serial correlation at `lag` (1 by default). Domain error unless n > 2 and 0 < 2 lag < n. |

### Exact probabilities used by the tests

| Function | Takes and returns |
| :--- | :--- |
| `poker_probabilities(d, k)` | Entry r is the probability that k random digits below d have r different values, for r = 0 to min(k, d). Domain error for d = 0. |
| `coupon_probabilities(d, most)` | Entry i is the probability that all d digits are complete after exactly d + i draws, for lengths below `most`; the last entry is the probability of `most` or more. Domain error unless 0 < d < `most`. |
| `collision_probabilities(m, n)` | Entry c is the probability that n values below m have c collisions; what is below 1e-20 at both ends is given as 0. Domain error for m = 0. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Parameters or values outside the stated ranges; too few values; a chi-squared test with an expected count below 5; a list of the wrong length. |
| `undefined_value` | `serial_correlation` of equal values. |
| `overflow` | More than 2^27 numbers or table entries; more than 2^22 values in `collision_test`; probabilities that take more than 2^28 steps; differences in `serial_correlation` that do not fit. |

## Example

The test uses the multiplier 65539 of RANDU with modulus 2^29. In three dimensions the points
satisfy the relation 9x - 6y + z = 0 (the comment in `tests/random_tests_tests.cpp`). The test checks
the value below:

```cpp
import nimblecas.bigint;

using namespace nimblecas::random_tests;
const auto randu = spectral_test(BigInt::from_i64(1LL << 29), BigInt::from_i64(65539), 3).value();
randu.back().nu_squared;  // 118
```

## See also

- [`rng`](rng.md): generators for simulation.
- [`hyptest`](hyptest.md): hypothesis tests.
- [`diophantine`](diophantine.md): integer solutions, such as the relation above.
- [Documentation hub](../Index.md)
