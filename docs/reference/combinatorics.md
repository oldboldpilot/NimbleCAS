# `nimblecas.combinatorics` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/combinatorics/combinatorics.cppm`

Exact, overflow-checked counting functions over `int64` — factorial, binomial,
permutations, Catalan, Fibonacci, and both kinds of Stirling number — plus
**Bernoulli numbers** as exact reduced [`Rational`](ratpoly.md)s (ROADMAP
§7.18). Every function is a free function returning `Result`; nothing throws.

```cpp
import nimblecas.combinatorics;
```

Depends on [`core`](core.md) and [`ratpoly`](ratpoly.md).

The suffix `_int64` marks a result that has to fit into 64 bits. Earlier the names had no suffix: `factorial`, `binomial`, `catalan`, `fibonacci`, `stirling_second`, `stirling_first`, `bernoulli`. These names are now the functions without a limit in [`bigcombinatorics`](bigcombinatorics.md), except `stirling_first`: there it is `stirling_first_unsigned` and `bernoulli`: `bernoulli_number` of [`bernoulli_polynomials`](bernoulli_polynomials.md).

## The overflow contract

Following the rest of the engine, arithmetic is **exact** and
**overflow-checked** (Rule 32): when an `int64` result would exceed the
representable range the operation returns `MathError::overflow` rather than
silently wrapping, and a mathematically undefined argument (e.g. a negative
factorial) returns `MathError::domain_error`. The integer routines are written
to keep intermediate magnitudes as small as the exact answer allows — `binomial_int64`
and `catalan_int64` interleave a division after every multiplication, so the running
value is always an exact integer that never exceeds the final answer, both
avoiding spurious overflow and keeping every step within `int64` whenever the
final answer is.

## Integer sequences

All return `Result<std::int64_t>`, are exact, and are overflow-checked.

| Function | Signature | Meaning & domain |
| :--- | :--- | :--- |
| `factorial_int64` | `auto factorial_int64(std::int64_t n) -> Result<std::int64_t>` | `n!` for `n >= 0`. `domain_error` for `n < 0`; `overflow` for `n > 20` (21! exceeds `INT64_MAX`). |
| `binomial_int64` | `auto binomial_int64(std::int64_t n, std::int64_t k) -> Result<std::int64_t>` | `C(n, k) = n! / (k!(n-k)!)`. Returns `0` when `k < 0` or `k > n` (the conventional empty count); `domain_error` for `n < 0`; `overflow` past `INT64_MAX`. Multiplicative formula, divide-as-you-go. |
| `permutations` | `auto permutations(std::int64_t n, std::int64_t k) -> Result<std::int64_t>` | `P(n, k) = n!/(n-k)!`, the falling factorial `n(n-1)…(n-k+1)`. Returns `0` when `k < 0` or `k > n`; `domain_error` for `n < 0`; `overflow` past `INT64_MAX`. |
| `catalan_int64` | `auto catalan_int64(std::int64_t n) -> Result<std::int64_t>` | The `n`-th Catalan number `C_n = C(2n, n)/(n+1)`. `domain_error` for `n < 0`; `overflow` once the value exceeds `INT64_MAX` (`n >= 36`). |
| `fibonacci_int64` | `auto fibonacci_int64(std::int64_t n) -> Result<std::int64_t>` | The `n`-th Fibonacci number (`F_0 = 0`, `F_1 = 1`), iterative. `domain_error` for `n < 0`; `overflow` once the value exceeds `INT64_MAX` (`n >= 93`). |
| `stirling_second_int64` | `auto stirling_second_int64(std::int64_t n, std::int64_t k) -> Result<std::int64_t>` | Stirling number of the second kind `S(n, k)`: partitions of `n` labelled elements into `k` non-empty unlabelled subsets. Returns `0` when `k > n`; `domain_error` for `n < 0` or `k < 0`; `overflow` past `INT64_MAX`. |
| `stirling_first_int64` | `auto stirling_first_int64(std::int64_t n, std::int64_t k) -> Result<std::int64_t>` | Unsigned Stirling number of the first kind `c(n, k)`: permutations of `n` elements with exactly `k` disjoint cycles. Returns `0` when `k > n`; `domain_error` for `n < 0` or `k < 0`; `overflow` past `INT64_MAX`. |

## Bernoulli numbers — `bernoulli_int64`

```cpp declaration
[[nodiscard]] auto bernoulli_int64(std::int64_t n) -> Result<Rational>;
```

The `n`-th Bernoulli number as an exact reduced fraction, computed with the
**Akiyama–Tanigawa** algorithm over exact `Rational`: seed a row
`a[m] = 1/(m+1)`, then repeatedly apply `a[m] <- (m+1)·(a[m] - a[m+1])`; the
final `a[0]` is `B_n`.

That recurrence natively yields the "second" Bernoulli numbers with
`B_1 = +1/2`; every other `B_n` is convention-independent. This module adopts
the more common **first convention `B_1 = -1/2`** by flipping the sign of that
single value. So `B_0 = 1`, `B_1 = -1/2`, `B_2 = 1/6`, and `B_{2k+1} = 0` for
`k >= 1`. Returns `domain_error` for `n < 0`; `overflow` if any intermediate
`Rational` exceeds `int64`.

## Harmonic numbers — `harmonic`, `generalized_harmonic`

```cpp declaration
[[nodiscard]] auto harmonic(std::int64_t n) -> Result<Rational>;
[[nodiscard]] auto generalized_harmonic(std::int64_t n, std::int64_t r) -> Result<Rational>;
```

The `n`-th **harmonic number** `H_n = Σ_{k=1}^n 1/k` and its **generalized**
form `H_{n,r} = Σ_{k=1}^n 1/k^r`, both returned as exact reduced
[`Rational`](ratpoly.md)s (`H_0 = 0`, `H_{0,r} = 0`, the empty sum). Each term
is accumulated with the overflow-checked `Rational::add`, so the value stays
exact until — and only until — the reduced fraction leaves `int64`. Because the
denominator grows like `lcm(1..n)`, that overflow arrives well before `n = 50`;
this is the honest `int64`-precision counterpart, not an unbounded one.
`generalized_harmonic` forms `k^r` in `int64` with an overflow check first, so a
large `r` that pushes `k^r` past `INT64_MAX` also surfaces as `overflow`.

`harmonic` returns `domain_error` for `n < 0`. `generalized_harmonic` requires
`n >= 0` **and** `r >= 1`, else `domain_error`.

## Error model

| Condition | Error |
| :--- | :--- |
| Negative `n` (`factorial_int64`, `binomial_int64`, `permutations`, `catalan_int64`, `fibonacci_int64`, `bernoulli_int64`, `harmonic`, `generalized_harmonic`) | `MathError::domain_error` |
| Negative `n` or `k` (`stirling_second_int64`, `stirling_first_int64`) | `MathError::domain_error` |
| `r < 1` (`generalized_harmonic`) | `MathError::domain_error` |
| Exact result exceeds `INT64_MAX` (integer sequences) | `MathError::overflow` |
| An intermediate `Rational` exceeds `int64` (`bernoulli_int64`, `harmonic`, `generalized_harmonic`) | `MathError::overflow` |
| `k^r` exceeds `INT64_MAX` (`generalized_harmonic`) | `MathError::overflow` |

Out-of-range-but-defined counts are **not** errors: `binomial_int64`, `permutations`,
`stirling_second_int64`, and `stirling_first_int64` return `0` for `k < 0` or `k > n` (the
conventional empty count).

## Worked values

```cpp
import nimblecas.combinatorics;
import nimblecas.ratpoly;
using namespace nimblecas;

factorial_int64(10).value();        // 3628800
factorial_int64(20).value();        // 2432902008176640000  (largest factorial in int64)
factorial_int64(21).error();        // MathError::overflow

binomial_int64(52, 5).value();      // 2598960  (poker hands)
binomial_int64(6, 3).value();       // 20
binomial_int64(5, 7).value();       // 0        (k > n)

permutations(5, 3).value();   // 60
catalan_int64(0..5);                // 1, 1, 2, 5, 14, 42
fibonacci_int64(92).value();        // 7540113804746346429  (largest Fibonacci in int64)

stirling_second_int64(4, 2).value();// 7
stirling_first_int64(4, 2).value(); // 11

bernoulli_int64(0).value();         // 1
bernoulli_int64(1).value();         // -1/2   (first convention)
bernoulli_int64(2).value();         // 1/6
bernoulli_int64(3).value();         // 0      (odd B_{2k+1} = 0)
bernoulli_int64(4).value();         // -1/30
bernoulli_int64(6).value();         // 1/42
bernoulli_int64(10).value();        // 5/66

harmonic(4).value();                  // 25/12  (1 + 1/2 + 1/3 + 1/4)
harmonic(0).value();                  // 0      (empty sum)
generalized_harmonic(3, 2).value();   // 49/36  (1 + 1/4 + 1/9)
generalized_harmonic(4, 1).value();   // 25/12  (== H_4)
generalized_harmonic(2, 0).error();   // MathError::domain_error  (r < 1)
```

## See also

- [`nimblecas.ratpoly`](ratpoly.md) — the exact `Rational` type Bernoulli
  numbers are returned in.
- [`nimblecas.matrix`](matrix.md) and [`nimblecas.orthopoly`](orthopoly.md) —
  the sibling `ratpoly`-consuming numeric modules.
- [Documentation hub](../Index.md)
