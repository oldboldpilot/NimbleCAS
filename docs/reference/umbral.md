# `nimblecas.umbral` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/umbral/umbral.cppm`, `src/umbral/umbral.cpp`

Umbral calculus, exact over Q, in the conventions of S. Roman, *The Umbral Calculus* (1984). The
Sheffer sequence for the pair (g, f) has the generating function exp(x h(t)) / g(h(t)), where h is the
compositional inverse of f.

```cpp
import nimblecas.umbral;
```

Depends on [`bigpowerseries`](bigpowerseries.md), [`bigratpoly`](bigratpoly.md),
[`bigrational`](bigrational.md) and [`core`](core.md).

| Group | Functions |
|---|---|
| Delta operators, as series in D | `derivative_delta`, `forward_delta`, `backward_delta`, `central_delta`, `touchard_delta`, `abel_delta` |
| Series and operators | `series_reversion`, `apply_operator`, `expand_operator` |
| `RiordanArray` | `make`, `rows`, `multiply`, `inverse` |
| `ShefferSequence` | `make`, `basic`, `appell`, `recognise`, `polynomials`, `compose`, `inverse`, `connection_to` |
| Named sequences | `bernoulli_sequence`, `euler_sequence`, `hermite_sequence`, `laguerre_sequence` |
| Umbrae | `umbral_evaluate`, `umbral_sum` |

The basic sequences of the delta operators are the powers, the falling, rising and central
factorials, the Touchard polynomials (whose coefficients are Stirling numbers), and the Abel
polynomials.

## Riordan array members

| Name | Meaning |
| :--- | :--- |
| `RiordanArray::make(d, h)` | Makes the array from d and h. Domain error unless d(0) is nonzero, h(0) = 0, h'(0) is nonzero, and both have the same order, from 2 to `kMaxUmbralOrder`. |
| `RiordanArray::order()` | The order of d. |
| `RiordanArray::d()`, `RiordanArray::h()` | The two generating series. |

## Limits and errors

- Series are truncated. An object of order N knows the polynomials 0 to N - 1. N is 2 to 128.
- `domain_error`: an order outside that range or orders that differ, a series that is not a delta
  series, g(0) = 0, a polynomial whose degree the series does not reach, missing moments, or, in
  `recognise`, polynomials that do not begin a Sheffer sequence.

## Example

```cpp
// x^n in falling factorials: the connection constants are the Stirling numbers S(n, k).
const auto powers = *derivative_delta(6).and_then(ShefferSequence::basic);
const auto falling = *forward_delta(6).and_then(ShefferSequence::basic);
powers.connection_to(falling)->polynomials()->at(4).to_string();  // x + 7x^2 + 6x^3 + x^4
```

## Tests

`tests/umbral_tests.cpp` compares with published polynomials and numbers.
`tests/fuzz/umbral_fuzz.cpp` checks the defining identities on drawn pairs (g, f).
