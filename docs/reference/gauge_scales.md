# `nimblecas.gauge_scales` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/gauge_scales/gauge_scales.cppm`

Gauge functions of a small positive parameter: their order, their expansions in gauges, and the
dominant balances of a polynomial.

```cpp
import nimblecas.gauge_scales;
```

Depends on [`core`](core.md), [`bigrational`](bigrational.md) and [`symbolic`](symbolic.md).

## Conventions

The small parameter tends to 0 from above. This page writes it `e`. Each function takes the name of
the symbol as a `std::string_view`, such as `"x"`. Let `L = ln(1/e)`. A gauge is

    exp(c_1 e^(-p_1) + c_2 e^(-p_2) + ...) e^a L^b (ln L)^c

with rational `a`, `b` and `c`. Each `p_j` is positive and each `c_j` is not 0.

## Types

- `ExponentialRate` holds `power` (p, positive) and `coefficient` (c, not 0).
- `Gauge` holds `rates`, the exponential part, by falling power with no power twice. It also holds
  `power` (a), `log_power` (b) and `loglog_power` (c). The default `Gauge` is the constant 1.
- `GaugeTerm` holds `coefficient`, a constant `Expr` that is not 0, and `gauge`.
- `GaugeExpansion` holds `terms`, the largest first, and `remainder`. The remainder is an optional
  gauge: f less the terms is O(remainder). It is empty when f is the sum of the terms.
- `OrderRelation` is `smaller`, `same` or `larger`.
- `OrderComparison` holds `relation` and `ratio`, which is 0 unless the relation is `same`.
- `Balance` holds `size`, the size of x at the balance (x = X size), `powers`, the powers of x whose
  terms balance, and `coefficients`. `coefficients[j]` goes with `powers[j]`.

## Gauges

- `compare_gauges(a, b)` returns `std::strong_ordering`. It is less when a/b tends to 0, equal when
  a = b, and greater when a/b tends to infinity.
- `gauge_product(a, b)` returns the product of two gauges.
- `gauge_power(g, exponent)` returns `g` raised to a rational `exponent`.
- `gauge_expression(g, epsilon)` returns `Result<Expr>`: the function of the symbol `epsilon`.
  It fails with `overflow` when a number does not fit an expression.
- `is_asymptotic_sequence(scale)` returns whether each function is o(the one before it). A function
  that repeats the one before it is not o of it, so the sequence fails.

## Expansions

- `gauge_expansion(f, epsilon, count)` returns `Result<GaugeExpansion>`: the first `count` terms of
  f for e -> 0+. `count` is from 1 to 32. The function f may be built from `+`, `*`, constant
  rational powers, `exp`, `ln`, `sqrt`, `sin`, `cos`, `tan`, `sinh`, `cosh`, `tanh` and `atan`.
  For f = 0 there are no terms and no remainder.
- `scale_coefficients(f, epsilon, scale)` returns `Result<std::vector<Expr>>`: the coefficients c_j
  with f = c_1 g_1 + c_2 g_2 + ..., up to O of the last function. The coefficient of the last
  function is exact too.

`gauge_expansion` fails with these errors:

- `domain_error`: f is not real near 0, or f holds another symbol.
- `not_implemented`: f uses another function; `exp` or `ln` of something whose result is no gauge,
  such as `exp(L^2)`; `sin` of an argument that is large; a coefficient of more than about 150
  nodes; or a test for 0 that is not decided.
- `not_converged`: more than 64 terms cancel.
- `overflow`: a coefficient does not fit an expression. With `exp` in f, this happens from about
  18 terms on.

`scale_coefficients` fails with `domain_error` when the scale is not an asymptotic sequence, or when
it lacks a function that f needs before its last one.

## Orders

`compare_orders(f, g, epsilon)` returns `Result<OrderComparison>` for e -> 0+.

- `smaller`: f = o(g).
- `same`: f/g tends to a number that is not 0. `ratio` holds that limit.
- `larger`: g = o(f).

It fails with `domain_error` when f or g is 0.

## Dominant balances

`dominant_balances(p, x, epsilon)` returns `Result<std::vector<Balance>>`. The polynomial `p` is in
`x`, and its coefficients are functions of `epsilon`, as in `gauge_expansion`. The balances are
listed from the largest x to the smallest.

The differences `powers.back() - powers.front()`, summed over all balances, give the number of
roots x that are not 0.

It fails with `domain_error` when `p` is 0 or has a single power of `x`.

## Limits

- Comparisons and products of gauges are exact.
- `count` in `gauge_expansion` is at most 32, and at most 64 terms may cancel.
- Coefficients above about 150 nodes are refused.
- Each function in f must be one of the listed functions. Others are refused.

## Example

```cpp
import nimblecas.reader;
import nimblecas.gauge_scales;

auto read = [](std::string_view s) { return parse(s).value(); };
compare_orders(read("exp(-1/x)"), read("x^50"), "x").value().relation;  // smaller
gauge_expansion(read("1/(1 - x) - 1 - x - x^2"), "x", 1).value().terms;  // one term: 1 x^3
dominant_balances(read("x*y^3 - y + 1"), "y", "x");  // sizes x^(-1/2) and 1
```

## Tests

`tests/gauge_scales_tests.cpp` has four groups: `order`, `expansions`, `comparison` and `balances`.

The expansions were confirmed with mpmath: the distance from f, divided by the next gauge, stays
bounded at small x. The sizes of the balances agree with the roots there.

The tests also check the refused inputs: `sin(1/x)` and `exp(ln(x)^2)` give `not_implemented`;
`ln(-x)`, `x + y` and `1/(x - x)` give `domain_error`.
