# `nimblecas.fractional_brownian` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/fractional_brownian/fractional_brownian.cppm`, `src/fractional_brownian/fractional_brownian.cpp`

Fractional Brownian motion: its covariance, exact simulation on a grid, the pathwise integral of Young for H > 1/2,
and the calculus of the Wick-Ito integral.

B is the Gaussian process with mean 0 and E B_s B_t = (s^2H + t^2H - |t - s|^2H) / 2, for 0 < H < 1. H = 1/2 is
Brownian motion. In the symbolic functions H and the other parameters may be symbols. A number for H is checked.

`nimblecas.processes` has the process as one of the Gaussian processes, drawn by a factorization of the covariance
matrix in O(n^3). Here the increments on equal steps are drawn in O(n log n).

## Functions

### Covariance and simulation

| Function | Result |
|---|---|
| `fractional_covariance` | E B_s B_t for 0 <= s <= t, symbolic |
| `fractional_noise_covariance` | the covariance of two increments over steps of length 1, `lag` steps apart |
| `draw_fractional_noise` | n increments over steps of length `step`, by the circulant embedding of Davies and Harte |

`draw_fractional_noise` gives the exact law of the increments. Its only errors are rounding and those of the random
generator.

### The integral of Young

| Function | Result |
|---|---|
| `young_integral` | the integral of y dx along paths known at the same times, by the trapezoidal sum |

`YoungIntegral` holds `value` and `difference`. `difference` is the distance to the sum over every second point. It
estimates the error and is not a bound.

For H > 1/2 the sums converge to the integral of Young as the grid is refined, since the Hoelder exponents of f(B) and
B have a sum above 1. For rougher paths the sums have another meaning or no limit.

### The Wick-Ito calculus

| Function | Result |
|---|---|
| `fractional_ito_formula` | drift and noise of f(t, B_t) |
| `fractional_mean` | E f(t, B_t) |
| `fractional_geometric_motion` | the solution of dX = m X dt + s X dB, X_0 = x0 |

`FractionalIntegral` selects the integral: `wick_ito` or `young`. `FractionalDifferential` holds `drift` and `noise`.
The symbols for time and path default to `t` and `w`.

For the integral of Wick and Ito, the drift of f(t, B_t) is f_t + H t^(2H - 1) f_ww and the noise is f_w. For the
integral of Young, with H > 1/2, the drift is f_t.

`fractional_mean` takes f as a sum of terms c w^n exp(k w), with c and k free of w.

`fractional_geometric_motion` is x0 exp(m t + s B_t), with - s^2 t^(2H) / 2 in the exponent for the integral of Wick
and Ito.

## Limits

- A number for H must lie in (0, 1). A symbol for H is not checked for its range.
- `draw_fractional_noise` returns `not_implemented` for n above 2^20 increments.
- `young_integral` gives the integral of Young only for H > 1/2. For rougher paths the result is not checked against
  any meaning.
- `fractional_mean` accepts only sums of terms c w^n exp(k w).

## Errors

| Error | When |
|---|---|
| `domain_error` | a number H outside (0, 1); a step that is not positive; no increments |
| `domain_error` | equal names for time and path (`fractional_ito_formula`) |
| `domain_error` | an even number of points, fewer than 3, or a point that is not finite (`young_integral`) |
| `domain_error` | an f of another form (`fractional_mean`) |
| `not_implemented` | more than 2^20 increments in `draw_fractional_noise` |

## Example

From the `calculus` test in `tests/fractional_brownian_tests.cpp`: the Wick-Ito formula for f(t, B) = B^2 with H = 3/4.

```cpp
import nimblecas.symbolic;
import nimblecas.reader;

auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }

const auto square = fractional_ito_formula(e("w^2"), e("3/4"), FractionalIntegral::wick_ito).value();
expect_values(t, square.drift, "3/2*t^(1/2)", "B^2 = 2 int B dB + t^(3/2)");
expect_values(t, square.noise, "2*w", "its noise");
```

For B^2 with H = 3/4, the drift comes out as 3/2 t^(1/2) and the noise as 2B.
