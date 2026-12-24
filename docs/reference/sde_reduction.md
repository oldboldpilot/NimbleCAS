# `nimblecas.sde_reduction` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/sde_reduction/sde_reduction.cppm`, `src/sde_reduction/sde_reduction.cpp`

Nonlinear stochastic differential equations in one dimension that a change of the variable makes
linear, and their solutions. The conventions are those of [`stochastic_calculus`](stochastic_calculus.md),
and the results are for the equation in the sense of Ito. The criteria are those of Kloeden and Platen,
"Numerical Solution of Stochastic Differential Equations", section 4.3.

A reduction gives a transform Y = U(t, x) and a linear equation for Y. Solutions hold until the process
reaches a point where the transform or a coefficient is singular. In a transform, ln(u) stands for ln|u|.

## Functions

| Function | Result |
|---|---|
| `autonomous_reducibility` | `reducible`, `irreducible` or `undecided` for dX = a(x) dt + b(x) dW |
| `additive_reducibility` | the same verdict for dX = a(t, x) dt + b(t, x) dW, with an additive noise after the change |
| `reduce_autonomous` | an `SdeReduction` for an equation whose coefficients do not depend on time |
| `reduce_to_additive` | an `SdeReduction` to dY = alpha(t) dt + beta(t) dW |
| `invert_expression` | the x with f(x) = value |
| `closed_form_solution` | X(t) as a function of t and W(t), with X(0) = x0 |

`LinearSde` holds `drift_slope`, `drift_level`, `noise_slope` and `noise_level`, for
dY = (drift_slope Y + drift_level) dt + (noise_slope Y + noise_level) dW. None of the four depends on
the state. They may depend on time.

`SdeReduction` holds `transform`, the Y = U(t, x) of a reduction, and `linear`, the `LinearSde` for Y.

## Limits

- The equation must be one-dimensional, with one Brownian motion, without jumps, and with noise.
- `reduce_autonomous` requires coefficients that do not depend on time.
- `invert_expression` handles an f in which x occurs once, below sums, products, constant powers and
  elementary functions. The principal branch of each inverse is taken.
- `closed_form_solution` is not available when the linear equation has no such solution, which makes X
  an integral over the path of W. It is also not available when the transform is not inverted, or when
  the branch found does not start in x0.

## Errors

| Error | When |
|---|---|
| `domain_error` | the process is not one-dimensional with one Brownian motion, without jumps and with noise; `reduce_autonomous` on time-dependent coefficients; `invert_expression` when f is free of x |
| `undefined_value` | `reduce_autonomous` when the equation is proved irreducible |
| `not_implemented` | the verdict is undecided; an integral is not known here; the cases listed under Limits |

## Example

From `tests/sde_reduction_tests.cpp`: for the Verhulst equation dX = (m X - X^2) dt + s X dW, the
transform is `1/x`. The linear equation of Y has `drift_slope` equal to `s^2 - m`, `drift_level` equal to
`1`, and `noise_slope` equal to `-s`.

For dX = m X dt + s X dW with X(0) = y, `closed_form_solution` gives `y*exp((m - s^2/2)*t + s*W)`.

Copied from `tests/sde_reduction_tests.cpp`, test `solutions`, with the helpers `e` and `sde`:

```cpp
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.stochastic_calculus;

auto e(std::string_view text) -> Expr { return parse(text).value(); }
auto sde(std::string_view a, std::string_view b) -> Sde { return {.variables = {"x"}, .drift = {e(a)}, .noise = {{e(b)}}}; }

expect_values(t, closed_form_solution(sde("m*x", "s*x"), e("y")), "y*exp((m - s^2/2)*t + s*W)", "geometric motion");
```

The test checks that the geometric-motion solution is y exp((m - s^2/2) t + s W).
