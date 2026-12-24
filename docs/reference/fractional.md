# nimblecas.fractional

Fractional calculus with lower terminal 0: the Mittag-Leffler function, the exact power rule,
discretised operators and Caputo initial value problems.

## Mittag-Leffler function

`mittag_leffler({.alpha = a, .beta = b}, x)` is `E_{a,b}(x)` for real `x`, `a > 0`, `|b| <= 150`.
A value is returned only when its estimated absolute error is at most `1e-10 |E|`.
`mittag_leffler_estimate` also returns the estimate, which is empirical and not a proven bound.

The power series is summed in double-double for positive `x` and for `|x|^(1/a) <= 45`. Elsewhere
the inverse Laplace integral is taken on parabolic contours, and two of them must agree.
`E_{1,1}` and `E_{1,-m}` use their closed forms.

The module refuses (`not_converged`):

- near a zero of the function, where no relative accuracy is available;
- values below `1e-290`;
- some arguments with `a` close to 1 and large negative `x`, or with very small `a` and large `|b|`;
- negative `x` with `a > 64` outside the range of the series.

## Exact power rule

`PowerSum` is a finite sum of `c x^p` with `Rational` `c` and `p`. `integral`, `derivative`
(Riemann-Liouville) and `caputo` take a `Rational` order and return another `PowerSum`. A
coefficient that is not rational is kept as `Gamma(u)/Gamma(v)`, with `u` and `v` brought into
`(0, 1]` where the factor fits in `int64`. A derivative that lands on a pole of Gamma is dropped.

All three need exponents above -1. `evaluate(x)` computes in double-double for `x >= 0`.

## Discretised operators

Each takes samples on a uniform grid, or a function and an `Interval`, and returns the value at
the last node. The error of a discretisation is not estimated.

| Function | Order `a` | Method | Error for smooth `f` |
|---|---|---|---|
| `grunwald_letnikov` | 0 to 20 | Grunwald-Letnikov sum | `O(h)` |
| `product_integral` | (0, 20] | product integration, piecewise linear `f` | `O(h^2)` |
| `caputo_l1` | (0, 1) | L1 | `O(h^(2-a))` |
| `caputo_l2` | (1, 2) | integral of order `2-a` of the second differences | `O(h^2)` |

## Initial value problems

`solve_fractional_ivp` solves `D^a y = f(t, y)` (Caputo, `0 < a <= 2`) by the
Adams-Bashforth-Moulton method of Diethelm, Ford and Freed, order `min(2, 1+a)` where `D^a y` is
smooth. It also solves with half as many steps and refuses when the two differ by more than
`tolerance (1 + max|y|)`. The cost grows with the square of the step count, which is at most 20000.

For `D^a y = lambda y + c` with rational data, `linear_solution` evaluates the Mittag-Leffler
form and `linear_series` returns the leading terms of the series as a `PowerSum`.

## API

| Name | Result |
|---|---|
| `mittag_leffler`, `mittag_leffler_estimate` | `E_{a,b}(x)`, with or without the error estimate |
| `PowerSum::make`, `add`, `scale` | build and combine sums |
| `PowerSum::integral`, `derivative`, `caputo` | the exact operators |
| `PowerSum::terms`, `is_zero`, `evaluate`, `to_string` | inspect and evaluate |
| `grunwald_letnikov`, `product_integral`, `caputo_l1`, `caputo_l2` | discretised operators |
| `solve_fractional_ivp` | numerical solution of an initial value problem |
| `linear_series`, `linear_solution` | the linear initial value problem |

## Types and functions with parameters

| Name | Meaning |
| :--- | :--- |
| `MittagLefflerOrder` | `alpha` (default 1) and `beta` (default 1), for E_{alpha,beta}(x) = sum over k of x^k / Gamma(alpha k + beta). |
| `MittagLefflerValue` | `value` and `error`, an estimate of its absolute error. |
| `mittag_leffler_estimate(order, x)` | The `MittagLefflerValue` at x. Domain error for alpha <= 0 or a non-finite x. Not implemented for |beta| > 150. |
| `mittag_leffler(order, x)` | The value of `mittag_leffler_estimate`. |
| `GammaRatio` | `numerator` and `denominator`: Gamma(numerator) / Gamma(denominator), as rationals. |
| `FractionalTerm` | `coefficient`, `gamma` (an optional `GammaRatio`, where an absent gamma is 1) and `exponent`: coefficient times gamma times x^exponent. |
| `UniformSamples` | `values` (f(0), f(step), ..., f(n step)) and `step`. |
| `FractionalIvp` | `alpha` (0 < alpha <= 2), `initial` (y(0), and y'(0) when alpha > 1), `t_end`, and `steps` (even, from 2 to 20000). It solves the Caputo problem D^alpha y = rhs(t, y). |
| `FractionalSolution` | `times`, `values` and `error_estimate` (the largest difference from the solution with half as many steps). |
| `LinearFractionalIvp` | `alpha`, `lambda`, `forcing`, `y0` and `y1`, for D^alpha y = lambda y + forcing. `y1` must be zero for alpha <= 1. |
| `solve_fractional_ivp(rhs, problem)` | The solution by the Adams-Bashforth-Moulton predictor-corrector method. Not converged when the error estimate is above the tolerance, which catches an unstable step. Undefined value when `rhs` returns a non-finite value. |
| `linear_series(problem, terms)` | The first `terms` powers of the three series of the linear solution, with 1 <= terms <= 200. Overflow if a coefficient does not fit in 64 bits. |
| `linear_solution(problem, t)` | The solution at t >= 0: y0 E_{a,1}(z) + y1 t E_{a,2}(z) + forcing t^a E_{a,a+1}(z), where z = lambda t^a. |
| `grunwald_letnikov(f, alpha)` | The Grunwald-Letnikov derivative of order alpha, 0 <= alpha <= 20, from uniform samples (at least 2). First order. A second overload takes a function and an `Interval`. |

## Errors

| Error | Meaning |
|---|---|
| `domain_error` | an argument outside the stated range, an exponent at or below -1 |
| `not_implemented` | `\|b\| > 150`; a Gamma argument beyond `1e9` or below -1000 in `evaluate` |
| `not_converged` | the accuracy could not be reached (see each section) |
| `overflow` | the value leaves `double`, or an exact number leaves `int64` |
| `undefined_value` | the right-hand side of an initial value problem returned a non-finite value |

## Example

```cpp
import nimblecas.ratpoly.rational;

const std::array terms{PowerTerm{Rational::from_int(1), Rational::from_int(1)}};
const auto x = PowerSum::make(terms).value();
const auto half = Rational::make(1, 2).value();
x.integral(half).value().integral(half) == x.integral(Rational::from_int(1));  // true
x.integral(half).value().derivative(half) == x;                                // true

mittag_leffler({.alpha = 0.5}, -1.0);  // 0.427583576155807 = e erfc(1)
```
