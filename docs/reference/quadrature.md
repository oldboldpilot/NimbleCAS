# `nimblecas.quadrature` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/quadrature/quadrature.cppm`, `src/quadrature/quadrature.cpp`

Numerical integration of functions given as code. Each integrator returns a value, an error estimate
and the number of evaluations, or refuses.

```cpp
import nimblecas.quadrature;
```

Depends on [`core`](core.md).

## Choosing an integrator

| Function | Use it for | Method |
|---|---|---|
| `integrate_adaptive` | the usual case; either limit may be infinite | bisection with the 10 and 21 point Gauss-Kronrod pair |
| `integrate_endpoint_singular` | algebraic or logarithmic singularities at the ends | tanh-sinh |
| `integrate_endpoint_distances` | the same at an end other than 0 | tanh-sinh; the integrand also gets its exact distances from the ends |
| `integrate_principal_value` | the Cauchy principal value of f(x) / (x - pole) | the odd part cancels around the pole |
| `integrate_box` | a finite box in 2 to 15 dimensions | subdivision with the Genz-Malik rules |

`gauss_legendre`, `gauss_jacobi`, `gauss_laguerre` and `gauss_hermite` return Gauss rules of up to
1000 points.

## Options

The options are a `QuadratureOptions`:

| Field | Default | Meaning |
|---|---|---|
| `absolute`, `relative` | 1e-12, 1e-10 | Stop when the error is at most `max(absolute, relative * abs(value))`. |
| `max_evaluations` | 1,000,000 | The budget. |
| `breakpoints` | none | Interior points where the integrand is not smooth, or where it has a narrow peak. |

## Results and Gauss rules

| Name | Meaning |
|---|---|
| `QuadratureResult` | `value`, `error` (an estimate of the absolute error) and `evaluations` (the number of integrand evaluations). Returned by the integrators. |
| `GaussRule` | `nodes` (ascending) and `weights`. Returned by `gauss_legendre(n)`, which is exact for polynomials of degree up to 2n - 1 on [-1, 1]. Domain error for n = 0 or n above 1000. Weights below 1e-300 are returned as 0. |

## Errors

| Error | When |
|---|---|
| `domain_error` | A NaN limit, bad tolerances, a bad dimension, pole or Gauss parameter, or an integrand value that is not finite. |
| `not_converged` | The tolerance was not met within the budget or within double precision. An integral that diverges like a power, `x^p` with `p <= -1`, ends here, or as `domain_error` when its values overflow. |

## Limits

- The error is an estimate, not a bound. See the next section for the functions it is made for.
- A peak that falls between all sample points is not seen. The integrators start with 168 points in one
  dimension, and with at least 16 boxes in several. On an infinite range put a breakpoint at a peak that is
  far from the finite limit, or from 0.
- Close to a strong singularity much of the integral lies nearer to the end than any double. For `x^p` on
  [0, 1] that part is about `2^(-1022 (1 + p)) / (1 + p)`. The error includes it, so below `p = -0.96` the
  default tolerance is refused. A larger tolerance gives an answer with a larger error.
- A divergence slower than any power, such as `1 / (x log x)`, is not recognized at a tolerance near 1.
- `1 / sqrt(1 - x)` on [0, 1] is refused by `integrate_endpoint_singular`: doubles near 1 are too far
  apart. Use `integrate_endpoint_distances`.
- The cost of `integrate_box` grows quickly with the dimension. Above about 7 use
  [`qmc`](qmc.md) or [`montecarlo`](montecarlo.md).
- Integrals over an infinite range of a slowly decaying oscillation are not supported.

## How far the error can be trusted

The estimates are made for functions that are smooth between the limits and the breakpoints, with at most
algebraic or logarithmic singularities there. For `integrate_box` the function has to be smooth in the whole
box. The table shows integrals with a known value and with random parameters and tolerances (from 1e-13 to
0.1 in one dimension, from 1e-9 to 0.1 in several). The ratio is the true error divided by the claimed one; it
should be below 1. Refused integrals are not counted.

| Integrator | Functions | Integrals | Largest ratio |
|---|---|---|---|
| `integrate_adaptive` | Gaussians, damped waves, peaks, `tanh`, `x^p` and `x^p log(x)` with p > -0.9, `(1 + x)^-q` and `x^p exp(-x)` to infinity | 4,300,000 | 0.19 |
| `integrate_endpoint_distances` | `x^p`, `x^p log(x)`, beta integrals, waves, peaks, exponentials | 2,400,000 | 0.22 |
| `integrate_box`, 2 to 5 dimensions | Genz's families: exponentials, waves, Gaussians, product peaks, corner peaks | 490,000 | 0.36 |

Outside this class the claim can be wrong by any factor. In the same measurement the error was larger than
claimed in 2% of the integrals of a kink such as `abs(x - c)`, in 5% of those of a jump, and in 10% of those of
a kink in a box. Put a breakpoint at the kink or jump, or split the box there.

## Example

```cpp
constexpr double kInf = std::numeric_limits<double>::infinity();

integrate_adaptive([](double x) { return std::exp(-x * x); }, -kInf, kInf);  // sqrt(pi)
integrate_endpoint_distances(
    [](double, double from_a, double to_b) { return 1.0 / std::sqrt(from_a * to_b); }, 3.0, 5.0);  // pi
```

## Tests

`tests/quadrature_tests.cpp` compares with closed forms and with Abramowitz and Stegun, Tables 25.4,
25.9 and 25.10. `tests/fuzz/quadrature_fuzz.cpp` draws the parameters of integrands with a closed
form, and requires that the true error is within the estimate, without any allowance beside rounding.
