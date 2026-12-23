# `nimblecas.oscillatory` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/oscillatory/oscillatory.cppm`, `src/oscillatory/oscillatory.cpp`

Integrals of oscillating functions. The cost of `integrate_oscillatory` does not grow with the
frequency. The cost of `integrate_fourier` with a Bessel kernel on a finite range does.

```cpp
import nimblecas.oscillatory;
```

Depends on [`core`](core.md) and [`quadrature`](quadrature.md). Inside, it uses
[`numerical_limits`](numerical_limits.md), [`special`](special.md) and
[`matrix_functions`](matrix_functions.md).

## Choosing a function

| Function | Use it for | Method |
|---|---|---|
| `integrate_oscillatory` | amplitude(x) exp(i phase(x)) over a finite range | adaptive Levin collocation, 16 Chebyshev points per panel |
| `integrate_fourier` | f(x) K(frequency x) over a range that may be infinite | integrates up to the last breakpoint, then sums half periods |

In `integrate_oscillatory`, a panel where the phase changes little is integrated with Fejer's rule.

## Options

The options are a `QuadratureOptions`. Its fields are described in
[`quadrature.md`](quadrature.md#options).

## Kernels and results

| Name | Meaning |
|---|---|
| `OscillatoryResult` | `value` (a complex number), `error` (an estimate of the absolute error) and `evaluations`. The evaluations count the amplitude. The phase is evaluated as often. |
| `OscillatingKernel` | `cosine`, `sine` or `bessel_j`. |
| `Oscillation` | `frequency`, `kernel` (default `cosine`) and `order` (default 0). The kernel is evaluated at `frequency * x`. |

The real and imaginary parts of `integrate_oscillatory` are the integrals with the cosine and the
sine of the phase.

`integrate_fourier` returns a `QuadratureResult`, as the integrators of
[`quadrature.md`](quadrature.md#results-and-gauss-rules) do.

The order of a Bessel kernel is in [0, 100]. The order is 0 for the other kernels.

With frequency 0, the sine gives 0, and `f` is not evaluated.

## Errors

- `domain_error`: a bad option, an infinite limit in `integrate_oscillatory`, or a value that is
  not finite.
- `domain_error` from `integrate_fourier`: a NaN frequency, a Bessel kernel with a frequency that
  is not positive, a negative limit for a Bessel kernel, or an order outside its range.
- `not_converged`: the tolerance is not met.

## Limits

- The errors are estimates, not bounds.
- A narrow peak between the sample points is not seen. Put a breakpoint at the peak.
- `f` must be smooth beyond the last breakpoint. It must not oscillate itself.
  `cos(x)^2 / sqrt(1 + x)` is refused.
- A tail of `f` that falls like a very low power is refused.
- The rounding of the phase limits the accuracy for a phase above about 1e10.
- Between finite limits, a Bessel kernel uses `integrate_adaptive` from [`quadrature.md`](quadrature.md).
  There the cost does grow with the frequency.
- The amplitude may have an integrable singularity at a limit or a breakpoint. It is never evaluated there.

## Example

```cpp
using enum OscillatingKernel;
constexpr double kInf = std::numeric_limits<double>::infinity();

integrate_oscillatory([](double x) { return 1.0 / (1.0 + x); }, [](double x) { return 1e6 * x; }, 0.0, 1.0);
integrate_fourier([](double x) { return 1.0 / x; }, {5.0, sine}, 0.0, kInf);                 // pi / 2
integrate_fourier([](double) { return 1.0; }, {2.0, bessel_j}, 0.0, kInf);                   // 1 / 2
```

## Tests

`tests/oscillatory_tests.cpp` compares with closed forms. Where they hold, the closed forms come
from exponential, Fresnel, Struve and Bessel functions, evaluated at 40 digits.

`tests/fuzz/oscillatory_fuzz.cpp` draws the parameters of integrals with closed forms. These are
exponentials, powers, Bessel kernels and cubic phases. It covers many sizes of the frequency. It
requires the true error to be within the estimate. It also requires that divergent integrals give
no answer.
