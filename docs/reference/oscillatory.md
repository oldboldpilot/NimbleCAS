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

The order of a Bessel kernel is in [0, 100]. The cosine and the sine need order 0.

With frequency 0, the sine gives 0, and `f` is not evaluated. The cosine with frequency 0 integrates `f` itself.
A negative frequency gives the cosine integral unchanged and the sine integral with the opposite sign.

## Errors

- `domain_error`: a bad option, an infinite limit in `integrate_oscillatory`, a missing function, or a value that is
  not finite.
- `domain_error` from `integrate_fourier`: a NaN or infinite frequency, a NaN limit, a missing function,
  a Bessel kernel with a frequency that is not positive, a negative limit for a Bessel kernel, or an order
  outside its range (for the cosine and the sine, any order but 0).
- `overflow` from `integrate_oscillatory`: the value is not finite.
- `not_converged`: the tolerance is not met.

## Limits

- The errors are estimates, not bounds.
- A narrow peak between the sample points is not seen. Put a breakpoint at the peak.
- `f` must tend to 0 beyond the last breakpoint, or for a Bessel kernel grow slower than sqrt(x). It must
  be smooth there, and it must not oscillate itself. `f(x) = cos(x)^2 / sqrt(1 + x)` with the cosine kernel of
  frequency 1 is refused, as in the test.
- An `f` that does not tend to 0 is refused. For example, `f = 1` with the cosine kernel of frequency 1 is refused.
- The rounding of the phase, about 1e-16 times |phase| (measurement conditions not stated), is part of the error. It can make a tolerance unreachable.
- Between finite limits, a Bessel kernel uses `integrate_adaptive` from [`quadrature.md`](quadrature.md).
  There the cost does grow with the frequency.
- The amplitude may have an integrable singularity at a limit or a breakpoint. It is never evaluated there.

## Example

From the `fourier` test in `tests/oscillatory_tests.cpp`. The helper `close` in that file checks a result against an expected value and the test's tolerance.

```cpp
constexpr double kInf = std::numeric_limits<double>::infinity();

const auto lorentz = [](double x) { return 1.0 / (1.0 + x * x); };
close(t, integrate_fourier(lorentz, {1.0}, 0.0, kInf), pi / (2.0 * e), "cos(x)/(1 + x^2)");
```

The test expects the integral of cos(x)/(1 + x^2) from 0 to infinity to be pi / (2e), within the error estimate.

The test also checks the sine case of 1/x and the Bessel case with `f = 1`. The same calls, without the test, are:

```cpp
import nimblecas.special;

using enum OscillatingKernel;
constexpr double kInf = std::numeric_limits<double>::infinity();

integrate_oscillatory([](double x) { return 1.0 / (1.0 + x); }, [](double x) { return 1e6 * x; }, 0.0, 1.0);
integrate_fourier([](double x) { return 1.0 / x; }, {5.0, sine}, 0.0, kInf);                 // pi / 2
integrate_fourier([](double) { return 1.0; }, {2.0, bessel_j}, 0.0, kInf);                   // 1 / 2
```

## Tests

- `tests/oscillatory_tests.cpp`: closed forms, with reference values from mpmath at 40 digits where they hold. The file header names exponential, Fresnel, Struve and Bessel functions; the checks use the exponential and Bessel forms.
- `tests/fuzz/oscillatory_fuzz.cpp`: integrals with closed forms: exponentials, powers, Bessel kernels and cubic phases, over many sizes of the frequency. The true error lies within the estimate, and a divergent integral gives no answer.
