# nimblecas.chaos

Numerical measures of chaos: Lyapunov spectra by repeated QR factorisation, the Kaplan-Yorke,
correlation and box-counting dimensions, delay embedding with false nearest neighbours, and the
0-1 test.

## Purpose

The module estimates, from a finite computation, the quantities used to describe chaotic motion:

- Lyapunov exponents of a map or a flow;
- the Kaplan-Yorke dimension of a spectrum;
- the correlation and box-counting dimensions of a point set;
- the fraction of false nearest neighbours of a delay embedding of a scalar series;
- the 0-1 test statistic of a scalar series.

It returns numbers only. No function returns a verdict that a system is or is not chaotic.

## Limits

- Every value is a numerical estimate from a finite computation. None is a proof of chaos or of its
  absence, and no function returns a verdict.
- `LyapunovSpectrum::drift` is the largest change of an exponent between the average at half way and
  the whole average. It shows how far the averages have settled. It is not an error bound.
- Map spectra (`map_lyapunov_spectrum`) use central differences for derivatives. They take at most
  8 states and 10^6 iterations, and discard `transient` iterations first (default 100).
- Flow spectra (`flow_lyapunov_spectrum`) use the classical Runge-Kutta method with a fixed step
  (`FlowLyapunovOptions::step`, default 0.01). They discard `transient` time first (default 10.0),
  renormalise every `renormalise` steps (default 10), and take at most 10^7 steps.
- The dimension and neighbour functions take time quadratic in the number of points. The point
  limit is `max_chaos_points`, 20 000.
- `correlation_dimension` and `box_counting_dimension` return the least-squares slope over `count`
  radii from `low` to `high`. `DimensionEstimate::residual` is the root mean square distance of the
  data from the fitted line; it is not an error bound on the slope.
- `false_neighbour_fractions` follows Kennel, Brown and Abarbanel. A neighbour counts as false when
  it moves apart by more than `ratio` times its distance (default 15.0).
- `zero_one_test` is the correlation form of Gottwald and Melbourne's test. Its value is near 0 for
  regular series and near 1 for chaotic ones. The series should be a sampling of a map, not an
  oversampled flow. It needs at least 200 values. The displacement is followed over lags up to a
  tenth of the length, at most 500.

## API

| Name | Result |
| --- | --- |
| `max_chaos_points` | `inline constexpr std::size_t` = 20 000; the point limit of the dimension and neighbour functions |
| `LyapunovSpectrum` | fields `exponents` (largest first) and `drift` |
| `map_lyapunov_spectrum(f, x0, iterations, transient = 100)` | `Result<LyapunovSpectrum>`; per iteration of a `DiscreteMap` |
| `FlowLyapunovOptions` | fields `step` (0.01), `transient` (10.0), `renormalise` (10) |
| `flow_lyapunov_spectrum(f, x0, time, options = {})` | `Result<LyapunovSpectrum>`; per unit time of an `OdeRhs`, after the transient |
| `kaplan_yorke_dimension(exponents)` | `Result<double>`; k + (l1 + ... + lk) / \|l(k+1)\| with k the largest number whose sum is not negative; 0 if the first exponent is negative, the number of exponents if the whole sum is not negative |
| `DimensionEstimate` | fields `value` (least-squares slope) and `residual` (root mean square distance from the fitted line) |
| `correlation_dimension(points, low, high, count)` | `Result<DimensionEstimate>`; Grassberger and Procaccia: slope of log C(r) against log r |
| `box_counting_dimension(points, low, high, count)` | `Result<DimensionEstimate>`; slope of log N(e) against log 1/e, N the number of boxes of side e that hold a point |
| `delay_embedding(series, dimension, lag)` | `Result<std::vector<std::vector<double>>>`; the vectors (s[i], s[i + lag], ..., s[i + (dimension - 1) lag]) |
| `false_neighbour_fractions(series, max_dimension, lag, ratio = 15.0)` | `Result<std::vector<double>>`; for each dimension from 1, the share of nearest neighbours that move apart by more than `ratio` times their distance when one more coordinate is added |
| `zero_one_test(series)` | `Result<double>`; the correlation form of the 0-1 test |

## Errors

| Error | When |
| --- | --- |
| `domain_error` | bad input, too little data, or radii at which there is nothing to count |
| `undefined_value` | the orbit, or a tangent vector, stopped being finite or vanished |
| `not_converged` | one direction contracts 10^10 times more than another between two renormalisations: central differences do not have that many digits |
| `not_implemented` | a size beyond the stated limits (for example more than 8 states, 10^6 iterations, 10^7 steps, or `max_chaos_points` points) |

## Example

From `tests/chaos_tests.cpp`, where `Vec` is `std::vector<double>`. The delay embedding of
1, 2, 3, 4, 5 with dimension 2 and lag 2 gives the vectors (1, 3), (2, 4) and (3, 5):

```cpp
using Vec = std::vector<double>;

const auto e = delay_embedding(Vec{1, 2, 3, 4, 5}, 2, 2);
t.expect(e && *e == std::vector<Vec>({{1, 3}, {2, 4}, {3, 5}}), "vectors");
```
