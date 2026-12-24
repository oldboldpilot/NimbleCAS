# `nimblecas.wide_linear_ode` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/wide_linear_ode/wide_linear_ode.cppm`

Analytic continuation of the solutions of `P(z) w'' + Q(z) w' + R(z) w = 0`, with polynomial coefficients, by Taylor series in 512-bit arithmetic. The module is for the functions that DLMF defines by such an equation, in chapters 28 to 31. The coefficients are given as vectors from the constant term up. The solution is given by its value and derivative at a starting point, and it is continued along the straight line to an end point. Values are returned as balls: a value together with an error bound. The function returns a `Result` and reports a `MathError` for an argument outside its domain.

| Name | Signature | Meaning |
|---|---|---|
| `WideLinearOde` | `struct WideLinearOde { std::vector<WideComplex> p; std::vector<WideComplex> q; std::vector<WideComplex> r; std::vector<WideComplex> singular; }` | the coefficients P, Q and R, from the constant term up, and the singular points |
| `BallJet` | `struct BallJet { WideBall value; WideBall derivative; }` | a value and a derivative, each as a ball |
| `ode_continued` | `auto ode_continued(const WideLinearOde& ode, const WideComplex& from, const BallJet& start, const WideComplex& to, double longest) -> Result<BallJet>` | the solution with the value and derivative `start` at `from`, continued along the straight line to `to`; no step is longer than `longest` |

## Limits and accuracy

The zeros of P are the singular points, and the caller knows them. The module does not find them.

`longest` should be of the order of the distance in which a solution changes by a factor of e^30.

The errors of the result include the growth of the error of the start by the transfer matrices. A failure of the start is kept.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is undefined; P is empty; `longest` is not positive; a singular point lies on the line, to 480 bits |
| `not_implemented` | more than 250 steps are needed, because a singular point is close to the line or because the end is far away |

## Example

From `tests/wide_linear_ode_tests.cpp`: for w'' = w, the solution with w(0) = 1 and w'(0) = 1 is exp(z). The test continues it to 20 - 30i with steps of at most 10.0, and checks the value and the derivative against exp at that point, to 400 bits.

```cpp
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.wide_linear_ode;
import nimblecas.hypergeometric_functions;

// w'' = w: P = 1, Q = 0, R = -1, and no singular point.
const nimblecas::WideLinearOde growth{{nimblecas::WideComplex{nimblecas::WideReal{1.0}}}, {}, {nimblecas::WideComplex{nimblecas::WideReal{-1.0}}}, {}};
const auto far = nimblecas::ode_continued(growth,
                                          nimblecas::WideComplex{nimblecas::WideReal{0.0}},
                                          nimblecas::BallJet{nimblecas::WideBall{1.0}, nimblecas::WideBall{1.0}},
                                          nimblecas::WideComplex{nimblecas::WideReal{20.0}, nimblecas::WideReal{-30.0}},
                                          10.0);  // Result<BallJet>; far->value is exp(20 - 30i)
```

## Tests

`tests/wide_linear_ode_tests.cpp` checks equations with solutions in closed form: w'' = w, for which the solution is exp(z) and the recessive solution exp(-z) is also checked; z^2 w'' + z w' - w / 9 = 0, whose solution is z^(1/3) continued above the branch point; and the Legendre equation near its singular point at 1. It checks that the error of the result grows with the solution, that a continuation with no step returns the start, and the refusals.

The fuzz harness `tests/fuzz/wide_linear_ode_fuzz.cpp` checks, on random equations of the form `(z - s) w'' + (q0 + q1 z) w' + (r0 + r1 z) w = 0`, that continuing a solution to a point and back returns the start, that a detour around a singular point that does not separate the two points gives the same result, and that the Wronskian of two solutions agrees with Abel's identity. Each check is compared with the size of the values involved, within the error bounds of the balls.
