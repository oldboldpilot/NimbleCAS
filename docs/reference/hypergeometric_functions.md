# `nimblecas.hypergeometric_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/hypergeometric_functions/hypergeometric_functions.cppm`

The confluent hypergeometric functions of Kummer and Tricomi, the Gauss hypergeometric function, and the
general hypergeometric series pFq (DLMF chapters 13, 15 and 16.2). The parameters and the argument are
complex. The first three are given in the regularised forms of Olver, which are entire in the parameters,
so the functions can be used at integer and half-integer parameters without special cases. Every function
returns a `Result` and reports a `MathError` for an argument outside its stated domain, except the `ball_*`
functions and the `WideBall` members, which are described below.

The values are computed in 512-bit arithmetic with a bound on the error carried along each step. The
result is rounded to double only at the end. If too few of the bits are certain, the function refuses
with `not_implemented` rather than return a poor value.

| Function | Definition | Domain |
|---|---|---|
| `olver_m(a, b, z)` | M(a, b, z) = 1F1(a; b; z) / Gamma(b), DLMF 13.2.2 | any finite a, b, z; entire in a and b; no pole |
| `tricomi_u(a, b, z)` | U(a, b, z), DLMF 13.2.6 | any finite a, b, z; principal branch, with the cut on (-inf, 0] taken from above. At z = 0 it needs Re(b) < 1, or a a non-positive integer |
| `olver_f(a, b, c, z)` | F(a, b; c; z) = 2F1(a, b; c; z) / Gamma(c), DLMF 15.2.1 | any finite a, b, c, z; principal branch, with the cut on [1, inf) taken from below. At z = 1 the limit is given when Re(c - a - b) > 0 |
| `complex_hypergeom_pfq(a, b, z)` | pFq(a; b; z), DLMF 16.2.1 | a list of upper and lower parameters of any length; see the notes below the table |

The lower parameters of `olver_m` and `olver_f` may be non-positive integers: the regularised series then
starts at a later term, with no division by zero.

For `complex_hypergeom_pfq`, the series is summed when there are at most as many upper parameters as lower
ones, or one more when |z| is at most 0.95, or when some upper parameter is a non-positive integer and so
ends the series. With one more upper parameter and a larger |z| the function is continued analytically, with
the cut on [1, inf) taken from below: by its differential equation, by DLMF 16.8.8 for |z| above 4, and at
z = 1 as the limit, which exists when Re(sum of the lower - sum of the upper parameters) > 0. With two or more extra upper parameters and no series that ends, the call is a
`domain_error`. A lower parameter that is a non-positive integer is a `domain_error` unless an upper
parameter ends the series earlier.

## Numbers with an error bound: `WideBall` and the `ball_*` functions

This part is for other modules that need these values as building blocks.

A `WideBall` is a 512-bit number together with a bound on its error. The true value differs from the stored
value by less than 2^error. Every addition moves the error exponent up by one, and every product moves it
up by two. A long sum therefore loses bits, which is why long sums belong in one of the series functions
above, which add up their terms with a single bound at the end. A `WideBall` can also carry a failure,
such as an overflow, and that failure is kept through every later operation. Its `rounded()` method gives
the final `Result`.

The `ball_*` functions return a `WideBall`. The functions named `ball_olver_m`, `ball_tricomi_u`,
`ball_olver_f` and `ball_pfq` are the same as the four public functions, before rounding. The others,
such as `ball_exp`, `ball_log`, `ball_pow`, `ball_gamma`, `ball_reciprocal_gamma` and `ball_digamma`,
are elementary functions and Gamma-type functions of exact arguments. `ball_limit` takes the limit of a
formula that is 0 / 0 at a point, by averaging its values at two points very close to it.

### `WideBall` members and the remaining `ball_*` functions

| Name | Meaning |
| :--- | :--- |
| `WideBall::widened(error)` | The same value with the error bound raised to at least `error` (an exponent in powers of two), plus one step. An exact value stays exact unless `error` is also exact. |
| `WideBall::scaled(n)` | The value multiplied by 2^n. The error bound moves with it. |
| `WideBall::rounded_real()` | `Result<double>`: the real part of the value, rounded. |
| `WideBall::rounded()` | `Result<std::complex<double>>`: the value, rounded. |
| `WideBall::value()` | The stored 512-bit complex value. |
| `WideBall::error()` | The error exponent: the true value differs from the stored value by less than 2^error. |
| `WideBall::exponent()` | The exponent of the stored value. |
| `WideBall::bits()` | The certain bits; none after a failure. |
| `WideBall::failure()` | The `MathError` carried by the value, such as an overflow, or nothing. |
| `WideBall` constructors | From a `WideComplex` with an optional error, from a `double`, or from a `MathError`. |
| `+`, `-`, `*`, `/`, unary `-` | Arithmetic on balls. `/` is `domain_error` for an exact 0. |
| `ball_pi()` | A `WideBall` for pi. |
| `ball_sin_pi(z)` | A `WideBall` for sin(pi z). |
| `ball_real(z)`, `ball_imag(z)` | The real or imaginary part of a `WideBall`, as a `WideBall`. |
| `ball_regularized_pfq(a, b, c, z)` | The regularised series with one lower parameter in Olver's form. `domain_error` when a b_j is 0, -1, and so on. |
| `ball_asymptotic(a, x)` | The formal series sum (a_1)_n ... x^n / n! up to its smallest term or to 2^-300. Its error bound is 2^40 times the first term left out, so the caller must know the function differs from the series by less. |

## Relation to `nimblecas.special`

The module `nimblecas.special` has the functions 1F1, U, 2F1 and pFq, for real parameters, in double
precision. This module covers the same functions with complex parameters and a complex argument. It
also gives the regularised forms, which are the ones that stay well defined at integer parameters, and it
provides the `WideBall` type for callers that need more than a rounded double.

## Limits and accuracy

Compared with mpmath 1.3 at 40 to 70 digits, at about 3500 random points, the values agree well. The points
include parameters up to 12 in modulus, integer, half-integer and nearly integer parameters, and arguments
with |z| up to 900. The worst relative error of the modulus of a result is 1.5e-16.

The accuracy is measured relative to the modulus of the result, so a result that is close to zero is
judged against its own size.

A value with fewer than 56 certain bits is refused. A value that is smaller than its error is 0 when that
error is below 2^-200.

Where the function cannot reach the bits it needs, it refuses rather than give a poor value. That happens
for very large parameters or arguments, beyond a few hundreds in most directions, and for values that are
cancelled almost completely by their terms.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; a singularity is hit, such as z = 0 for `tricomi_u` with Re(b) >= 1, or z = 1 for `olver_f` or `complex_hypergeom_pfq` when the limit does not exist; a lower parameter is a non-positive integer for `complex_hypergeom_pfq` and no upper parameter ends the series; or there are two or more extra upper parameters and the series does not end |
| `overflow` | the modulus is above the range of double. Below the range the value is 0 |
| `not_implemented` | too many terms are needed, or too few bits are certain, which happens for very large parameters or arguments; or, for a pFq with one more upper parameter than lower ones and \|z\| above 0.95, there are more than 12 upper parameters, or z is not 1 but nearer to 1 than about 1e-35 |

## Example

From `tests/hypergeometric_functions_tests.cpp` (function `kummer`): the test checks `olver_m(0.5, 1.25, 2.0)`
against 3.059480829552447235 to a relative error of 4e-16 of the modulus.

```cpp
using Complex = std::complex<double>;

auto near(TestContext& t, const Result<Complex>& got, Complex want, std::string_view what, double tolerance = 4e-16) -> void {
    const Complex v = got.value_or(Complex{std::nan("")});
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {} + {} i, not {} + {} i", what, v.real(), v.imag(), want.real(), want.imag()));
}
[[maybe_unused]] auto near(TestContext& t, const Result<double>& got, double want, std::string_view what, double tolerance = 4e-16) -> void {
    const double v = got.value_or(std::nan(""));
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {}, not {}", what, v, want));
}

near(t, olver_m({0.5, 0.0}, {1.25, 0.0}, {2.0, 0.0}), 3.059480829552447235, "olver_m");
```

The value is 3.059480829552447235.

## Tests

`tests/hypergeometric_functions_tests.cpp` has eight suites: Kummer, Tricomi, Gauss, pFq, the continuation of pFq, elementary
cases, error bounds, and refusals. The reference values come from mpmath with 60 digits. A value is
accepted when its error is at most 4e-16 relative to the modulus. The elementary-cases suite checks exact
closed forms, such as the cases where a parameter makes the series end, and the values on the two sides of
the cut. The error-bounds suite checks the `WideBall` arithmetic. The refusals suite checks the
domain_error, overflow and not_implemented cases in the table above.

The fuzz harness `tests/fuzz/hypergeometric_functions_fuzz.cpp` checks identities from DLMF 13 and 15
instead of fixed values: contiguous relations in each parameter, Kummer's and Euler's transformations,
the Wronskian, and the reflection formula for Gamma. The continuation of 3F2 is checked by relations between
neighbouring parameters and against 2F1. The two sides of each identity are compared in the
error-bound arithmetic, and the difference has to lie within its own bound.
