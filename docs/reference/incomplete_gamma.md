# `nimblecas.incomplete_gamma` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/incomplete_gamma/incomplete_gamma.cppm`

The incomplete gamma and beta functions, the generalized exponential integral, the generalized sine and cosine integrals, the sine and cosine integrals with their auxiliary functions (DLMF chapters 6 and 8). The parameters and the argument are complex. Every function returns a `Result` and reports a `MathError` for an argument outside its domain. The one exception is `ball_upper_gamma`, which returns a `WideBall` (see below).

The values are built from Olver's M and F and from Tricomi's U, which come from `nimblecas.hypergeometric_functions`. They are computed in 512-bit arithmetic with an error bound, and the result is rounded to double only at the end. Powers and logarithms are principal. The cut along (-inf, 0] takes the values from above it.

| Function | Definition | Domain |
|---|---|---|
| `lower_incomplete_gamma(a, z)` | gamma(a, z) = integral from 0 to z of t^(a-1) exp(-t) dt, DLMF 8.2.1 | any finite z; a is not 0, -1, -2, ... (these are poles) |
| `upper_incomplete_gamma(a, z)` | Gamma(a, z) = integral from z to infinity of t^(a-1) exp(-t) dt, DLMF 8.2.2 | any finite a and z; principal branch. At z = 0 it needs Re(a) > 0, and then it is Gamma(a) |
| `incomplete_gamma_star(a, z)` | gamma*(a, z) = z^(-a) gamma(a, z) / Gamma(a), DLMF 8.2.6 | any finite a and z; entire in both, no pole |
| `incomplete_beta(a, b, x)` | B_x(a, b) = integral from 0 to x of t^(a-1) (1-t)^(b-1) dt, DLMF 8.17.1 | a is not 0, -1, -2, ...; for x above 1 the values are from below that cut |
| `generalized_exponential_integral(p, z)` | E_p(z) = z^(p-1) Gamma(1-p, z), DLMF 8.19.1 | any finite p and z. At z = 0 it needs Re(p) > 1, and then it is 1 / (p - 1) |
| `generalized_sine_integral(a, z)` | Si(a, z) = integral from 0 to z of t^(a-1) sin t dt, DLMF 8.21.4 | any finite z; a is not -1, -3, ... (these are poles) |
| `generalized_cosine_integral(a, z)` | Ci(a, z) = integral from 0 to z of t^(a-1) cos t dt, DLMF 8.21.5 | any finite z; a is not 0, -2, ... (these are poles) |
| `sine_integral_tail(a, z)` | si(a, z) = Si(a, infinity) - Si(a, z), DLMF 8.21.6 | any finite a and z; entire in a. At z = 0 it needs Re(a) > 0 |
| `cosine_integral_tail(a, z)` | ci(a, z), the same integral of cos t from z to infinity, DLMF 8.21.7 | any finite a and z; entire in a. At z = 0 it needs Re(a) > 0 |
| `entire_exponential_integral(z)` | Ein(z) = integral from 0 to z of (1 - exp(-t)) / t dt, DLMF 6.2.3 | any finite z; entire |
| `entire_cosine_integral(z)` | Cin(z) = integral from 0 to z of (1 - cos t) / t dt, DLMF 6.2.12 | any finite z; entire |
| `shifted_sine_integral(z)` | si(z) = Si(z) - pi / 2, DLMF 6.2.10 | any finite z; entire. At z = 0 it is -pi / 2 |
| `sine_integral_f(z)` | f(z) = integral from 0 to infinity of sin t / (t + z) dt, DLMF 6.2.17 and 6.7.13 | any finite z except 0 |
| `sine_integral_g(z)` | g(z) = integral from 0 to infinity of cos t / (t + z) dt, DLMF 6.2.18 and 6.7.13 | any finite z except 0 |

The poles of `lower_incomplete_gamma`, `incomplete_beta`, `generalized_sine_integral` and `generalized_cosine_integral` are the points listed in the domain column. They are reported as `domain_error`, not as a value of infinity.

## Numbers with an error bound: `ball_upper_gamma`

This part is for other modules that need the value as a building block. `ball_upper_gamma(a, z)` returns Gamma(a, z) as a `WideBall`, which is a 512-bit number together with a bound on its error. The true value differs from the stored value by less than the bound. The function is the same as `upper_incomplete_gamma`, before rounding. A `WideBall` can carry a failure, such as an overflow, and that failure is kept through later operations. Its `rounded()` method gives the final `Result`.

## Relation to `nimblecas.special`

The module `nimblecas.special` has the real functions P and Q, the incomplete beta I_x, the exponential integral E_n for integer n, the sine and cosine integrals Si and Ci, the Fresnel integrals C and S, and the Voigt profile. It gives them for real arguments in double precision.

This module covers the same kind of functions with complex parameters and a complex argument. It also has the generalized forms, with a general parameter a, p or b, and the auxiliary functions f and g. Those are not in `nimblecas.special`.

## Limits and accuracy

Compared with mpmath 1.3 at 40 to 70 digits, at random points, the values agree well. The points include parameters up to 15 in modulus, with integers, half-integers and nearly integers included, and arguments with |z| up to 900. The worst relative error of the modulus of a result is 1.5e-16.

The accuracy is measured relative to the modulus of the result, so a result that is close to zero is judged against its own size.

Where the function cannot reach the bits it needs, it refuses rather than give a poor value. That happens for very large parameters or arguments, and for values that are cancelled almost completely by their terms.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; a pole is hit, such as a = -1 in `lower_incomplete_gamma`; z = 0 for `upper_incomplete_gamma` with Re(a) <= 0, or for the tails with Re(a) <= 0; z = 0 for `sine_integral_f` or `sine_integral_g`; or the parameter of `generalized_exponential_integral` is at most 1 at z = 0 |
| `overflow` | the modulus is above the range of double. Below the range the value is 0 |
| `not_implemented` | too few bits are certain, which happens for very large parameters or arguments, such as `lower_incomplete_gamma(1e8, 1e8)` |

## Example

From `tests/incomplete_gamma_tests.cpp` (function `gamma`): the test checks `lower_incomplete_gamma({0.5, 0.0}, {2.0, 0.0})`
against 1.691806732945198337 to a relative error of 4e-16 of the modulus.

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

near(t, lower_incomplete_gamma({0.5, 0.0}, {2.0, 0.0}), 1.691806732945198337, "lower_incomplete_gamma");
```

The value is 1.691806732945198337. The test `special_values` also checks that `incomplete_gamma_star(-2.0, 3.0)` is exactly 9, since gamma*(-n, z) = z^n:

```cpp
using Complex = std::complex<double>;

t.expect(incomplete_gamma_star(-2.0, 3.0) == Complex{9.0} && incomplete_gamma_star(0.0, 7.0) == Complex{1.0}, "gamma*(-n, z) = z^n");
```

## Tests

`tests/incomplete_gamma_tests.cpp` has seven suites: gamma, beta, exponential integrals, sine and cosine integrals, auxiliary functions, special values, and refusals. The reference values come from mpmath with 60 digits, computed by other formulas as well. A value is accepted when its error is at most 4e-16 relative to the modulus. The special-values suite checks exact cases, such as Gamma(1, z) = exp(-z), and the values on the two sides of the cut. The refusals suite checks the domain_error, overflow and not_implemented cases in the table above.

The fuzz harness `tests/fuzz/incomplete_gamma_fuzz.cpp` checks identities instead of fixed values. These are the recurrences and connection formulas of DLMF chapters 6 and 8, such as the split of the gamma function into its lower and upper parts, the sum of the Si and si parts, and the relation between f, g and the exponential integral. The arguments are multiples of 1/64, so that the shifts by one are exact. Each identity is compared against the size of its largest term.
