# `nimblecas.error_integrals` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/error_integrals/error_integrals.cppm`

The integrals related to the error function (DLMF chapter 7): the repeated integrals of erfc, the Fresnel integral F and its auxiliary functions f and g, the Goodwin and Staton integral G, and the functions U and V of Voigt. The first four take a complex argument. The Voigt functions take real arguments. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

The values are formed from Kummer's M and Tricomi's U, which come from `nimblecas.hypergeometric_functions`. They are computed in 512-bit arithmetic with an error bound, and the result is rounded to double only at the end. The cut of the Goodwin and Staton function along (-inf, 0] takes the values from above it.

| Function | Definition | Domain |
|---|---|---|
| `repeated_erfc(n, z)` | i^n erfc(z) = integral from z to infinity of i^(n-1) erfc(t) dt, DLMF 7.18.1 and 7.18.2. For n = -1 it is 2 exp(-z^2) / sqrt(pi), and for n = 0 it is erfc(z) | any finite z; n is an integer at least -1. For n below -1 it is a `domain_error` |
| `fresnel_f(z)` | F(z) = integral from z to infinity of exp(pi i t^2 / 2) dt, DLMF 7.2.6 | any finite z; entire |
| `fresnel_auxiliary_f(z)` | f(z), DLMF 7.2.10. With g(z) it gives the Fresnel integrals C and S: C = 1/2 + f sin(pi z^2 / 2) - g cos(pi z^2 / 2), and S = 1/2 - f cos(pi z^2 / 2) - g sin(pi z^2 / 2) | any finite z; entire. At z = 0 it is 1/2 |
| `fresnel_auxiliary_g(z)` | g(z), DLMF 7.2.11, with the formulas given for f | any finite z; entire. At z = 0 it is 1/2 |
| `goodwin_staton(z)` | G(z) = integral from 0 to infinity of exp(-t^2) / (t + z) dt, DLMF 7.2.12 | any finite z except 0. The cut is along (-inf, 0], and the values are those from above it |
| `voigt_u(x, t)` | U(x, t) = (4 pi t)^(-1/2) times the integral over all y of exp(-(x-y)^2 / (4t)) / (1 + y^2), DLMF 7.19.1 | x finite; t finite and at least 0. At t = 0 it is 1 / (1 + x^2) |
| `voigt_v(x, t)` | V(x, t), the same with y / (1 + y^2) in place of 1 / (1 + y^2), DLMF 7.19.2 | x finite; t finite and at least 0. At t = 0 it is x / (1 + x^2) |

## Relation to `nimblecas.special`

The module `nimblecas.special` has the Fresnel integrals C and S and the Voigt profile, in double precision and for real arguments.

This module gives the complex Fresnel integral F, and the auxiliary functions f and g. The table gives the formulas that express C and S through f and g. The module also has the repeated integrals of erfc, the Goodwin and Staton function G, and the functions U and V, which are the two parts used to build the Voigt profile. These are for complex arguments where the table allows it.

## Limits and accuracy

Compared with mpmath 1.3 at 40 to 70 digits, at random points, the values agree well. The points include arguments with |z| up to 26, orders n up to 151, and values of t from 1e-6 to 1e6 for the Voigt functions. The worst relative error of the modulus of a result is 1.5e-16 (measurement conditions not stated).

The accuracy is measured relative to the modulus of the result, so a result that is close to zero is judged against its own size.

Where the function cannot reach the bits it needs, it refuses rather than give a poor value. That happens for large arguments, and for values that are cancelled almost completely by their terms.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; n is below -1 for `repeated_erfc`; z = 0 for `goodwin_staton`; t is below 0 for the Voigt functions |
| `overflow` | the modulus is above the range of double. Below the range the value is 0 |
| `not_implemented` | too few bits are certain, which happens for large arguments; or n is above 100 000 for `repeated_erfc` |

## Example

From `tests/error_integrals_tests.cpp`, in `erfc_integrals`:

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

    near(t, repeated_erfc(-1, {0.5, 0.0}), 0.8787825789354447941, "repeated_erfc");
```

The value that comes out is 0.8787825789354447941, to a relative error of 4e-16.

## Tests

`tests/error_integrals_tests.cpp` has six suites: repeated integrals, Fresnel, Goodwin-Staton, Voigt, special values, and refusals. The reference values come from mpmath with 60 digits, computed by other formulas as well. A value is accepted when its error is at most 4e-16 relative to the modulus. The special-values suite checks exact cases, such as the value at zero and the limits at t = 0, and the refusals suite checks the domain_error, overflow and not_implemented cases in the table above.

The fuzz harness `tests/fuzz/error_integrals_fuzz.cpp` checks identities instead of fixed values. It checks the recurrence of the repeated integrals, and erfc(z) + erfc(-z) = 2. It checks the relation between F and the auxiliary functions f and g, the jump of G across the real axis, and the Voigt functions against a numerical quadrature of their defining integrals. Each identity is compared against the size of its largest term.
