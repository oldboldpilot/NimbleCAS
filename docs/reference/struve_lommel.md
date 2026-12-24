# `nimblecas.struve_lommel` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/struve_lommel/struve_lommel.cppm`

The Struve functions K and M, the Lommel functions s and S, and the Anger-Weber function A (DLMF chapter 11). The orders and the argument are complex. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

The values come from power series and asymptotic series, computed in 512-bit arithmetic with an error bound, and rounded to double at the end. Each function is the principal branch, cut along (-inf, 0]. On the cut the values are taken from above it.

| Function | Definition | Domain |
|---|---|---|
| `struve_k(nu, z)` | K_nu(z) = H_nu(z) - Y_nu(z), DLMF 11.2.5 | z is not 0 |
| `struve_m(nu, z)` | M_nu(z) = L_nu(z) - I_nu(z), DLMF 11.2.6 | z = 0 only where M is finite there |
| `lommel_s(mu, nu, z)` | s_(mu, nu)(z), the series of DLMF 11.9.3 | poles where mu + nu or mu - nu is -1, -3, ... |
| `lommel_second(mu, nu, z)` | S_(mu, nu)(z), DLMF 11.9.5 | z is not 0; entire in mu and nu |
| `anger_weber_a(nu, z)` | A_nu(z) = (1 / pi) integral from 0 to infinity of exp(-nu t - z sinh t) dt, DLMF 11.10.4 | any finite nu; continued from Re z > 0 to the cut plane; at z = 0 only for Re nu > 0, where it is 1 / (pi nu) |

## Relation to `nimblecas.special`

The module `nimblecas.special` has the Struve functions H and L, the Anger function J and the Weber function E of real order, in double precision.

This module covers complex orders and a complex argument. It also has the Struve function K and M, the Lommel functions s and S, and the Anger-Weber function A. These are not in `nimblecas.special`.

## Limits and accuracy

Compared with mpmath 1.3 at 40 to 70 digits, at random points, the worst relative error of the modulus of a result is 1.5e-16. The points cover arguments with |z| up to 900, and orders up to 12 in modulus.

The accuracy is measured relative to the modulus of the result, so a value near zero is judged against its own size.

Where the function cannot reach the bits it needs, it refuses rather than give a poor value. That happens for orders or arguments beyond some hundreds. For S near the imaginary axis, with 50 < |z| < 80, it also refuses when mu + nu or mu - nu is -1, -3, ...

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; or a pole, such as z = 0 where a function is infinite; or the pole of `lommel_s` where mu + nu or mu - nu is -1, -3, ... |
| `overflow` | the modulus is above the range of double. Below the range the value is 0 |
| `not_implemented` | too few bits are certain, for orders or arguments beyond some hundreds, or the case of `lommel_second` near the imaginary axis given under Limits |

## Example

From `tests/struve_lommel_tests.cpp`: `struve_k(0.5, 2.0)` equals sqrt(1 / pi). The test checks it to a relative error of 4e-16. The same file checks that `lommel_second(1.0, 0.0, 3.0)` is exactly 1.

The line from `special_values` in `tests/struve_lommel_tests.cpp`, which checks the value above:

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

    near(t, struve_k(0.5, 2.0), std::sqrt(1.0 / std::numbers::pi), "K_(1/2)");
```

## Tests

`tests/struve_lommel_tests.cpp` has five suites: the Struve functions, the Lommel functions, the Anger-Weber function, special values, and refusals. The reference values come from mpmath with 60 digits. A value is accepted when its error is at most 4e-16 relative to the modulus. The special-values suite checks exact cases, such as K at order 1/2, and K at order -1/2, which is zero.

The fuzz harness `tests/fuzz/struve_lommel_fuzz.cpp` checks identities instead of fixed values. These are the recurrences of DLMF chapter 11, the symmetry of s and S in nu, and the integral 11.10.4. Each identity is checked against the size of its largest term.
