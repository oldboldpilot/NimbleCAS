# `nimblecas.bessel_complex_order` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/bessel_complex_order/bessel_complex_order.cppm`

Bessel functions of complex order and complex argument (DLMF chapter 10): J, Y, I, K and the two Hankel functions. It also has the spherical function i_n^(2), and Kelvin's functions of real order. Every function in the table returns a `Result` and reports a `MathError` for an argument outside its domain. The order and the argument are complex, except for the Kelvin functions, which take real values.

The values come from power series and from Tricomi's U, computed in 512-bit arithmetic with an error bound, and rounded to double at the end. Each function is the principal branch, cut along (-inf, 0]. On the cut the values are taken from above it.

| Function | Definition | Domain |
|---|---|---|
| `bessel_j_of_order(nu, z)` | J_nu(z), the Bessel function of the first kind | any finite nu; z = 0 only where J is finite there (Re nu > 0, or an integer) |
| `bessel_y_of_order(nu, z)` | Y_nu(z), the Bessel function of the second kind | any finite nu; z is not 0 |
| `bessel_i_of_order(nu, z)` | I_nu(z), the modified Bessel function of the first kind | as for J |
| `bessel_k_of_order(nu, z)` | K_nu(z), the modified Bessel function of the second kind | any finite nu; z is not 0 |
| `hankel_1_of_order(nu, z)` | H^(1)_nu(z), the first Hankel function | any finite nu; z is not 0 |
| `hankel_2_of_order(nu, z)` | H^(2)_nu(z), the second Hankel function | any finite nu; z is not 0 |
| `spherical_bessel_i2(n, z)` | i_n^(2)(z) = sqrt(pi / (2z)) I_(-n-1/2)(z), DLMF 10.47.8 | integer n >= 0; z is not 0 |
| `kelvin_ber_of_order(nu, x)` | ber_nu x, the real part of J_nu(x exp(3 pi i / 4)), DLMF 10.61.1 | real nu; x >= 0 |
| `kelvin_bei_of_order(nu, x)` | bei_nu x, the imaginary part of the same, DLMF 10.61.1 | real nu; x >= 0 |
| `kelvin_ker_of_order(nu, x)` | ker_nu x, the real part of exp(-nu pi i / 2) K_nu(x exp(pi i / 4)), DLMF 10.61.2 | real nu; x is above 0 |
| `kelvin_kei_of_order(nu, x)` | kei_nu x, the imaginary part of the same, DLMF 10.61.2 | real nu; x is above 0 |

The Kelvin functions are the real and imaginary parts of the two expressions in the table. Each one is returned on its own, and its relative error is that of that one function.

## Numbers with an error bound: the `ball_` functions

For other modules that need a value as a building block, there are six functions named `ball_bessel_j`, `ball_bessel_y`, `ball_bessel_i`, `ball_bessel_k`, `ball_hankel_1` and `ball_hankel_2`. Each takes two `WideComplex` values and returns a `WideBall`. A `WideBall` is a 512-bit number with a bound on its error. The stored value differs from the true value by less than that bound. Its `rounded()` method gives the final `Result`.

## Relation to `nimblecas.special`

The module `nimblecas.special` has Bessel functions of real order, the Kelvin functions of order 0, and the Struve, Anger, Weber, Airy and parabolic cylinder functions, all in double precision. For real order it is faster.

This module covers complex order and complex argument. It also has the spherical function i_n^(2) and the Kelvin functions of real order, where `nimblecas.special` has only order 0.

## Limits and accuracy

Compared with mpmath 1.3 at 40 to 70 digits, at random points, the worst relative error of the modulus of a result is 1.5e-16. The points cover orders up to 40 in modulus, and arguments with |z| up to 900.

The accuracy is measured relative to the modulus of the result, so a value near zero is judged against its own size.

Where the function cannot reach the bits it needs, it refuses rather than give a poor value. That happens for orders or arguments beyond some hundreds.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; or z = 0 is the singularity of the function, such as Y, K, H1 and H2 at 0; or n < 0 for i_n^(2) |
| `overflow` | the modulus is above the range of double. Below the range the value is 0 |
| `not_implemented` | too few bits are certain, for orders or arguments beyond some hundreds; and for `spherical_bessel_i2`, n above 100 000 |

## Example

From `tests/bessel_complex_order_tests.cpp`: `bessel_j_of_order({0.5, 1.0}, {2.0, -1.0})` is 2.771908252026087092 + 1.111196031617690373 i. The test checks it to a relative error of 4e-16. The same file checks that J at order 1/2 equals sin(z) / sqrt(pi) at z = 2.

The line from `bessel_j` in `tests/bessel_complex_order_tests.cpp`, which checks the value above:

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

    near(t, bessel_j_of_order({0.5, 1.0}, {2.0, -1.0}), {2.771908252026087092, 1.111196031617690373}, "bessel_j_of_order");
```

## Tests

`tests/bessel_complex_order_tests.cpp` has ten suites: J, Y, I, K, the two Hankel functions, i_n^(2), the Kelvin functions, special values, and refusals. The reference values come from mpmath with 60 digits. A value is accepted when its error is at most 4e-16 relative to the modulus. The special-values suite checks exact cases, such as order 1/2, and the values on both sides of the cut. The refusals suite checks the errors in the table above.

The fuzz harness `tests/fuzz/bessel_complex_order_fuzz.cpp` checks identities instead of fixed values. These are the recurrences, the Wronskians and the connection formulas of DLMF chapter 10, and they are checked against the size of their largest term.
