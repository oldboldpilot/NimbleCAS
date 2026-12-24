# `nimblecas.theta_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/theta_functions/theta_functions.cppm` (interface) and `src/theta_functions/theta_functions.cpp`

The theta functions of Jacobi for a complex argument and a complex lattice parameter, with their
derivatives in z, and the theta functions of Neville (DLMF chapter 20). The nome is q = exp(i pi tau),
and the period in z is 2 pi. Every function except `wide_theta` returns a `Result` and reports a
`MathError` for an argument outside its stated domain.

| Function | Definition | Domain |
|---|---|---|
| `complex_theta(j, z, tau, derivative)` | theta_j(z \| tau), j = 1 .. 4, with the derivative of the given order in z (0 is the function) | Im tau > 0; derivative order at most 12 |
| `complex_theta_nome(j, z, q, derivative)` | theta_j(z \| tau) with the nome q = exp(i pi tau), \|q\| < 1 | \|q\| < 1; the root q^(1/4) is the principal one |
| `neville_theta(kind, z, tau)` | theta_s, theta_c, theta_d or theta_n of DLMF 20.1, given by `NevilleKind` | the quotients of two of them are the Jacobi functions |
| `wide_theta(j, z, tau, order)` | f^(k)(z) / k! for k = 0 .. order, with 512 bits | for other modules; empty when j or the order is out of range or Im tau <= 0 |
| `rounded_or_overflow(v)` | rounds a `WideComplex` to `std::complex<double>` | for other modules; an undefined value becomes `overflow` |

The sums are taken with 512 bits. The argument tau is first moved by modular transformations to
|Re tau| <= 1/2 and |tau| >= 1, so the cost does not grow as Im tau goes to 0.

## Limits and accuracy

Measured against mpmath 1.3 at 40 digits or more, on about 1300 points with 0.004 < Im tau < 16 and
derivatives to order 12, the worst relative error of the modulus is 1.5e-16.

`complex_theta` is not_implemented when |z| or |tau| is above 1e15, when Im tau is below 1e-15, or when
the derivative order is above 12.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite, j is outside 1 .. 4, Im tau <= 0, or \|q\| >= 1 in `complex_theta_nome` |
| `overflow` | the modulus is above the range of double; below the range the value is 0 |
| `not_implemented` | \|z\| or \|tau\| above 1e15, Im tau below 1e-15, or a derivative of order above 12 |

## Example

From `tests/theta_functions_tests.cpp` (function `jacobi`): the test checks `complex_theta(1, {0.5, 0.25}, {0.3, 0.8}, 0)`
against 0.4628799737607966566 + 0.345670704855373794 i to a relative error of 4e-16 of the modulus.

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

near(t, complex_theta(1, {0.5, 0.25}, {0.3, 0.8}, 0), {0.4628799737607966566, 0.345670704855373794}, "complex_theta");
```

The value is 0.4628799737607966566 + 0.345670704855373794 i.
