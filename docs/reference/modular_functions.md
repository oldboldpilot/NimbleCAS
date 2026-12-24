# `nimblecas.modular_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/modular_functions/modular_functions.cppm` (interface) and `src/modular_functions/modular_functions.cpp`

The modular functions of DLMF 23.15: the elliptic modular function lambda, Klein's complete invariant
J, and Dedekind's eta function. The argument tau lies in the upper half plane. Every function returns a
`Result` and reports a `MathError` for an argument outside its stated domain.

| Function | Definition | Domain |
|---|---|---|
| `modular_lambda(tau)` | lambda = theta_2^4 / theta_3^4, which is the parameter m = k^2 with tau = i K' / K | Im tau > 0 |
| `klein_invariant(tau)` | J = g2^3 / (g2^3 - 27 g3^2); J(i) = 1, and 1728 J is the j-invariant | Im tau > 0 |
| `dedekind_eta(tau)` | eta = exp(i pi tau / 12) times the product of 1 - exp(2 i pi n tau) over n >= 1 | Im tau > 0 |

For J and eta the argument is first moved to |Re tau| <= 1/2 and |tau| >= 1 by the modular group. J is a
rational function of the theta functions at 0 there, and eta is Euler's pentagonal series times the
factor of the move. lambda is a quotient of theta functions at tau itself. All arithmetic has 512 bits.

## Limits and accuracy

Measured against mpmath 1.3 at 40 digits or more, on 300 points per function with 0.003 < Im tau < 20,
the worst relative error of the modulus is 1.5e-16.

Each function is not_implemented when |tau| is above 1e15 or Im tau is below 1e-15.

## Errors

| Error | When |
|---|---|
| `domain_error` | tau is not finite, or Im tau <= 0 |
| `overflow` | the modulus is above the range of double; below the range the value is 0 |
| `not_implemented` | \|tau\| above 1e15, or Im tau below 1e-15 |

## Example

From `tests/modular_functions_tests.cpp` (function `table`): the test checks `modular_lambda({0.3, 0.8})`
against 0.7660028750453566524 + 0.4097863252796356457 i to a relative error of 4e-16 of the modulus.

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

near(t, modular_lambda({0.3, 0.8}), {0.7660028750453566524, 0.4097863252796356457}, "modular_lambda");
```

The value is 0.7660028750453566524 + 0.4097863252796356457 i.
