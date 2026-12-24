# `nimblecas.riemann_theta` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/riemann_theta/riemann_theta.cppm` (interface) and `src/riemann_theta/riemann_theta.cpp`

The theta function of several variables (DLMF chapter 21). For a symmetric g by g matrix Omega whose
imaginary part is positive definite, and a vector z of g values, the sum is over all integer vectors n:

    theta[alpha, beta](z | Omega) = sum over n in Z^g of
        exp(2 pi i ((n + alpha) . Omega . (n + alpha) / 2 + (n + alpha) . (z + beta)))

The overload with a `ThetaCharacteristic` gives alpha and beta; the overload without one uses the zero
characteristic. The matrix Omega is given by rows,
with g^2 entries. Every function returns a `Result` and reports a `MathError` for an argument outside
its stated domain.

| Function | Definition | Domain |
|---|---|---|
| `riemann_theta(z, omega)` | theta(z \| Omega) with zero characteristic | g = 1 .. 6; Omega symmetric with Im Omega positive definite |
| `riemann_theta(z, omega, characteristic)` | theta[alpha, beta](z \| Omega), with `ThetaCharacteristic` holding alpha and beta | as above |
| `scaled_riemann_theta(z, omega)` | exp(-pi Im z . (Im Omega)^-1 . Im z) theta(z \| Omega), which is bounded in z (21.2.2) | as above |

Each sum is taken over the lattice points in the ellipsoid that matter, with 512 bits. A sum below 2^-380
of its largest term is reported as 0. That happens where the terms cancel in pairs.

## Limits and accuracy

The checks are for g = 1, 2 and 3, against mpmath 1.3 at 40 digits or more, on 60 points, and the worst
relative error of the modulus is 1.5e-16. For g = 4 the check uses a diagonal Omega only. g = 5 and g = 6
are not checked.

Each function is not_implemented when g is above 6, when an entry of Omega, z or the characteristic is above 1e12, or when the
ellipsoid has more than 200000 points. An imaginary part near singular gives the last case.

## Errors

| Error | When |
|---|---|
| `domain_error` | the sizes of z and Omega do not agree, g = 0, a value is not finite, Omega is not symmetric, or Im Omega is not positive definite |
| `overflow` | the modulus is above the range of double |
| `not_implemented` | g above 6, an entry above 1e12, or an ellipsoid with more than 200000 points |

## Example

From `tests/riemann_theta_tests.cpp` (function `direct_sums`, with the constants `kZ` and `kOmega` above it):
the test checks `riemann_theta(kZ, kOmega)` against 0.9957784847473150424 + 0.17364529815622626216 i to a
relative error of 4e-16 of the modulus.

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

const std::vector<Complex> kZ{{0.25, 0.5}, {-0.75, 0.125}};
const std::vector<Complex> kOmega{{0.5, 1.0}, {0.25, -0.25}, {0.25, -0.25}, {-1.0, 0.75}};
near(t, riemann_theta(kZ, kOmega), {0.9957784847473150424, 0.17364529815622626216}, "two variables");
```

The value is 0.9957784847473150424 + 0.17364529815622626216 i.
