# `nimblecas.scorer` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/scorer/scorer.cppm`

The functions of Scorer, Gi and Hi, and their derivatives, for a complex argument (DLMF chapter 9.12). Gi and Hi are the inhomogeneous Airy-type functions of Scorer. Each one is returned with its derivative. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

The differential equations are Gi'' - z Gi = -1/pi and Hi'' - z Hi = 1/pi. The function Bi is the sum Gi + Hi. All four functions are entire, so there is no cut and no pole.

The values come from a power series and an asymptotic series, computed in 512-bit arithmetic with an error bound, and rounded to double at the end.

| Function | Definition | Domain |
|---|---|---|
| `scorer_gi(z)` | Gi(z), the solution of Gi'' - z Gi = -1/pi with Gi + Hi = Bi | any finite z |
| `scorer_gi_prime(z)` | the derivative of Gi | any finite z |
| `scorer_hi(z)` | Hi(z), the solution of Hi'' - z Hi = 1/pi with Gi + Hi = Bi | any finite z |
| `scorer_hi_prime(z)` | the derivative of Hi | any finite z |

## Relation to `nimblecas.special`

The module `nimblecas.special` has the Airy functions Ai and Bi in double precision, for real and complex arguments. It does not have Scorer's functions Gi and Hi.

## Limits and accuracy

Compared with mpmath 1.3 at 40 to 70 digits, at random points, the worst relative error of the modulus of a result is 1.5e-16. The points cover arguments with |z| up to 60.

The accuracy is measured relative to the modulus of the result, so a value near zero is judged against its own size.

Where the function cannot reach the bits it needs, it refuses rather than give a poor value. That happens for very large arguments near the zeros.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite |
| `overflow` | the modulus is above the range of double. Below the range the value is 0 |
| `not_implemented` | too few bits are certain, for very large arguments near the zeros |

## Example

From `tests/scorer_tests.cpp`: `scorer_gi({0.0, 0.0})` is 0.2049755424820002451. The test checks it to a relative error of 4e-16. The same file checks that `scorer_hi(-1e9)` is close to 1e-9 / pi, which is the leading term of the asymptotic series there.

The line from `scorer_gi_values` in `tests/scorer_tests.cpp`, which checks the value above:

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

    near(t, scorer_gi({0.0, 0.0}), 0.2049755424820002451, "scorer_gi");
```

## Tests

`tests/scorer_tests.cpp` has five suites: Gi, its derivative, Hi, its derivative, and refusals. The reference values come from mpmath with 60 digits. A value is accepted when its error is at most 4e-16 relative to the modulus. The refusals suite checks the domain error for a value that is not finite, the overflow at large positive arguments, and the asymptotic values at very large arguments.

The fuzz harness `tests/fuzz/scorer_fuzz.cpp` checks the differential equations, and it checks each derivative against a derivative found by Cauchy's integral on a circle around the point. Each check is compared against the size of its largest term.
