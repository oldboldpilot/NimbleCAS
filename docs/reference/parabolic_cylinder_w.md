# `nimblecas.parabolic_cylinder_w` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/parabolic_cylinder_w/parabolic_cylinder_w.cppm`

The real parabolic cylinder functions W(a, x) and the function U-bar(a, x) (DLMF chapter 12.14 and 12.2(vi)). All arguments and results are real. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

The values come from Kummer's functions, computed in 512-bit arithmetic with an error bound, and rounded to double at the end. The accuracy holds near the zeros of the functions too.

| Function | Definition | Domain |
|---|---|---|
| `parabolic_cylinder_w(a, x)` | W(a, x), the solution of w'' + (x^2 / 4 - a) w = 0 with W(a, 0) = 2^(-3/4) \|Gamma(1/4 + ia/2) / Gamma(3/4 + ia/2)\|^(1/2) | any finite a and x |
| `parabolic_cylinder_w_prime(a, x)` | the derivative of W(a, x) in x, with W'(a, 0) = -2^(-1/4) \|Gamma(3/4 + ia/2) / Gamma(1/4 + ia/2)\|^(1/2) | any finite a and x |
| `parabolic_cylinder_u_bar(a, x)` | U-bar(a, x) = Gamma(1/2 - a) V(a, x), DLMF 12.2.21 | any finite x; poles at a = 1/2, 3/2, ... |

The poles of `parabolic_cylinder_u_bar` are the values of a listed in the domain column. They are reported as `domain_error`, not as a value of infinity.

## Relation to `nimblecas.special`

The module `nimblecas.special` has the parabolic cylinder functions U, V and D, in double precision, for real arguments.

This module adds the function W(a, x), and the function U-bar, which is U-bar = Gamma(1/2 - a) V. Neither is in `nimblecas.special`.

## Limits and accuracy

Compared with mpmath 1.3 at 40 to 70 digits, at random points, the worst relative error of the modulus of a result is 1.5e-16. The points cover |a| up to 30 and |x| up to 40.

The accuracy is measured relative to the modulus of the result, so a value near zero is judged against its own size.

Where the function cannot reach the bits it needs, it refuses rather than give a poor value. For large arguments, where W is recessive, the certain bits end at about sqrt(a) x = 170.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; or a pole of `parabolic_cylinder_u_bar`, at a = 1/2, 3/2, ... |
| `overflow` | the modulus is above the range of double. Below the range the value is 0 |
| `not_implemented` | too few bits are certain, for large arguments, as in the note on limits above |

## Example

From `tests/parabolic_cylinder_w_tests.cpp`: `parabolic_cylinder_w(0.0, 0.0)` is 1.022765672113168672. The test checks it to a relative error of 4e-16. The same file checks that `parabolic_cylinder_u_bar(-0.5, 0.0)` is exactly 0, since that function is odd there.

The line from `w_function` in `tests/parabolic_cylinder_w_tests.cpp`, which checks the value above:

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

    near(t, parabolic_cylinder_w(0.0, 0.0), 1.022765672113168672, "parabolic_cylinder_w");
```

## Tests

`tests/parabolic_cylinder_w_tests.cpp` has three suites: W, U-bar, and refusals. The reference values come from mpmath with 60 digits. A value is accepted when its error is at most 4e-16 relative to the modulus. The refusals suite checks the domain errors, the overflow, and the large-argument refusal.

The fuzz harness `tests/fuzz/parabolic_cylinder_w_fuzz.cpp` checks the Wronskian, the differential equation and the recurrence of DLMF chapter 12. Each identity is checked against the size of its largest term.
