# `nimblecas.legendre_general` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/legendre_general/legendre_general.cppm`

The Ferrers functions P and Q, the associated Legendre functions P, Q and the bold Q of general degree and order (DLMF chapter 14.3), and the conical functions (DLMF 14.20). The degree and the order are complex. The Ferrers functions take a real x. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

The values come from Olver's hypergeometric function, computed in 512-bit arithmetic with an error bound, and rounded to double at the end. The Ferrers functions have the phase of DLMF. For integer order, P_l^m therefore has the factor (-1)^m.

| Function | Definition | Domain |
|---|---|---|
| `ferrers_p(nu, mu, x)` | the Ferrers function of the first kind, for -1 < x < 1 | -1 < x < 1 |
| `ferrers_q(nu, mu, x)` | the Ferrers function of the second kind, for -1 < x < 1 | -1 < x < 1; poles where nu + mu = -1, -2, ... |
| `legendre_p_general(nu, mu, z)` | P_nu^mu(z), DLMF 14.3.6 | principal branch in the plane cut along (-inf, 1] |
| `legendre_q_olver(nu, mu, z)` | Olver's function Q_nu^mu(z) exp(-mu pi i) / Gamma(nu + mu + 1), entire in nu and mu | principal branch in the plane cut along (-inf, 1] |
| `legendre_q_general(nu, mu, z)` | Q_nu^mu(z) itself, DLMF 14.3.10 | principal branch in the plane cut along (-inf, 1]; poles where nu + mu = -1, -2, ... |
| `conical_p(mu, tau, x)` | P_(-1/2 + i tau)^(-mu)(x), the conical function of real mu and tau | x > -1; for x above 1 it is DLMF 14.3.6, and at x = 1 it is the limit, which is infinite for mu < 0 other than -1, -2, ... |
| `conical_q(mu, tau, x)` | the hat Q of DLMF 14.20.2, the conical function of the second kind | -1 < x < 1 |

The poles of `ferrers_q` and `legendre_q_general` are the points listed in the domain column. They are reported as `domain_error`, not as a value of infinity.

## Relation to `nimblecas.special`

The module `nimblecas.special` has the Legendre functions of integer degree and order, in double precision. Its associated Legendre function P leaves out the factor (-1)^m that this module has for integer order. Anyone who compares the two must allow for that sign.

It also has Q_n of integer degree. This module covers complex degree and order, and the conical functions.

## Limits and accuracy

Compared with mpmath 1.3 at 40 to 70 digits, at random points, the worst relative error of the modulus of a result is 1.5e-16. The points cover degrees up to 15 in modulus, orders up to 10 in modulus, and arguments with |z| up to 100. For the Ferrers functions, x is taken to within 1e-9 of +1 or -1.

The accuracy is measured relative to the modulus of the result, so a value near zero is judged against its own size.

Where the function cannot reach the bits it needs, it refuses rather than give a poor value. That happens for degrees or orders beyond some hundreds.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite or is outside its domain; a pole, such as nu + mu = -1, -2, ... for the Q functions; a point on the cut for the associated functions; or x = 1 for `conical_p` with mu < 0 other than -1, -2, ... |
| `overflow` | the modulus is above the range of double. Below the range the value is 0 |
| `not_implemented` | too few bits are certain, for degrees or orders beyond some hundreds |

## Example

From `tests/legendre_general_tests.cpp`: `legendre_p_general({0.5, 0.0}, {0.25, 0.0}, {1.5, 0.0})` is 1.228092104091833788. The test checks it to a relative error of 4e-16. The same file checks that `ferrers_p(2.0, 0.0, 0.5)` is exactly -0.125, which is P_2(0.5) = (3 x^2 - 1) / 2.

The line from `associated` in `tests/legendre_general_tests.cpp`, which checks the first value above:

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

    near(t, legendre_p_general({0.5, 0.0}, {0.25, 0.0}, {1.5, 0.0}), 1.228092104091833788, "legendre_p_general");
```

## Tests

`tests/legendre_general_tests.cpp` has five suites: the Ferrers functions, the associated functions, the conical functions, special values, and refusals. The reference values come from mpmath with 60 digits. A value is accepted when its error is at most 4e-16 relative to the modulus. The special-values suite checks exact cases, such as P_2, P_1^1 and Q_0, and the values near the negative axis. The refusals suite checks the errors in the table above.

The fuzz harness `tests/fuzz/legendre_general_fuzz.cpp` checks identities instead of fixed values. These are the recurrences, the Wronskians and the connection formulas of DLMF chapter 14. Each identity is checked against the size of its largest term.
