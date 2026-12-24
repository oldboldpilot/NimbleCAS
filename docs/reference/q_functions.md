# `nimblecas.q_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/q_functions/q_functions.cppm`

The q-functions of DLMF chapter 17 for complex arguments: shifted factorials, q-gamma and q-beta, the
q-exponential and q-trigonometric functions, basic hypergeometric series, and Appell's q-series. Every
function returns a `Result` and reports a `MathError` for an argument outside its stated domain. The
parameter q is complex, except in `q_gamma`, `q_beta` and `q_bernoulli`, which take a real q.

The values are computed in 512-bit arithmetic and rounded to double. Products are taken factor by factor
until the factors are negligible. For |q| near 1 the product is taken through its logarithm instead. A
series is summed term by term while its largest term is tracked. A value with fewer than 60 certain bits
is refused as `not_implemented`; a finite sum whose terms cancel to less than its own tiny error is 0.

| Function | Definition | Domain |
|---|---|---|
| `q_pochhammer(a, q, n)` | (a; q)_n | any integer n and any q; (a; q)_(-n) = 1 / (a q^(-n); q)_n |
| `q_pochhammer_infinite(a, q)` | (a; q)_infinity | \|q\| < 1 |
| `q_gamma(z, q)` | Gamma_q(z) | 0 < q < 1; tends to Gamma(z) as q tends to 1, but q = 1 is not taken as that limit |
| `q_beta(a, b, q)` | Gamma_q(a) Gamma_q(b) / Gamma_q(a + b) | 0 < q < 1 |
| `q_bernoulli(n, x, q)` | the q-Bernoulli polynomial beta_n(x, q), DLMF 17.3.7, and B_n(x) at q = 1; it is a polynomial in q^x, whose coefficients `nimblecas.q_polynomials` gives | n >= 0, q > 0; n above 1000 is refused |
| `small_q_exponential(x, q)` | e_q(x) = 1 / ((1 - q) x; q)_infinity, DLMF 17.3 | \|q\| < 1; meromorphic in x; domain_error at the pole x = 1 / (1 - q) |
| `big_q_exponential(x, q)` | E_q(x) = (-(1 - q) x; q)_infinity, DLMF 17.3 | \|q\| < 1; entire in x |
| `small_q_sine(x, q)` | small q-sine, DLMF 17.3 | \|q\| < 1; meromorphic in x |
| `small_q_cosine(x, q)` | small q-cosine, DLMF 17.3 | \|q\| < 1; meromorphic in x |
| `big_q_sine(x, q)` | big q-sine, DLMF 17.3 | \|q\| < 1; entire in x |
| `big_q_cosine(x, q)` | big q-cosine, DLMF 17.3 | \|q\| < 1; entire in x |
| `basic_hypergeometric(a, b, q, z)` | r phi s (a; b; q, z), DLMF 17.4.1 | \|q\| != 1. For \|q\| < 1 and r = s + 1 also the continuation to \|z\| >= 1, with poles at z = q^(-k). For \|q\| > 1 the sum, or its continuation, when no parameter is 0 |
| `terminating_basic_hypergeometric(n, a, b, q, z)` | (r+1) phi s (q^(-n), a; b; q, z), a sum of n + 1 terms | n >= 0 (domain_error for n < 0); any q other than 0 |
| `bilateral_basic_hypergeometric(a, b, q, z)` | r psi s, DLMF 17.4.3 | 0 < \|q\| < 1 and r <= s. Where the series converges: \|b_1 ... b_s / (a_1 ... a_r)\| < \|z\|, and \|z\| < 1 when r = s |
| `q_appell_1(a, b, b2, c, q, x, y)` | Phi^(1), DLMF 17.4.5 | \|q\| < 1, \|x\| < 1, \|y\| < 1; a single sum |
| `q_appell_2(a, b, b2, c, c2, q, x, y)` | Phi^(2), DLMF 17.4.6 | \|q\| < 1, \|x\| < 1, \|y\| < 1; a double sum |
| `q_appell_3(a, a2, b, b2, c, q, x, y)` | Phi^(3), DLMF 17.4.7 | \|q\| < 1, \|x\| < 1, \|y\| < 1; a double sum |
| `q_appell_4(a, b, c, c2, q, x, y)` | Phi^(4), DLMF 17.4.8 | \|q\| < 1, \|x\| < 1, \|y\| < 1; a double sum |

## Limits and accuracy

Compared with the defining sums and products in mpmath 1.3 at 50 digits or more, the values agree to a
relative tolerance of 4e-15, relative to the modulus of the result (measurement conditions not stated). The
points have \|q\| up to 0.99, and \|x\|, \|y\| up to 0.7 for Appell's functions.

Values for q = 1 are not taken as limits, except in `q_bernoulli`. `q_gamma` and `q_beta` need 0 < q < 1. For
1 - q below 1e-4 they are computed from Gamma and an expansion in powers of log q, and are `not_implemented` when
(1 + \|z\|)(1 - q) is above 2. They are also refused for \|z\| above 1e6. The basic series need \|q\| != 1, and `q_pochhammer_infinite`
needs \|q\| < 1.

For \|x\| or \|y\| above 0.6 the Appell double sums are computed as sums of products of single series, up to
\|x\| and \|y\| near 1. They are `not_implemented` when \|q\| is above about 0.99 and \|x\| or \|y\| is large too.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite, a pole is hit exactly, a series has no value, or an argument is outside the stated domain, such as q = 1 for `q_gamma` |
| `overflow` | the modulus is above the range of double. Below the range the value is 0 |
| `not_implemented` | more than 300000 terms or factors are needed, as when \|q\| is near 1. Also too many digits cancel, a series diverges, or a range listed above is refused |

## Example

From `tests/q_functions_tests.cpp`, in `products`:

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

    near(t, q_gamma({0.5, 0.0}, 0.5), 1.572032725786323883, "q_gamma");
```

The value that comes out is 1.572032725786323883, to a relative error of 4e-16.

## Tests

`tests/q_functions_tests.cpp` has five suites: products, series, Appell, special values, and refusals.
A value is accepted when its error is at most 4e-16 relative to the modulus, unless the test gives a looser
tolerance: 1e-14 for Euler's function at q = exp(-pi), and 1e-4 for q_gamma near q = 1. The refusals suite checks
the domain_error and not_implemented cases in the table above.
