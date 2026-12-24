# `nimblecas.big_zeta` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/big_zeta/big_zeta.cppm`, `src/big_zeta/big_zeta.cpp`, `src/big_zeta/gamma.cpp`

The gamma function, its logarithm and derivatives, and the zeta functions of Hurwitz, Riemann and Dirichlet, for a complex argument with any number of digits and a proved bound of the error. Gamma and polygamma use Stirling's series with F. Johansson's remainder. Zeta functions use Euler and Maclaurin summation with Johansson's remainder from rigorous high-precision computation of the Hurwitz zeta function and its derivatives.

```cpp
import nimblecas.big_zeta;
```

## What is exact

Functions in `nimblecas::balls` compute once: the result holds the value for all numbers of the arguments. Functions in `nimblecas` take a number of bits and repeat with more bits until the error is below 2^-prec times the modulus of the value, or below 2^-(2 prec) where the value is that small.

## Method

Gamma and polygamma apply Stirling's series after a shift of the argument, with the remainder of Theorem 3.3 in F. Johansson, "Arbitrary-precision computation of the gamma function" (arXiv:2109.08392). Zeta functions use the summation of Euler and Maclaurin with the remainder of Theorem 1 in F. Johansson, "Rigorous high-precision computation of the Hurwitz zeta function and its derivatives" (arXiv:1309.2877).

## Limits

The precision is at most 10000 bits. log gamma and the polygamma functions reach to Re z = -20000. To the left of its pole at 0 log gamma is the analytic continuation from the right through the upper half plane onto the cut (-inf, 0]. An argument given as a ball bounds the accuracy of the result.

## API

### nimblecas::balls functions

| Function | Returns | Meaning |
|---|---|---|
| `log_gamma(a, z)` | `ComplexBall` | The logarithm of gamma, continuous but for the cut (-inf, 0] |
| `gamma(a, z)` | `ComplexBall` | The gamma function |
| `reciprocal_gamma(a, z)` | `ComplexBall` | The reciprocal of gamma(z), entire |
| `polygamma(a, m, z)` | `ComplexBall` | The m-th derivative of digamma, 0 ≤ m ≤ 1000 |
| `hurwitz_zeta_series(a, s, q, order, finite_part)` | `std::vector<ComplexBall>` | Coefficients of x^0 .. x^order in zeta(s + x, q); with finite_part those of zeta(s + x, q) − 1/(s + x − 1), also at s = 1; 0 ≤ order ≤ 200 |
| `zeta(a, s)` | `ComplexBall` | The Riemann zeta function |
| `dirichlet_eta(a, s)` | `ComplexBall` | The Dirichlet eta function, sum of (−1)^(n−1) n^−s |
| `dirichlet_beta(a, s)` | `ComplexBall` | The Dirichlet beta function, sum of (−1)^n (2n + 1)^−s |
| `dirichlet_l(a, s, chi)` | `ComplexBall` | The Dirichlet L-function for character chi |

### nimblecas functions

| Function | Returns | Meaning |
|---|---|---|
| `big_log_gamma(z, prec)` | `Result<ComplexBounded>` | The logarithm of gamma(z) with error bound |
| `big_gamma(z, prec)` | `Result<ComplexBounded>` | The gamma function with error bound |
| `big_polygamma(m, z, prec)` | `Result<ComplexBounded>` | The m-th derivative of digamma |
| `big_hurwitz_zeta(s, q, order, prec)` | `Result<ComplexBounded>` | The derivative of given order of Hurwitz zeta; order 0 is the function |
| `big_zeta(s, prec)` | `Result<ComplexBounded>` | The Riemann zeta function |
| `big_dirichlet_eta(s, prec)` | `Result<ComplexBounded>` | The Dirichlet eta function |
| `big_dirichlet_beta(s, prec)` | `Result<ComplexBounded>` | The Dirichlet beta function |
| `big_dirichlet_l(s, chi, prec)` | `Result<ComplexBounded>` | The Dirichlet L-function |
| `big_stieltjes(n, q, prec)` | `Result<ComplexBounded>` | The Stieltjes constant gamma_n(q); 0 ≤ n ≤ 200 |
| `to_precision(f, prec)` | `Result<ComplexBounded>` | Calls the `BallFunction` f with more and more bits until the error is as stated, for other modules |

## Errors

| Error | When |
|---|---|
| `domain_error` | A pole: gamma, log gamma and polygamma at 0, -1, -2, ..; a zeta function at s = 1, and L(1, chi) for a principal chi; q = 0, -1, ..; prec < 2, m < 0 and an order below 0; a malformed character |
| `not_implemented` | prec > 10000; m > 1000; an order above 200; log gamma and polygamma for Re z < -20000; an s or q so large that more than 100000 terms are needed |
| `not_converged` | An argument that is itself not known well enough, as a ball with a radius |
| `overflow` | A result with an exponent out of the range of `Ball` |

## Example

```cpp
import nimblecas.big_complex;

using balls::complex_ball;
// zeta(1/2 + 14 i) and the derivative of zeta at -1, with 160 bits.
const auto zeta = big_zeta(complex_ball({0.5, 14.0}), 160).transform([](const balls::ComplexBounded& v) { return v.re.to_string(45); });
const auto derivative = big_hurwitz_zeta(complex_ball(-1), complex_ball(1), 1, 160).transform([](const balls::ComplexBounded& v) { return v.re.to_double(); });
// derivative is -0.16542114370045092..
```
