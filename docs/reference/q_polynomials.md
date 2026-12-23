# `nimblecas.q_polynomials` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/q_polynomials/q_polynomials.cppm`

Exact q-analysis over the rationals: q-binomial coefficients, terminating basic hypergeometric sums, the
q-derivative and q-antiderivative, and the orthogonal polynomials of the q-Hahn and Askey-Wilson classes
(DLMF 17.2, 17.3, 18.27, 18.28, 26.9). The inputs are `BigRational` values, and the polynomials are
`BigRationalPoly` values in x. Every function returns a `Result`. Every value is exact.

The polynomials use the normalisation of DLMF. A parameter q^alpha there is a parameter a here. The
q-factorials are built by products of 1 - a q^k. The polynomial families are built by their three-term
recurrences, or by a sum whose terms are formed from the ratios of consecutive terms. Each step is done in
exact rational arithmetic.

| Function | Definition | Domain |
|---|---|---|
| `exact_q_pochhammer(a, q, n)` | (a; q)_n | \|n\| <= 200; (a; q)_(-n) = 1 / (a q^(-n); q)_n |
| `gaussian_polynomial(n, k)` | [n, k]_q, the Gaussian polynomial, DLMF 26.9 | n >= 0; 0 for k < 0 and k > n |
| `q_binomial(n, k, q)` | [n, k]_q at a number | every q; q = 1 gives the binomial coefficient |
| `exact_basic_hypergeometric(n, a, b, q, z)` | (r+1) phi s (q^(-n), a; b; q, z), a finite sum, DLMF 17.4.1 | n >= 0; q != 0 where q^(-1) occurs |
| `q_stirling(m, s, q)` | a_(m, s)(q), the q-Stirling numbers, DLMF 17.3.9 | q != 1; as q tends to 1 these are the Stirling numbers of the second kind |
| `q_euler_number(m, s, q)` | A_(m, s)(q), the q-Euler numbers, DLMF 17.3.8 | q != 1; q = 0 is refused |
| `q_bernoulli_polynomial(n, q)` | the polynomial P with beta_n(x, q) = P(q^x), for the q-Bernoulli polynomials of DLMF 17.3.7 | q != 0, and q^k != 1 for k = 1 .. n + 1 |
| `q_derivative(f, q)` | (f(x) - f(qx)) / ((1 - q) x) | every q; q = 1 gives the derivative |
| `q_antiderivative(f, q)` | the inverse of `q_derivative` with no constant term, the q-integral from 0 to x | `domain_error` when f has a coefficient of x^(k-1) with [k] = 0, for q = -1 and even k |
| `q_hahn(n, alpha, beta, N, q)` | Q_n(x; alpha, beta, N; q), DLMF 18.27.3 | 0 <= n <= N |
| `big_q_jacobi(n, a, b, c, q)` | P_n(x; a, b, c; q), DLMF 18.27.5 | n >= 0 |
| `little_q_jacobi(n, a, b, q)` | p_n(x; a, b; q), DLMF 18.27.13 | n >= 0 |
| `q_laguerre(n, a, q)` | L_n^(alpha)(x; q) with a = q^alpha, DLMF 18.27.15 | n >= 0 |
| `stieltjes_wigert(n, q)` | S_n(x; q), DLMF 18.27.18 | n >= 0; q != 1 and q != -1 |
| `discrete_q_hermite_1(n, q)` | h_n(x; q), DLMF 18.27.21 | n >= 0 |
| `discrete_q_hermite_2(n, q)` | h~_n(x; q), DLMF 18.27.23 | n >= 0 |
| `askey_wilson(n, a, b, c, d, q)` | p_n(x; a, b, c, d \| q), DLMF 18.28.1, with x = cos theta | n >= 0; symmetric in a, b, c, d |
| `al_salam_chihara(n, a, b, q)` | Q_n(x; a, b \| q) = p_n(x; a, b, 0, 0 \| q), DLMF 18.28.7 | n >= 0; with 1 / q for q, the polynomials of DLMF 18.28(iv) |
| `continuous_q_ultraspherical(n, beta, q)` | C_n(x; beta \| q), DLMF 18.28.13 | n >= 0 |
| `continuous_q_hermite(n, q)` | H_n(x \| q), DLMF 18.28.16 | n >= 0 |
| `continuous_q_inverse_hermite(n, q)` | h_n(x \| q) = i^(-n) H_n(ix \| 1/q), DLMF 18.28.18 | n >= 0; q != 0 |
| `continuous_q_jacobi(n, a, b, r)` | P_n^(alpha, beta)(x \| q) with a = q^(alpha/2 + 1/4), b = q^(beta/2 + 1/4), r = q^(1/2), DLMF 18.28.24 | n >= 0; a = 0 is refused |
| `q_racah(n, alpha, beta, gamma, delta, q)` | R_n(x; alpha, beta, gamma, delta \| q), with x = q^(-y) + gamma delta q^(y+1), DLMF 18.28.19 | n >= 0; no zero denominator. The family is orthogonal and finite when one of alpha q, beta delta q, gamma q is q^(-N) |

The constant `kMaxQOrder` is 200. It is the largest order that the q-factorials take.

## Limits and accuracy

All values are exact. No rounding takes place, so each coefficient is a rational number.

q = 1 and q = -1 are refused where (q; q)_n is a denominator, even where a limit exists. For example,
`stieltjes_wigert` refuses both values. The refusal is a `domain_error`, not a limit.

An order above 200 is refused with `not_implemented`.

## Errors

| Error | When |
|---|---|
| `domain_error` | a negative order; q = 0 where q^(-1) occurs; a denominator is 0, such as (q; q)_n at q = 1 or q = -1, or (c; q)_n = 0 for a lower parameter c |
| `not_implemented` | an order above 200 |

## Example

From `tests/q_polynomials_tests.cpp`: `exact_q_pochhammer(2/3, 1/3, 5)` is 3331825/14348907. The test
compares the value with that rational exactly.

```cpp
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.q_polynomials;

auto a = nimblecas::BigRational::from_string("2/3").value();
auto q = nimblecas::BigRational::from_string("1/3").value();
auto p = nimblecas::exact_q_pochhammer(a, q, 5);  // Result<BigRational>, 3331825/14348907
```

## Tests

`tests/q_polynomials_tests.cpp` has three suites: table, identities, and refusals. The table suite
compares each family, at two values of q, with values from the defining sums in exact rational
arithmetic. The identities suite checks, for example, [5, 2]_q and the q-binomial at q = 1 and q = -1.
The refusals suite checks each domain_error and not_implemented case in the table above.
