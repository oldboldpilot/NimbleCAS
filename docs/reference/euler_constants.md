# `nimblecas.euler_constants` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/euler_constants/euler_constants.cppm`, `src/euler_constants/euler_constants.cpp`

Products over all primes and the constants made of them, with any number of digits and a proved bound of the error. The product of f(1/p) for a rational function f is taken directly for primes up to a bound B. Beyond B, its logarithm is the sum of c_k P_B(k), where c_k are Taylor coefficients of log f and P_B(k) is the sum of p^−k over primes above B, expressed through zeta without those small primes. All computation uses ball arithmetic.

```cpp
import nimblecas.euler_constants;
```

## What is exact

Every function takes a number of bits and returns a middle value and a radius below 2^−prec times the value. The result proves its own accuracy through ball arithmetic.

## Method

log zeta_B(s), the logarithm of zeta(s) without the factors of the primes up to B, comes from [`big_zeta`](big_zeta.md); P_B(k) is the sum of mu(n)/n log zeta_B(n k). What the sums leave out is bounded by the integral of x^−k beyond B. No list of large primes is needed. [`euler_products`](euler_products.md) has some of the constants in double precision.

## Limits

The precision is at most 4000 bits: the time grows with its third power and more. The polynomials have degrees up to 64 and coefficients up to 10^6.

## API

### EulerFactor struct

| Field | Type | Meaning |
|---|---|---|
| `numerator` | `std::vector<BigInt>` | Polynomial coefficients c_0, c_1, ... in u = 1/p, starting with 1 |
| `denominator` | `std::vector<BigInt>` | Polynomial coefficients d_0, d_1, ... in u = 1/p, starting with 1 |

The rational function f(u) = numerator(u) / denominator(u) defines a Euler product.

### PrimeConstant enum

| Constant | Product | Meaning |
|---|---|---|
| `artin` | 1 − 1/(p(p − 1)) | Density of primes with a given primitive root |
| `twin_primes` | 1 − 1/(p − 1)^2 for p ≥ 3 | Hardy and Littlewood constant |
| `stephens` | 1 − p/(p^3 − 1) | Stephens constant |
| `feller_tornier` | (1 + ∏(1 − 2/p^2)) / 2 | The density of the numbers with an even number of primes to a power above 1 |
| `totient` | 1 + 1/(p(p − 1)) | Landau constant; zeta(2) zeta(3) / zeta(6) |
| `murata` | 1 + 1/(p − 1)^2 | Murata constant |
| `taniguchi` | 1 − 3/p^3 + 2/p^4 + 1/p^5 − 1/p^6 | Taniguchi constant |
| `quadratic_class` | 1 − 1/(p^2(p + 1)) | Related to class numbers of real quadratic fields |
| `carefree` | 1 − (2p − 1)/p^3 | Carefree constant |
| `strongly_carefree` | 1 − (3p − 2)/p^3 | The density of the triples of numbers without common factors in pairs |
| `mertens` | none: the limit of ∑ 1/p over p ≤ x, less log log x | Mertens constant |
| `landau_ramanujan` | none: √(1/2) ∏ (1 − p^−2)^(−1/2) over p = 3 mod 4 | The density of the sums of two squares, times √(log x) |

### Functions

| Function | Returns | Meaning |
|---|---|---|
| `prime_product(f, first, prec)` | `Result<balls::Bounded>` | Product of f(1/p) over the primes p ≥ first; exactly 0 where a factor is 0 |
| `big_prime_zeta(s, prec)` | `Result<balls::Bounded>` | P(s), the sum of p^−s over all primes, for a rational s > 1 |
| `to_string_view(c)` | `std::string_view` | The name of constant c |
| `prime_constant(c, prec)` | `Result<balls::Bounded>` | The value of the constant c |
| `bendersky_constant(k, prec)` | `Result<balls::Bounded>` | A_k = exp(H_k B_(k+1) / (k + 1) − zeta'(−k)); 0 ≤ k ≤ 200; A_0 = √(2π), and A_1 is the constant of Glaisher and Kinkelin |

## Errors

| Error | When |
|---|---|
| `domain_error` | prec < 2; a polynomial that does not start with 1; f'(0) not 0, as the product does not converge then; s ≤ 1; k < 0; no value of `PrimeConstant` |
| `division_by_zero` | `prime_product` with a pole of f at a 1/p, p ≥ first |
| `not_implemented` | prec > 4000; a degree above 64 or a coefficient above 10^6; `first` above 10^6; s < 1.001 or s > 100000; k > 200 |

## Example

```cpp
import nimblecas.big_ball;
import nimblecas.bigint;

const auto artin = prime_constant(PrimeConstant::artin, 1000).transform([](const balls::Bounded& v) { return v.middle.to_string(300); });
// The product of 1 - 1/p^2 over all primes, 6 / pi^2.
const std::vector<BigInt> top{BigInt::from_i64(1), BigInt::from_i64(0), BigInt::from_i64(-1)};
const auto coprime = prime_product({top, {BigInt::from_i64(1)}}, 2, 200).transform([](const balls::Bounded& v) { return v.middle.to_double(); });
// artin starts with 0.37395581361920228805472805434641641511162924860615, coprime is 0.6079271018540267.
```
