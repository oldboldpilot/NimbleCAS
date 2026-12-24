# `nimblecas.q_products` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/q_products/q_products.cppm`

Infinite products as power series in q with whole coefficients: products of (a; q^m) symbols, products of a given series, theta series, and the identities of Jacobi, Watson, Rogers, Ramanujan, Andrews and Gordon. All coefficients are exact `BigInt` values. Depends on [`core`](core.md), [`bigint`](bigint.md).

```cpp
import nimblecas.q_products;
```

## What is exact

All coefficients in the series are exact `BigInt` values. The series is a vector of coefficients of q^0, q^1, ... up to the requested number of terms.

## Conventions

A q-series is represented as a vector of coefficients indexed by the power of q. The product symbols denote (a; q^m) = (1 - a)(1 - a q^m)(1 - a q^(2m)) ... For theta series, the exponent sum is over all integers n (positive, negative, and zero). The Jacobi triple product and Watson's quintuple identity relate products to sums as stated in the original literature.

## API

| Name | Type and meaning |
| :--- | :--- |
| `QSeries` | `std::vector<BigInt>`; coefficients of q^0, q^1, ..., q^(n-1) |
| `QFactor::sign` | `int`; 1 or -1 |
| `QFactor::start` | `std::int64_t`; the exponent in the first factor |
| `QFactor::step` | `std::int64_t`; spacing between exponents |
| `QFactor::exponent` | `std::int64_t`; power of the entire product |
| `LaurentQSeries` | `std::map<std::int64_t, QSeries>`; a Laurent series in z with q-series coefficients |
| `LaurentQFactor::sign` | `int`; 1 or -1 |
| `LaurentQFactor::z_power` | `std::int64_t`; the power of z in the factor |
| `LaurentQFactor::start` | `std::int64_t`; the q exponent in the first factor |
| `LaurentQFactor::step` | `std::int64_t`; spacing between q exponents |
| `product_series(factors, terms)` | Result\<QSeries\>; the product of (1 - sign q^(start + n step))^exponent for n = 0, 1, ... |
| `power_product_series(exponents, terms)` | Result\<QSeries\>; the product of (1 - q^n)^exponents[n-1] for n = 1, 2, ... |
| `product_exponents(series)` | Result\<std::vector<BigInt>\>; the exponent sequence a_1, a_2, ... such that the series is their product form |
| `product_period(exponents)` | std::optional\<std::size_t\>; the period p if exponents repeat with period p over at least two full periods, else nothing |
| `series_dissection(series, step, offset)` | Result\<QSeries\>; coefficients of q^(step n + offset) for n = 0, 1, ... |
| `theta_series(a, b, sign, terms)` | Result\<QSeries\>; the sum of sign^n q^((a n^2 + b n) / 2) over all integers n |
| `theta_product(a, b, sign)` | Result\<std::vector<QFactor>\>; the three factors of the theta series by Jacobi's triple product |
| `laurent_product_series(factors, terms)` | Result\<LaurentQSeries\>; the product of 1 - sign z^z_power q^(start + n step) for n = 0, 1, ... |
| `jacobi_triple_series(terms)` | Result\<LaurentQSeries\>; (q; q) (z; q) (q/z; q) = sum of (-1)^n q^(n(n-1)/2) z^n |
| `quintuple_series(terms)` | Result\<LaurentQSeries\>; Watson's identity relating five factors to a sum with 1 - z q^n terms |
| `andrews_gordon_series(k, i, terms)` | Result\<QSeries\>; the sum over k-tuples by Rogers, Ramanujan, Andrews and Gordon |
| `andrews_gordon_product(k, i)` | Result\<std::vector<QFactor>\>; the infinite product: 1 / (1 - q^n) for all n not 0, i, or -i modulo 2k + 1 |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | 0 terms requested; sign other than 1 or -1; start < 0 or step < 1 in `QFactor`; start = 0 with negative exponent in `QFactor`; exponent above a million with start = 0; first coefficient of series is not 1 in `product_exponents`; step = 0 and offset >= step in `series_dissection`; a + b not even, or \|b\| > a, or a <= 0 or a > 2^40 in `theta_series`; \|z_power\| > 1000 or more than 64 factors in `laurent_product_series`; i > k or k < 2 or k > 50 in `andrews_gordon_series` or `andrews_gordon_product` |
| `not_implemented` | More than 10000 terms requested in single-variable functions; more than 500 terms in two-variable functions; exponent above a million in `QFactor` with start = 0 |

## Example

```cpp
import nimblecas.bigint;

const auto pentagonal = product_series(
    std::array{QFactor{1, 1, 1, 1}},
    16
).and_then([](const QSeries& p) {
    return product_exponents(p);
}).transform([](const std::vector<BigInt>& exp) {
    return product_period(exp);
});
// The exponents of the pentagonal number series repeat with period 1.
```
