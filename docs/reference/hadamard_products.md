# `nimblecas.hadamard_products` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/hadamard_products/hadamard_products.cppm`, `src/hadamard_products/hadamard_products.cpp`

The factorization of Hadamard and Weierstrass of an entire function given by a formula: f = c z^m P(z) exp(Q(z)) times the products of E_p(z / a) over its zeros a. No zero has to be computed for it. The functions are those of [`entire_growth`](entire_growth.md).

```cpp
import nimblecas.hadamard_products;
```

## What is exact

The factorization: c, m, the genus, and the coefficients of P and Q are exact expressions. `hadamard_value` gives a number with a proved bound of its error, to any precision up to 10000 bits.

## Method

For an entire function with zeros a_n and genus p, the Hadamard factorization is f = c z^m P(z) exp(Q(z)) prod E_p(z / a_n), where E_p(u) = (1 - u) exp(u + u^2 / 2 + ... + u^p / p). Since log E_p(u) starts with u^(p+1), a product over zeros adds nothing to log f up to degree p in z, so Q is the Taylor polynomial of log(f / (c z^m P)) computed exactly from the Taylor coefficients, without computing any zero. Supported entire functions are those of nimblecas.entire_growth: sin, cos, sinh, cosh, reciprocal_gamma, airy_ai, airy_bi, bessel_j, bessel_i, erf, erfc, jacobi_theta, and riemann_xi.

## Conventions

E_p is the Weierstrass primary factor of genus p. Zero families are indexed by an optional integer parameter: ZeroIndex::all_whole for n = ..., -1, 0, 1, ... and ZeroIndex::from_zero for n = 0, 1, .... The left_out field stores the integer n where w_n = w(0), marking solutions of w(z) = w_n that belong to the multiplicity m and polynomial P instead of the zero family. If no formula exists for the zeros (e.g., Airy functions when composed), zero is not set.

## Limits

For a polynomial w: sin, cos, sinh, cosh, and reciprocal_gamma accept any w(0); others require w(0) = 0. riemann_xi needs a w of degree 1, so that the genus is 1. Bessel functions reach to the order 15, and the reciprocal of gamma to a whole w(0) from -20 to 20. `hadamard_value` needs a formula for the zeros and a w of degree 1. Jacobi theta functions return not_implemented. not_implemented is returned where it is not decided whether g(w(0)) = 0.

## API

| Name | Type and meaning |
| :--- | :--- |
| `ZeroIndex` | enum class with values `all_whole` (n = ..., -1, 0, 1, ...) and `from_zero` (n = 0, 1, ...) |
| `ZeroFamily` | struct with EntireFactor `factor`, std::int64_t `genus`, std::optional\<Expr\> `zero`, ZeroIndex `index`, std::optional\<std::int64_t\> `left_out` |
| `HadamardFactorization` | struct with Expr `constant`, std::int64_t `multiplicity` (m), std::vector\<Expr\> `polynomial` (P coefficients from z^0, P(0) = 1), std::vector\<Expr\> `exponent` (Q coefficients from z^0, Q(0) = 0), std::vector\<ZeroFamily\> `families` |
| `hadamard_factorization` | Result\<HadamardFactorization\>; exact factorization from an expression f and variable name; domain_error for f = 0; not_implemented for functions not supported or undecidable parameters |
| `hadamard_value` | Result\<balls::ComplexBounded\>; value at complex ball z to precision prec from a factorization; factors of zeros near 0 one by one, others by Hurwitz zeta sums; not_implemented for families without a zero formula or non-polynomial argument; domain_error for a constant with parameters |
| `constant_ball` | balls::ComplexBall; a constant expression as a ball; supports numbers, pi, e, i, gamma, phi, +, \*, ^, exp, ln, sqrt, sin, cos, sinh, cosh, gamma, reciprocal_gamma, digamma, polygamma, zeta; domain_error for unsupported names |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | f = 0; constant with a free parameter in hadamard_value; unsupported name in constant_ball |
| `not_implemented` | Function not in entire_growth or Jacobi theta; w(0) != 0 for functions that require it; genus not 1 for riemann_xi; undecidable whether g(w(0)) = 0; zero family has no formula or non-polynomial argument in hadamard_value |

## Example

```cpp
import nimblecas.symbolic;
import nimblecas.big_complex;

const Expr z = Expr::symbol("z");
// The product of Weierstrass: c = 1, m = 1, P = 1 and Q = gamma z, with the zeros -1, -2, ..
const auto factors = hadamard_factorization(Expr::apply("reciprocal_gamma", {z}), "z");
const auto slope = factors.transform([](const HadamardFactorization& f) { return f.exponent.back().to_string(); });
const auto value = factors.and_then([](const HadamardFactorization& f) { return hadamard_value(f, balls::complex_ball({1.25, -0.5}), 160); });
const auto digits = value.transform([](const balls::ComplexBounded& v) { return v.re.to_string(45); });
```

Some results:

| f | c | m | P | Q |
| :--- | :--- | :--- | :--- | :--- |
| sin(pi z) | pi | 1 | 1 | 0 |
| sin(2 z + 1) | sin(1) | 0 | 1 | 2 cot(1) z |
| sin(3 z^2 + z) | 1 | 1 | 1 + 3 z | -z^2 / 6 |
| 1 / gamma(z) | 1 | 1 | 1 | gamma z |
| Ai(z) | 1 / (3^(2/3) gamma(2/3)) | 0 | 1 | -3^(1/3) gamma(2/3) / gamma(1/3) z |
| erf(z) | 2 / sqrt(pi) | 1 | 1 | -z^2 / 3 |
| xi(z) | 1/2 | 0 | 1 | (log(4 pi) / 2 - gamma / 2 - 1) z |
