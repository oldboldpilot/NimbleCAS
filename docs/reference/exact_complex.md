# `nimblecas.exact_complex` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/exact_complex/exact_complex.cppm`, `tests/exact_complex_tests.cpp`

Rational complex numbers, their arithmetic, polynomials with such coefficients, and quotients of them. For exact work in the unit disc where conjugates and squares of moduli occur but no roots are required.

```cpp
import nimblecas.exact_complex;
```

## What is exact

A complex number is a pair of `BigRational` values, one for the real part and one for the imaginary part. Arithmetic preserves exactness: sums, differences, products, and quotients of rational numbers are rational. No rounding occurs.

## Method

Addition, subtraction, and multiplication of complex numbers follow the standard formulas with `BigRational` operands. Division applies the conjugate formula: (a + bi) / (c + di) = ((ac + bd) + (bc - ad)i) / (c^2 + d^2). The norm returns the squared modulus |z|^2 = a^2 + b^2 as a single `BigRational`. The inverse of a nonzero complex number is computed via the conjugate formula.

## Conventions

The real part is `re` and the imaginary part is `im`. Polynomials store coefficients in ascending order of powers: the vector [c0, c1, c2, ...] represents c0 + c1 z + c2 z^2 + .... The zero polynomial is represented by an empty coefficient vector. The `normalized` invariant means no trailing zero coefficients, so equality and string output are canonical.

## API

| Name | Type and meaning |
| :--- | :--- |
| `ExactComplex` | struct with `BigRational re`, `BigRational im` |
| `is_zero()` | bool; true if both parts are zero |
| `conjugate()` | ExactComplex; complex conjugate |
| `norm()` | BigRational; squared modulus \|z\|^2 |
| `inverse()` | Result\<ExactComplex\>; reciprocal 1/z |
| `to_double()` | std::complex\<double\>; approximate conversion |
| `to_string()` | std::string; text like "1/2 - 3 i" |
| `operator==` | bool; exact equality comparison |
| `exact_complex(int64_t re, int64_t im = 0)` | ExactComplex; constructor from integers |
| `operator+(const ExactComplex&, const ExactComplex&)` | ExactComplex; sum |
| `operator-(const ExactComplex&, const ExactComplex&)` | ExactComplex; difference |
| `operator-(const ExactComplex&)` | ExactComplex; negation |
| `operator*(const ExactComplex&, const ExactComplex&)` | ExactComplex; product |
| `ExactComplexPoly` | class; polynomial with ExactComplex coefficients |
| `coefficients()` | const std::vector\<ExactComplex\>&; all coefficients |
| `degree()` | std::int64_t; highest power with nonzero coefficient, -1 for zero polynomial |
| `is_zero()` | bool; true if the polynomial is 0 |
| `at(const ExactComplex& z)` | ExactComplex; Horner evaluation at z |
| `derivative()` | ExactComplexPoly; formal derivative |
| `scaled(const ExactComplex& c)` | ExactComplexPoly; polynomial scaled by constant c |
| `reversed(int64_t n)` | Result\<ExactComplexPoly\>; Schwarz reflection z^n conj(p(1 / conj(z))) |
| `divide(const ExactComplexPoly& d)` | Result\<std::pair\<ExactComplexPoly, ExactComplexPoly\>\>; quotient and remainder |
| `to_string()` | std::string; text representation |
| `operator==` | bool; exact equality comparison |
| `operator+(const ExactComplexPoly&, const ExactComplexPoly&)` | ExactComplexPoly; sum |
| `operator-(const ExactComplexPoly&, const ExactComplexPoly&)` | ExactComplexPoly; difference |
| `operator*(const ExactComplexPoly&, const ExactComplexPoly&)` | ExactComplexPoly; product |
| `common_divisor(const ExactComplexPoly& a, const ExactComplexPoly& b)` | ExactComplexPoly; greatest common divisor with leading coefficient 1 |
| `by_multiplicity(const ExactComplexPoly& p)` | std::vector\<ExactComplexPoly\>; square-free factors of p |
| `ExactComplexQuotient` | struct with `ExactComplexPoly numerator`, `ExactComplexPoly denominator` |
| `reduced(const ExactComplexQuotient& f)` | Result\<ExactComplexQuotient\>; equivalent fraction in lowest terms |
| `value_at(const ExactComplexQuotient& f, const ExactComplex& z)` | Result\<ExactComplex\>; evaluation at z |
| `taylor_series(const ExactComplexQuotient& f, const ExactComplex& z0, size_t count)` | Result\<std::vector\<ExactComplex\>\>; Taylor coefficients at z0 |

## Errors

| Error | When |
| :--- | :--- |
| `division_by_zero` | inverse of 0, divide by zero polynomial, or reduced with zero denominator |
| `domain_error` | reversed with n smaller than degree or greater than 100000 |
| `not_implemented` | taylor_series requests more than 10000 coefficients |

## Example

```cpp
const auto z_1_2i = exact_complex(1, 2);
const auto z_3_m4i = exact_complex(3, -4);
const auto product = z_1_2i * z_3_m4i;
const auto inv = z_1_2i.inverse().transform([](const ExactComplex& z) { return z.to_string(); });

const auto p = ExactComplexPoly{{exact_complex(0, 1), exact_complex(1)}};
const auto q = ExactComplexPoly{{exact_complex(0, -1), exact_complex(1)}};
const auto pq = p * q;
const auto at_1_1i = pq.at(exact_complex(1, 1));

const ExactComplexQuotient f{
    ExactComplexPoly{{exact_complex(1), exact_complex(0), exact_complex(1)}},
    ExactComplexPoly{{exact_complex(0, 2), exact_complex(2)}}
};
const auto f_reduced = reduced(f);
const auto f_at_1 = f_reduced.and_then([](const auto& rf) { 
    return value_at(rf, exact_complex(1));
});
```
