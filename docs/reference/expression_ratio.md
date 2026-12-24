# `nimblecas.expression_ratio` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/expression_ratio/expression_ratio.cppm`, `src/expression_ratio/expression_ratio.cpp`

Expressions read as whole numbers, rational numbers, linear forms and ratios of polynomials over Q, and rational numbers written as expressions. Depends on [`core`](core.md), [`symbolic`](symbolic.md), and [`ratpoly`](ratpoly.md).

```cpp
import nimblecas.expression_ratio;
```

## API

| Name | Meaning |
| :--- | :--- |
| `rational_value(e)` | The number of a constant, or `not_implemented` for a double and for everything that is not a constant |
| `whole_value(e)` | The number of a constant that is whole and exact, or none |
| `rational_constant(r)` | The rational number `r` as a constant expression |
| `linear_factor(e, x)` | The coefficient `a` when `e` is `a x`, or none if the form does not stand there: `2 (x + 1)` and `x + x` are neither |
| `shift_from(e, x)` | The addend `c` when `e` is `x + c`, or none if the form does not stand there: `2 (x + 1)` and `x + x` are neither |
| `PolynomialQuotient` | `num` and `den`, two `RationalPoly`, not reduced |
| `kMaxQuotientDegree` | The highest degree that `quotient_of` expands to, 1000 |
| `quotient_of(e, variable)` | Expression `e` as a ratio of polynomials in the variable; sums, products and whole powers of it and of rational constants |

## Errors

| Error | When |
| :--- | :--- |
| `not_implemented` | `rational_value` given a double or non-constant, or `quotient_of` given an expression above `kMaxQuotientDegree` or not built from sums, products, whole powers and rational constants |
| `division_by_zero` | `quotient_of` given a negative power of 0 |
| `overflow` | A numerator or denominator overflows during the expansion |

## Example

```cpp
import nimblecas.symbolic;

const Expr x = Expr::symbol("x");
const auto n = [](std::int64_t v) { return Expr::integer(v); };

rational_value(n(-7));                         // -7
Expr::rational(3, 4).and_then(rational_value);  // 3/4
whole_value(x);                                // none

linear_factor(Expr::product({n(3), x}), x);  // 3
linear_factor(Expr::product({x, x}), x);     // none

// (x + 1) / x^2 + 3 = (3x^2 + x + 1) / x^2
const Expr e = Expr::sum({Expr::product({Expr::sum({x, n(1)}), Expr::power(x, n(-2))}), n(3)});
quotient_of(e, "x");  // num = 3x^2 + x + 1, den = x^2
```
