# `nimblecas.entire_growth` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/entire_growth/entire_growth.cppm`, `src/entire_growth/entire_growth.cpp`

Exact growth analysis of entire functions from formulas: order, type, genus and exponent of convergence, computed exactly with `BigRational` values and symbolic expressions. Depends on [`core`](core.md), [`bigrational`](bigrational.md), [`bigratpoly`](bigratpoly.md), [`symbolic`](symbolic.md).

```cpp
import nimblecas.entire_growth;
```

## What is exact

The order, type, genus, and exponent of convergence are computed exactly from the formula. The order is a rational number or infinity; the type is either a symbolic expression or infinity. The genus and exponent of convergence are integers or rationals where the data determine them.

## Conventions

With M(r) the maximum of \|f\| on the circle \|z\| = r:

- **Order** ρ: the limit superior of log log M(r) / log r.
- **Type** τ: the limit superior of log M(r) / r^ρ, a constant expression greater than 0.
- **Exponent of convergence** λ: the infimum of s for which the sum of \|a_n\|^−s converges, where a_n are the nonzero zeros.
- **Genus** p: the larger of the degree of the polynomial Q and the least non-negative integer p for which the sum of \|a_n\|^−(p + 1) converges, in the Hadamard factorization f = z^m e^Q(z) prod_{n} E_p(z / a_n).

These definitions follow Boas, *Entire Functions*, chapters 1 and 2. Finitely many numbers cannot decide any of these quantities, so no function here takes them as arguments.

## Rules

| Function | Order | Type | Exponent |
| :--- | :--- | :--- | :--- |
| sin(z), cos(z), sinh(z), cosh(z) | 1 | 1 | 1 |
| 1/gamma(z) | 1 | ∞ | 1 |
| airy_ai(z), airy_bi(z) | 3/2 | 2/3 | 3/2 |
| bessel_j(n, z), bessel_i(n, z) | 1 | 1 | 1 |
| erf(z), erfc(z) | 2 | 1 | 2 |
| jacobi_theta(k, z, q) | 2 | 1/log(1/\|q\|) | 2 |
| riemann_xi(z) | 1 | ∞ | 1 |

**Polynomial composition:** For a polynomial w of degree n with leading coefficient a, g(w(z)) has order n ρ and type τ \|a\|^ρ.

**Products:** The largest order is that of the product. The type is given where one factor alone has this order, or where exp(Q) meets one factor of infinite type. Otherwise it is absent: exp(z) sin(z) has the type sqrt(2), which no rule here gives. Polynomials have the order 0 and no type.

**Entire arguments:** For an entire function w that is not a polynomial, as in exp(exp(z)), the order of g(w(z)) is infinite (Polya), and nothing else is given. Two such factors are `not_implemented`, because they can cancel.

## API

| Name | Type and meaning |
| :--- | :--- |
| `GrowthType` | struct; a type constant or infinity |
| `GrowthType::infinite` | bool; whether the type is unbounded |
| `GrowthType::value` | Expr; the type when not infinite |
| `GrowthOrder` | struct; an order or infinity |
| `GrowthOrder::infinite` | bool; whether the order is infinite |
| `GrowthOrder::value` | BigRational; the order when not infinite |
| `EntireGrowth` | struct; the four quantities for an entire function |
| `EntireGrowth::order` | GrowthOrder; the order ρ |
| `EntireGrowth::type` | std::optional\<GrowthType\>; nothing for order 0 or where the rules do not give it |
| `EntireGrowth::genus` | std::optional\<int64_t\>; the genus, nothing where the data do not give it |
| `EntireGrowth::convergence_exponent` | std::optional\<BigRational\>; the exponent of convergence, nothing where not determined; 0 for finitely many zeros |
| `EntireFunction` | enum class; a known entire function |
| `EntireFunction::sine` | The function sin(z) |
| `EntireFunction::cosine` | The function cos(z) |
| `EntireFunction::sinh` | The function sinh(z) |
| `EntireFunction::cosh` | The function cosh(z) |
| `EntireFunction::reciprocal_gamma` | The function 1/gamma(z) |
| `EntireFunction::airy_ai` | The Airy function Ai(z) |
| `EntireFunction::airy_bi` | The Airy function Bi(z) |
| `EntireFunction::bessel_j` | Bessel J function |
| `EntireFunction::bessel_i` | Bessel I function |
| `EntireFunction::erf` | The error function erf(z) |
| `EntireFunction::erfc` | The complementary error function erfc(z) |
| `EntireFunction::jacobi_theta` | Jacobi theta function |
| `EntireFunction::riemann_xi` | The Riemann xi function |
| `EntireFactor` | struct; an entire function with parameters and argument |
| `EntireFactor::function` | EntireFunction; which function |
| `EntireFactor::parameters` | std::vector\<Expr\>; n for Bessel, k and q for Jacobi theta |
| `EntireFactor::argument` | std::vector\<Expr\>; coefficients of w(z) from z^0 onward, degree ≥ 1, last coefficient nonzero |
| `EntireFactor::power` | int64_t; the exponent, ≥ 1 |
| `EntireFactors` | struct; a product as constant · polynomial · exp(exponent) · functions |
| `EntireFactors::constant` | Expr; a leading constant |
| `EntireFactors::polynomial` | std::vector\<Expr\>; coefficients from z^0 onward; {1} for none |
| `EntireFactors::exponent` | std::vector\<Expr\>; coefficients of Q(z) from z^0 onward; {0} for none |
| `EntireFactors::functions` | std::vector\<EntireFactor\>; the factorized functions |
| `entire_factors(f, var)` | Result\<EntireFactors\>; factorize a product of polynomials in `var`, exponentials, and the known entire functions of polynomials |
| `growth_of_expr(f, var)` | Result\<EntireGrowth\>; growth of a formula in `var` |
| `growth_of_factors(f)` | Result\<EntireGrowth\>; growth of factorized form |
| `growth_from_coefficient_ratio(numerator, denominator)` | Result\<EntireGrowth\>; growth of a power series with c_(n+1) / c_n = numerator(n) / denominator(n) for large n |
| `growth_from_zero_power(power)` | Result\<EntireGrowth\>; growth of a product with zero density \|a_n\| / n^power bounded above and below |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | The function is 0; a nome with \|q\| not between 0 and 1; a factor without an argument of degree 1 or more; gamma(w)^k for k > 0; Bessel of non-integer order; power ≤ 0 in growth_from_zero_power; degree difference ≤ 0 in growth_from_coefficient_ratio; no variable provided |
| `not_implemented` | An expression that is not a product of known functions; a sum of such functions; whether a constant or leading coefficient is undecided; two entire functions of infinite order in a product; a leading coefficient with parameters; a genus exceeding one million |

## Example

```cpp
import nimblecas.symbolic;

const Expr z = Expr::symbol("z");
const auto growth = growth_of_expr(Expr::apply("airy_ai", {Expr::integer(3) * z * z + z}), "z");
const auto order = growth.transform([](const EntireGrowth& g) { return g.order.value.to_string(); });
const bool finite_type = growth.transform([](const EntireGrowth& g) { return g.type.has_value() && !g.type->infinite; }).value_or(false);
// Ai(3 z^2 + z) has the order 3, the genus 3 and the type (2/3) 3^(3/2).
```
