# `nimblecas.entire_growth` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/entire_growth/entire_growth.cppm`, `tests/entire_growth_tests.cpp`

The order, type, genus and exponent of convergence of an entire function, computed exactly from expression, coefficient ratio, or zero asymptotics. No estimation from finitely many values.

```cpp
import nimblecas.entire_growth;
```

## What is exact

The order, type, genus and exponent of convergence are computed exactly as extended rationals, never estimated. When the input is an entire function in the stated grammar, all four are determined. When the input is a coefficient ratio given as a rational function of n that holds for all large n, the order and type are exact; genus and convergence exponent depend on the finer asymptotics. When the input is a power law for the zeros a_n ~ c n^β, the exponent of convergence and genus are exact; the type is left open (the order of the canonical product equals the exponent of convergence, but the type depends on the finer asymptotics).

## Conventions

The order ρ of an entire function f is inf { s : |f(z)| ≤ exp(|z|^s) for large |z| }. The type τ is the least c with |f(z)| ≤ exp(c |z|^ρ). The exponent of convergence λ of the zeros a_n is inf { s : ∑ |a_n|^(−s) converges }. The genus p is the least integer with ∑ |a_n|^(−(p+1)) < ∞ and deg Q ≤ p in the Hadamard–Weierstrass factorisation f = z^m e^Q ∏ E_p(z / a_n). See Boas, Entire Functions (chapters 1–2) and Levin, Lectures on Entire Functions.

## API

| Name | Type and meaning |
| :--- | :--- |
| `GrowthValue` | struct; fields `bool infinite` (true if the value is +∞) and `BigRational value` (the finite value, ignored if infinite) |
| `finite_growth(value)` | GrowthValue; a finite value from a BigRational |
| `infinite_growth()` | GrowthValue; +∞ |
| `EntireGrowth` | struct; fields `GrowthValue order`, `GrowthValue type`, `std::optional<std::int64_t> genus`, `std::optional<GrowthValue> convergence_exponent` |
| `growth_from_coefficient_ratio(num, den)` | Result\<EntireGrowth\>; from the ratio c_{n+1} / c_n = num(n) / den(n) of a rational function; domain_error if den has a zero root or the ratio is not entire (degree of den ≤ degree of num); not_implemented if the type is irrational |
| `growth_from_zero_power(coeff, power)` | Result\<EntireGrowth\>; from zeros a_n ~ coeff n^power with coeff > 0, power > 0; exponent of convergence is 1 / power; domain_error if coeff ≤ 0 or power ≤ 0 |
| `growth_of_expr(f, var)` | Result\<EntireGrowth\>; from an entire expression f in the variable var, simplified and in the grammar of products of z^m, exp(polynomial), sin, cos, sinh, cosh of polynomial, reciprocal_gamma, airy_ai, airy_bi, and Bessel functions; domain_error for the zero function or an expression outside the grammar; not_implemented if multiple factors share the greatest finite order (type not fixed) or if an argument is not a polynomial |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | The denominator of a coefficient ratio has a zero root or the ratio is not entire; a coefficient or power is non-positive in growth_from_zero_power; the input expression is zero or outside the grammar |
| `not_implemented` | The type from a coefficient ratio is irrational; multiple factors in an expression share the greatest finite order; an argument to sin, cos, sinh, cosh is not a polynomial |

## Example

```cpp
const auto is_genus_one = growth_of_expr(Expr::apply("sin", {Expr::symbol("z")}), "z")
    .transform([](const EntireGrowth& g) {
        return g.genus == std::optional{std::int64_t{1}};
    });
// is_genus_one is Result<bool>; yields true because sin(z) has genus 1.
```
