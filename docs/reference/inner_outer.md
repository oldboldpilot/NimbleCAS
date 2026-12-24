# `nimblecas.inner_outer` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/inner_outer/inner_outer.cppm`, `src/inner_outer/inner_outer.cpp`

Factorization of a function of the unit disc into an inner and an outer function. For rational functions the factorization is exact, and its values have any number of digits. From values on the circle it comes from the integral of Schwarz, in double precision with an estimated error.

```cpp
import nimblecas.inner_outer;
```

## What is exact

For rational functions: how many zeros I has and where F has zeros on the circle, and both functions as quotients of polynomials where their coefficients are rational. That they are not rational is proved too; then the zeros, as balls, are the result. `inner_outer_values` gives numbers with a proved bound. The functions of values on the circle are in double precision, and their error is an estimate.

## Method

I is the product of ((z - a) / (1 - conj(a) z))^multiplicity over the zeros a of f in the disc, which [`polynomial_zeros`](polynomial_zeros.md) finds with a proof, and F = f / I. For values on the circle log F has the Taylor coefficients c_0 and 2 c_n, c_n being the Fourier coefficients of log \|f\|: that is the integral of Schwarz, taken by the trapezoidal rule with 64 to 2^18 points (Garnett, Bounded Analytic Functions, chapter II).

## Conventions

For rational functions I is that product, without another constant of modulus 1. For values on the circle F(0) > 0. A finite Blaschke product as a map is in [`blaschke_maps`](blaschke_maps.md). [`filters`](filters.md) has `minimum_phase` for a filter given by zeros and poles in double precision, where the powers are those of 1 / z.

## Limits

Degrees up to 150 and 10000 bits, as for `zeros_by_circle`. A modulus with a zero or a jump on the circle is not resolved with 2^18 points.

## API

### Structs and Classes

| Name | Fields \| Members | Meaning |
|---|---|---|
| `RationalInnerOuter` | `zeros: std::vector<PolynomialZero>`, `boundary: std::vector<PolynomialZero>`, `inner: std::optional<ExactComplexQuotient>`, `outer: std::optional<ExactComplexQuotient>` | Inner and outer factors of a rational function, with zeros of I and boundary zeros of F |
| `InnerOuterValues` | `inner: balls::ComplexBounded`, `outer: balls::ComplexBounded` | Evaluated values of I and F at a point |
| `OuterFunction` | constructor, `logarithm()`, `error()`, `value()` | The outer function given by its Taylor expansion in log form |
| `BoundaryInnerOuter` | `outer: OuterFunction`, `inner: std::vector<std::complex<double>>` | Inner and outer factors from boundary values |

### Functions

| Function | Returns | Meaning |
|---|---|---|
| `rational_inner_outer(f, prec)` | `Result<RationalInnerOuter>` | Factorization of a rational function into I and F |
| `inner_outer_values(f, z, prec)` | `Result<InnerOuterValues>` | Values I(z) and F(z) with error bounds |
| `outer_function(modulus, tolerance)` | `Result<OuterFunction>` | The outer function from \|F\| on the circle, by the integral of Schwarz |
| `boundary_inner_outer(f, tolerance)` | `Result<BoundaryInnerOuter>` | Inner and outer factors from f on the circle |

### OuterFunction Members

| Member | Returns | Meaning |
|---|---|---|
| `OuterFunction()` | — | Default constructor; represents the constant function 1 |
| `logarithm()` | `const std::vector<std::complex<double>>&` | Taylor coefficients c_0, c_1, c_2, \... where F(z) = exp(c_0 + c_1 z + c_2 z^2 + \...) |
| `error()` | `double` | Estimated relative error of values in the closed disc, without proof |
| `value(z)` | `Result<std::complex<double>>` | F(z) for \|z\| ≤ 1 |

## Errors

| Error | When |
|---|---|
| `domain_error` | f = 0, a pole with \|z\| <= 1, prec < 2; `inner_outer_values` at a pole of I or F; a modulus that is not finite and above 0, a tolerance outside 1e-14 .. 1; `boundary_inner_outer` for a function that is not analytic in the disc; `OuterFunction::value` for \|z\| > 1 |
| `division_by_zero` | The denominator 0 |
| `not_implemented` | A degree above 150 or prec > 10000 |
| `not_converged` | The Fourier coefficients of the logarithm do not fall below the tolerance |
| `overflow` | A value of the outer function out of the range of double |

## Example

```cpp
import nimblecas.exact_complex;

// f = (2 z - 1)(z - 3): I = (2 z - 1) / (2 - z) and F = (2 - z)(z - 3).
const ExactComplexPoly first{{exact_complex(-1), exact_complex(2)}};
const ExactComplexPoly second{{exact_complex(-3), exact_complex(1)}};
const auto parts = rational_inner_outer({first * second, ExactComplexPoly{{exact_complex(1)}}}, 60);
const auto inner = parts.transform([](const RationalInnerOuter& r) { return r.inner.transform([](const ExactComplexQuotient& i) { return i.numerator.to_string(); }).value_or("not rational"); });
// The outer function with |F| = exp(cos t) on the circle is exp(z).
const auto outer = outer_function([](double t) { return std::exp(std::cos(t)); });
const auto value = outer.and_then([](const OuterFunction& f) { return f.value({0.5, 0.0}); });
```
