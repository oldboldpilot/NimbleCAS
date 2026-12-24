# `nimblecas.schur_interpolation` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/schur_interpolation/schur_interpolation.cppm`, `src/schur_interpolation/schur_interpolation.cpp`

The Nevanlinna-Pick interpolation of analytic functions from the unit disc into itself, solved exactly by the algorithm of Schur. All functions with \|f\| <= 1 in \|z\| < 1 satisfying given values and derivatives at given points are found as transformations of arbitrary Schur functions.

```cpp
import nimblecas.schur_interpolation;
```

## What is exact

The solvability, uniqueness, and all Schur parameters are computed exactly from rational input data. With rational conditions, all arithmetic is rational, so nothing depends on rounding. The solution set is parameterized by a linear fractional transformation of Schur functions: f = (a g + b) / (c g + d) for Schur g.

## Method

The Schur class holds the analytic functions with \|f\| <= 1 in \|z\| < 1. With b(z) = (z - a) / (1 - conj(a) z) and c = f(a), \|c\| < 1, the function f_1 = (f - c) / ((1 - conj(c) f) b) is in it exactly when f is. So one condition after the other is taken away, and the numbers c are the Schur parameters. \|c\| > 1 means that there is no solution; \|c\| = 1 that the function left is the constant c, and f a finite Blaschke product, if the other conditions agree (Garnett, Bounded Analytic Functions, chapter I).

## Conventions

A condition gives the Taylor coefficients of f at a point: f(point), f'(point), f''(point) / 2, .. The parameters come in the order of the conditions. All solutions are f = (a g + b) / (c g + d) with g from the Schur class, each one once.

## How to use it

Put the conditions into a vector and call `schur_interpolation`. If `solvable` is false, no function of the disc into itself keeps the conditions. If `unique` is true there is one alone, a Blaschke product. `schur_solution` gives a solution as a quotient of polynomials: for a unique one g does not matter, else every g of the Schur class gives another one. [`blaschke_maps`](blaschke_maps.md) answers solvability in double precision.

## API

| Name | Type and meaning |
| :--- | :--- |
| `DiscCondition` | struct with `ExactComplex point`, `std::vector<ExactComplex> taylor` |
| `SchurSolutions` | struct containing the solution set description |
| `solvable` | bool; whether at least one solution exists |
| `unique` | bool; whether there is exactly one solution |
| `parameters` | std::vector\<ExactComplex\>; Schur parameters in condition order, up to first with modulus >= 1 |
| `a` | ExactComplexPoly; linear fractional numerator polynomial |
| `b` | ExactComplexPoly; linear fractional numerator polynomial |
| `c` | ExactComplexPoly; linear fractional denominator polynomial |
| `d` | ExactComplexPoly; linear fractional denominator polynomial |
| `schur_interpolation(span<const DiscCondition> conditions)` | Result\<SchurSolutions\>; solve for all functions |
| `schur_solution(const SchurSolutions& s, const ExactComplexQuotient& g = {})` | Result\<ExactComplexQuotient\>; evaluate f = (a g + b) / (c g + d) for given g |
| `schur_parameters(const ExactComplexQuotient& f, size_t count)` | Result\<std::vector\<ExactComplex\>\>; first count Schur parameters of f |
| `from_schur_parameters(span<const ExactComplex> parameters)` | Result\<ExactComplexQuotient\>; Schur function from parameters |
| `is_blaschke_product(const ExactComplexQuotient& f)` | Result\<bool\>; test for finite Blaschke product |
| `frostman_shift(const ExactComplexQuotient& f, const ExactComplex& w)` | Result\<ExactComplexQuotient\>; Frostman transform (f - w) / (1 - conj(w) f) |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A point outside the open disc, a point twice, a condition without a coefficient; `schur_solution` where there is no solution, or for a constant g with \|g\| > 1; `schur_parameters` of a function that is not in the class, as far as the parameters asked for show; parameters of a modulus above 1, or of 1 before the last; `frostman_shift` for \|w\| >= 1 |
| `division_by_zero` | The denominator 0 |
| `not_implemented` | More than 500 coefficients or parameters |

That there is no solution is no error: `solvable` says it. That g is in the Schur class is checked for constants only.

## Example

```cpp
import nimblecas.exact_complex;
import nimblecas.bigint;
import nimblecas.bigrational;

const auto over = [](std::int64_t n, std::int64_t d) { return ExactComplex{BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}), {}}; };
// f(0) = 0 and f(1/2) = 1/4: many functions, and z / 2 for g = 0.
const std::vector<DiscCondition> conditions{{over(0, 1), {over(0, 1)}}, {over(1, 2), {over(1, 4)}}};
const auto solutions = schur_interpolation(conditions);
const bool many = solutions.transform([](const SchurSolutions& s) { return s.solvable && !s.unique; }).value_or(false);
const auto simplest = solutions.and_then([](const SchurSolutions& s) { return schur_solution(s); });
const auto half = simplest.and_then([&](const ExactComplexQuotient& f) { return value_at(f, over(1, 1)); });
// half is 1/2.
```
