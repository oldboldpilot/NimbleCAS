# `nimblecas.reduction_formulae` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/reduction_formulae/reduction_formulae.cppm`

Reduction formulae: an integral with an exponent `n` written in terms of the same integral with
a smaller exponent. The module also gives antiderivatives for some integrands, and Wallis's
integrals.

```cpp
import nimblecas.reduction_formulae;
```

Depends on [`core`](core.md) and [`symbolic`](symbolic.md).

## Conventions

Each integrand has an order `n` and an argument `u`. The `x` in the formulae is the variable. Each
function takes the name of the variable as a `std::string_view`, such as `"x"`.

## Types

- `ReductionFamily` is the kind of integrand. Its enumerators are:
  - `sine`: sin(u)^n.
  - `cosine`: cos(u)^n.
  - `tangent`: tan(u)^n.
  - `cotangent`: cot(u)^n.
  - `secant`: sec(u)^n.
  - `cosecant`: csc(u)^n.
  - `hyperbolic_sine`: sinh(u)^n.
  - `hyperbolic_cosine`: cosh(u)^n.
  - `hyperbolic_tangent`: tanh(u)^n.
  - `hyperbolic_secant`: sech(u)^n.
  - `power_exponential`: x^n exp(u).
  - `power_sine`: x^n sin(u).
  - `power_cosine`: x^n cos(u).
  - `power_logarithm`: u^power ln(u)^n.
  - `reciprocal_quadratic`: (x^2 + u)^(-n), with u free of x.
- `ReducibleIntegral` holds `family`, `order` (n), `argument` (u) and `power`. The order is a number
  or any expression free of `x`. The argument is `a x + b` with `a` not 0, except for
  `reciprocal_quadratic`. `power` is used only by `power_logarithm`. It defaults to 0.
- `ReductionStep` holds `boundary`, `factor` and `rest`. The integral equals `boundary` plus
  `factor` times the integral of `rest`.

## Functions

- `reducible_integrand(integral, x)` returns the integrand of `integral` as an `Expr` in `x`.
- `reduction_step(integral, x)` returns `Result<ReductionStep>`: one use of the formula. The order
  may be symbolic.
- `integrate_by_reduction(f, x)` returns `Result<Expr>`: an antiderivative of `f`.
- `wallis_integral(m, n)` returns `Result<Expr>`: the integral of sin(x)^m cos(x)^n from 0 to pi/2.

`reduction_step` divides by n, by n - 1, by power + 1 or by the argument. It fails with these
errors:

- `division_by_zero`: the number divided by is 0. A symbolic number is assumed not to be 0.
- `domain_error`: the argument is not of the form `a x + b`, except for `reciprocal_quadratic`.
  Also, the order or the power contains `x`.

`integrate_by_reduction` takes a sum of constant multiples of these terms:

- sin(u)^m cos(u)^n tan(u)^p ..., with whole exponents. When all is written in sin and cos,
  |m| + |n| is at most 128.
- sinh(u)^n, cosh(u)^n, tanh(u)^n and sech(u)^n.
- x^n exp(v), x^n sin(u), x^n cos(u), x^n exp(v) sin(u) and x^n exp(v) cos(u).
- x^m ln(x)^n, with m free of `x`. A symbolic m is assumed not to be -1.
- (k x^2 + c)^(-n), where c/k is a positive number.

The order n is a whole number from 0 to 64. The arguments u and v have the form `a x + b`. Any
other term must be one that `nimblecas.symint` integrates. Logarithms are written so that they are
real wherever the integrand is. The result holds on each interval on which the integrand is
continuous.

`integrate_by_reduction` fails with these errors:

- `not_implemented`: any other term.
- `overflow`: a coefficient does not fit an expression.

`wallis_integral` takes `m` and `n` as `std::size_t`. It fails with these errors:

- `not_implemented`: `m + n` is above 1000.
- `overflow`: the fraction does not fit an expression. This happens for one power
  above about 60.

## Limits

- The order in `integrate_by_reduction` is at most 64.
- In a product of sin and cos, `|m| + |n|` is at most 128.
- `wallis_integral` accepts `m + n` up to 1000.
- A coefficient that does not fit an expression gives `overflow`.

## Example

```cpp
import nimblecas.reader;
import nimblecas.reduction_formulae;

auto read = [](std::string_view s) { return parse(s).value(); };
reduction_step({.family = ReductionFamily::sine, .order = read("n"), .argument = read("x")}, "x");
integrate_by_reduction(read("x^3*exp(x)"), "x");  // exp(x)*(x^3 - 3*x^2 + 6*x - 6)
wallis_integral(3, 3);                            // 1/12
```

## Tests

`tests/reduction_formulae_tests.cpp` has three groups: `steps`, `antiderivatives` and `wallis`.

The `steps` group checks the formulae for `sin(x)^n` with symbolic `n`, `sec(2x)^5`, and
`x^m ln(x)^n`. It also checks the refused inputs: division by 0, and an argument that is not
linear.

The `antiderivatives` group checks that the derivative of each result equals its integrand, at
three points. It also checks the refused inputs: `exp(x^2)`, `1/ln(x)` and a product of sin, sin
and exp.

The formulae follow by hand from one integration by parts. The other antiderivatives are checked
against their integrands, and Wallis's values are products of fractions.
