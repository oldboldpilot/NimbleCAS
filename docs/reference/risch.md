# nimblecas.risch

**Author:** Olumuyiwa Oluwasanmi

Source: `src/risch/risch.cppm` · Tests: `tests/risch_tests.cpp`

Transcendental elementary integration and special-function antiderivatives. The module handles the elementary class through delegation to `nimblecas.symint`, rational functions over Q with their logarithmic part in real (Rioboo) form, the exponential case via the polynomial Risch differential equation, and named special-function antiderivatives. Every returned antiderivative is verified by differentiation.

```cpp
import nimblecas.risch;
```

Depends on [`core`](core.md) and [`symbolic`](symbolic.md) in its interface, and on [`symint`](symint.md), [`diff`](diff.md), [`expr_operators`](expr_operators.md), [`rewrite`](rewrite.md) and [`simplify`](simplify.md) in its implementation.

## The honesty boundary

`risch_integrate` **never returns a result whose derivative disagrees with the integrand**. A candidate F is checked by `nimblecas.zero_test::decide_zero` on `differentiate(F) - f`: when that PROVES the difference zero the result carries `Certainty::proved`; when the exact zero test is undecided and the difference is 0 to at least 100 digits at 3 points or more, the result is still returned -- never silently -- carrying `Certainty::numerical`; when the difference is PROVED nonzero the candidate is rejected. `not_implemented` is returned only when no candidate could be built (including a proved non-elementary integrand). This is **not** a complete decision procedure for elementariness.

## Scope

The module integrates within the following classes:

- **Elementary**: The class of `nimblecas.symint` (linearity, the power rule, elementary functions of a linear argument, and rational functions over Q via Hermite reduction and Rothstein–Trager) is tried first.
- **Rational functions over Q** in full: the rational part by Hermite reduction and the logarithmic part by Rothstein–Trager, rendered as a real expression. Rational residues give `c*ln(...)`; a real quadratic residue factor gives two logarithms with a `sqrt` coefficient; a complex quadratic residue factor gives the Lazard–Rioboo–Trager real form, a logarithm of a real polynomial plus a `sqrt`-scaled `atan`. A residue field of degree 3 or more is `not_implemented`.
- **The exponential case**: Integrands of the form $\int p(x) e^{q(x)} dx$ where $p$ is a rational function and $q$ is a polynomial, solved through the polynomial Risch differential equation `solve_rde`. When $q$ is linear or the differential equation has a polynomial solution the antiderivative is elementary; when $q$ is quadratic and it does not, the answer is an error function (erf for a negative leading coefficient, erfi for a positive one); a higher-degree $q$ with no polynomial solution has no elementary antiderivative (`nonelementary`, unless a special-function form is found).
- **Algebraic integrands with the square root of a quadratic** (Euler), $\int P(x)\, q(x)^{\pm 1/2}\, dx$ for $P$ a polynomial and $q$ a quadratic: reduced to $R(x)\sqrt q + \kappa \int 1/\sqrt q\,dx$, the base integral rendered as a real logarithm (asinh/acosh) when the leading coefficient is positive and as an arcsine when it is negative. The arcsine case verifies only when its radical matches $\sqrt q$ (for example $\int 1/\sqrt{1-x^2}\,dx = \operatorname{asin}(x)$); a scaled radical such as $1/\sqrt{2-x^2}$ the symbolic zero test cannot recombine, so it is `not_implemented`.
- **Named special-function antiderivatives**, each recognised by its integrand and verified:
  - The exponential integral Ei: $\int \frac{e^{ax+b}}{x-r} dx$
  - The logarithmic integral li: $\int \frac{1}{\ln(ax+b)} dx$
  - The sine and cosine integrals Si and Ci: $\int \frac{\sin(ax)}{x} dx$, $\int \frac{\cos(ax)}{x} dx$
  - The hyperbolic counterparts Shi and Chi: $\int \frac{\sinh(ax)}{x} dx$, $\int \frac{\cosh(ax)}{x} dx$
  - The dilogarithm: $\int \frac{-\ln(1-ax)}{x} dx = \mathrm{dilog}(ax)$

## Public API

| Name | Signature | Meaning |
| :--- | :--- | :--- |
| `risch_integrate` | `(const Expr& f, std::string_view var) -> Result<Antiderivative>` | An antiderivative of `f` with respect to `var` (no constant of integration), as an `Antiderivative` holding the expression and the `Certainty` of its check. `not_implemented` for integrands outside the supported classes. |
| `integral_class` | `(const Expr& f, std::string_view var) -> Result<IntegralKind>` | Classifies the integrand as `elementary`, `special_function`, `nonelementary`, or `unknown`. Returns `domain_error` only when `var` is empty. |
| `solve_rde` | `(const Expr& coefficient, const Expr& rhs, std::string_view var) -> Result<Expr>` | Solves the Risch differential equation $y' + \mathrm{coefficient} \cdot y = \mathrm{rhs}$ for a polynomial solution $y$ in `var`. Both `coefficient` and `rhs` must be polynomials in `var` over Q. Returns `not_implemented` when no polynomial solution exists or arguments are not polynomials with rational coefficients. Returns `domain_error` when `var` is empty. |

### Antiderivative and Certainty

`risch_integrate` returns an `Antiderivative { Expr value; Certainty certainty; }`. The `Certainty` enum is `proved` (the zero test proved `differentiate(value) - f` is identically 0) or `numerical` (the exact zero test was undecided, and the derivative agrees with the integrand to at least 100 digits at 3 points or more: evidence, not a proof).

### IntegralKind enum

| Value | Meaning |
| :--- | :--- |
| `elementary` | An elementary antiderivative was found and verified by differentiation. |
| `special_function` | No elementary antiderivative exists, but one using erf, erfi, Ei, li, Si, Ci, Shi, Chi, or dilog was found and verified. |
| `nonelementary` | Proved (Liouville, via the polynomial Risch differential equation) to have no *elementary* antiderivative, and no special-function form was found either. $\int e^{x^3} dx$ is `nonelementary`; $\int e^{x^2} dx$ is `special_function` because the erfi form is found, even though it too is non-elementary. |
| `unknown` | The integrand is outside the scope of this module; neither built nor refuted. |

## Error model

| Condition | Error |
| :--- | :--- |
| Integrand outside the supported classes (including proved non-elementary forms, e.g. $e^{q(x)}$ with $q$ a polynomial of degree ≥ 3 and no polynomial RDE solution) | `MathError::not_implemented` |
| Empty `var` argument to `risch_integrate` or `integral_class` | `MathError::domain_error` |
| `solve_rde` with an argument that is not a polynomial in `var` over Q | `MathError::not_implemented` |
| `solve_rde` with no polynomial solution (e.g. the quadratic case without a polynomial solution, leaving only the error-function form) | `MathError::not_implemented` |
| `solve_rde` with an empty `var` | `MathError::domain_error` |

## Worked examples

```cpp
import nimblecas.risch;
import nimblecas.reader;
import nimblecas.diff;
import nimblecas.expr_operators;
import nimblecas.symbolic;

using namespace nimblecas;

auto p(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("ERROR")); }

// Elementary exponential: int x e^x dx = (x - 1) e^x.
auto F1 = risch_integrate(p("x*exp(x)"), "x").transform([](const Antiderivative& a) { return a.value; });  // (x - 1) e^x

// Error function: int e^{-x^2} dx = (sqrt(pi)/2) erf(x).
auto F2 = risch_integrate(p("exp(-x^2)"), "x").transform([](const Antiderivative& a) { return a.value; });  // the erf form

// Special function: int e^x/x dx = Ei(x).
auto F3 = risch_integrate(p("exp(x)/x"), "x").transform([](const Antiderivative& a) { return a.value; });  // Ei(x)

// Non-elementary: int e^{x^3} dx is not_implemented (proved non-elementary).
auto F4 = risch_integrate(p("exp(x^3)"), "x");  // has_value() == false

// Classify an integrand.
auto kind = integral_class(p("exp(-x^2)"), "x").value();  // special_function

// Solve a Risch differential equation: y' + 2x y = 2x has solution y = 1.
auto y = solve_rde(p("2*x"), p("2*x"), "x").value();  // equals 1

// Verify: int x*exp(x) dx really differentiates back to x*exp(x).
const Expr F = p("(x - 1)*exp(x)");
const auto check = differentiate(F, "x")
    .transform([&](const Expr& dF) { return vanishes(dF - p("x*exp(x)")); })
    .value_or(false);  // true
```

The test suite in `tests/risch_tests.cpp` verifies each result both by its expected closed form and by independent re-differentiation with `nimblecas.diff`.

## Relationship to the rest of the engine

`risch` is the high-level integration driver for `Expr`, building on:

- [`symint`](symint.md) — the elementary integrator this module delegates to first; responsible for linearity, power rule, and simple elementary forms.
- [`diff`](diff.md) — the oracle behind the differentiate-back guarantee; `risch_integrate` verifies all results using this module.
- [`expr_operators`](expr_operators.md) — specifically the `vanishes` zero test used to verify candidates.
- [`reader`](reader.md) — provides `parse` for constructing `Expr` values from strings.

## See also

- [`nimblecas.symint`](symint.md) — Elementary integration.
- [`nimblecas.diff`](diff.md) — Differentiation (the verifying inverse).
- [`nimblecas.expr_operators`](expr_operators.md) — Expression manipulation and the zero test.
- [`nimblecas.reader`](reader.md) — Parsing expressions.
- [Documentation hub](../Index.md)
