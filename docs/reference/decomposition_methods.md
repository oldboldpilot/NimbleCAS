# `nimblecas.decomposition_methods` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/decomposition_methods/decomposition_methods.cppm`

Adomian decomposition, homotopy perturbation and homotopy analysis for systems of
differential equations of any order, with initial or boundary conditions, exact over the
rational numbers. Each method writes the solution as u = u_0 + u_1 + u_2 + ..., where
every u_n is a polynomial in x.

```cpp
import nimblecas.decomposition_methods;
```

Depends on [`core`](core.md), [`bigrational`](bigrational.md), [`bigratpoly`](bigratpoly.md) and
[`symbolic`](symbolic.md). [`perturbation`](perturbation.md) treats u' = f(u), u(0) = u0;
[`inteq`](inteq.md) and [`pde`](pde.md) treat integral and evolution equations.

## Conventions

Each method writes the solution as u = u_0 + u_1 + u_2 + ..., where every u_n is a polynomial in
the variable x with exact rational coefficients.

Each unknown has a symbol of its own, and one for each of its derivatives that a right side uses:
{"u", "du"} for u and u'. The right side of each equation is an `Expr` in x and these symbols.

The points where conditions are stated are `BigRational` values. At each point, a linear
combination of the derivatives at that point is set to a rational value.

## Types

- `PointTerm` holds `derivative` (the order of the derivative), `point` (where it is taken)
  and `coefficient` (defaults to 1). It represents one term in a linear condition.
- `PointCondition` holds `terms` (a vector of `PointTerm`) and `value`. It states that the
  sum over `terms` of coefficient * u^(derivative)(point) equals `value`.
- `DecomposedEquation` holds `names` (the symbols of u, u', .., up to the highest derivative
  of u that any equation uses, below `order`), `order` (the order of
  the leading derivative), `rhs` (the right
  side, an expression in the variable and all unknown symbols), and `conditions` (a vector
  of `PointCondition` on this unknown alone: `order` of them, one fewer when singular > 0,
  since only the solution regular at 0
  is sought). The field `singular` is >= 0; with singular > 0, the equation has the form
  u^(order) + (singular / x) u^(order - 1) = rhs. The field `guess` is an optional initial
  approximation meeting the conditions; without it the polynomial of lowest degree matching
  the conditions is used.
- `DecompositionProblem` holds `variable` (the name of x) and `equations` (a vector of
  `DecomposedEquation`).
- `DecompositionMethod` is an enum with three values: `adomian` (the classic decomposition),
  `homotopy_perturbation` (starting from the guess), and `homotopy_analysis` (with a parameter
  hbar). With L u the left side, rhs = g(x) + N(x, u) and A_n the Adomian polynomials of N:
  - `adomian`: L u_0 = g, L u_(n+1) = A_n.
  - `homotopy_perturbation`: u_0 is the guess, L u_1 = g + A_0 - L u_0, L u_(n+1) = A_n.
  - `homotopy_analysis`: L (u_n - c_n u_(n-1)) = hbar (L u_(n-1) - A_(n-1) - (1 - c_n) g), with
    c_1 = 0 and c_n = 1 after it.
- `DecompositionOptions` holds `method` (defaults to adomian), `terms` (number of terms u_0 to
  u_(terms - 1), from 1 to 24, default 8), and `hbar` (for homotopy_analysis, defaults to -1,
  which makes it homotopy perturbation; it must not be 0).
- `DecompositionSolution` holds `components` (a 2D vector indexed by n then by unknown,
  holding each u_n as a `BigRationalPoly`) and `sums` (the sum u_0 + u_1 + ... for each
  unknown).
- `HbarChoice` holds `hbar` (a multiple of 1/100 in [-2, -1/100]) and `residual` (the root
  mean square of the residuals at 12 points inside [lower, upper]).

## Functions

- `solve_by_decomposition(problem, options)` returns `Result<DecompositionSolution>`: the
  components and sums for each decomposition method.
- `decomposition_residual(problem, sums, x)` returns `Result<std::vector<double>>`: the value
  of L u - rhs at x for each equation, where u is `sums`, showing how well the series solves
  the equations there.
- `choose_hbar(problem, terms, lower, upper)` returns `Result<HbarChoice>`: the hbar with
  the smallest residual for this number of terms: the best multiple of 1/10, then the best
  multiple of 1/100 next to it. A smaller residual between the multiples of 1/10 can be missed.
- `adomian_expressions(nonlinearity, names, count)` returns `Result<std::vector<Expr>>`: the
  first `count` Adomian polynomials A_0 .. A_(count - 1) of a nonlinearity N in the symbols
  `names`. Component k of unknown u is the symbol "u" + k, so for u^2 they are u0^2, 2 u0 u1,
  2 u0 u2 + u1^2.

### Right-hand sides

The rhs is made of numbers, the symbols, + *, whole powers, and of exp, sin, cos, sinh,
cosh, ln, sqrt and rational or negative powers. These functions are applied only to an
expression whose part of order 0 is a rational constant for which the value is rational.
For exp(u) the constant part must be 0, for ln(u) it must be 1, for 1/u it must be a
nonzero constant.

### Errors

`solve_by_decomposition` fails with these errors:

- `domain_error`: a symbol in rhs is not named in `names`; a name is used twice; `order` is
  not 1 to 8; there are more than 8 equations; conditions do not determine a unique solution
  of L u = g; `terms` is not 1 to 24; for homotopy_analysis, `hbar` is 0; `guess` does not
  meet the conditions.
- `not_implemented`: rhs uses a function or structure not listed above; `degree` exceeds 400;
  numbers have more than 20000 bits.

`decomposition_residual` fails with these errors:

- `domain_error`: at x = 0, when singular > 0 and u^(order - 1)(0) is not 0.
- The errors of `eval_double` for the right sides.

`choose_hbar` fails with these errors:

- `domain_error`: lower is not less than upper.

`adomian_expressions` fails with these errors:

- `domain_error`: no names, an empty name, or a component symbol already in `nonlinearity`.
- `not_implemented`: `count` is 0 or above 10.

### Limits and decisions

- `terms` is 1 to 24.
- `order` is 1 to 8.
- At most 8 equations.
- `hbar` is a multiple of 1/100 in [-2, -1/100] for `choose_hbar`.
- Degree is at most 400.
- Numbers have at most 20000 bits.
- `count` in `adomian_expressions` is at most 10.
- Whether and where the sum converges is not decided: use `decomposition_residual` to check.

## Example

```cpp
import nimblecas.reader;
import nimblecas.decomposition_methods;
import nimblecas.symbolic;
import nimblecas.bigrational;

auto f = [](std::string_view s) -> Expr { return parse(s).value(); };
auto r = [&](std::int64_t n) { return BigRational::from_int(n); };
auto at = [&](std::size_t d, std::int64_t p, std::int64_t v) -> PointCondition {
    return {.terms = {{d, r(p)}}, .value = r(v)};
};

// u'' = -u with u(0) = 1, u'(0) = 0: the cosine series.
DecompositionProblem cosine{
    "x",
    {{.names = {"u"}, .order = 2, .rhs = f("-u"),
      .conditions = {at(0, 0, 1), at(1, 0, 0)}}}};
auto solution = solve_by_decomposition(cosine, {.terms = 4});

// The residual at x = 1.
auto residual = decomposition_residual(cosine, solution->sums, r(1));

// For u' = 1 - u^2 with u(0) = 0, choose the best hbar in [0, 2].
DecompositionProblem tanh{
    "x",
    {{.names = {"u"}, .order = 1, .rhs = f("1 - u^2"),
      .conditions = {at(0, 0, 0)}}}};
auto best = choose_hbar(tanh, 12, r(0), r(2));
```

## Tests

`tests/decomposition_methods_tests.cpp` has five groups: `initial values`, `boundary
values`, `homotopies`, `polynomials` and `refusals`.

The `initial values` group checks the series for equations with closed-form solutions:
cosine, the Lane and Emden problem for n = 5, an isothermal sphere, a system of two first-
order equations (sine and cosine), and the tangent equation with the first derivative named.

The `boundary values` group checks Bratu's equation, a fourth-order beam problem, conditions of the
third kind for which the series does not converge, and conditions on the
slope only, which are refused.

The `homotopies` group checks the three decomposition methods and their differences in the
first terms. It verifies that homotopy analysis with hbar = -1 gives the same terms as
homotopy perturbation. It also checks `choose_hbar` and the convergence at a point where the
series diverges with hbar = -1 but converges with the tuned hbar.

The `polynomials` group checks `adomian_expressions` for u^2, exp(u), and u * v.

The `refusals` group checks the errors returned for symbols with no value, exp(u) with a
nonzero constant part, division without a nonzero constant, and refused inputs to
`adomian_expressions`.
