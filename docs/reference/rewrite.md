# nimblecas.rewrite

**Author:** Olumuyiwa Oluwasanmi

Source: `src/rewrite/rewrite.cppm` · Tests: `tests/rewrite_tests.cpp`

Rewriting of symbolic expressions: a rational normal form (together, cancel, numerator, denominator, apart), collection and coefficient lists, selected expansion (powers, logs, trig, the real and imaginary parts), factoring of a polynomial and of the common factor of a sum, completing the square, simplification under assumptions, and comparison of simplified size.

```cpp
import nimblecas.rewrite;
```

Depends on [`core`](core.md) and [`symbolic`](symbolic.md).

## Honesty boundary

Every function returns the exact answer or a `MathError`. The rational normal form is exact over `Q(atoms)`, where an atom is a symbol or an opaque subexpression (a function application, a non-integer or symbolic power); a function is never assumed to be anything but a fixed value, so `x/x` reduces and `sin(x)/sin(x)` reduces too (same atom), while `sin(x) + cos(x)` does not collapse. A computation whose polynomials exceed the multivariate gcd budget is `not_implemented`, never a wrong value. The expansions `expand_log`, `expand_power` and `expand_trig` return an EQUAL expression wherever the input is defined and every base is positive (the principal branch); that honesty boundary is the one `nimblecas.expr_operators::elementary_form` already documents. `apart` decomposes over the irreducible factors of the denominator (so it fully splits a reducible denominator into its linear/irreducible pieces, not merely its square-free parts). `expand_trig` reduces every integer multiple and sign; `contract_trig` is its inverse on a single circular angle. `simplify_assuming` applies only the stated kinds of assumption and leaves everything else untouched.

## API

| Name | Signature | Meaning |
| :--- | :--- | :--- |
| `rational_form` | `(const Expr& e) -> Result<RationalForm>` | The numerator and denominator of e as a single reduced fraction, each an expanded polynomial in the atoms of e, with their gcd divided out and a positive leading denominator. |
| `together` | `(const Expr& e) -> Result<Expr>` | e written as one reduced fraction numerator/denominator. Same errors as `rational_form`. |
| `cancel` | `(const Expr& e) -> Result<Expr>` | e with every common factor of its numerator and denominator cancelled. Equal to `together` on a single rational expression. |
| `numerator` | `(const Expr& e) -> Result<Expr>` | The numerator of the reduced fraction. |
| `denominator` | `(const Expr& e) -> Result<Expr>` | The denominator of the reduced fraction. |
| `apart` | `(const Expr& e, std::string_view var, ApartLevel level = irreducible) -> Result<Expr>` | Partial-fraction decomposition over the IRREDUCIBLE factors of the denominator over Q (so `1/(x^2-1)` splits into `(1/2)/(x-1) - (1/2)/(x+1)`, while `1/(x^2+1)` stays). `level=real` splits a real quadratic further into its two real linear factors (with `sqrt`); `level=complex` splits every quadratic into a complex conjugate pair (with `sqrt` and the unit `i`). A factor of degree >= 3 is not split at `real`/`complex`. |
| `collect` | `(const Expr& e, std::span<const std::string> variables) -> Result<Expr>` | e collected as a polynomial in `variables`: one term coefficient × product(var_i^e_i) for each distinct monomial. |
| `collect` | `(const Expr& e, std::span<const std::string> variables, const std::function<Result<Expr>(const Expr&)>& f) -> Result<Expr>` | The same, with `f` applied to each coefficient before it is multiplied back in (e.g., factor or simplify the coefficients). |
| `coefficient_list` | `(const Expr& e, std::string_view var) -> Result<std::vector<Expr>>` | The coefficients c₀, …, cₙ of e as a polynomial in `var` (cᵢ the coefficient of var^i, 0 where absent); empty for e = 0. |
| `coefficient` | `(const Expr& e, std::string_view var, std::size_t power) -> Result<Expr>` | The coefficient of var^power in e (0 when absent). |
| `factor_polynomial` | `(const Expr& e, std::string_view var) -> Result<Expr>` | e as a product leading × product(factor_i^multiplicity_i), with each factor an irreducible polynomial in `var` over Q and `leading` free of var. |
| `factor_terms` | `(const Expr& e) -> Result<Expr>` | The common factor of the terms of a sum pulled to the front: the rational content times the product of the lowest power of each atom common to every term, times the remaining sum. |
| `complete_square` | `(const Expr& e, std::string_view var) -> Result<Expr>` | a×var² + b×var + c written as a×(var + b/(2a))² + (c − b²/(4a)); a, b, c may be expressions free of var. |
| `expand_log` | `(const Expr& e) -> Result<Expr>` | log(ab) → log a + log b, log(a^n) → n log a, log(a/b) → log a − log b, for ln and log. Equal where every argument is positive. |
| `expand_power` | `(const Expr& e) -> Result<Expr>` | (ab)^c → a^c b^c, (a^b)^c → a^(bc), and log(a^b) → b log a. Equal where every base is positive (PowerExpand). |
| `expand_trig` | `(const Expr& e) -> Result<Expr>` | Forward (expand): every sin, cos, tan, cot, sec, csc, sinh, cosh, tanh, coth, sech, csch of a sum or an INTEGER multiple is written out recursively, through every sign, as a rational expression in the sin and cos (or sinh and cosh) of the bare argument -- so `sin(3x)` becomes a polynomial in `sin x`, `cos x`. A non-integer (half-angle) multiple is left as it stands. Exact for every real argument. (Previously it unfolded only one level and ignored negative multiples.) |
| `contract_trig` | `(const Expr& e, std::string_view var) -> Result<Expr>` | The way back: a polynomial in `sin(var)`, `cos(var)` (products and non-negative integer powers, coefficients free of var) is linearised into a sum of `cos(k var)` and `sin(k var)` -- so `sin(var)^2` becomes `1/2 - cos(2 var)/2`. `not_implemented` for a hyperbolic function, a second distinct angle, or any other var-dependence. |
| `expand_complex` | `(const Expr& e) -> Result<Expr>` | e as re + i×im with the symbol i the imaginary unit and every other symbol real (ComplexExpand). The errors of `nimblecas.complex_expressions::cartesian_form`. |
| `simplify_assuming` | `(const Expr& e, std::span<const Assumption> assumptions) -> Result<Expr>` | e simplified under the assumptions. Only the rewrites listed for each AssumptionKind are applied; every other part is simplified as usual. |
| `simplified_size` | `(const Expr& e) -> Result<std::size_t>` | The number of nodes of simplify(e). The errors of simplify. |
| `smaller_form` | `(const Expr& a, const Expr& b) -> Result<Expr>` | Whichever of a and b simplifies to the fewer nodes (a on a tie). The errors of simplify. |

## Structs and Enums

**`RationalForm`**: The result of `rational_form`.

| Member | Type | Meaning |
| :--- | :--- | :--- |
| `numerator` | `Expr` | The numerator of the reduced fraction. |
| `denominator` | `Expr` | The denominator of the reduced fraction. |

**`AssumptionKind`**: An enum class that specifies what kind of assumption is being made about a symbol.

| Value | Meaning |
| :--- | :--- |
| `equal` | Substitutes `value` for the symbol. |
| `positive` | Resolves abs(symbol), sqrt(symbol²), (symbol²)^(1/2) and sign(symbol). |
| `negative` | Resolves abs(symbol), sqrt(symbol²), (symbol²)^(1/2) and sign(symbol). |
| `nonzero` | Lets symbol^0 and symbol/symbol fold. |

**`Assumption`**: A fact about a symbol used when simplifying.

| Member | Type | Meaning |
| :--- | :--- | :--- |
| `symbol` | `std::string` | The name of the symbol. |
| `kind` | `AssumptionKind` | The kind of assumption (default: `AssumptionKind::positive`). |
| `value` | `Expr` | The value for `equal` kind (read only for other kinds; default: 0). |

## Error model

| Function | Error | When |
| :--- | :--- | :--- |
| `rational_form`, `together`, `cancel`, `numerator`, `denominator` | `not_implemented` | The expression is not a ratio of polynomials in its atoms, or the multivariate gcd computation exceeds the budget. |
| `rational_form`, `together`, `cancel`, `numerator`, `denominator` | `division_by_zero` | The denominator reduces to 0. |
| `apart` | `not_implemented` | The expression is not a ratio of polynomials in the variable, or the coefficients in `var` are not rational numbers, or the multivariate gcd computation exceeds the budget. |
| `apart` | `division_by_zero` | The denominator reduces to 0. |
| `apart` (`real`/`complex`) | `not_implemented` | A denominator factor of degree >= 3 cannot be split into linear factors here. |
| `contract_trig` | `not_implemented` | The input is not a polynomial in `sin`/`cos` of a single circular angle (a hyperbolic function, a second angle, or other var-dependence). |
| `collect`, `coefficient_list`, `coefficient` | `domain_error` | The input is not a polynomial in the variables. |
| `collect`, `coefficient_list`, `coefficient` | `not_implemented` | Degree exceeds 64 or the number of terms exceeds 20000. |
| `factor_polynomial` | `domain_error` | The input is not a polynomial in `var` with rational coefficients. |
| `factor_polynomial` | `not_implemented` | The factorization budget is exceeded. |
| `factor_terms` | `not_implemented` | The terms are not polynomials in their atoms. |
| `complete_square` | `domain_error` | The input does not have degree exactly 2 in `var`. |
| `expand_log`, `expand_power`, `expand_trig`, `expand_complex` | (from simplify) | The errors of `simplify` or, for `expand_complex`, of `cartesian_form`. |
| `simplify_assuming` | (from simplify) | The errors of `simplify`. |
| `simplified_size`, `smaller_form` | (from simplify) | The errors of `simplify`. |

## Example

```cpp
import nimblecas.rewrite;
import nimblecas.reader;
using namespace nimblecas;

auto parse = [](std::string_view s) { return nimblecas::reader::parse(s); };

// Rational form: 1/x + 1/y combines to (x + y)/(x*y)
const auto sum = parse("1/x + 1/y");
const auto combined = together(*sum);
// *combined == (x + y)/(x*y)

// Cancellation: (x^2 - 1)/(x - 1) reduces to x + 1
const auto frac = parse("(x^2 - 1)/(x - 1)");
const auto cancelled = cancel(*frac);
// *cancelled simplifies to x + 1

// Completion of the square: x^2 + 6x + 5 becomes (x + 3)^2 - 4
const auto quad = parse("x^2 + 6*x + 5");
const auto completed = complete_square(*quad, "x");
// *completed == (x + 3)^2 - 4

// Collection: a*x + b*x + c*x^2 becomes (a + b)*x + c*x^2
const auto expr = parse("a*x + b*x + c*x^2");
const auto collected = collect(*expr, std::vector<std::string>{"x"});
// *collected == (a + b)*x + c*x^2

// Expansion: sin(x + y) becomes sin(x)*cos(y) + cos(x)*sin(y)
const auto trig = parse("sin(x + y)");
const auto expanded = expand_trig(*trig);
// *expanded == sin(x)*cos(y) + cos(x)*sin(y)

// Factorization: 2*x^2 - 2 becomes 2*(x - 1)*(x + 1)
const auto poly = parse("2*x^2 - 2");
const auto factored = factor_polynomial(*poly, "x");
// *factored == 2*(x - 1)*(x + 1)

// Simplification with assumptions: sqrt(x^2) becomes x when x > 0
const Assumption positive_x{.symbol = "x", .kind = AssumptionKind::positive};
const auto radical = parse("sqrt(x^2)");
const auto simplified = simplify_assuming(*radical, std::array{positive_x});
// *simplified == x
```

## See also

- [expand.md](expand.md) — algebraic expansion (the dual of simplification)
- [simplify.md](simplify.md) — canonical simplification
- [symbolic.md](symbolic.md) — the `Expr` model and node kinds
- [Documentation hub](../Index.md)
