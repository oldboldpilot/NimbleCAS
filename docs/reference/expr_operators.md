# `nimblecas.expr_operators` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/expr_operators/expr_operators.cppm`, `src/expr_operators/expr_operators.cpp`

The arithmetic operators for expressions, and the questions that symbolic modules ask of them. The
operators only build the tree; nothing is simplified. `elementary_form` simplifies, and `vanishes` and
`constant_in` answer questions about an expression without changing it.

Constants enter as `Rational` or `BigRational` through `exact_expr`. `polynomial_terms` writes an
expression as a polynomial in named variables, with the coefficients as expressions.

## Functions

| Function | Result |
|---|---|
| `operator+`, `operator-`, `operator*`, `operator/` | the binary operation on two expressions |
| `operator-` (unary) | the negation of an expression |
| `exact_expr` | the constant as an expression, from a `Rational` or a `BigRational` |
| `exp_of` | exp(e) |
| `elementary_form` | an equal expression, simplified |
| `vanishes` | true when e is proved to be 0 wherever it is defined |
| `constant_in` | the value of e written without `name`, when that is proved |
| `polynomial_terms` | e as a map from exponent vectors to coefficients, zero terms left out |
| `exponential_terms` | e as a sum of terms c x^n exp(k x), alike terms collected |
| `gaussian_mean` | the mean of such an e over a normal law of the variable, with symbols for its mean and variance |

`elementary_form` expands integer powers into products and powers, cancels a function with its inverse,
and rewrites exp(a + c ln u) as u^c exp(a) and ln(u exp(a)) as a + ln u.

## Limits

- `elementary_form` gives an equal expression for real arguments where e is defined. The result may be
  defined at more points.
- `vanishes` is one-sided. True is a proof that e is 0. False says nothing.
- `constant_in` returns nothing when independence from `name` is not proved.
- `exact_expr` holds numbers that fit an expression, which means 64-bit numbers.
- `polynomial_terms` takes coefficients that may be any expressions free of the variables. It does not
  handle degree above 64 or more than 20000 terms.

## Result type

| Name | Meaning |
| :--- | :--- |
| `PolynomialExponential` | One term `coefficient * x^power * exp(rate * x)`, for the variable `x` named in the call, with `power` an unsigned integer. `exponential_terms(e, name)` returns a list of these. |

## Errors

| Error | When |
|---|---|
| `overflow` | `exact_expr`: the number does not fit an expression |
| `domain_error` | `polynomial_terms`: e is not written as a polynomial in the variables, as with `1/x` or `sin(x)`; `exponential_terms`: e is not written as such a sum |
| `not_implemented` | `polynomial_terms` and `exponential_terms`: degree above 64 or more than 20000 terms |

## Example

From `tests/expr_operators_tests.cpp`: `(x - y) * (x + y) / -y` has the same value as `y - x^2/y`.

For the variables `x` and `y`, `polynomial_terms` of `(x + a*y)^2 - x^2 + sin(a)` has three terms. The
term in `x^2` cancels. The coefficient of `x*y` is `2*a`, that of `y^2` is `a^2`, and the constant term
is `sin(a)`.

Copied from `tests/expr_operators_tests.cpp`. The helper `e` parses text into an `Expr`:

```cpp
auto e(std::string_view text) -> Expr { return parse(text).value(); }

const auto terms = exponential_terms(e("(x + exp(a*x + b))^2 - x^2 + exp(-2*x)*sin(a)"), "x").value();
// terms.size() == 3: the x^2 terms cancel
auto r = exponential_terms(e("exp(x^2)"), "x");
// r == std::unexpected(MathError::domain_error)
```

The first call gives three terms, because the x^2 terms cancel. The square in the exponent of `exp(x^2)` is a domain error.

