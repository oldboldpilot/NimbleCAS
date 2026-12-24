# `nimblecas.expr_operators` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/expr_operators/expr_operators.cppm`, `src/expr_operators/expr_operators.cpp`

The arithmetic operators for expressions, and the questions that symbolic modules ask of them. The
operators only build the tree; nothing is simplified. `elementary_form` simplifies, and `vanishes` and
`constant_in` answer questions about an expression without changing it.

Constants enter as `Rational` or `BigRational` through `exact_expr`. `polynomial_terms` writes an
expression as a polynomial in named variables, with the coefficients as expressions.

`exact_expr` is in the small interface `nimblecas.expr_operators.exact`, so that only its users depend on the types of exact numbers.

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

## Signatures

Declarations as in `src/expr_operators/expr_operators.cppm`, without their comments.

```cpp
import nimblecas.ratpoly.rational;
import nimblecas.bigrational;

Expr operator+(const Expr& a, const Expr& b);
Expr operator-(const Expr& a, const Expr& b);
Expr operator*(const Expr& a, const Expr& b);
Expr operator/(const Expr& a, const Expr& b);
Expr operator-(const Expr& a);
Result<Expr> exact_expr(const Rational& q);
Result<Expr> exact_expr(const BigRational& q);
Expr exp_of(const Expr& e);
Result<Expr> elementary_form(const Expr& e);
bool vanishes(const Expr& e);
std::optional<Expr> constant_in(const Expr& e, std::string_view name);
Result<PolynomialTerms> polynomial_terms(const Expr& e, std::span<const std::string> variables);
Result<std::vector<PolynomialExponential>> exponential_terms(const Expr& e, std::string_view name);
Result<Expr> gaussian_mean(const Expr& e, std::string_view name, const Expr& mean, const Expr& variance);
```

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
| `PolynomialTerms` | `std::map<std::vector<std::size_t>, Expr>`: the exponents of the variables, in their order, to the coefficient. |
| `PolynomialExponential` | One term `coefficient * x^power * exp(rate * x)`, for the variable `x` named in the call, with `power` an unsigned integer. `exponential_terms(e, name)` returns a list of these. |

## Errors

| Error | When |
|---|---|
| `overflow` | `exact_expr`: the number does not fit an expression |
| `domain_error` | `polynomial_terms`: e is not written as a polynomial in the variables, as with `1/x` or `sin(x)`; `exponential_terms`: e is not written as such a sum |
| `not_implemented` | `polynomial_terms` and `exponential_terms`: degree above 64 or more than 20000 terms |

## Example

From `tests/expr_operators_tests.cpp`, in the `polynomials` test. The helper `e` parses text into an `Expr`. (Indentation is removed.)

```cpp
import nimblecas.symbolic;
import nimblecas.reader;

auto e(std::string_view text) -> Expr { return parse(text).value(); }

const std::vector<std::string> xy{"x", "y"};
const auto p = polynomial_terms(e("(x + a*y)^2 - x^2 + sin(a)"), xy).value();
t.expect(p.size() == 3 && !p.contains({2, 0}), "three terms, x^2 cancels");
testing::expect_values(t, p.at({1, 1}), "2*a", "x y");
testing::expect_values(t, p.at({0, 2}), "a^2", "y^2");
testing::expect_values(t, p.at({0, 0}), "sin(a)", "constant");
```

The polynomial has three terms: the x^2 term cancels, and the coefficients of x y, y^2 and the constant term are 2*a, a^2 and sin(a).
