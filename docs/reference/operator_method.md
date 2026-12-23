# nimblecas.operator_method

**Author:** Olumuyiwa Oluwasanmi

Source: `src/operator_method/operator_method.cppm` and `operator_method.cpp`

Linear ordinary differential equations with constant rational coefficients, P(D) y = f, solved by the
inverse operator, and Cauchy-Euler equations. Namespace `nimblecas`. All arithmetic is exact. Every
solution is substituted back into the equation before it is returned.

```cpp
import nimblecas.operator_method;
```

## Right-hand sides

A right-hand side f is an exponential polynomial: a finite sum of
e^(a x) (C(x) cos(b x) + S(x) sin(b x)), with rational a and b, and polynomials C and S over the
rationals. The sums, products and non-negative integer powers of rationals, of the variable, and of
`exp`, `sin`, `cos`, `sinh` and `cosh` of k x (k rational, no constant phase) are read as such.
Phases, symbolic parameters and floating-point constants are `not_implemented`.

For Cauchy-Euler equations (on x > 0), the class is sums of products of x^a (rational a), `log(x)`,
and `cos` or `sin` of b log(x).

## Limits

- Degree of P: at most 32.
- An exponential polynomial: at most 64 terms, and polynomial degree at most 64.
- `particular_solution`: (digits of all coefficients of P, of a and of b, together) * (order + degree of the polynomial) must be at most 200. A coefficient of the polynomial must be at most 60 digits.
- `annihilator`: degree at most 128, and the digits of a and b times that degree at most 200.
- The complementary solution needs factors of degree 1 or 2 (see [`spectral_factors`](rsolve.md)).
- No initial or boundary value problems.

## Types

| Name | Meaning |
| :--- | :--- |
| `ExpPolyTerm` | One term e^(a x) (`cos_part` cos(b x) + `sin_part` sin(b x)), with rational `a`, and `b` >= 0 (`sin_part` is zero when b = 0). |
| `ExpPolynomial` | A list of `ExpPolyTerm`, ordered by (a, b), with no two alike and none zero. The zero function has no terms. |
| `LinearOdeSolution` | `particular` (a solution of P(D) y = f) and `basis` (the solutions of P(D) y = 0). The general solution is the particular one plus any linear combination of the basis, as many as the order of the equation. |
| `BigRationalPoly` | A polynomial with exact rational coefficients: coefficient i multiplies D^i, where D is d/dx. |

## API

| Function | Parameters and result |
| :--- | :--- |
| `to_exp_polynomial(f, variable)` | Reads the expression `f` as an `ExpPolynomial` in `variable` (x by default). Not implemented for anything outside the class. |
| `exp_polynomial_expr(f, variable)` | The `Expr` of an `ExpPolynomial`. |
| `apply_operator(p, y)` | The exponential polynomial P(D) y. Not implemented when the degree of P is above 32. |
| `annihilator(f)` | The monic operator of least degree, among products of ((D - a)^2 + b^2)^k and (D - a)^k, that sends `f` to zero. It is 1 for f = 0. |
| `particular_solution(p, f)` | A solution of P(D) y = f, by 1/P(D) with the exponential shift. Resonance is included. Domain error for P = 0. |
| `complementary_basis(p, variable)` | A basis of the solutions of P(D) y = 0: x^j e^(r x), x^j e^((u ± sqrt(d)) x), and x^j e^(u x) cos and sin of sqrt(-d) x, as needed. Domain error for P = 0. |
| `solve_linear_ode(p, f, variable)` | The `LinearOdeSolution`: `particular` and `basis` together. |
| `solve_cauchy_euler(coefficients, f, variable)` | A solution of sum of coefficients[k] x^k y^(k) = f on x > 0, with the last coefficient not zero. The substitution t = log x turns it into an equation with constant coefficients. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | P = 0; a zero leading coefficient in a Cauchy-Euler equation. |
| `not_implemented` | f outside the class; a factor of degree 3 or more; a degree or size limit above. |
| `overflow` | A constant of an `Expr` does not fit in 64 bits. |

## Example

From the test `polynomial_right_hand_side` in `tests/operator_method_tests.cpp`. The equation
y'' + y = x^2 has the particular solution x^2 - 2. The test checks the value of the solution at
several points, against x^2 - 2.

```cpp
import nimblecas.operator_method;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.evalnum;
import nimblecas.symbolic;
using namespace nimblecas;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value();
}
auto poly(std::initializer_list<std::int64_t> low_first) -> BigRationalPoly {
    std::vector<BigRational> c;
    for (const auto v : low_first) {
        c.push_back(q(v));
    }
    return BigRationalPoly::from_coeffs(std::move(c));
}
auto num(std::int64_t v) -> Expr { return Expr::integer(v); }
auto x() -> Expr { return Expr::symbol("x"); }

const auto s = solve_linear_ode(poly({1, 0, 1}), x().pow(num(2)));
const auto at_one = eval_double(s->particular, "x", 1.0);  // x^2 - 2 at x = 1, that is -1
```

## See also

- [`rsolve`](rsolve.md): recurrences, which are the discrete form of these equations.
- [`odesolve`](odesolve.md): numerical integration of the same equations.
- [Documentation hub](../Index.md)
