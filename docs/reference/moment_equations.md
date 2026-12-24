# `nimblecas.moment_equations` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/moment_equations/moment_equations.cppm`, `src/moment_equations/moment_equations.cpp`

The equations of the moments E[x_1^p_1 ... x_n^p_n] of a stochastic differential equation, exact where
they close, and with a stated closure where they do not. The equation is given as a `Sde` of
[`stochastic_calculus`](stochastic_calculus.md).

For a process with polynomial coefficients, the generator maps a monomial to a polynomial. So
d/dt E[x^p] is a linear combination of moments. The coefficients may contain parameters and the time. A
higher moment that is needed but not kept is replaced by the `MomentClosure` chosen. The results are
formal: that the moments exist is not checked.

## Functions

| Function | Result |
|---|---|
| `moment_equations` | the equations of all moments of total order 1 to `order`, as a `MomentSystem`, with the `MomentClosure` given (default `none`) |
| `linear_moments` | the matrix A and vector b of m' = A m + b, for a system linear in the moments |
| `cumulant_from_moments` | the cumulant with these powers as a polynomial in the moments |
| `moment_from_cumulants` | the moment with these powers as a polynomial in the cumulants, whose symbols are named such as `k_2_0` |
| `moment_name` | the symbol of a moment, such as `m_2_0` for the powers 2 and 0 |

`MomentSystem` holds the moments, their symbols in `names`, the derivative of each in `derivatives`, and
`closed`, which is true when no closure was used.

## Closures

| `MomentClosure` | A moment above the order that is kept is replaced by |
|---|---|
| `none` | nothing: `undefined_value` if one is needed |
| `zero_moments` | 0 |
| `zero_cumulants` | the value for which all cumulants above the order are 0; order 2 is the Gaussian closure, and order 1 replaces E[f(x)] by f(E[x]) |
| `lognormal` | the moment of the lognormal law with the same moments of order 1 and 2; order 2 only |

## Types

| Name | Meaning |
| :--- | :--- |
| `MomentIndex` | The powers p, one for each variable. A moment is named by them, as in `moment_name`. |
| `LinearMoments` | `matrix` (one `ExprRow` for each row of A) and `constant` (b), for m' = A m + b. Returned by `linear_moments`. |

## Limits

- The order must be from 1 to 12. More than 500 moments gives `not_implemented`.
- A closure makes the equations an approximation, unless the process has the property that the closure
  assumes. `closed` is then false.
- `linear_moments` accepts only a system that is linear in the moments. A system that has been closed by
  `zero_cumulants` is not linear in general.
- Cumulants and moments are limited to a total order of 12. The product of the powers, each plus 1, must
  not exceed 64. That limit also applies to `zero_cumulants`.
- The drift and the products of the noise coefficients must be polynomials in the variables, as must the
  jump sizes and intensities.

## Errors

| Error | When |
|---|---|
| `domain_error` | `check_sde` fails; coefficients are not polynomials; order outside 1 to 12; `lognormal` with an order other than 2; `linear_moments` on a non-linear system; cumulant powers of 0 or total order above 12 |
| `not_implemented` | more than 500 moments; the product of the powers, each plus 1, above 64 |
| `undefined_value` | higher moments are needed and the closure is `none` |

## Example

The example is from the `exact` test in `tests/moment_equations_tests.cpp`. The helper `e` parses text into an `Expr`.
The process is dX = k(q - X) dt + s X^(1/2) dW. Its noise is not a polynomial, but its square is.

```cpp
import nimblecas.stochastic_calculus;
import nimblecas.symbolic;
import nimblecas.reader;

auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }

const Sde root{.variables = {"x"}, .drift = {e("k*(q - x)")}, .noise = {{e("s*x^(1/2)")}}};
const auto m = moment_equations(root, 2).value();
t.expect(m.closed && m.names == std::vector<std::string>{"m_1", "m_2"}, "two moments, exact");
expect_values(t, m.derivatives.front(), "k*(q - m_1)", "mean");
expect_values(t, m.derivatives.back(), "2*k*q*m_1 - 2*k*m_2 + s^2*m_1", "second moment");
```

The two moment equations close exactly. The mean has derivative k(q - m_1), and the second moment has derivative
2kq m_1 - 2k m_2 + s^2 m_1.

