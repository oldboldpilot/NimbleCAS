# Integrate and differentiate

**Author:** Olumuyiwa Oluwasanmi

Symbolic modules return an expression that can be checked. Numerical modules return a value with
an error estimate.

## Which module

| Problem | Module | Function |
| :--- | :--- | :--- |
| Derivative of an expression | `diff` | `differentiate` |
| Taylor polynomial of an expression about a point | `series` | `taylor_polynomial` |
| Indefinite integral of an expression, symbolic | `symint` | `integrate` |
| Definite integral of an expression, symbolic | `symint` | `integrate_definite` |
| Integral of a rational function, exact, with logarithms | `integrate` | `integrate_rational` |
| Limit of an expression | `limits` | `limit` |
| Gradient, divergence, curl | `vectorcalc` | `gradient`, `divergence`, `curl` |
| Definite integral of a function of one variable, numerical, with an error estimate | `quadrature` | `integrate_adaptive` |
| Integral with an endpoint singularity | `quadrature` | `integrate_endpoint_singular` |
| Integral over a box in several dimensions | `quadrature` | `integrate_box` |

## Examples

Symbolic indefinite integral. From `tests/symint_tests.cpp`, test `power_rule_x_squared`.

```cpp
import nimblecas.symbolic;
import nimblecas.integrate;

const auto x = Expr::symbol("x");
auto F = integrate(x.pow(Expr::integer(2)), "x");
// F is x^3/3. The test also checks that differentiating F with respect to x gives x^2 back.
```

Numerical definite integral. From `tests/quadrature_tests.cpp`, test `finite_ranges`, first check.

```cpp
import nimblecas.quadrature;

auto r = integrate_adaptive([](double x) { return std::exp(x); }, 0.0, 1.0);
// r->value is e - 1 to the test's tolerance. r->error is the estimated absolute error.
```

## Limits

- Symbolic integration covers a fixed class of integrands. Every antiderivative it returns is
  checked to differentiate back to the integrand. Outside that class it returns `not_implemented`.
- `integrate_rational` returns rational residues only in its first form. The extended form includes
  algebraic residues.
- `taylor_polynomial` is a truncated sum. It is not a closed form for the function.
- `limits` decides only a narrow class: continuity, L'Hopital for 0/0, and rational functions at
  infinity. Any other limit returns an honest `MathError`.
- `integrate_adaptive` gives an estimate of the error, not a bound. A peak that falls between all
  sample points is not seen. On an infinite range, put a breakpoint at a peak that is far from the
  finite limit, or from 0.
- `integrate_endpoint_singular` refuses a singularity that rounding hides, for example 1/sqrt(1-x)
  on [0, 1]. Use `integrate_endpoint_distances` for that case.
- The cost of `integrate_box` grows quickly with the dimension. Above about 7 dimensions, use
  `qmc` or `montecarlo`.
- Integrals over an infinite range of a slowly decaying oscillation are not supported.
