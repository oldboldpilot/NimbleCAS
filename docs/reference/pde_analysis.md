# `nimblecas.pde_analysis` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/pde_analysis/pde_analysis.cppm`, `src/pde_analysis/equations.cpp`, `src/pde_analysis/solutions.cpp`

Partial differential equations, symbolically: classification of second-order equations, characteristics, Charpit's
equations, transport and conservation laws, reductions by travelling waves and similarity, fundamental solutions and
Green's functions for the Laplace, screened Laplace, biharmonic, heat and advection-diffusion operators, and eleven named
exact solutions. An equation is given as an expression F = 0 in named variables and an unknown. Every solution that is
returned has been substituted into its equation, and the zero test has proved the result zero. A solution for which that
proof fails is not returned. The zero test and the rational arithmetic are those of the modules the file imports, and
the results are classical: they are valid where their expression is smooth. The operator classification that
`evolution_symbol` feeds is in `nimblecas.operator_theory`.

| Group | Name | What it is |
|---|---|---|
| Equations | `kMaxPdeVariables` | The largest number of variables of an equation, 6 |
| Equations | `kMaxPdeOrder` | The largest order of a derivative, 8 |
| Equations | `Pde` | F, which has to vanish, the variables (distinct single letters, not `e` or `pi`) and the unknown (default `u`) |
| Equations | `DerivativeOrders` | One order for each variable |
| Equations | `make_pde` | Checks the names and writes every derivative in its standard form. `domain_error` for no variables, more than 6, names that are not distinct letters, the names `e` or `pi`, or a derivative of order above 8 |
| Equations | `derivative_symbol` | The symbol of a derivative of the unknown. `domain_error` when the orders do not match the variables, an order is above 8, or the total is above 16 |
| Equations | `derivative_orders` | The orders of a symbol; nothing if it is not the unknown or one of its derivatives |
| Equations | `derivatives_in` | The derivatives that occur in an expression, the unknown included, each once, highest total order first |
| Equations | `jet_derivative` | The total derivative D_i of an expression in the variables, the unknown and its derivatives. `domain_error` for a variable index out of range; `not_implemented` when the total order would exceed 16 |
| Equations | `pde_residual` | F with the unknown replaced by an expression in the variables. `domain_error` when that expression contains derivatives or the equation is malformed |
| Equations | `verify_solution` | Substitutes a solution and proves F zero. `yes` and `no` are proofs, as for `prove_zero`; otherwise `undecided` |
| Equations | `verify_implicit_solution` | Whether every function with relation = 0 solves F, where the derivative of the relation in the unknown is not zero. `yes` is a proof; otherwise `undecided`, because the relation itself is not used to simplify |
| Second order | `PdeType` | `elliptic`, `hyperbolic`, `ultrahyperbolic`, `parabolic` or `degenerate`, by the signs of the principal part |
| Second order | `SecondOrderType` | The type, the counts of positive, negative and zero signs, and a transform with transform^T A transform diagonal |
| Second order | `principal_part` | The matrix A of the principal part, with the off-diagonal entries halved. `domain_error` for an equation that is not of order 2 |
| Second order | `classify_pde` | The type at a point, exactly. `at` gives rational values to the symbols of A. `domain_error` when one is missing; `not_implemented` when a value is not rational |
| Second order | `CharacteristicSlopes` | The discriminant b^2 - ac and the optional pair of slopes |
| Second order | `characteristic_slopes` | The characteristic slopes dy/dx = (b +- sqrt(b^2 - ac)) / a of two variables. `domain_error` unless there are exactly two variables. No slopes when a is identically zero |
| First order | `CharacteristicSystem` | The variables, unknown and derivatives of the Charpit equations along a parameter s |
| First order | `characteristic_system` | The Charpit equations, or Lagrange's when F is linear in the derivatives. `domain_error` unless the equation is of first order |
| First order | `CharacteristicPoint` | The position x, the value u and the gradient p at one point |
| First order | `CharacteristicStrip` | The points of a traced characteristic and `drift`, the largest \|F\| along it, which is evidence of the error |
| First order | `trace_characteristic` | Integrates the Charpit system numerically, with relative tolerance 1e-10. `domain_error` unless \|F\| <= 1e-8 at the start, 2 <= count <= 10000, and every other symbol of F is bound in `constants` |
| First order | `complete_integral` | A complete integral with as many constants a1, a2, ... as variables, for F free of the variables and of u and linear in some p_k or in p_k^2 only, and for Clairaut's equation. The result is checked by substitution. `domain_error` for an equation that is not of first order or that already contains a1 .. an; `not_implemented` otherwise |
| First order | `TransportProblem` | The variables (time last), one speed for each variable but the last, the growth c, the source d and the initial data. Speeds, c and d are free of the variables |
| First order | `solve_transport` | The solution of u_t + sum speed_i u_(x_i) = c u + d with u = initial at t = 0. A growth that is not proved zero is taken as nonzero. `domain_error` for a wrong shape, or a coefficient that depends on a variable, or initial data that depends on time |
| First order | `conservation_law_solution` | The relation u - initial(x - a(u) t) = 0 for u_t + a(u) u_x = 0, which defines the solution until the first shock. `domain_error` unless the speed is free of x and t and the initial data is free of t and u; `not_implemented` unless the relation is proved to solve the equation |
| First order | `breaking_time` | The time -1 / min of d/dx a(initial(x)) over [lower, upper], when that slope is negative somewhere, else nothing. Numerical: the minimum is taken over 4096 sample points and then refined, and a narrower minimum is missed. `domain_error` for non-finite bounds or lower not below upper |
| Constant coefficients | `evolution_symbol` | The Fourier symbol of the operator P in u_t = P(d/dx) u, with rational constant coefficients, in two variables x and t. `not_implemented` for variable coefficients or an equation that is not of this form |
| Constant coefficients | `dalembert_solution` | The d'Alembert solution of u_tt = c^2 u_xx with the given displacement and velocity at t = 0. `domain_error` when the data contain t or u, or c contains x or is proved zero; `not_implemented` when the velocity has no antiderivative that `nimblecas.symint` finds |
| Reduction | `ReducedEquation` | The ordinary equation for f(z), written as a `Pde` in z, the argument of f and the amplitude, so that u = amplitude f(argument) |
| Reduction | `travelling_wave_reduction` | u = f(sum k_i x_i) for constants k_i. `domain_error` when F contains a variable explicitly, when it contains a constant z or f, or when the wave vector has the wrong length |
| Reduction | `ScalingSymmetry` | The exponents of the scaling of each variable and of the unknown |
| Reduction | `scaling_symmetries` | A basis of the scalings that multiply F by a power of s, with x_i -> s^(variables_i) x_i and u -> s^unknown u. `not_implemented` unless F is, after expansion, a sum of products of powers of symbols; constants are not scaled. `domain_error` when F contains no derivative |
| Reduction | `similarity_reduction` | Two variables with weights (a, b) of (x, t) and c of u, giving u = t^(c/b) f(x t^(-a/b)). `domain_error` for b = 0 or for a scaling that is not a symmetry |
| Reduction | `lift_reduction` | The function u from a solution f of the reduced equation |
| Fundamental solutions | `FundamentalOperator` | `laplace` (-Delta), `screened_laplace` (-Delta + k^2 with k > 0), `biharmonic` (Delta^2), `heat` (d/dt - D Delta with D > 0) and `advection_diffusion` (d/dt - D Delta + v d/dx) |
| Fundamental solutions | `FundamentalSolution` | The equation, the fundamental solution G as `value`, and for a steady operator the radial form in r = \|x\| |
| Fundamental solutions | `fundamental_solution` | G with L G = delta at the origin (and at t = 0, with G = 0 before, for the time-dependent operators). Dimension 1, 2 or 3; `domain_error` otherwise |
| Fundamental solutions | `verify_fundamental_solution` | Whether L G = 0 away from the origin and the weight of the point source is 1. `yes` is a proof. The weight is the flux through a small sphere, or for the heat kernel the integral over space |
| Fundamental solutions | `GreenDomain` | `half_space_dirichlet` (last coordinate > 0), `half_space_neumann` and `ball_dirichlet` (\|x\| < R, not in dimension 1) |
| Fundamental solutions | `GreenFunction` | The variables, the value G, and the squared distance to the source and to its image |
| Fundamental solutions | `laplace_green_function` | G with -Delta G = delta(x - s) in the domain, for a source point (a, b, c), as many coordinates as the dimension. Dimension 2 or 3 only; `domain_error` otherwise |
| Fundamental solutions | `verify_green_function` | Whether G is harmonic away from the source and satisfies the boundary condition. `yes` is a proof. The image term has no singularity where the source point is inside the domain |
| Named solutions | `ExactSolution` | Eleven named solutions: `heat_gaussian`, `heat_step`, `heat_half_line`, `burgers_shock`, `kdv_soliton`, `kdv_two_solitons`, `mkdv_soliton`, `fisher_front`, `sine_gordon_kink`, `liouville` and `porous_medium` |
| Named solutions | `NamedSolution` | The equation and the exact solution |
| Named solutions | `exact_solution` | The named solution, substituted and proved before it is returned. `not_implemented` when the proof fails |

`evolution_symbol` is in the small interface `nimblecas.pde_analysis.evolution`, so that only its users depend on
[`nimblecas.operator_theory`](operator_theory.md). `evolution_operator` gives the coefficients of the same operator, that of (d/dx)^k in place k.

`classify_pde`, `PdeType` and `SecondOrderType` are in the small interface `nimblecas.pde_analysis.type`, so that only their users
depend on [`nimblecas.bigmatrix`](bigmatrix.md). `principal_part_at` gives the matrix that it classifies.

## Limits

- Solutions are classical. They are valid where their expression is smooth, and they are returned only after the zero
  test has proved the substitution zero. A failed proof gives `not_implemented`, not a wrong answer.
- `verify_solution` and `verify_implicit_solution` return `undecided` when the zero test cannot decide. Only `yes` is a
  proof of a solution, and `verify_implicit_solution` never returns `no`.
- The unknown and its derivatives are named as in `make_pde`. An equation outside the class stated for a function gives
  `not_implemented`.
- The principal part, the characteristics and the type apply to second-order equations; the characteristics are for two
  variables only.
- `trace_characteristic` is numerical and its `drift` is evidence of the error, not a bound on it.
- `breaking_time` is numerical, with 4096 sample points, and can miss a minimum narrower than the sampling.
- A `TransportProblem` has speeds, growth and source free of the variables, and initial data free of the time.
- `scaling_symmetries` does not scale constants, and `similarity_reduction` is for two variables.
- `fundamental_solution` covers dimensions 1 to 3, and `laplace_green_function` covers dimensions 2 and 3.
- `exact_solution` covers the eleven named solutions of the table and no others.

## Errors

Errors are returned as a `MathError` in a `Result`. The table lists the cases named in the interface comments; each
function's comment gives its exact conditions.

| Error | Where it is returned |
|---|---|
| `domain_error` | `make_pde` (no variables, more than 6, names not distinct letters, `e` or `pi`, order above 8); `derivative_symbol`; `pde_residual`; `verify_implicit_solution` (an equation that is not valid); `principal_part` (order not 2); `characteristic_slopes` (not two variables); `characteristic_system` (not first order); `trace_characteristic` (see the table); `complete_integral` (not first order); `solve_transport`; `conservation_law_solution`; `breaking_time`; `evolution_symbol` (not two variables); `dalembert_solution`; `travelling_wave_reduction`; `scaling_symmetries` (no derivative); `similarity_reduction`; `fundamental_solution` (dimension outside 1 to 3); `laplace_green_function` (dimension outside 2 to 3) |
| `not_implemented` | `classify_pde` (a value that is not rational); `jet_derivative` (total order above 16); `evolution_symbol` (variable coefficients); `dalembert_solution`; `scaling_symmetries`; `complete_integral`; `solve_transport`; `conservation_law_solution`; `exact_solution` (proof fails) |

## Example

The tests build equations with the helpers `pde` and `e`, which parse the text and call `make_pde`. From
`tests/pde_analysis_tests.cpp`, in the `equations` test:

```cpp
import nimblecas.symbolic;
import nimblecas.reader;

auto e(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("missing")); }

auto pde(std::string_view s, std::vector<std::string> v) -> Result<Pde> { return make_pde(e(s), std::move(v)); }

const Pde p = pde("u_tx + u*u_x", {"x", "t"});
t.expect(p.equation == e("u_xt + u*u_x"), "the standard order of the letters");
t.expect(derivative_orders(p, "u_xxt") == DerivativeOrders{2, 1}, "u_xxt");
```

The equation written as u_tx + u*u_x is stored as u_xt + u*u_x, and u_xxt has the orders 2 in x and 1 in t.

## Verification

`tests/pde_analysis_tests.cpp` compares the results with classical results derived by hand at each check, or taken
from Evans, Partial Differential Equations, chapters 2 to 4. Its tests cover the equations and their derivatives, the
classification, the characteristics and Charpit's equations, the constant-coefficient evolution and wave problems, the
reductions, the fundamental solutions and Green's functions, and the named solutions.
