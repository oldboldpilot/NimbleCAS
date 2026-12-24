# `nimblecas.pde_symmetry` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/pde_symmetry/pde_symmetry.cppm`

Lie point symmetries, conservation laws and Noether's theorem for one partial differential equation. The equations are
those of `nimblecas.pde_analysis`: an expression F = 0 in the variables, the unknown and its derivatives. A symmetry is a
vector field X = sum xi_i d/dx_i + phi d/du whose coefficients depend on the variables and on the unknown. X is a symmetry
when its prolongation annihilates F wherever F = 0 (Olver, Applications of Lie Groups to Differential Equations). The
searches are exact linear algebra over the rationals. Each one finds everything in its stated finite-dimensional space of
polynomials and nothing outside it, so an equation may have further symmetries or conservation laws than those returned.

| Group | Name | What it is |
|---|---|---|
| Symmetries | `PointSymmetry` | The field X: `variables` holds xi_i, one for each variable, and `unknown` holds phi (default 0) |
| Symmetries | `prolongation_coefficient` | phi^J = D_J(phi - sum xi_i u_i) + sum xi_i u_(J,i), the coefficient of d/du_J in the prolongation of X |
| Symmetries | `apply_prolongation` | The prolongation of X applied to F |
| Symmetries | `is_lie_symmetry` | Whether the prolonged field annihilates F where F = 0. F is any expression linear in one of its derivatives, with a coefficient free of that derivative; the coefficient is taken as nonzero. `yes` and `no` are proofs, as for `prove_zero` |
| Symmetries | `determining_equations` | The linear equations for the coefficients xi1, xi2, .. and phi, each of which has to vanish. The unknown is one letter, F is polynomial, and one of its derivatives occurs linearly with a rational coefficient. Other symbols are allowed as constants, except names that start with xi or phi |
| Symmetries | `lie_point_symmetries` | A basis of the symmetries whose xi_i and phi are polynomials of total degree at most `degree` in the variables and the unknown. `degree` is at most 4. For a linear equation the basis contains the solutions phi(x, t) of that degree |
| Symmetries | `lie_bracket` | [X, Y] = X(Y) - Y(X), coefficient by coefficient |
| Symmetries | `StructureTable` | The alias `std::vector<std::vector<std::vector<Rational>>>`. Entry [i][j][k] is c in [X_i, X_j] = sum c X_k |
| Symmetries | `symmetry_algebra` | The structure table of a list of fields. At most 200 linearly independent fields with polynomial coefficients. `domain_error` when they are dependent or do not span a Lie algebra |
| Conservation laws | `euler_operator` | E(L) = sum (-1)^\|J\| D_J (dL/du_J), which vanishes identically exactly for a total divergence. The equation of `space` is not used |
| Conservation laws | `divergence_potential` | P with sum D_i P_i = G, for a polynomial G. `domain_error` when G is not a total divergence |
| Conservation laws | `ConservationLaw` | `multiplier` and `fluxes`, with sum D_i fluxes_i = multiplier F identically, so the divergence vanishes on every solution. There is one flux for each variable; for the time it is the density |
| Conservation laws | `conservation_laws` | One law for each element of a basis of the multipliers that are polynomials of total degree at most `degree` in the variables, the unknown and its derivatives of order at most `order`, except the derivative that F = 0 determines. `degree` and `order` are at most 4, and there are at most 2000 monomials |
| Noether | `noether_law` | When X is a symmetry of the integral of L up to a divergence, the law whose multiplier is the characteristic phi - sum xi_i u_i of X, a multiplier of E(L) = 0. `domain_error` when X is not such a symmetry. L has order at most 4, and L and the coefficients of X are polynomials; other symbols are allowed as constants |

## Limits

- The searches cover only the stated degrees and orders. An equation may have further symmetries or conservation laws
  than the ones returned.
- `is_lie_symmetry` takes the coefficient of the linear derivative as nonzero. A `yes` depends on that.
- `symmetry_algebra` takes at most 200 linearly independent fields, with polynomial coefficients.
- `lie_point_symmetries` and `conservation_laws` take degrees of at most 4, and `conservation_laws` takes orders of at
  most 4 and at most 2000 monomials.
- `noether_law` takes a Lagrangian of order at most 4.
- A coefficient that does not fit the 64-bit fractions of an expression gives `overflow`.

## Errors

Errors are returned as a `MathError` in a `Result`.

| Error | Where it is returned |
|---|---|
| `domain_error` | A malformed equation, or arguments outside the stated range. Examples: `divergence_potential` when G is not a total divergence; `symmetry_algebra` when the fields are dependent; `noether_law` when X is not a symmetry |
| `not_implemented` | An equation outside the stated class |
| `overflow` | A coefficient that does not fit the 64-bit fractions of an expression |

## Example

The tests build equations with the helpers `pde`, `e` and `same`, and the field `field`, all defined at the top of
`tests/pde_symmetry_tests.cpp`. `same` checks with `prove_zero` that two expressions agree. The calls below are copied
from the tests:

```cpp
import nimblecas.pde_analysis;
import nimblecas.tensor_algebra.zero;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.pde;

auto e(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("missing")); }

const Pde line = pde("u_xx", {"x"});
const PointSymmetry rotation{.variables = {e("-u")}, .unknown = e("x")};
t.expect(same(prolongation_coefficient(line, rotation, {1}).value(), "1 + u_x^2"), "u_x");
t.expect(same(prolongation_coefficient(line, rotation, {2}).value(), "3*u_x*u_xx"), "u_xx");
t.expect(is_lie_symmetry(line, rotation) == Proof::yes, "straight lines stay straight");
```

The rotation of the (x, u) plane is a symmetry of u_xx = 0. Its first prolongation coefficient is 1 + u_x^2, its second
is 3 u_x u_xx, and `is_lie_symmetry` returns `yes`.

## Verification

`tests/pde_symmetry_tests.cpp` takes its symmetry groups from Olver, Applications of Lie Groups to Differential
Equations: examples 2.41 (heat), 2.42 (Burgers), 2.44 (Korteweg-de Vries) and 4.36 (its conservation laws). Its tests
cover the prolongations, the symmetry groups, the symmetry algebras, the determining equations, the conservation laws
and Noether's theorem.
