# nimblecas.planar_systems

Planar autonomous systems x' = P(x, y), y' = Q(x, y). For polynomial fields with rational
coefficients the answers are exact.

## Limits

- `DynamicsVerdict::proved` and `refuted` are proofs; `undecided` says nothing either way.
- Degree at most 8. Equilibria must be isolated; a degenerate equilibrium with irrational
  coordinates may not be settled (`not_converged`). Exact arithmetic on fields of higher degree and
  on polygons of many sides is slow.
- Types `centre_or_focus` and `degenerate` are not decided. Focal values are computed only at
  rational equilibria; a centre is proved only when the divergence vanishes identically or the field
  is reversible about a line parallel to an axis.
- `dulac_global` recognises one kind of sum of squares only. No search for a Dulac function.
- Trapping regions are polygons, the flux strictly one way through every edge.
- Smooth non-polynomial fields have only `smooth_equilibrium`, `planar_orbit`-style numerics through
  `nimblecas.odesolve`, and no proofs.
- `find_limit_cycle`, `poincare_return`, `separatrices`, `nullclines`, `planar_orbit` are numerical.

## API

| Function | Result |
| --- | --- |
| `planar_equilibria` | all real equilibria, certified, with nonlinear type |
| `lyapunov_quantities` | focal values at a weak focus |
| `winding_number`, `equilibrium_index` | exact index |
| `dulac_test`, `dulac_global` | absence of periodic orbits, with certificate |
| `poincare_bendixson`, `regular_polygon` | existence of a periodic orbit in a trapping region |
| `lienard_theorem` | unique stable limit cycle |
| `equilibria_at_infinity` | Poincare compactification |
| `hamiltonian_of`, `potential_of`, `first_integrals` | integrals |
| `planar_rhs`, `planar_orbit`, `nullclines`, `separatrices`, `poincare_return`, `find_limit_cycle`, `smooth_equilibrium` | numerics |

## Errors

| Error | When |
| --- | --- |
| `domain_error` | variables other than x, y; bad polygon or rectangle; curve through an equilibrium |
| `not_implemented` | non-isolated equilibria, degree above the limit |
| `not_converged` | an exact decision or a Newton iteration did not finish |

## Example

```cpp
const PlanarField f{x - y - x * r2, x + y - y * r2};          // r' = r (1 - r^2)
const auto outer = *regular_polygon({}, two, 16);
const auto inner = *regular_polygon({}, half, 16);
const auto ring = poincare_bendixson(f, outer, inner);        // proved
```
