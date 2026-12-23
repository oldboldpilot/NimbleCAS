# `nimblecas.orbit_families` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/orbit_families/orbit_families.cppm`, `orbit_families.cpp` · Tests: `tests/orbit_families_tests.cpp`

Periodic and quasi-periodic orbits of the restricted three-body problem without any assumed
symmetry: multiple shooting, pseudo-arclength continuation of families through their bifurcations,
invariant tori (Lissajous and quasi-halo orbits) and connections between invariant manifolds.
Depends on [`three_body`](three_body.md) and, internally, [`symbolic`](symbolic.md),
[`odesolve`](odesolve.md), [`nlsolve`](nlsolve.md), [`floquet`](floquet.md),
[`eigensolve`](eigensolve.md) and [`bifurcation`](bifurcation.md).

```cpp
import nimblecas.orbit_families;   // namespace nimblecas::astro
```

## Limits

- Continuation is single shooting on a symbolic form of the equations. It costs seconds for each
  member, and many seconds for a very unstable orbit.
- Bifurcation events are located from the stability indices. A test function is read at
  consecutive members. Two events of one kind within one step are missed. An event is interpolated
  and then refined by correction, where the family allows that.
- Continuation stops early where it cannot go on, and returns the members it reached. It is
  `not_converged` when fewer than two members are reached.
- An unstable orbit needs a close guess. Without one, multiple shooting may return another orbit
  altogether. Pass the Jacobi constant to pin the orbit down.
- `correct_orbit` takes a period of at most 20 and 1 to 20 arcs. The orbit found is the one near
  the guess.
- Tori have an amplitude above 0 and at most 0.2, and an odd number of nodes from 5 to 41. The
  nodes must resolve the torus, or the result is `not_converged`.
- `manifold_section` takes at most 200 phases. A departure that does not arrive at the section
  within 20 time units is left out.
- The offset of `manifold_section` and `manifold_connection` must not be zero nor exceed 0.1 in
  size; otherwise they return `domain_error`.
- `manifold_connection` tries both signs of each eigenvector. It is `not_converged` when no pair
  of points on the two manifolds can be made to meet.

## API

| Function | Result |
| :--- | :--- |
| `correct_orbit` | multiple shooting from a guess of state and period, optionally with a Jacobi constant |
| `continue_orbit_family` | pseudo-arclength continuation of a family, with the bifurcations met on the way |
| `quasi_periodic_orbit`, `torus_state` | an invariant circle of the stroboscopic map, and its trigonometric interpolation |
| `manifold_section` | where the unstable manifold of an orbit first meets `x = value` or `y = value` |
| `manifold_connection` | the cheapest join of two manifolds on a section, with the impulse that makes it |

| Type | Contents |
| :--- | :--- |
| `FamilyBifurcation` | `fold`, `branch`, `period_doubling`, `krein` |
| `FamilyEvent` | `kind`, `after` (between members `after` and `after + 1`), `jacobi`, `period` |
| `OrbitFamily` | `members` (the start first) and `events` |
| `FamilyOptions` | `step` 0.01, `max_step` 0.02, `members` 10 (at most 200), `direction` `-1` |
| `InvariantTorus` | `curve`, `period`, `rotation`, `jacobi` |
| `SectionPoint` | `state`, `phase`, `duration` (negative on a stable manifold) |
| `ManifoldConnection` | `departure`, `arrival`, `position_gap`, `delta_v` |

`manifold_connection` uses 40 phases on each manifold by default.

## Errors

| Error | Meaning |
| :--- | :--- |
| `domain_error` | bad input, or no orbit of the requested kind there: a period above 20, arcs outside 1 to 20, an orbit that does not close, an amplitude outside (0, 0.2], nodes that are not odd from 5 to 41, no pair of multipliers on the unit circle, a count outside 1 to 200 |
| `not_converged` | a correction, a continuation or an integration did not finish; fewer than two members; no join found |
| `overflow` | a result is not finite |

## Example

From `tests/orbit_families_tests.cpp`, for the Earth and Moon (`mu = 0.012150585`):

```cpp
const auto start = lyapunov_orbit(mu, 1, 0.015);
const auto family = continue_orbit_family(*start, mu, {.step = 0.02, .max_step = 0.03, .members = 4,
                                                        .direction = 1});
const auto again = correct_orbit(halo->state, 1.001 * halo->period, mu, 4, halo->jacobi);
const auto join = manifold_connection(*first, *second, mu, 1e-4, SectionAxis::x, 1.0 - mu, 20);
```

The test checks that the continued planar family, from the L1 Lyapunov orbit, has an event of kind
`branch` at Jacobi constant `3.1863548971591` and period `2.7429940749`, to `1e-5` and `1e-4`. That
is where the halo family crosses it.

## How it is tested

The branch point of the L1 planar family was found with scipy 1.16 DOP853 and brentq on the
variational equations. The other checks propagate the results with
[`three_body`](three_body.md) at points the solvers did not use. Re-correcting the halo orbit from
1.001 times its period returns the same orbit to `1e-8`. An orbit about L4, which has no symmetry
about the x axis, closes to `1e-8`. The invariant tori are invariant to `1e-7` between their nodes.
A connection meets on the Moon's section, `x = 1 - mu`, to within `1e-7`, and its departure point
keeps the first orbit's Jacobi constant to `1e-5`.
