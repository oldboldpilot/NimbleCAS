# nimblecas.discrete_maps

Discrete dynamics: the classical maps (logistic, tent, Henon, standard, baker), orbits and periodic
points, cobwebs, rotation numbers, Sharkovskii's order, subshifts of finite type and kneading theory.

## Limits

- Counts, the zeta function and Sharkovskii's order are exact. Orbits, periodic points and multipliers
  are double precision findings, not proofs.
- `PeriodicPoint::stability` is `undecided` when a multiplier is within 1e-6 of the unit circle.
- `find_periodic_point` takes periods up to 4096. Its derivative is a central difference, so the map
  should be smooth near the orbit. It finds a point only from the given guess.
- `max_map_dimension` is 8 and `max_orbit_length` is 1,000,000.
- `rotation_number` returns `error_bound = 1 / count`. That bound holds only if the lift is continuous
  and increasing; the code does not check this.
- `baker_map`: in double precision every orbit reaches the line x = 0 after about 53 steps, because
  doubling shifts the digits out.
- `subshift_entropy` and `subshift_zeta_denominator` take at most 32 symbols, with entries at most 1000.
  `subshift_periodic_points` takes 1 <= n <= 256.
- `kneading_sequence` defaults to `tolerance = 0.0`, so a point is C only when it is exactly c.
  Tests pass 1e-9 to classify a near-critical point.

## API

| Name | Result |
| --- | --- |
| `max_map_dimension` | constant, 8 |
| `max_orbit_length` | constant, 1,000,000 |
| `DiscreteMap` | `std::function<Result<void>(std::span<const double>, std::span<double>)>` |
| `logistic_map(r)` | r x (1 - x) |
| `tent_map(mu)` | mu min(x, 1 - x) |
| `henon_map(a, b)` | (1 - a x^2 + y, b x) |
| `standard_map(k)` | Chirikov's standard map, (q, p) mod 2 pi |
| `baker_map()` | (x, y) -> (2 x mod 1, (y + floor(2 x)) / 2) on the unit square |
| `map_orbit(f, x0, count)` | x0, f(x0), ..., f^count(x0) |
| `CobwebPoint` | struct `{ double x; double y; }` |
| `cobweb(f, x0, count)` | cobweb of a map of the line: (x0, 0), (x0, x1), (x1, x1), ... |
| `MapStability` | `attracting`, `repelling`, `saddle`, `undecided` |
| `PeriodicPoint` | `orbit` (one minimal period), `multipliers`, `stability`, `residual` = \|f^period(x) - x\| |
| `find_periodic_point(f, guess, period)` | Newton's method from the guess for a point of period dividing `period` |
| `RotationNumber` | struct `{ double value; double error_bound; }` |
| `rotation_number(lift, x0, count)` | (F^n(x0) - x0) / n, in turns, for a lift F with F(x + 1) = F(x) + 1 |
| `sharkovskii_precedes(m, n)` | whether m comes strictly before n in Sharkovskii's order |
| `sharkovskii_forced(m, limit)` | the periods up to `limit` that period m forces, m included |
| `EntropyBounds` | struct `{ double lower; double upper; }`, bounds on the topological entropy |
| `subshift_entropy(adjacency, symbols)` | entropy bounds from the edge-count matrix, row by row |
| `subshift_periodic_points(adjacency, symbols, n)` | trace(A^n), the points fixed by the n-th iterate, as `BigInt` |
| `subshift_zeta_denominator(adjacency, symbols)` | det(I - t A), constant term first, as `BigInt` coefficients |
| `kneading_sequence(f, critical, count, tolerance)` | symbols L, C, R of f(c), f^2(c), ... for a unimodal map |
| `kneading_determinant(sequence)` | coefficients 1, e1, e1 e2, ... of the Milnor-Thurston determinant, e = +1 for L, -1 for R, 0 for C |

## Errors

| Error | When |
| --- | --- |
| `domain_error` | bad input: a size mismatch between x0 and the map, or an adjacency of the wrong shape |
| `undefined_value` | the map is not finite somewhere on the orbit, or an empty shift |
| `not_converged` | Newton's method found no periodic point from this guess, or the orbit found has a multiplier within 1e-5 of 1 and cannot be resolved |
| `not_implemented` | a size beyond the stated limits |
| `overflow` | a result beyond double |

The tests also expect an error (category not stated in the sources) for a period of 0 in
`find_periodic_point`, for `sharkovskii_precedes(0, 1)`, and for a symbol other than L, C or R in
`kneading_determinant`.

## Example

```cpp
using Vec = std::vector<double>;
const auto path = map_orbit(logistic_map(4), Vec{0.25}, 2);
// path->size() == 3, (*path)[1][0] == 0.75, (*path)[2][0] == 0.75
```
