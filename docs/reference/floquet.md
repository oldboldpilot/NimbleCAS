# nimblecas.floquet

Floquet theory of periodic linear systems x' = A(t) x, Hill's and Mathieu's equations, and the
multipliers of periodic orbits of autonomous systems.

## Limits

- Double precision. A stability verdict is about the computed monodromy matrix and its estimated
  error; it is not a proof. `undecided` means an error of that size could move a multiplier across
  the unit circle. A centre or any multiplier on the circle is always `undecided`.
- `Monodromy::error_estimate` is the change between two accuracies plus rounding, not a bound.
- Dimension at most 32, and at most 8 with the symplectic integrator.
- `find_periodic_orbit` is single shooting: it needs a good guess, fails for strongly repelling
  orbits (where the flow over a period blows up), and may return a multiple of the minimal period.
- Mathieu regions, exponents, tongues and charts: |q| <= 400 and tongues up to 40 (the
  discriminant alone, found by integration, goes to |q| = 500). The characteristic values are those of
  `nimblecas.special`.
- `floquet_factorisation` verifies exp(kTR) = M^k to 1e-6 relative and refuses otherwise.

## API

| Function | Result |
| --- | --- |
| `monodromy(A, n, T, options)` | M, error estimate, integral of tr A, Phi(t) |
| `Monodromy::liouville_defect` | \|det M exp(-∫tr A) - 1\| |
| `symplectic_defect(M, n)` | \|\|M^T J M - J\|\| |
| `floquet_multipliers`, `floquet_exponents` | eigenvalues of M; log(mu)/T |
| `floquet_stability(M, n, error)` | asymptotically_stable, unstable or undecided |
| `floquet_factorisation` | Phi(t) = P(t) exp(Rt), R real, P of period T or 2T |
| `complex_floquet_factorisation` | Phi(t) = P(t) exp(Bt), B complex, P of period T |
| `principal_fundamental_matrix` | Phi(t, t0) |
| `orbit_monodromy` | monodromy of the variational equation along a solution |
| `hamiltonian_spectrum` | reciprocal pairs, Krein signatures, strong stability |
| `hill_discriminant(q, T)` | trace of M for y'' + q(t) y = 0 |
| `hill_determinant(a, theta)` | the same by Hill's infinite determinant, period pi |
| `hill_characteristic_values(theta, count)` | tongue edges for a + 2 sum theta_k cos 2kx |
| `mathieu_discriminant`, `mathieu_region`, `mathieu_exponent`, `mathieu_tongue`, `mathieu_stability_chart` | Mathieu's equation |
| `find_periodic_orbit(f, x0, T0)` | point, period, multipliers, orbital stability |

## Errors

| Error | When |
| --- | --- |
| `domain_error` | sizes, non-finite input, period not positive, q out of range, pole of Hill's determinant |
| `undefined_value` | the coefficient or vector field is not finite |
| `overflow` | the solution or a result does not fit in a double |
| `not_converged` | steps or Newton iterations exhausted, an equilibrium instead of an orbit, a failed check |
| `not_implemented` | dimension above the limit, tongue above 40 |

## Example

The Markus-Yamabe system has frozen eigenvalues with negative real part for every t and is still
unstable:

```cpp
const auto m = monodromy(markus_yamabe, 2, std::numbers::pi);
// multipliers -exp(pi/2) and -exp(-pi)
const auto s = floquet_stability(m->matrix(), 2, m->error_estimate());  // unstable
const auto f = floquet_factorisation(*m);                               // f->period_multiple() == 2
```
