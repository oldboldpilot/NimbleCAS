# nimblecas.floquet

**Author:** Olumuyiwa Oluwasanmi

Source: `src/floquet/floquet.cppm` and `src/floquet/floquet.cpp`

Floquet theory of periodic linear systems x' = A(t) x, Hill's and Mathieu's equations, and the
multipliers of periodic orbits of autonomous systems. Namespace `nimblecas`.

```cpp
import nimblecas.floquet;
```

Everything is double precision. A stability verdict is a statement about the computed monodromy
matrix and its estimated error. It is not a proof. The verdict is `undecided` whenever a
perturbation of the size of that error could move a multiplier across the unit circle.

## Limits

- `max_floquet_dimension`: the dimension of a system is at most 32. With the symplectic integrator (`symplectic_steps` > 0) it is at most 8.
- `MonodromyOptions::max_steps`: 200000 steps by default.
- Mathieu: |q| at most 400 for `mathieu_region` and the stability chart. `mathieu_discriminant` goes by integration to |q| = 500. Tongues up to 40.
- `mathieu_stability_chart`: at least two points each way, and at most 10^6 points in all.
- `hill_characteristic_values`: `count` at most 64.
- `floquet_factorisation` checks that exp(kTR) reproduces M^k to 1e-6 relative, and refuses otherwise.
- `find_periodic_orbit` solves from a guess by Newton's method. It needs a good guess, as the orbit can be hard to reach from a poor one.

## Types

| Name | Meaning |
| :--- | :--- |
| `PeriodicCoefficient` | A function of t that writes the n * n values of A(t), row by row, into a span. It returns a `Result<void>`. |
| `MonodromyOptions` | `tolerance` (1e-11, the relative local tolerance of the integration), `symplectic_steps` (0 for an adaptive integrator of order 8; otherwise a symplectic Gauss method of order 6 with that many steps in a period, which keeps M^T J M = J for a Hamiltonian system) and `max_steps` (200000). |
| `Monodromy` | The monodromy matrix M = Phi(T) with its dimension, period, error estimate, integral of the trace, and the solution used to find Phi(t). |
| `FloquetStability` | `asymptotically_stable` (every multiplier inside the unit circle), `unstable` (some multiplier outside it), or `undecided`. |
| `FloquetVerdict` | `stability`, `spectral_radius`, `inside` and `outside` (the counts of multipliers inside and outside the circle), and `circle_separated` (no matrix within the error of M has an eigenvalue on the circle). |
| `FloquetFactorisation` | Phi(t) = P(t) exp(R t) with R real. `period_multiple` is 1, or 2 when M has a real negative multiplier. `residual` is the check of the factorisation. |
| `ComplexFloquetFactorisation` | Phi(t) = P(t) exp(B t) with B complex and P of period T. `residual` is ||exp(TB) - M|| / ||M||. |
| `HamiltonianMultiplier` | A multiplier, its Krein signature (the sign of i v^H J v for its eigenvector, or 0 off the circle), and `on_circle`. |
| `HamiltonianStability` | `strongly_stable`, `unstable` or `undecided`. |
| `HamiltonianSpectrum` | `multipliers`, the `reciprocal_defect` (the largest distance from 1 of a multiplier times its best partner) and `stability`. |
| `ScalarPeriodic` | A function of t giving q(t) for Hill's equation, returning `Result<double>`. |
| `HillStability` | `stable` (|trace| < 2 beyond the error), `unstable` (|trace| > 2 beyond it), or `undecided`. |
| `HillResult` | `discriminant` (the trace of M), `error_estimate`, `wronskian_defect` (|det M - 1|) and `stability`. |
| `HillDeterminant` | `discriminant` and `error_estimate`, from Hill's infinite determinant. |
| `MathieuKind` | `stable_band`, `tongue` or `boundary`. |
| `MathieuRegion` | `kind` and `index`. |
| `StabilityChart` | The grid of `a` and `q` values and the `regions`, with q values by rows and a values by columns. |
| `ResonanceTongue` | `lower` and `upper` bounds in a. |
| `PeriodicOrbitOptions` | `tolerance` (1e-9, on the closing defect relative to 1 + |x|), `max_newton` (40), `integration` (tolerance 1e-12) and `jacobian` (empty for central differences). |
| `PeriodicOrbit` | `point`, `period`, `closing_defect`, `monodromy`, `monodromy_error`, the `trivial_multiplier` (1 in exact arithmetic), the other `multipliers` and the orbital `stability`. |
| `OrbitMonodromy` | `matrix`, `error_estimate` and `closing_defect` of the variational equation along a solution. |

## Member functions of the factorisations and the monodromy

| Name | Meaning |
| :--- | :--- |
| `Monodromy::trace_integral()` | The integral of the trace of A over a period. det M is its exponential (Liouville's formula). |
| `FloquetFactorisation::exponent_matrix()` | R, the real exponent of Phi(t) = P(t) exp(R t). |
| `FloquetFactorisation::periodic_factor(t)` | P(t), for any finite t. Returns a `Result` of the entries. |
| `ComplexFloquetFactorisation::exponent_matrix()` | B, the complex exponent of Phi(t) = P(t) exp(B t). |
| `ComplexFloquetFactorisation::periodic_factor(t)` | P(t), as complex entries. |

## API

### Monodromy and factorisation

| Function | Takes and returns |
| :--- | :--- |
| `monodromy(a, dimension, period, options)` | The `Monodromy` M = Phi(T), where Phi' = A(t) Phi and Phi(0) = I. |
| `Monodromy::liouville_defect()` | |det M exp(-integral of tr A)| - 1|. Overflow or undefined value if det M cannot be formed. |
| `Monodromy::fundamental(t)` | Phi(t) for t from 0 to the period. |
| `principal_fundamental_matrix(a, dimension, t0, t, options)` | Phi(t, t0), the solution with Phi(t0, t0) = I. t may be before t0. |
| `symplectic_defect(m, dimension)` | The Frobenius norm of M^T J M - J, with J = [[0, I], [-I, 0]] and the state (q, p). Domain error for an odd dimension. |
| `floquet_multipliers(m, dimension)` | The eigenvalues of M, the largest modulus first. |
| `floquet_exponents(multipliers, period)` | log(mu) / period for each multiplier, with imaginary part in (-pi / period, pi / period]. Domain error for a zero multiplier or a period that is not positive. |
| `floquet_stability(m, dimension, error)` | The `FloquetVerdict`. `error` bounds the Frobenius norm of the error of M. One multiplier beyond the circle, beyond doubt, gives `unstable` even if others sit on it. A multiplier on the circle otherwise gives `undecided`, including a stable centre, since the linear part cannot settle it. |
| `floquet_factorisation(monodromy)` | The `FloquetFactorisation`. Not converged if the check fails, as for a matrix too close to singular. Domain error for a singular M. |
| `complex_floquet_factorisation(monodromy)` | The `ComplexFloquetFactorisation`. Exists for every monodromy matrix. |

### Hamiltonian systems

| Function | Takes and returns |
| :--- | :--- |
| `hamiltonian_spectrum(m, dimension, error)` | The `HamiltonianSpectrum` of a matrix that is symplectic in exact arithmetic. Domain error if its symplectic defect is not explained by `error`, or the dimension is odd. A floating-point verdict, not a proof. |

### Hill's equation

| Function | Takes and returns |
| :--- | :--- |
| `hill_discriminant(q, period, options)` | The `HillResult` for y'' + q(t) y = 0, by integration over one period. |
| `hill_determinant(a, theta, size)` | The discriminant of y'' + (a + 2 sum theta[k] cos(2 (k + 1) x)) y = 0 over the period pi, from Hill's infinite determinant truncated to harmonics of order at most `size` (32 by default), without integrating (Whittaker and Watson 19.42). Domain error when a is within 1e-6 of (2m)^2, where the determinant has a pole. |
| `hill_characteristic_values(theta, count)` | The first `count` values of a, in increasing order, at which that equation has a solution of period pi or 2 pi. The first is the lower end of the spectrum; tongue n >= 1 lies between values 2n - 1 and 2n. Not converged unless a larger truncation confirms the values. |

### Mathieu's equation

The characteristic values a_n(q) and b_n(q) are those of [`special`](special.md) (`mathieu_a`, `mathieu_b`).

| Function | Takes and returns |
| :--- | :--- |
| `mathieu_discriminant(a, q)` | The `HillResult` for y'' + (a - 2 q cos 2x) y = 0. |
| `mathieu_region(a, q)` | The `MathieuRegion` of the point in the stability chart, from the characteristic values. |
| `mathieu_exponent(a, q)` | The characteristic exponent nu, for y = exp(i nu x) p(x) with p of period pi. In a stable band it is real and between n and n + 1. In tongue n >= 1 it is n + i mu with mu > 0. The sign is arbitrary. On a boundary it is an integer. |
| `mathieu_stability_chart(a_low, a_high, a_points, q_low, q_high, q_points)` | The `StabilityChart` on a grid with both ends included. |
| `mathieu_tongue(n, q)` | The `ResonanceTongue` for tongue n >= 1 at q: between b_n(q) and a_n(q). |

### Periodic orbits of autonomous systems

| Function | Takes and returns |
| :--- | :--- |
| `orbit_monodromy(f, point, period, options)` | The `OrbitMonodromy` of the variational equation v' = Df(x(t)) v along the solution from `point`. When `closing_defect` is zero, that is the monodromy matrix of a periodic orbit. |
| `find_periodic_orbit(f, point_guess, period_guess, options)` | A `PeriodicOrbit`, found by Newton's method on the point and the period from the guess. Not converged if the iteration fails. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A size; a non-finite input; a period that is not positive; q out of range; a pole of Hill's determinant; a singular monodromy matrix in `floquet_factorisation`; an odd dimension in `symplectic_defect` or `hamiltonian_spectrum`. |
| `undefined_value` | The coefficient or the vector field is not finite. |
| `overflow` | The solution or a result does not fit in a double. |
| `not_converged` | Steps or Newton iterations used up; a failed check. |
| `not_implemented` | A dimension above the limit; a tongue above 40. |

## Example

The Markus-Yamabe system of the test `Markus-Yamabe` in `tests/floquet_tests.cpp`. Its frozen
eigenvalues have negative real part at every t, yet the system is unstable. Its monodromy matrix
over the period pi has the multipliers -e^(pi/2) and -e^(-pi).

```cpp
auto markus_yamabe(double t, std::span<double> a) -> Result<void> {
    const double c = std::cos(t);
    const double s = std::sin(t);
    a[0] = -1.0 + 1.5 * c * c;
    a[1] = 1.0 - 1.5 * s * c;
    a[2] = -1.0 - 1.5 * s * c;
    a[3] = -1.0 + 1.5 * s * s;
    return {};
}

const auto m = monodromy(markus_yamabe, 2, std::numbers::pi);   // markus_yamabe as in the test
const auto mult = floquet_multipliers(m->matrix(), 2);          // -e^(pi/2), -e^(-pi)
const auto s = floquet_stability(m->matrix(), 2, m->error_estimate());
s->stability;                                                   // unstable, with one multiplier outside
const auto f = floquet_factorisation(*m);
f->period_multiple();                                           // 2
```

## See also

- [`odesolve`](odesolve.md): the integrator used for the monodromy matrix.
- [`special`](special.md): Mathieu's characteristic values.
- [`planar_systems`](planar_systems.md): the phase plane of two-dimensional systems.
- [Documentation hub](../Index.md)
