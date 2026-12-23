# nimblecas.hamiltonian_systems

Symplectic integration of Hamiltonian systems H = |p|^2 / 2 + V(q) (Störmer-Verlet, Yoshida's fourth
order composition, and a two-stage Gauss method), and Melnikov's function of a homoclinic orbit for a
planar system with a periodic forcing.

## Purpose

- `symplectic_integrate` returns states at 0, h, 2h, ..., count h for a force f = -grad V.
- `gauss_legendre_integrate` returns states of the two-stage Gauss method for y' = f(t, y).
- `melnikov_function` returns M(t0), the integral that the Melnikov method uses to locate transverse
  intersections of stable and unstable manifolds, for a homoclinic orbit supplied by the caller.

## Limits

- `symplectic_integrate`: at most 64 degrees of freedom. `h` may be negative. Order 2 for
  `stormer_verlet`, order 4 for `yoshida4` (three Verlet steps, Yoshida 1990). The header declares
  `max_symplectic_steps` = 1,000,000 but does not say which error results when `count` exceeds it; no
  test checks this.
- Energy error: the tests check one harmonic oscillator, h = 0.1 for 100,000 steps, with energy error
  below 2e-3. This is an observed value, not a bound for other systems or times.
- `gauss_legendre_integrate`: at most 128 states. The stages are found by fixed point iteration, which
  converges only when h times the Lipschitz constant of f is below about 1. The header asserts that
  the method is symplectic for every Hamiltonian system; the tests check only that a rotation keeps its
  quadratic invariant to 1e-11 over 10,000 steps of h = 0.1.
- `melnikov_function`: the homoclinic orbit is taken as given and is not verified. The integral runs
  over (-half_width, half_width), default 40, and returns `not_converged` if the integrand has not died
  away at the ends. `error_estimate` is the change at the last halving of the step plus the end terms;
  it is not a bound. The header states that a simple zero of M means the manifolds cross transversally
  for small eps > 0; that statement is not proved by the library, which returns a number and no
  verdict.
- Not proved: a bound on energy error for general systems or all times; symplecticity of the Gauss
  method (asserted in the header, not tested); that a zero of M exists, is simple, or implies a
  transverse crossing.

## API

| Name | Result |
| --- | --- |
| `max_symplectic_steps` | constant 1,000,000; see Limits |
| `ForceField` | `std::function` writing f = -grad V(q) from q |
| `PhaseState` | struct: `q`, `p` |
| `SymplecticMethod` | `stormer_verlet` (order 2), `yoshida4` (order 4) |
| `symplectic_integrate(force, start, h, count, method)` | states at 0, h, ..., count h; at most 64 degrees of freedom |
| `gauss_legendre_integrate(f, y0, h, count)` | states of the two-stage Gauss method of order 4; at most 128 states |
| `PlanarField` | `std::function` giving the vector field (x, y) |
| `PlanarForcing` | `std::function` giving g(x, y, t) |
| `PlanarOrbit` | `std::function` giving the homoclinic orbit q(t) |
| `MelnikovValue` | struct: `value`, `error_estimate` |
| `melnikov_function(orbit, field, forcing, t0, half_width)` | M(t0) by integration over (-half_width, half_width); default half_width 40 |

## Errors

| Error | When |
| --- | --- |
| `domain_error` | bad input: mismatched sizes (q and p of different lengths), h = 0 |
| `undefined_value` | the field or the state stopped being finite |
| `not_converged` | Gauss stages did not settle (the test uses y' = -100 y with h = 1); the Melnikov integrand has not died away at the ends; the integral did not settle |
| `not_implemented` | a size beyond the stated limits: more than 64 degrees of freedom, more than 128 states |

The test that passes a constant orbit to `melnikov_function` checks only that the call fails; the
error code is not asserted.

## Example

From `tests/hamiltonian_systems_tests.cpp`, the spring used by the energy test and its integration
call, copied as written:

```cpp
const ForceField spring = [](std::span<const double> q, std::span<double> f) -> Result<void> {
    f.front() = -q.front();
    return {};
};
const auto path = symplectic_integrate(spring, {{1.0}, {0.0}}, 0.1, 100'000);
```

`path` holds the states of x'' = -x starting at q = 1, p = 0, and the test checks the energy along
them.
