# `nimblecas.collocation` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/collocation/collocation.cppm` with `collocation.cpp`, `bases.cpp`

Collocation, coefficient and element spectral methods in double precision.

```cpp
import nimblecas.collocation;
```

Depends on [`core`](core.md), [`quadrature`](quadrature.md) (Gauss rules),
[`eigensolve`](eigensolve.md) (`DenseMatrix`, eigenvalues) and, privately, [`fft`](fft.md).

## Functions

| Function | Purpose |
|---|---|
| `jacobi_rule`, `laguerre_rule` | Gauss, Radau (and for Jacobi, Lobatto) nodes and weights |
| `basis_values`, `series_value`, `to_coefficients` | Chebyshev, Legendre, Gegenbauer, Jacobi, Hermite and Laguerre polynomials; values to coefficients |
| `barycentric_weights`, `interpolate`, `integration_matrix` | interpolation, its derivatives and integrals |
| `differentiation_matrix` | any order up to 16 on any distinct nodes, optionally for Hermite or Laguerre functions |
| `fourier_derivative_matrix`, `sinc_derivative_matrix`, `rational_chebyshev` | periodic, sinc and rational bases |
| `fit_chebyshev`, `evaluate_series` | adaptive degree from the decay of the coefficients |
| `solve_collocation`, `solve_adaptive`, `solve_weighted_residual`, `evaluate_solution` | linear boundary value problems by collocation, tau, Galerkin and Petrov-Galerkin |
| `ultraspherical_system`, `solve_ultraspherical` | the method of Olver and Townsend |
| `collocation_eigenvalues` | `L u = lambda M u` with homogeneous conditions |
| `dealiased_product` | products of Fourier series with the 3/2 or 2/3 rule |
| `phi_functions`, `integrate_stiff` | ETDRK4 and integrating factor Runge-Kutta |
| `apply_along_axis`, `helmholtz_box` | tensor products; `-lap u + sigma u = f` on a square or cube |
| `sphere_grid`, `sphere_analysis`, `sphere_synthesis` | spherical harmonics |
| `disk_grid`, `disk_analysis`, `disk_synthesis` | Zernike polynomials |
| `spectral_elements`, `evaluate_elements` | hp elements for `-(p u')' + q u = f` |
| `exponential_filter`, `gegenbauer_reconstruct` | filtering and reconstruction |

The exact contracts are the comments in `collocation.cppm`.

## Limits

- **The adaptive degree is a heuristic.** `fit_chebyshev` samples at 17, 33, ... 4097 points and
  accepts when the last eighth of the coefficients (at least three) is below the tolerance relative
  to the largest. A feature that falls between all the samples is not seen. `solve_adaptive`
  applies the same test up to degree 512.
- A boundary value problem is solved by dense LU. No error estimate is returned by the fixed-degree
  methods, and an unresolved solution (a thin boundary layer, too few points) is returned as is.
- `ultraspherical_system` produces the banded operator with its boundary rows, but the solve is
  dense: there is no almost-banded solver.
- `collocation_eigenvalues` returns every eigenvalue of the discrete problem. Only the ones of
  moderate modulus approximate the differential operator; compare two values of `n`.
- Differentiation matrices lose digits as `n` and the order grow (the entries grow like
  `n^(2 order)` on Gauss points).
- `gegenbauer_reconstruct` needs a function that is analytic on `[a, b]`. It refines its
  quadrature until two rules agree; the truncation error of the reconstruction itself depends on
  `lambda` and `m` and is not estimated.
- There are no bases on triangles.

## Errors

| Error | When |
|---|---|
| `domain_error` | NaN or infinity, repeated nodes, sizes or parameters out of range, a wrong number of conditions |
| `division_by_zero` | a singular discrete system (for example Neumann conditions at both ends without a reaction term), dependent boundary conditions |
| `overflow` | a result outside the range of `double` |
| `not_converged` | `fit_chebyshev`, `solve_adaptive`, `gegenbauer_reconstruct` |

## Example

`u'' = e^x` on `[-1, 1]` with `u(±1) = 0`, from `tests/collocation_tests.cpp`:

```cpp
const BoundaryValueProblem p{
    .op = {{}, {}, [](double) { return ComplexDouble{1.0}; }},
    .rhs = [](double x) { return ComplexDouble{std::exp(x)}; },
    .conditions = {{.left = {1.0}, .right = {}}, {.left = {}, .right = {1.0}}}};
const auto u = solve_adaptive(p);
const auto v = evaluate_solution(*u, 0.1);  // e^0.1 - 0.1 sinh 1 - cosh 1
```
