# `nimblecas.collocation` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/collocation/collocation.cppm` with `collocation.cpp` and `bases.cpp`

Spectral and pseudospectral methods in double precision: nodes and weights, orthogonal polynomial
bases, differentiation and integration matrices, boundary value and eigenvalue problems, time
stepping, periodic problems, bases on the sphere, the disk and boxes, spectral elements, and filters.
Namespace `nimblecas`.

```cpp
import nimblecas.collocation;
```

Depends on [`core`](core.md), [`quadrature`](quadrature.md) (Gauss rules), [`eigensolve`](eigensolve.md)
(eigenvalues), [`dense_matrix`](dense_matrix.md) (`DenseMatrix`) and, privately, [`fft`](fft.md).

The accuracy of a result is that of the method. A result is the solution of the discretised
problem, which approximates the continuous one only as far as the basis resolves it. Where the decay
of the coefficients can show that, the adaptive functions do so. That test is a heuristic (see
`fit_chebyshev`).

## Limits

- `kMaxCollocationPoints`: 1000 points for one-dimensional matrices and bases.
- Derivative order: at most 16 in `basis_values`, `differentiation_matrix`, `fourier_derivative_matrix` and `evaluate_solution`.
- `sinc_derivative_matrix` and `rational_chebyshev`: derivative order at most 8.
- `helmholtz_box`: 4 to 40 points per axis in 3 dimensions, and 4 to 200 in 2 dimensions.
- `sphere_analysis` and `sphere_synthesis`: degree at most 100. `disk_analysis`: degree at most 60.
- `spectral_elements`: degrees from 1 to 40 per element, and at most 2000 elements.
- `phi_functions`: the series is used for |z| below 1.
- `gegenbauer_reconstruct`: 0 < lambda <= 50 and m at most 100.
- `jacobi_rule`: -1 < alpha, beta <= 50.
- `apply_along_axis`: a total of at most 2^20 entries.

## Types

| Name | Meaning |
| :--- | :--- |
| `NodeType` | `gauss`, `radau_left`, `radau_right` or `lobatto`: the kind of quadrature rule. |
| `Family` | `chebyshev`, `legendre`, `gegenbauer`, `jacobi`, `hermite` or `laguerre`: the orthogonal polynomials. |
| `Basis` | A family with its parameters `alpha` and `beta` (for Gegenbauer, Jacobi and Laguerre). |
| `Weight` | `none` (the function is the polynomial), `hermite` (the polynomial times exp(-x^2/2), Hermite functions) or `laguerre` (times exp(-x/2)). |
| `RationalDomain` | `line` or `half_line`: the domain of a rational Chebyshev grid. |
| `RationalGrid` | `nodes` and the `derivative` matrix. |
| `ChebyshevSeries` | A series on [a, b] with `coefficients`. |
| `Coefficient` | A function of x giving a complex coefficient. |
| `DifferentialOperator` | A list of coefficients: entry k multiplies u^(k). An empty function is zero. |
| `LinearCondition` | Given `left` and `right` coefficients for u^(k) at the two ends, and a `value`: the sum of left[k] u^(k)(a) + right[k] u^(k)(b) equals `value`. |
| `BoundaryValueProblem` | `op` (its length minus 1 is the order m), `rhs`, exactly m `conditions`, and the interval [a, b]. |
| `SpectralSolution` | The interval and the `coefficients` of the solution as a Chebyshev series. |
| `Method` | `tau`, `galerkin` or `petrov_galerkin`: the coefficient methods. |
| `UltrasphericalSystem` | The `matrix` (the conditions first, then the banded operator), `rhs`, and the bandwidths. |
| `CollocationMode` | An eigenvalue `value`, its `function` and the `residual` of the discrete pencil. |
| `Dealias` | `none`, `three_halves` (padding) or `two_thirds` (truncation). |
| `TimeScheme` | `integrating_factor_rk4` or `etdrk4`. |
| `Nonlinearity` | A function from the coefficients of u to the coefficients of N(u). |
| `BoxSolution` | The Chebyshev-Lobatto `nodes` of one axis and the `values` (the last index varies fastest). |
| `PolarGrid` | `radial` (theta on the sphere, r on the disk), the `weights` and the number of `angles`. |
| `EndCondition` | `dirichlet` (with `value`), or a Robin condition p u' + `robin` u = `value`. |
| `ElementSolution` | The `mesh`, the Gauss-Lobatto `nodes` of each element, and the `values` there. |

## API

### Nodes, weights and polynomials

| Function | Parameters and result |
| :--- | :--- |
| `jacobi_rule(n, alpha, beta, type)` | `n` nodes and weights for (1 - x)^alpha (1 + x)^beta on [-1, 1], as a `GaussRule`, for Gauss, Radau or Lobatto nodes. Chebyshev is (-1/2, -1/2), Legendre (0, 0). Exact to degree 2n - 1 (Gauss), 2n - 2 (Radau) or 2n - 3 (Lobatto, n >= 2). |
| `laguerre_rule(n, alpha, type)` | `n` nodes and weights for x^alpha exp(-x) on [0, infinity), Gauss or left Radau (which includes 0). For Hermite nodes, use `gauss_hermite` of [`quadrature`](quadrature.md). |
| `basis_values(basis, n, x, order)` | The values, or the derivative of the given order, of p_0 to p_(n-1) at `x`. |
| `series_value(basis, coefficients, x, order)` | The sum of c_k p_k(x), or its derivative of the given order. |
| `to_coefficients(basis, rule, values)` | The coefficients from values at the nodes of `rule`, by discrete orthogonality: the inverse of `series_value` at those nodes. |

### Interpolation, differentiation and integration

| Function | Parameters and result |
| :--- | :--- |
| `barycentric_weights(nodes)` | The weights of distinct nodes, scaled to largest modulus 1. Overflow if one is below the smallest normal double, as for nodes at very different distances. |
| `interpolate(nodes, values, x, order)` | The value, or derivative of the given order (0 for the value), at `x` of the polynomial through the data. Inexact where the rounding of the data could change the answer by more than a thousandth of it. |
| `differentiation_matrix(nodes, order, weight)` | The matrix that takes values of w p at the nodes to values of the derivative of the given order. Exact for polynomials p of degree below the number of nodes. Its rounding error grows like n^(2 order) at Chebyshev nodes. |
| `integration_matrix(nodes, lower)` | The matrix that takes values at the nodes to the integral of the interpolant from `lower` to each node. |
| `fourier_derivative_matrix(n, order)` | Differentiation at x_j = 2 pi j / n, exact for trigonometric polynomials of degree below n/2. |
| `sinc_derivative_matrix(n, h, order)` | Differentiation of the sinc interpolant at x_j = (j - (n-1)/2) h. |
| `rational_chebyshev(n, scale, order, domain)` | A `RationalGrid`: Chebyshev points mapped to the line (x = scale t / sqrt(1 - t^2)) or the half line (x = scale (1 + t) / (1 - t)), with the derivative matrix in x. Exact for functions that are polynomials in t. |

### Chebyshev series and adaptive degree

| Function | Parameters and result |
| :--- | :--- |
| `evaluate_series(series, x)` | The value of a `ChebyshevSeries` at `x`. |
| `fit_chebyshev(f, a, b, tolerance)` | The `ChebyshevSeries` of f on [a, b], with adaptive degree: interpolation at 17, 33, ... 4097 Chebyshev points, until the last eighth (at least 3) of the coefficients is below `tolerance` (1e-13 by default) times the largest. The tail below that level is dropped. A feature between the samples can be missed, and the result then is wrong. |

### Boundary value and eigenvalue problems

| Function | Parameters and result |
| :--- | :--- |
| `evaluate_solution(u, x, order)` | The value, or derivative of the given order, of a `SpectralSolution` at `x`. |
| `solve_collocation(problem, n)` | Rectangular collocation (Driscoll and Hale) with `n` coefficients: the equation at n - m Chebyshev points, and the m conditions. |
| `solve_adaptive(problem, tolerance)` | Solves with n = 17, 33, ... 513 until the coefficients have decayed as in `fit_chebyshev`. Near a problem without a unique solution, the next n must also give the same to 1e-3. |
| `solve_weighted_residual(problem, n, method)` | The tau, Galerkin or Petrov-Galerkin method on expansion coefficients. Inner products by 2n + 16 Gauss points. |
| `ultraspherical_system(problem, n)` | The system of Olver and Townsend, with coefficients in ultraspherical bases, in which differentiation and conversion are banded. The variable coefficients are fitted by `fit_chebyshev`. |
| `solve_ultraspherical(problem, n)` | The solution of that system, by dense LU. |
| `collocation_eigenvalues(l, m, conditions, a, b, n)` | The eigenvalues of L u = lambda M u on [a, b], with the conditions homogeneous (their values are ignored), by rectangular collocation. Returns the `CollocationMode`s by increasing |lambda|. The order of M must not exceed that of L. Only the ones of smallest modulus approximate the continuous problem; compare two values of n. |

### Time stepping and periodic problems

| Function | Parameters and result |
| :--- | :--- |
| `dealiased_product(u, v, rule)` | The Fourier coefficients of the product u v. With `three_halves` (padding) or `two_thirds` (truncation), the retained modes are free of aliasing. The Nyquist mode of an even n is set to zero. |
| `phi_functions(z)` | phi_1(z) = (e^z - 1)/z, phi_2 = (phi_1 - 1)/z, phi_3 = (phi_2 - 1/2)/z. |
| `integrate_stiff(linear, nonlinear, initial, dt, steps, scheme)` | Integrates u_t = L u + N(u) in coefficient space: `linear[k]` multiplies mode k. `steps` steps of size `dt`, by `etdrk4` (default) or the integrating factor Runge-Kutta method. An empty N is zero. |

### Tensor products, boxes and disks, spheres

| Function | Parameters and result |
| :--- | :--- |
| `apply_along_axis(d, values, shape, axis)` | Applies the matrix `d` along one axis of an array with the given shape (the last index varies fastest). |
| `helmholtz_box(dimension, n, sigma, f)` | Solves -laplacian u + sigma u = f on [-1, 1]^d, d = 2 or 3, with u = 0 on the boundary, by collocation and diagonalisation of the one-dimensional operator. Returns a `BoxSolution`. |
| `sphere_grid(degree)`, `disk_grid(degree)` | A `PolarGrid` for functions of degree at most `degree`: Gauss points in cos(theta) on the sphere, or in r^2 on the disk, with equal angles 2 pi j / count. |
| `sphere_analysis(degree, values)`, `sphere_synthesis(coefficients, theta, phi)` | The coefficients of the orthonormal spherical harmonics Y_l^m, l <= degree, at index l(l+1) + m, from values on `sphere_grid`; and the value of the series at a point. |
| `disk_analysis(degree, values)`, `disk_synthesis(coefficients, r, phi)` | The coefficients of the Zernike polynomials R_l^|m|(r) exp(i m phi), l <= degree, l - |m| even, ordered by l and then m. The polynomials are not normalised: R(1) = 1. |

### Spectral elements and filters

| Function | Parameters and result |
| :--- | :--- |
| `spectral_elements(p, q, f, mesh, degrees, left, right)` | Solves -(p u')' + q u = f on the mesh, with a degree for each element (1 to 40), and end conditions `left` and `right`. |
| `evaluate_elements(u, x)` | The value of an `ElementSolution` at `x`. |
| `exponential_filter(coefficients, order, strength)` | Multiplies coefficient k by exp(-strength (k/(n-1))^order), for Legendre or Chebyshev coefficients (strength 36 by default). |
| `gegenbauer_reconstruct(approximation, a, b, lambda, m, x)` | On a smooth piece [a, b], re-expands a slowly converging approximation in Gegenbauer polynomials C^lambda up to degree `m`, and evaluates at `x` (Gottlieb and Shu). `lambda` and `m` should grow with the resolution. The integrals are refined by 250, 500 and 1000 points until two agree. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | NaN or infinity; repeated nodes; sizes or parameters out of range; a wrong number of conditions; mismatched lengths; a non-finite value of a supplied function. |
| `division_by_zero` | A discrete system singular to rounding, so that rounding errors could change its solution by a hundredth or more. Examples: growth by e^32 away from the initial value; Neumann conditions at both ends without a reaction term; or u'' + (pi/2)^2 u = 1 with u(-1) = u(1) = 0. Also dependent boundary conditions. |
| `overflow` | A result outside the range of `double`; a barycentric weight below it. |
| `inexact` | `interpolate` where the rounding of the values decides the answer, as for clustered nodes seen from afar. |
| `not_converged` | `fit_chebyshev`, `solve_adaptive` and `gegenbauer_reconstruct`, when a limit is reached. |

## Notes on accuracy

- `fit_chebyshev` is a heuristic. A feature that falls between all the samples is not seen.
- A continuous problem without a solution is recognised only when the discrete one is singular to rounding, which takes enough points. With fewer, the solution is large and wrong. `solve_adaptive` compares two degrees in that case.
- The fixed-degree methods return no error estimate. An unresolved solution (a thin boundary layer, too few points) is returned as it is.
- `ultraspherical_system` gives the banded matrix with its boundary rows, but `solve_ultraspherical` is dense: there is no almost-banded solver.
- Differentiation matrices lose digits as n and the order grow.
- `gegenbauer_reconstruct` needs a function analytic on [a, b]. The truncation error of the reconstruction is not estimated.
- There are no bases on triangles.

## Example

`u'' = e^x` on [-1, 1] with u(-1) = u(1) = 0, from the test in `tests/collocation_tests.cpp`. The
solution is u = e^x - x sinh 1 - cosh 1.

```cpp
import nimblecas.dense_matrix;

const BoundaryValueProblem p{
    .op = {{}, {}, [](double) { return ComplexDouble{1.0}; }},
    .rhs = [](double x) { return ComplexDouble{std::exp(x)}; },
    .conditions = {{.left = {1.0}, .right = {}}, {.left = {}, .right = {1.0}}}};
const auto u = solve_adaptive(p);
const auto v = evaluate_solution(*u, 0.1);  // e^0.1 - 0.1 sinh 1 - cosh 1
```

## See also

- [`quadrature`](quadrature.md), [`eigensolve`](eigensolve.md), [`fft`](fft.md)
- [`special`](special.md): the orthogonal polynomials as special functions.
- [Documentation hub](../Index.md)
