# `nimblecas.eigensolve` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/eigensolve/eigensolve.cppm` with `dense.cpp`, `iterative.cpp`, `nonlinear.cpp`

Eigenvalues, singular values and pseudospectra in double precision, for dense complex matrices and
for operators given as functions.

```cpp
import nimblecas.eigensolve;
```

Depends on [`core`](core.md). For exact arithmetic use [`eigen`](eigen.md); for Krylov relations
over the rationals [`krylov`](krylov.md).

## Problems and results

An `EigenProblem` states `A x = lambda B x` by what can be done with the matrices: `apply` (A),
`mass` (B), `solve` (x with `(A - shift B) x = r`), `mass_solve` and `hermitian`.
`dense_problem(a)` and `dense_problem(a, b)` fill in all of them; `real_map` adapts a real operator.

Every `EigenPair` has its residual `|A x - value B x| / |x|`. For a Hermitian problem it also has
an interval that the residual proves to contain an eigenvalue, widened for rounding (with a mass
matrix this needs `mass_solve`).

`EigenTarget` chooses the eigenvalues: `largest_magnitude`, `largest_real`, `smallest_real`, or
`nearest` a shift, which uses shift and invert.

## Functions

| Function | Purpose |
|---|---|
| `multiply`, `as_operator`, `real_map`, `dense_problem`, `solve_linear` | build operators and problems |
| `solve_conditioned` | a linear system with an estimate of its condition |
| `jacobi_eigen` | all pairs of a Hermitian matrix by Jacobi rotations |
| `schur_decomposition`, `general_eigen` | complex Schur form and all pairs of any square matrix |
| `jacobi_svd` | singular value decomposition by one-sided Jacobi |
| `sturm_count`, `bisection_eigenvalues`, `tridiagonal_eigenpairs` | symmetric tridiagonal: Sturm counts, bisection, inverse iteration |
| `divide_and_conquer` | symmetric tridiagonal: Cuppen's method with deflation |
| `power_iteration`, `inverse_iteration`, `rayleigh_quotient_iteration` | one pair |
| `subspace_iteration` | k pairs by block iteration |
| `lanczos` | Hermitian, thick restart with full reorthogonalization, or selective without restart |
| `krylov_schur` | implicitly restarted Arnoldi in Krylov-Schur form |
| `jacobi_davidson` | Jacobi-Davidson with deflation and an optional preconditioner |
| `lobpcg` | Hermitian, smallest or largest, matrix-free with a preconditioner |
| `golub_kahan_svd` | the largest singular triplets by bidiagonal Lanczos |
| `inertia_below` | the number of eigenvalues below a shift (Bunch-Kaufman) |
| `spectrum_slice` | every eigenvalue of an interval, checked against the inertia count |
| `polynomial_eigen`, `quadratic_eigen` | companion linearization with scaling; infinite eigenvalues counted |
| `nonlinear_newton`, `winding_count`, `contour_eigen` | `T(z) x = 0`: Newton, the argument principle, Beyn's method |
| `smallest_singular_value`, `pseudospectrum` | resolvent norm at points and on grids |
| `pseudospectral_abscissa`, `pseudospectral_radius` | criss-cross method of Burke, Lewis and Overton |

## Errors

| Error | When |
|---|---|
| `domain_error` | Bad sizes or k, NaN or infinity in the input or from an operator, a missing capability, or an operator declared Hermitian that fails a test on random vectors. |
| `not_converged` | The tolerance was not met. Nothing is returned in its place. |
| `undefined_value` | `inertia_below` at a shift within rounding of an eigenvalue. |
| `not_implemented` | Jacobi-Davidson for a non-Hermitian pencil; contour problems too large for the block Hankel matrices. |
| `overflow` | Entries too large for the dense kernels. |
| `division_by_zero` | `solve_linear`, `solve_conditioned` with a zero pivot. A singular matrix seldom gives one: see the amplification of `solve_conditioned`. |

## Limits

- An iterative method can miss an eigenvalue or a copy of a multiple one. The restarts with random
  vectors make that unlikely and prove nothing. Only `spectrum_slice` returns `complete = true`,
  from the inertia; the count is exact for a matrix within rounding of the given one.
- Selective Lanczos does not look for further copies of a multiple eigenvalue.
- LOBPCG converges very slowly for a cluster wider than its block (`2 k + 8`, or
  `options.subspace`).
- Eigenvalues of a non-normal matrix can be far more sensitive than the residual suggests. Use the
  pseudospectra to judge.
- The relative accuracy of a small singular value from `jacobi_svd` is limited by the condition number of
  the matrix with its columns scaled to length 1, not by that of the matrix.
- `winding_count` samples the contour at unequal steps, twice; it is not a proof, and so `contour_eigen` does not claim
  completeness. An eigenvalue on or very near the circle makes both fail.
- In `polynomial_eigen` a multiple infinite eigenvalue can appear as very large finite ones.
- Pseudospectral abscissa and radius: at most 100 rows.
- Real matrices are computed in complex arithmetic.

## Example

```cpp
const auto p = dense_problem(a);                                   // a: the 2-D Laplacian
const auto pairs = krylov_schur(*p, 6, {Which::smallest_real});    // double eigenvalues included
const auto all = spectrum_slice(*p, [&](double s) { return inertia_below(a, s); }, -0.1, 8.1);
// all->complete is true
```
