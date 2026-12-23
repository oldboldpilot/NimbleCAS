# `nimblecas.eigensolve` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/eigensolve/eigensolve.cppm` with `dense.cpp`, `iterative.cpp` and `nonlinear.cpp`

Eigenvalues, singular values and pseudospectra in double precision, for dense complex matrices and
for operators given as functions. Namespace `nimblecas`.

```cpp
import nimblecas.eigensolve;
```

Depends on [`core`](core.md). For exact arithmetic use [`eigen`](eigen.md); for Krylov relations
over the rationals, [`krylov`](krylov.md).

## Conventions

- Everything is complex. A real symmetric matrix is a Hermitian one, and a real operator applied to real vectors stays real (see `real_map`).
- Every returned pair carries its residual, computed from the operator that was given, assumed to be applied to rounding accuracy.
- An iterative method sees only the subspace it built, and **can miss an eigenvalue**, or a copy of a multiple one. The methods restart with fresh random vectors to make that unlikely, which proves nothing. Only `spectrum_slice` returns `complete = true`, from an inertia count, which shows that nothing in the interval is missing.

## Limits

- `kMaxDenseSize`: a dense matrix of at most 2000 rows and columns. A larger size gives an empty matrix, which every function refuses.
- `pseudospectrum`: at least 2 points in each direction, and at most 250000 points in all.
- `pseudospectral_abscissa`, `pseudospectral_radius`: `eps` above zero; at most 100 rows.
- `winding_count`, `contour_eigen`: about 200000 evaluations of the matrix function at most.
- `EigenOptions::tolerance`: a number in (0, 1), default 1e-10. `max_iterations` defaults to 1000.
- `lobpcg`: the block has max(`subspace`, 2 k + 8) vectors.
- `jacobi_svd`, `real_jacobi_svd`: `jacobi_svd` gives overflow if the Frobenius norm of A exceeds 1e150. `real_jacobi_svd` takes a matrix of any size and any finite magnitude.

## Types

| Name | Meaning |
| :--- | :--- |
| `ComplexDouble`, `ComplexVector` | `std::complex<double>`, and a vector of them. |
| `DenseMatrix` | A complex matrix, row by row. `rows()`, `cols()`, `row(i)`, `operator()(i, j)`, `entries()`, and `identity(n)`. |
| `LinearMap` | A function from a vector x to the vector A x. |
| `ShiftSolver` | A function (shift, r) that gives the x with (A - shift B) x = r. B is the identity without a mass matrix. |
| `EigenProblem` | The problem A x = lambda B x: `size`, `apply` (A), `mass` (B; empty means the identity), `solve` (needed for shift and invert), `mass_solve` (B^-1, needed by the Krylov methods without a shift), and `hermitian` (A Hermitian and B Hermitian positive definite). |
| `Which` | `largest_magnitude`, `largest_real`, `smallest_real` or `nearest` (to a shift, which uses shift and invert and needs `solve`). |
| `EigenTarget` | `which` and, for `nearest`, the `shift`. |
| `EigenOptions` | `tolerance` (1e-10: a pair is accepted when its residual is at most tolerance times (|A| + |lambda| |B|), the norms estimated, plus 64 eps |shift| |B| with shift and invert), `max_iterations` (1000), `subspace` (the largest basis kept; 0 chooses one) and `seed` (1, for the random start vectors). |
| `EigenInterval` | `lower` and `upper`. |
| `EigenPair` | `value`, `vector` (2-norm 1), `residual` (|A x - value B x| / |x|), and an optional `enclosure`: for a Hermitian problem, an interval that the residual proves to contain an eigenvalue, widened for rounding. |
| `EigenSpectrum` | `pairs` (the preferred eigenvalue first), `iterations`, and `complete` (true only when an inertia count shows that none is missing). |
| `Schur` | `q` (unitary) and `t` (upper triangular), with A = Q T Q^*. |
| `Svd` | `u` (m by r), `values` (descending) and `v` (n by r), with r = min(m, n). |
| `JacobiLimits` | `tolerance` (0 by default) and `max_sweeps` (80). The sweeps stop when no two columns have a cosine above `tolerance`, which is never taken below 4 eps, or they fail with `not_converged` after `max_sweeps` sweeps. |
| `RealSvd` | `u` (rows by r, row-major), `values` (descending) and `v` (cols by r, row-major), with r = min(rows, cols). |
| `ConditionedSolution` | `x` and `amplification`: about the largest relative change of x for a relative change of size 1 in every entry of A and b. Times 1e-16, it is the relative error of x. Near 1, A is singular to rounding. |
| `Reorthogonalization` | `full` (against the whole basis, with a thick restart) or `selective` (against converged Ritz vectors only, with no restart). |
| `Preconditioner` | A function r to K r, an approximate inverse of A - shift B. |
| `SingularTriplet` | `value`, `u`, `v` and `residual` (of the pair, a singular value lies this close). |
| `PolynomialSpectrum` | `pairs` (the finite eigenvalues; the residual is a backward error) and `infinite` (the number at infinity). |
| `MatrixFunction` | A function z to the matrix T(z), square and analytic in z. |
| `PseudospectrumGrid` | `real` and `imaginary` (the abscissae and ordinates), and `sigma` (the smallest singular value at each point, row by row). |

## API

### Dense matrices and linear systems

| Function | Parameters and result |
| :--- | :--- |
| `multiply(a, x)` | The product A x of a dense matrix and a vector. |
| `as_operator(a)` | The map x to A x, holding a copy of `a`. |
| `real_map(f)` | A map applied to the real and imaginary parts of a vector separately, for a real operator `f`. |
| `dense_problem(a)` or `dense_problem(a, b)` | An `EigenProblem` with every capability, by LU factorization. `hermitian` is decided from the entries. |
| `solve_linear(a, b)` | The solution of A x = b by LU with partial pivoting. Division by zero if a pivot is zero. |
| `solve_conditioned(a, b)` | The `ConditionedSolution`: the same solution, with its amplification estimated from eight further solves with random right sides. A singular matrix is seldom met as an exact zero pivot, so this is how to recognise one. |

### Dense eigenproblems and decompositions

| Function | Parameters and result |
| :--- | :--- |
| `jacobi_eigen(a)` | All eigenpairs of a Hermitian matrix by cyclic Jacobi rotations, ascending, with orthonormal eigenvectors. Domain error if `a` is not Hermitian to rounding. |
| `schur_decomposition(a)` | The `Schur` form, by Hessenberg reduction and shifted QR. |
| `general_eigen(a)` | All eigenpairs of a square matrix, largest modulus first. For a defective or nearly defective matrix, the residual can be small while the value is not accurate. |
| `jacobi_svd(a)` | The `Svd` by one-sided Jacobi. The relative error of each singular value is about 1e-16 times the condition number of A, with its columns (rows, if m < n) scaled to length 1. A singular value below 1e-290 of the largest has no such accuracy. |
| `real_jacobi_svd(rows, cols, a, limits)` | The `RealSvd` of a real `rows` by `cols` row-major matrix, by the same one-sided Jacobi kernel, in real arithmetic. Domain error for a wrong length, an empty matrix or an entry that is not finite. |

There is one Jacobi SVD kernel. `jacobi_svd` and `real_jacobi_svd` are its two entry points, and `nimblecas::svd`, `lti::thin_svd` and `numeric_forms::complex_svd` all use it. The `svd` and `numeric_forms` modules add their own completion and sign conventions on top.

### Symmetric tridiagonal matrices

These take a `diagonal` of n entries and an `off` of n - 1 entries.

| Function | Parameters and result |
| :--- | :--- |
| `sturm_count(diagonal, off, x)` | The number of eigenvalues below x, counted by the signs of the Sturm sequence. Exact for a matrix within rounding of the given one. |
| `bisection_eigenvalues(diagonal, off, first, count)` | Eigenvalues number `first` to `first + count - 1`, counted from the smallest from 0, by bisection. |
| `tridiagonal_eigenpairs(diagonal, off, first, count)` | The same eigenvalues with eigenvectors, by inverse iteration, reorthogonalized within clusters. |
| `divide_and_conquer(diagonal, off)` | All eigenpairs, by Cuppen's divide and conquer with deflation and the Gu-Eisenstat weights. |

### One pair at a time

| Function | Parameters and result |
| :--- | :--- |
| `power_iteration(problem, options)` | The eigenpair of largest modulus. Not converged when two have the same modulus. |
| `inverse_iteration(problem, shift, options)` | The eigenpair nearest `shift`. Needs `solve`. |
| `rayleigh_quotient_iteration(problem, start, options)` | The eigenpair that a start vector is drawn to. Needs `solve`. |

### Several pairs

| Function | Parameters and result |
| :--- | :--- |
| `subspace_iteration(problem, k, target, options)` | `k` eigenpairs by block power iteration with Rayleigh-Ritz: largest modulus, or nearest the target's shift. |
| `lanczos(problem, k, target, options, reorthogonalization)` | `k` eigenpairs of a Hermitian problem, by Lanczos, with full or selective reorthogonalization. |
| `krylov_schur(problem, k, target, options)` | `k` eigenpairs by Krylov-Schur, which is implicitly restarted Arnoldi in a stable form. For a Hermitian problem it is thick-restart Lanczos. |
| `jacobi_davidson(problem, k, target, options, preconditioner)` | `k` eigenpairs by Jacobi-Davidson with deflation; the correction equation is solved by a few GMRES steps. Not implemented for a non-Hermitian problem with a mass matrix. Needs no solver: `nearest` takes the Ritz value nearest the shift. |
| `lobpcg(problem, k, target, options, preconditioner)` | The `k` smallest (or largest) eigenvalues of a Hermitian problem, using only products; the preconditioner approximates A^-1. Domain error for another target. |
| `golub_kahan_svd(apply, adjoint, rows, cols, k, options)` | The `k` largest singular triplets of a rows-by-cols operator, by Golub-Kahan bidiagonal Lanczos. |

### Inertia and spectrum slicing

| Function | Parameters and result |
| :--- | :--- |
| `inertia_below(a, sigma)` | The number of eigenvalues below `sigma` of a Hermitian matrix, from the inertia of A - sigma I (Bunch-Kaufman LDL^*). Exact for a matrix within rounding of A - sigma I. Undefined value if `sigma` is within rounding of an eigenvalue. |
| `inertia_below(a, b, sigma)` | The same for the pencil (A, B), with B positive definite. |
| `spectrum_slice(problem, count_below, lower, upper, options)` | Every eigenvalue in [lower, upper] of a Hermitian problem with `solve`, by shift and invert on slices, with `count_below` giving the count below a point. The result has `complete` true and exactly as many pairs as the count says. Errors of the counter are passed on. |

### Polynomial and nonlinear problems

| Function | Parameters and result |
| :--- | :--- |
| `polynomial_eigen(coefficients)` | Solves (A0 + z A1 + ... + z^d Ad) x = 0 by companion linearization. `coefficients[i]` is Ai. Domain error if det P vanishes at every trial point. |
| `quadratic_eigen(m, c, k)` | Solves (z^2 M + z C + K) x = 0. |
| `nonlinear_newton(t, derivative, start, options)` | Newton's method on T(z) x = 0 with a normalised x, from `start`. |
| `winding_count(t, centre, radius)` | The number of zeros of det T inside a circle, from the winding of its argument. Sampling is not a proof: det T can turn faster on an arc shorter than every sample. |
| `contour_eigen(t, centre, radius, options)` | The eigenvalues inside a circle, by Beyn's contour integral method. The count matches `winding_count`, and T must be analytic inside. Eigenvalues on or very near the circle make it fail. |

### Pseudospectra

| Function | Parameters and result |
| :--- | :--- |
| `smallest_singular_value(a, z)` | The smallest singular value of z I - A. |
| `pseudospectrum(a, lower_left, upper_right, nx, ny)` | The smallest singular value of z I - A at `nx` by `ny` points of the box with those corners, as a `PseudospectrumGrid`. |
| `pseudospectral_abscissa(a, eps)` | The largest real part over the eps-pseudospectrum, by the criss-cross method of Burke, Lewis and Overton. |
| `pseudospectral_radius(a, eps)` | The largest modulus over the eps-pseudospectrum, by the same method. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Sizes that do not match; size 0; k outside 1 to the size; NaN or infinity in the input or from an operator; a tolerance outside (0, 1); a capability that is needed and not given (`solve`, `mass_solve`); an operator declared Hermitian that fails a test on random vectors; `jacobi_eigen` of a matrix that is not Hermitian; `lobpcg` for another target. |
| `not_converged` | The tolerance was not met within the iteration limit (nothing is returned in its place); `power_iteration` with two eigenvalues of equal modulus; a count or contour that does not finish within its limits. |
| `undefined_value` | `inertia_below` at a shift within rounding of an eigenvalue. |
| `not_implemented` | Jacobi-Davidson for a non-Hermitian pencil; contour problems too large for the block Hankel matrices. |
| `overflow` | Entries too large for the dense kernels; `jacobi_svd` with a Frobenius norm above 1e150. |
| `division_by_zero` | `solve_linear` and `solve_conditioned` with a zero pivot. |

## Notes on accuracy

- Selective Lanczos does not look for further copies of a multiple eigenvalue.
- LOBPCG converges very slowly for a cluster wider than its block.
- Eigenvalues of a non-normal matrix can be far more sensitive than the residual suggests. Use the pseudospectra to judge.
- `winding_count` and `contour_eigen` are sampled, not proved; `contour_eigen` does not claim completeness.
- In `polynomial_eigen`, a multiple infinite eigenvalue can appear as very large finite ones.
- Real matrices are computed in complex arithmetic.

## Example

From the test with the two-dimensional Laplacian `laplacian_2d(side)` in `tests/eigensolve_tests.cpp`.
Its eigenvalues include some that are double.

```cpp
const auto p = dense_problem(a);                                  // a: the 2-D Laplacian
const auto pairs = krylov_schur(*p, 6, {Which::smallest_real});  // six smallest; double ones included
const auto all = spectrum_slice(*p, [&](double s) { return inertia_below(a, s); }, -0.1, 8.1);
// all->complete is true: every eigenvalue in [-0.1, 8.1] is there, proved by the inertia count
```

## See also

- [`core`](core.md), [`eigen`](eigen.md), [`krylov`](krylov.md)
- [`floquet`](floquet.md): monodromy matrices, whose multipliers are eigenvalues.
- [Documentation hub](../Index.md)
