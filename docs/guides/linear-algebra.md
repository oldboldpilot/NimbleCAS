# Linear algebra

**Author:** Olumuyiwa Oluwasanmi

Dense matrices over Q are exact. Eigenvalues and decompositions that need an iteration are
numerical, and the module says so.

## Which module

| Problem | Module | Function |
| :--- | :--- | :--- |
| Determinant, solve, inverse, rank of a matrix over Q | `matrix` | `Matrix::determinant`, `Matrix::solve`, `Matrix::inverse`, `Matrix::rank` |
| Determinant and solve of a matrix over Q with unbounded entries | `bigmatrix` | `BigMatrix::determinant`, `BigMatrix::solve` |
| Characteristic polynomial and rational eigenvalues | `bigeigen` | `characteristic_polynomial`, `rational_eigenvalues`; with results in 64 bits: `eigen` |
| Eigenvalues of a real matrix, numerical | `numeigen` | `eigenvalues_qr` |
| Tridiagonal or banded system | `bandsolve` | `solve_tridiagonal`, `solve_banded` |
| LU decomposition | `matdecomp` | `lu_decompose` |
| Singular values, numerical | `svd` | `svd` |
| Jordan form with the transforming matrix | `jordan` | `jordan_form` |
| Rational canonical form and minimal polynomial | `frobenius` | `rational_canonical_form_int64`, `minimal_polynomial_int64`; without the limit of 64 bits: `minimal_polynomial` of `bigfrobenius` |
| Iterative solve of a large sparse system | `krylov` | `cg` and the other iterative solvers |
| Stationary iteration (Jacobi, Gauss-Seidel, SOR) | `stationary` | `jacobi_iteration`, `gauss_seidel`, `sor`, `ssor` |
| Matrix exponential | `matexp` | `matrix_exp` |

## Examples

Determinant. From `tests/matrix_tests.cpp`, test `determinant`. The helper `mat` in that file
builds a `Matrix` from rows of integers.

```cpp
auto d = mat({{1, 2}, {3, 4}}).determinant().value();
// d is -2, that is 1*4 - 2*3.
```

Eigenvalues of a real symmetric matrix, numerical. From `tests/numeigen_tests.cpp`, test
`symmetric_2x2_real_spectrum`.

```cpp
import nimblecas.numeigen;

const std::vector<double> a = {2, 1, 1, 2};   // the 2 x 2 matrix [[2,1],[1,2]], row by row
auto e = eigenvalues_qr(a, 2);
// The eigenvalues are 1 and 3. The imaginary parts are exactly 0.
```

## Limits

- `matrix` results are exact. Overflow of an `int64` entry is reported as `overflow`. `bigmatrix`
  has no such limit.
- `eigen` returns rational eigenvalues only. Eigenvalues that are irrational are not returned as
  exact values.
- `numeigen` results are approximations, accurate to about the tolerance. A defective matrix, with
  fewer eigenvectors than its dimension, or a badly conditioned one, can lose several digits.
- `svd` is numerical. Its exact part is `gram_matrix` and `exact_singular_value_squares`, which
  returns only rational squares. No exact irrational singular value is returned.
- `krylov` recomputes the true residual at exit. `converged == false` is an honest result, and an
  indefinite input is never reported as converged.
- `bandsolve` covers tridiagonal and banded systems only.
