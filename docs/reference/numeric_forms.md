# `nimblecas.numeric_forms` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/numeric_forms/numeric_forms.cppm` and `numeric_forms.cpp`

Unitary and symplectic factorizations of dense matrices in double precision. Every result is an
approximation: each factor satisfies its identity up to rounding. The factors are not unique, because
phases and bases of repeated values can be chosen in many ways. The matrices are `ZMatrix` values from
[`matrix_functions`](matrix_functions.md), which also has the complex Schur form and its reordering.
Exact canonical forms are in [`normal_forms`](normal_forms.md). Real QR and real Schur decompositions
are in [`qrschur`](qrschur.md), and real SVD is in [`svd`](svd.md).

```cpp
import nimblecas.numeric_forms;
```

A real input is a `ZMatrix` whose imaginary parts are zero.

## Limits

- Accuracy: every factor is approximate, and its identity holds up to rounding. `unitarity_defect` measures how far a matrix is from having orthonormal columns.
- `generalized_schur` handles regular pencils only. It computes the Schur form of (A - sB)^-1 B for a well-conditioned shift s, and does not use the QZ iteration. Entries below the diagonals are set to 0 if they are at most 1e-9 of the norm of their matrix; larger ones, from a shift that is badly conditioned, are `not_converged`.
- `cs_decomposition` and `generalized_svd` need each block to have at least as many rows as columns. Otherwise the result is `not_implemented`.
- `williamson_form` needs a positive definite matrix whose smallest eigenvalue is above 10^-12 times its largest. Otherwise the result is `domain_error`.
- `real_skew_schur` needs a real skew-symmetric matrix, to rounding.

## Types

| Name | Meaning |
| :--- | :--- |
| `DenseQr` | `q` (unitary, m by m) and `r` (upper triangular, m by n), with A = q r. |
| `ComplexSvd` | `u`, `values` (descending, nonnegative) and `v`, with A = u diag(values) v^H. |
| `ComplexPolar` | `unitary` and `positive` (the Hermitian square root of A^H A), with A = unitary times positive. |
| `Bidiagonal` | `u`, `b` (real, nonnegative, upper bidiagonal) and `v`, with A = u b v^H. |
| `Tridiagonal` | `q` and `t` (real, symmetric, tridiagonal, nonnegative off-diagonal entries), with A = q t q^H. |
| `GeneralizedSchur` | `q`, `z` (unitary), `s` and `t` (upper triangular), with A = q s z^H and B = q t z^H. |
| `ThinCs` | `u1`, `u2`, `v`, and the cosines `c` and sines `s` (c^2 + s^2 = 1, c descending), with top = u1 diag(c) v^H and bottom = u2 diag(s) v^H. |
| `UnitaryCs` | `u1`, `u2`, `v1`, `v2`, `c` and `s`, for a unitary matrix of order 2n in four n by n blocks. |
| `GeneralizedSvd` | `u`, `v`, `x` (nonsingular), `c` and `s`, with A = u diag(c) x and B = v diag(s) x. |
| `Takagi` | `u` (unitary) and `values` (descending), with A = u diag(values) u^T, for a complex symmetric A. |
| `SkewSchur` | `q` (real orthogonal), `t` (blocks [[0, f], [-f, 0]] and zeros) and `frequencies` (the f values, descending), with A = q t q^T. |
| `Williamson` | `symplectic` (S) and `nu` (the symplectic eigenvalues, ascending), with S^T A S = diag(nu, nu) and S^T J S = J. |

## API

| Function | Result |
| :--- | :--- |
| `unitarity_defect(q)` | The Frobenius norm of Q^H Q - I. It is zero for orthonormal columns. |
| `householder_qr(a)` | The `DenseQr` of `a`, by Householder reflections. |
| `complex_svd(a)` | The `ComplexSvd`, with min(m, n) columns, by `jacobi_svd`, the one-sided Jacobi kernel of [`eigensolve`](eigensolve.md). |
| `complex_polar(a)` | The `ComplexPolar` of a square matrix. |
| `bidiagonal_form(a)` | The `Bidiagonal` reduction, by Householder reflections. |
| `tridiagonal_form(a)` | The `Tridiagonal` reduction of a Hermitian matrix, by Householder reflections. |
| `generalized_schur(a, b)` | The `GeneralizedSchur` of a regular pencil. The eigenvalues of A x = lambda B x are s(i, i) / t(i, i), and are infinite where t(i, i) is zero. A singular pencil is `domain_error`. |
| `cs_decomposition(q, m1)` | The `ThinCs` of a matrix with orthonormal columns, split after row `m1`. |
| `unitary_cs_decomposition(q)` | The `UnitaryCs` of a unitary matrix of order 2n, with Q11 = u1 C v1^H, Q12 = -u1 S v2^H, Q21 = u2 S v1^H and Q22 = u2 C v2^H. |
| `generalized_svd(a, b)` | The `GeneralizedSvd` of two matrices with the same number of columns. The stacked matrix (a; b) must have full column rank, or the result is `domain_error`. |
| `takagi_factorization(a)` | The `Takagi` factorization of a complex symmetric matrix. |
| `real_skew_schur(a)` | The `SkewSchur` form of a real skew-symmetric matrix. |
| `williamson_form(a)` | The `Williamson` form of a real symmetric positive definite matrix of even order 2n. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A wrong shape or symmetry; non-finite input; a complex matrix where a real one is needed; a singular pencil in `generalized_schur`; a stacked matrix without full column rank in `generalized_svd`; a matrix that is not positive definite (or badly conditioned) in `williamson_form`. |
| `not_implemented` | A block with fewer rows than columns in `cs_decomposition`, `unitary_cs_decomposition` or `generalized_svd`. |
| `not_converged` | An iteration (Jacobi or QR) that ran out; a shift that makes the Schur form of `generalized_schur` fail its triangular-shape check; a factor that fails its own residual check. |
| `overflow` | A result that is not finite. |

## Example

This is the test `Takagi, skew Schur, Williamson` in `tests/numeric_forms_tests.cpp`. The matrix
`{{0, 1, 2}, {-1, 0, 2}, {-2, -2, 0}}` is real and skew-symmetric, with one block of frequency 3.

```cpp
import nimblecas.dense_matrix;

auto dense(std::size_t rows, std::vector<double> v) -> ZMatrix {
    return *ZMatrix::from_real(rows, v.size() / rows, v);
}

const ZMatrix k = dense(3, {0, 1, 2, -1, 0, 2, -2, -2, 0});
const auto s = real_skew_schur(k);
// s->frequencies is {3}, and s->q * s->t * s->q^T equals k.
```

## See also

- [`matrix_functions`](matrix_functions.md), [`normal_forms`](normal_forms.md)
- [`qrschur`](qrschur.md), [`svd`](svd.md)
- [Documentation hub](../Index.md)
