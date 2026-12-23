# `nimblecas.numeric_forms`

**Author:** Olumuyiwa Oluwasanmi

Unitary and symplectic factorizations in double precision, over `ZMatrix` from
[`matrix_functions`](matrix_functions.md), which also has the complex Schur form and its
reordering. Exact canonical forms are in [`normal_forms`](normal_forms.md); real QR, real Schur
and real SVD are in [`qrschur`](qrschur.md) and [`svd`](svd.md).

## Limits

| Subject | Contract |
| :--- | :--- |
| Accuracy | Every factor is approximate. Phases and bases of repeated values are not unique. |
| `generalized_schur` | Regular pencils only, through the Schur form of `(A - sB)^-1 B`; it is not the QZ iteration. An ill-conditioned shift shows up as `not_converged`. |
| `cs_decomposition`, `generalized_svd` | Each block needs at least as many rows as columns, else `not_implemented`. |
| `williamson_form` | Positive definite with a condition number below about 10^12, else `domain_error`. |

## API

| Name | Factorization |
| :--- | :--- |
| `householder_qr`, `complex_svd`, `complex_polar` | QR, SVD, polar |
| `bidiagonal_form`, `tridiagonal_form` | Householder reductions |
| `generalized_schur` | `A = Q S Z^H`, `B = Q T Z^H` |
| `cs_decomposition`, `unitary_cs_decomposition` | CS decompositions |
| `generalized_svd` | `A = U C X`, `B = V S X` |
| `takagi_factorization` | `A = U diag(s) U^T`, A complex symmetric |
| `real_skew_schur` | real Schur form of a skew-symmetric matrix |
| `williamson_form` | symplectic diagonalization of a positive definite matrix |
| `unitarity_defect` | `||Q^H Q - I||` |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | wrong shape or symmetry, non-finite input, a singular pencil, not positive definite |
| `not_implemented` | a short block in the CS decomposition or generalized SVD |
| `not_converged` | Jacobi or QR iterations, or a factor failing its own residual check |
| `overflow` | a result that is not finite |

## Example

From the tests: the frequency of a 3 x 3 skew matrix with entries 1, 2, 2 is 3.

```cpp
const auto s = real_skew_schur(dense(3, {0, 1, 2, -1, 0, 2, -2, -2, 0}));
```
