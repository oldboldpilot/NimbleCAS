# `nimblecas.statbase` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/statbase/statbase.cppm`, `src/statbase/statbase.cpp`

Numerics shared by the floating-point statistics modules: a dense real matrix, least squares, the
symmetric decompositions, sample summaries and the tail probabilities of the test distributions.

```cpp
import nimblecas.statbase;
```

## Limits

IEEE double arithmetic, not exact. For exact rational statistics see [`stats`](stats.md) and
[`statinfer`](statinfer.md). Rank is judged with a tolerance: a column whose part orthogonal to the
earlier ones is below 1e-10 of its length counts as dependent. `spd_cholesky` and
`symmetric_eigen` accept asymmetry up to 1e-8 of the largest entry and read the matrix as
symmetric.

## API

| Name | Result |
| :--- | :--- |
| `RealMatrix` | Dense matrix stored by rows: `from_rows`, `rows`, `cols`, `row`, `at`, `set`, `column`, `finite`. |
| `real_transpose`, `real_product`, `with_intercept` | Transpose, product, leading column of ones. |
| `householder_least_squares(x, y)` | Coefficients, `(X'X)^-1`, residual sum of squares. |
| `spd_cholesky`, `spd_solve`, `spd_inverse`, `spd_log_determinant` | Symmetric positive definite matrices. |
| `symmetric_eigen(a)` | Eigenvalues in decreasing order and orthonormal eigenvectors (Jacobi). |
| `real_mean`, `real_variance`, `sample_median`, `average_ranks` | Sample summaries; tied values share a rank. |
| `normal_two_sided`, `student_t_two_sided`, `chi_square_sf`, `f_sf` | Tail probabilities, computed without the complement of a number near 1, for any positive degrees of freedom. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Non-finite input, mismatched shapes, rank deficiency, not positive definite, empty sample, non-positive degrees of freedom. |
| `overflow` | A finite input without a finite result. |
| `not_converged` | The Jacobi sweeps did not finish, or both degrees of freedom of an F are above about 1e13. |

## Example

```cpp
const auto x = RealMatrix::from_rows({{1, 0}, {1, 1}, {1, 2}, {1, 3}}).value();
const std::vector<double> y{1, 3, 4, 8};
const auto fit = householder_least_squares(x, y).value();
// coefficients 0.7, 2.2; residual_sum_squares 1.8
```

## See also

- [`regression`](regression.md)
- [Documentation hub](../Index.md)
