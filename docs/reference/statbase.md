# `nimblecas.statbase` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/statbase/statbase.cppm`, `src/statbase/statbase.cpp`

Numerics shared by the floating-point statistics modules: a dense real matrix, least squares, the
symmetric decompositions, sample summaries and the tail probabilities of the test distributions.

```cpp
import nimblecas.statbase;
```

## Limits

- IEEE double arithmetic, not exact. For exact rational statistics see [`stats`](stats.md) and
  [`statinfer`](statinfer.md).
- Rank is judged with a tolerance. In `householder_least_squares`, a column whose part orthogonal to
  the columns before it is below 1e-10 of its length counts as dependent.
- `spd_cholesky`, `spd_solve`, `spd_inverse`, `spd_log_determinant` and `symmetric_eigen` accept an
  asymmetry up to 1e-8 of the largest entry, and read the matrix as symmetric.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `RealMatrix` | A dense matrix of doubles, stored by rows. The default is empty. |
| `LeastSquaresFit` | `coefficients`, `unscaled_covariance` (the matrix (X'X)^-1) and `residual_sum_squares`. |
| `SymmetricEigen` | `values` in decreasing order, and `vectors`, whose column j belongs to `values[j]`. Each vector has its largest entry positive. |

### RealMatrix

| Member | Meaning |
| :--- | :--- |
| `RealMatrix(rows, cols)` | A matrix of zeros with that shape. |
| `RealMatrix::from_rows(rows)` | The matrix with the given rows. Refused (`domain_error`) for rows of unequal length, or for an entry that is not finite. |
| `rows()`, `cols()` | The number of rows and of columns. |
| `row(i)` | Row `i`, as a span: read-only for a constant matrix, writable otherwise. |
| `at(i, j)` | The entry in row `i` and column `j`. |
| `set(i, j, value)` | Sets the entry in row `i` and column `j`. |
| `column(j)` | Column `j` as a `vector<double>`. |
| `finite()` | True when every entry is finite. |
| `operator==` | Equal when the shapes and all entries are equal. |

The indices of `row`, `at` and `set` must be in range.

### Matrix operations

| Function | Result |
| :--- | :--- |
| `real_transpose(a)` | The transpose of `a`. |
| `real_product(a, b)` | The product a b. Refused (`domain_error`) when the shapes do not match. |
| `with_intercept(x)` | `x` with a leading column of ones, the intercept of a design matrix. |

### Least squares

| Function | Result |
| :--- | :--- |
| `householder_least_squares(x, y)` | The `LeastSquaresFit` that minimizes the norm of y - X b, by Householder QR. Refused when there are fewer rows than columns, or when a column is a linear combination of the columns before it. |

### Symmetric positive definite matrices

| Function | Result |
| :--- | :--- |
| `spd_cholesky(a)` | The lower-triangular L with L L' = a. `a` must be square, symmetric and positive definite. |
| `cholesky_solve(factor, b)` | The x with L L' x = b, for an L of `spd_cholesky`: for several b with one matrix. |
| `spd_solve(a, b)` | The solution x of a x = b. |
| `spd_inverse(a)` | The inverse of `a`. |
| `spd_log_determinant(a)` | The natural logarithm of the determinant of `a`. |
| `symmetric_eigen(a)` | The `SymmetricEigen` of a symmetric matrix, by cyclic Jacobi rotations. |

### Sample summaries

Each function refuses an empty or non-finite sample with `domain_error`.

| Function | Result |
| :--- | :--- |
| `real_mean(x)` | The mean, summed with Neumaier's compensated summation. |
| `real_variance(x, ddof)` | The sum of squared deviations from the mean, divided by n - `ddof` (default 1). Needs n > `ddof`. |
| `sample_median(x)` | The median. |
| `average_ranks(x)` | The ranks 1 to n. Tied values share the average of their ranks. |

### Tail probabilities

Each is computed directly, so that a small probability keeps its relative accuracy.

| Function | Result |
| :--- | :--- |
| `normal_two_sided(z)` | P(\|Z\| >= \|z\|) for a standard normal Z. |
| `student_t_two_sided(t, df)` | P(\|T\| >= \|t\|) for Student's t with `df` degrees of freedom. |
| `chi_square_sf(x, df)` | P(X >= x) for chi-square with `df` degrees of freedom. |
| `f_sf(x, df1, df2)` | P(F >= x) for the F distribution with `df1` and `df2` degrees of freedom. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A non-finite input; mismatched shapes; rank deficiency; a matrix that is not positive definite to working precision; an empty sample; `real_variance` with n not above `ddof`; a degrees-of-freedom argument that is not positive. |
| `overflow` | A finite input with no finite result. |
| `not_converged` | The Jacobi sweeps of `symmetric_eigen` did not finish. |

## Example

This is the test `least_squares_by_hand` in `tests/statbase_tests.cpp`.

```cpp
const auto x = RealMatrix::from_rows({{1, 0}, {1, 1}, {1, 2}, {1, 3}}).value();
const std::vector<double> y{1, 3, 4, 8};
const auto fit = householder_least_squares(x, y).value();
// fit.coefficients is {0.7, 2.2}; fit.residual_sum_squares is 1.8.
```

## See also

- [`regression`](regression.md)
- [`stats`](stats.md), [`statinfer`](statinfer.md)
- [Documentation hub](../Index.md)
