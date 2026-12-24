# `nimblecas.dense_solvers` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/dense_solvers/dense_solvers.cppm`, `src/dense_solvers/dense_solvers.cpp`

Dense linear systems and least-squares problems in double precision. Most solvers also return an
error estimate. Matrices are dense.

```cpp
import nimblecas.dense_solvers;
```

Depends on [`core`](core.md) and [`statbase`](statbase.md) in the interface. `RealMatrix` comes from
[`statbase`](statbase.md).

## Choosing a function

| Problem | Use |
|---|---|
| Square matrix, no special form | `RealLu::factorize`, then `solve`. |
| The same for small systems that are solved very often | `solve_by_elimination(a, b)`, for `a` as numbers row by row. One elimination without refinement and estimates. It returns a `ports::LinearSolution` and is the implementation of `nimblecas.port.linear_solver` (see [`plugin`](plugin.md)). |
| Symmetric matrix that may be indefinite | `SymmetricFactors::factorize`, then `solve` and `inertia`. |
| Positive definite matrix | `spd_cholesky` and `spd_solve` in [`statbase`](statbase.md). |
| Any shape and rank, least squares | `minimum_norm_least_squares`. |
| Least squares with constraints that hold exactly | `equality_least_squares`. |
| Least squares with lower and upper bounds | `bounded_least_squares`. |
| Changing a Cholesky factor by a rank-one term | `cholesky_update`. |

For exact rational matrices, see [`matrix`](matrix.md). For sparse matrices, see
[`sparse_solvers`](sparse_solvers.md).

## Square systems

| Function | Use it for |
|---|---|
| `RealLu::factorize` | Factorizing `a` with partial pivoting. Refused when a column has no pivot. |
| `solve` | The solution of `a x = b`, with `error` and `condition`. |
| `solve_transposed` | The solution of `a' x = b`. |
| `inverse` | The inverse of `a`. |
| `log_determinant` | The logarithm of the absolute determinant, and its sign. |
| `condition` | An estimate of the condition of `a` in the 1-norm. |
| `SymmetricFactors::factorize` | Factorizing a symmetric `a` (Bunch and Kaufman). Refused unless `a` is exactly symmetric. |
| `SymmetricFactors::solve` | The solution of `a x = b`. Refused for a singular `a`. |
| `SymmetricFactors::inertia` | A `MatrixInertia`: the numbers of `positive`, `negative` and `zero` eigenvalues. |
| `SymmetricFactors::inverse_diagonal` | The diagonal of the inverse, not refined. |

`DenseSolution` holds `x`, `error` and `condition`. `error` estimates the largest error of an element of `x`.
`condition` estimates how much a relative change of `a` and `b` is amplified in the largest element of `x`.

`MatrixInertia` holds `positive`, `negative` and `zero`: the numbers of positive, negative and zero eigenvalues.

## Least squares

| Function | Use it for |
|---|---|
| `minimum_norm_least_squares` | The shortest `x` among those with the least `\|a x - b\|`, with the rank cut at `tolerance`. |
| `equality_least_squares` | The same, among the `x` with `c x = d` exactly. |
| `bounded_least_squares` | The least `\|a x - b\|` with `lower <= x <= upper`. |
| `cholesky_update` | The factor of `l l' + x x'`, or of `l l' - x x'` when downdating. |

`LeastSquares` holds `x`, `residual`, `rank`, `smallest_kept` and `largest_dropped`. `residual` is `|a x - b|`.
`rank` counts the pivots kept. `smallest_kept` and `largest_dropped` are the last pivot kept and the first one
dropped, relative to the longest column. The rank is safe when they are far apart.

`EqualityConstraints` holds `c` and `d`. `Bounds` holds `lower` and `upper`. Bounds may be infinite, and an
empty list means no bound.

`BoundedLeastSquares` holds `x`, `residual`, `gradient` and `iterations`. The elements of `gradient` are the
conditions for the minimum. Each is zero between the bounds, and has the sign that the bound allows at a bound.

## Errors

Every function returns `domain_error` for shapes that do not match, an empty matrix and numbers that are not
finite. Every function returns `overflow` when a result is too large for a double. Other refusals:

| Function | Refused when |
|---|---|
| `RealLu::factorize` | A column has no pivot other than 0. |
| `RealLu::solve` | `a` is singular to working precision, or `b` has the wrong length. |
| `SymmetricFactors::factorize` | `a` is not symmetric. |
| `cholesky_update` | `l` is not lower triangular with a positive diagonal, or the downdate is not positive definite. |
| `minimum_norm_least_squares` | `b` has the wrong length, or `tolerance` is negative or 1 or more. |
| `equality_least_squares` | No `x` satisfies `c x = d`. |
| `bounded_least_squares` | A bound list of the wrong length, a lower bound above its upper bound, a lower bound of `+inf`, or an upper bound of `-inf`. |

`bounded_least_squares` returns `not_converged` when its active set changes too often.

## Limits

- Matrices are dense. The work grows with the cube of the order.
- There is no blocking and no use of threads.
- `error` and `condition` are estimates, not proofs.
- The least-squares functions return no error estimate for `x`. They return only the residual and what
  decided the rank.
- A rank depends on the tolerance.
- `equality_least_squares` and `bounded_least_squares` take no tolerance.
- `SymmetricFactors::inertia` may count an eigenvalue that is within rounding of 0 on either side.

## Example

An indefinite system: the distances between four points on a line. The solution is `(1.5, 0, 0.5, 0)`, and the
inertia has one positive and three negative eigenvalues.

```cpp
const auto a = RealMatrix::from_rows({{0, 1, 2, 3}, {1, 0, 1, 2}, {2, 1, 0, 1}, {3, 2, 1, 0}}).value();
const auto f = SymmetricFactors::factorize(a).value();
const auto s = f.solve(std::vector{1.0, 2.0, 3.0, 5.0});  // x = (1.5, 0, 0.5, 0)
const auto in = f.inertia();                              // positive 1, negative 3, zero 0
```

A least-squares problem with `x` not negative: five equations and three unknowns. The bounds are zero below and
none above. The solution is `(1.25, 0, 0)`, and the residual is 2.4238399287081647.

```cpp
const auto a = RealMatrix::from_rows({{1, 2, 0}, {0, 1, 1}, {2, 1, -1}, {1, 0, 3}, {0, 2, 1}}).value();
const std::vector<double> b{1.0, -2.0, 3.0, 0.5, -1.0};
const auto r = bounded_least_squares(a, b, {.lower = {0.0, 0.0, 0.0}, .upper = {}});
// r->x = (1.25, 0, 0); r->residual = 2.4238399287081647
```

## Tests

`tests/dense_solvers_tests.cpp` compares with mpmath at 60 digits, NumPy and SciPy.

`tests/fuzz/dense_solvers_fuzz.cpp` solves systems of integers whose solution is known and checks the error
estimate. It compares the inertia with the sign of the determinant. It checks the conditions that define each
kind of minimum.

## See also

[`qr_updates`](qr_updates.md)
