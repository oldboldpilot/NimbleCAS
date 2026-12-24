# `nimblecas.qr_updates` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/qr_updates/qr_updates.cppm`

A QR factorization that follows changes of its matrix: rows and columns that come and go, and rank-1 changes by rotations. Each change costs O(rows columns) steps, compared to O(rows columns²) for a new factorization. Namespace `nimblecas`.

```cpp
import nimblecas.qr_updates;
```

Depends on [`core`](core.md) and [`dense_matrix`](dense_matrix.md) in the interface.

## Honesty boundary

- Factorizations are in double precision. The factorization is backward stable; after k changes the error is about k times that of one factorization.
- A change that is refused leaves the factors as they were.
- Solve returns the least squares solution, or the unique solution for a square matrix. It is refused when a diagonal element of R is at most max(rows, columns) times the machine epsilon times the largest one (then x is not determined).

## Types

| Name | Meaning |
|---|---|
| `UpdatedQr` | A QR factorization of a matrix: Q with orthonormal columns and R upper triangular. Methods: `factorize`, `q`, `r`, `insert_row`, `insert_column`, `remove_row`, `remove_column`, `add_product`, and `solve`. |

## API

| Group | Functions |
|---|---|
| Creation | `UpdatedQr::factorize` |
| Access | `q`, `r`, `rows`, `cols` |
| Updates | `insert_row`, `insert_column`, `remove_row`, `remove_column`, `add_product` |
| Solving | `solve` |

## Errors

| Error | When |
|---|---|
| `domain_error` | shapes and places that do not match, numbers that are not finite, fewer rows than columns, or no column would be left after removal, or x is not determined in `solve` |
| `overflow` | a factor does not fit a double |

## Limits

- Changes follow Daniel, Gragg, Kaufman and Stewart (1976) by rotations.
- A matrix with linearly dependent columns has zeros on the diagonal of R up to rounding.
- The columns keep their order: there is no pivoting.
- `cholesky_update` in `dense_solvers` does the same for Cholesky factors.

## Example

A row more, and a least-squares solution:

```cpp
using namespace nimblecas;
const RealMatrix a(2, 2, {1, 2, 3, 4});
auto qr = UpdatedQr::factorize(a).value();
const std::vector<double> row{5, 6};
const std::vector<double> b{1, 0, 1};
const auto x = qr.insert_row(1, row).and_then([&] { return qr.solve(b); });  // rows (1 2), (5 6), (3 4)
```

## See also

[`nimblecas.dense_solvers`](dense_solvers.md) for complete factorizations and least-squares without updates.
