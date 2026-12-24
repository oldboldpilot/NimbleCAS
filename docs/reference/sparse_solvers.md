# `nimblecas.sparse_solvers` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/sparse_solvers/sparse_solvers.cppm`

Sparse linear systems of discretized differential equations: assembly, a direct factorization, preconditioned Krylov
methods and multigrid, geometric or algebraic. A matrix is a `SparseRows` of `nimblecas.stationary`. Every function here
takes rows whose columns increase strictly, as `assemble_rows` makes them, with finite entries. A square matrix has one
row for each column. The iterations come from `nimblecas.krylov`, and this module supplies what they need to converge.

| Group | Name | What it is |
|---|---|---|
| Assembly and products | `MatrixEntry` | One entry: `row`, `column` and `value` |
| Assembly and products | `assemble_rows` | The matrix of the given size from the entries. Entries at the same place are added |
| Assembly and products | `apply_rows` | The product A x |
| Assembly and products | `transpose_rows` | The transpose of A, where A has `columns` columns |
| Assembly and products | `multiply_rows` | The product a b, where b has `b_columns` columns |
| Assembly and products | `add_rows` | alpha a + beta b, with both matrices having `columns` columns |
| Assembly and products | `as_matvec` | A square matrix as the operator that the iterations of `nimblecas.krylov` take |
| Direct solution | `bandwidth_order` | The reverse Cuthill-McKee order of the pattern of a + a^T. Entry k is the row that comes k-th |
| Direct solution | `SparseLu` | The factorization L U = P A Q, by columns in the order Q of `bandwidth_order`, with threshold pivoting: a diagonal entry is kept while it is at least `threshold` times the largest candidate |
| Direct solution | `SparseLu::factorize` | The factorization of a, with `threshold` defaulting to 0.1. `division_by_zero` for a zero pivot, as for a singular matrix |
| Direct solution | `SparseLu::solve` | The solution for the right-hand side b, from the factorization |
| Direct solution | `SparseLu::nonzeros` | The number of entries of L and U |
| Direct solution | `solve_sparse` | Factorizes, solves and refines once. The residual is at most 1e-10 (\|A\| \|x\| + \|b\|) in the maximum norm. `not_converged` for a direct solution with a large residual, which means the matrix is singular to rounding |
| Preconditioners | `jacobi_preconditioner` | An operator r -> z that approximates z = A^-1 r, from the diagonal of a. `division_by_zero` for a zero diagonal |
| Preconditioners | `ssor_preconditioner` | Symmetric successive over-relaxation, with `omega` from 0 to 2 exclusive, defaulting to 1. Symmetric when a is |
| Preconditioners | `ilu0_preconditioner` | The incomplete factorization on the pattern of a. Symmetric when a is |
| Krylov methods | `preconditioned_cg` | Conjugate gradients for a and m symmetric and positive definite. `converged` tells whether the residual is at most `tolerance` times \|b\|, with defaults 1e-10 and 1000 iterations. An indefinite matrix ends with `converged` false |
| Krylov methods | `preconditioned_gmres` | GMRES, preconditioned from the right, so the residual tested is that of a x = b. `restart` defaults to 30; `tolerance` and `max_iterations` default to 1e-10 and 1000 |
| Krylov methods | `preconditioned_bicgstab` | BiCGSTAB with the preconditioner m. `tolerance` and `max_iterations` default to 1e-10 and 1000 |
| Multigrid | `Prolongation` | From `nimblecas.stationary`: the values on a fine level from those on the next coarser one. Has `rows` and `columns` |
| Multigrid | `MultigridOptions` | `before`, forward Gauss-Seidel sweeps before the correction, 1 to 10, default 1; `after`, backward sweeps after it, default 1; `recursion`, 1 for V cycles and 2 for W cycles; `strength`, the coupling threshold of algebraic coarsening, default 0.08; `coarsest`, the size at which an algebraic level is solved directly, default 100 |
| Multigrid | `Multigrid` | A multigrid hierarchy. Coarse matrices are P^T A P, and the coarsest is factorized. For a symmetric positive definite matrix with `before` equal to `after`, a cycle is a symmetric positive definite preconditioner |
| Multigrid | `Multigrid::make` | A geometric hierarchy from the given prolongations, listed from the finest level down. `domain_error` when the sizes do not match |
| Multigrid | `Multigrid::algebraic` | A hierarchy by smoothed aggregation, with constants as the near kernel. For scalar equations of second order |
| Multigrid | `Multigrid::levels` | The number of levels, the coarsest included |
| Multigrid | `Multigrid::operator_complexity` | The entries of all the level matrices over the entries of the finest |
| Multigrid | `Multigrid::cycle` | One cycle from zero for the right-hand side b. `domain_error` when the size is wrong |
| Multigrid | `Multigrid::preconditioner` | The cycle as an operator r -> z, for use as a preconditioner |
| Multigrid | `solve_multigrid` | Cycles until the residual is at most `tolerance` times \|b\|, with defaults 1e-10 and at most 100 cycles |

## Limits

- Every function takes rows whose columns increase strictly, with finite entries. A square matrix has one row for each
  column.
- `SparseLu` pivots by threshold. Its order is that of `bandwidth_order`, and `threshold` defaults to 0.1.
- `solve_sparse` states a residual of at most 1e-10 (\|A\| \|x\| + \|b\|) in the maximum norm.
- `ssor_preconditioner` takes `omega` strictly between 0 and 2.
- `preconditioned_cg` takes a and m symmetric and positive definite. An indefinite matrix ends with `converged` false.
- `preconditioned_gmres` tests the residual of a x = b, because it is preconditioned from the right. `restart` defaults
  to 30.
- `MultigridOptions::before` is from 1 to 10, and `recursion` is 1 for V cycles or 2 for W cycles.
- `Multigrid::algebraic` is for scalar equations of second order.
- `Multigrid::make` takes prolongations that match the sizes of the matrix.
- `solve_multigrid` stops after `max_cycles`, which defaults to 100, whether or not it has converged; the result's
  `converged` flag says which.

## Errors

Errors are returned as a `MathError` in a `Result`.

| Error | Where it is returned |
|---|---|
| `domain_error` | Sizes that do not match; columns that are out of range or not increasing; an entry that is not finite; an option outside its range. Examples: `assemble_rows` for a column out of range; `Multigrid::make` for prolongations that do not match; `Multigrid::cycle` for a wrong size |
| `division_by_zero` | A zero pivot, from a singular matrix, or a zero diagonal where a method divides by it. Examples: `SparseLu::factorize`; `jacobi_preconditioner` |
| `not_converged` | A direct solution with a large residual, which means the matrix is singular to rounding. Example: `solve_sparse` |

## Example

The tests use the helpers `near` and `laplacian`, defined at the top of `tests/sparse_solvers_tests.cpp`. `near` checks that
two values agree to a stated absolute tolerance. The calls below are copied from the tests:

```cpp
// No nonzero on the diagonal.
const auto swap = assemble_rows(2, 2, std::array{MatrixEntry{0, 1, 2}, MatrixEntry{1, 0, 4}}).value();
t.expect(solve_sparse(swap, std::array{2.0, 4.0}).value() == std::vector{1.0, 1.0}, "pivoting");
```

The 2 by 2 matrix with no nonzero on the diagonal is solved with pivoting, and the solution comes out as (1, 1).

## Verification

`tests/sparse_solvers_tests.cpp` checks against known answers: discrete Laplacians, whose eigenvectors are products of
sines, and factorizations worked by hand. Its tests cover the products, the direct solution, the preconditioned Krylov
methods and the multigrid cycles.
