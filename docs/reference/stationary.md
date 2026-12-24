# `nimblecas.stationary` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/stationary/stationary.cppm`, `src/stationary/stationary.cpp`

The classical stationary iterations for a sparse linear system A x = b. They are slow; use them as
smoothers and preconditioners, and [`krylov`](krylov.md) to solve.

```cpp
import nimblecas.stationary;
```

| Function | Method | Known to converge when |
|---|---|---|
| `jacobi_iteration(a, b, options, weight)` | Jacobi, damped when `weight` < 1 | A is strictly diagonally dominant |
| `gauss_seidel(a, b, options)` | Gauss-Seidel | as above, or A is symmetric positive definite |
| `sor(a, b, omega, options)` | successive over-relaxation | A is symmetric positive definite and 0 < omega < 2 |
| `ssor(a, b, omega, options)` | a forward and a backward SOR sweep | as above |
| `optimal_sor_weight(rho)` | Young's best omega from the Jacobi spectral radius | A is consistently ordered |

`SparseRows` holds the entries of each row. The iteration stops when the residual, computed from x,
is at most `tolerance` times the norm of b, both in the maximum norm.

| Error | When |
|---|---|
| `domain_error` | Sizes that do not match, an entry out of range or not finite, a bad weight or tolerance. |
| `division_by_zero` | A zero on the diagonal. |
| `not_converged` | The iteration limit is reached, or the iteration diverges. |

## Prolongation

| Name | Meaning |
| :--- | :--- |
| `Prolongation` | `rows`, a sparse matrix; `columns`, its number of columns. The values on a fine level from those on the next coarser one. Used by multigrid and geometric refinement |

## Options and result

| Name | Meaning |
| :--- | :--- |
| `StationaryOptions` | `tolerance` (default 1e-10: stop when the residual is at most tolerance times ||b||, in the maximum norm), `max_iterations` (default 10000) and `start` (the starting x; empty means zero). |
| `StationaryResult` | `x` (the solution), `iterations` (the number of sweeps) and `residual` (||b - A x|| in the maximum norm, computed from x). |

`tests/stationary_tests.cpp` checks a hand-solved system and the known ratios of the convergence
rates; `tests/fuzz/stationary_fuzz.cpp` draws matrices with a planted solution.
