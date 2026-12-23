# `nimblecas.svd` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/svd/svd.cppm`.

Numeric thin **singular value decomposition** (one-sided Jacobi) and **polar
decomposition**, plus an exact-over-`Q` slice of the singular spectrum. Like
[`qrschur`](qrschur.md), this module is deliberately split along its honesty
boundary: a real `m x n` matrix's singular values are the square roots of the
eigenvalues of `AᵀA`, and those eigenvalues are in general irrational, so **no
exact SVD over `Q` exists for almost every input** — faking one would violate
Rule 32. The numeric path and the exact path are offered as two separate,
clearly labelled products.

```cpp
import nimblecas.svd;
```

Depends on [`core`](core.md), [`eigensolve`](eigensolve.md) (`real_jacobi_svd`, the library's one Jacobi SVD kernel), [`ratpoly`](ratpoly.md) (`Rational`),
[`matrix`](matrix.md) (the exact rational `Matrix`, and `gram_matrix`'s
`transpose`/`multiply`), [`eigen`](eigen.md) (`rational_eigenvalues`, the
source of `exact_singular_value_squares`), and [`eigensolve`](eigensolve.md)
(`real_jacobi_svd`, the SVD kernel that `svd` runs).

## Honesty boundary

| Product | Regime | What it returns |
| :--- | :--- | :--- |
| `svd` | **NUMERIC** (double) | Thin SVD `A = U·diag(sigma)·Vᵀ` by **one-sided Jacobi rotation directly on `A`** (never by forming `AᵀA` and eigendecomposing it, which would square `A`'s condition number and roughly halve attainable accuracy). `svd` calls `real_jacobi_svd` in [`eigensolve`](eigensolve.md), the real-arithmetic form of that one-sided Jacobi kernel. Accurate to `~tol` relative. |
| `polar` | **NUMERIC** (double) | Polar decomposition `A = U·P` (`U` orthogonal, `P` symmetric PSD), built from the thin SVD. |
| `gram_matrix` | **EXACT over `Q`** | The Gram matrix `AᵀA`, overflow-checked `Rational`. |
| `exact_singular_value_squares` | **EXACT over `Q`, a SLICE** | The **rational** eigenvalues of `AᵀA` — i.e. the rational `sigma^2` values, with multiplicity, descending. An irrational `sigma^2` is honestly **absent** from the result, never approximated and dressed up as exact. **No function in this module ever returns an exact irrational singular value** — `sigma` itself is never claimed exact even when `sigma^2` is rational. |

Three honest consequences enforced in code:

- **Exhausting the sweep budget is never silently accepted.** `svd` /
  `polar` return `MathError::not_converged` (propagated) if `max_sweeps`
  cyclic Jacobi sweeps all still find an off-diagonal pair to rotate —
  nothing partial or silently inaccurate is ever returned.
- **A zero singular value still yields a genuine orthonormal `U` column.**
  Rather than leaving a degenerate column at `0` (or `NaN`), it is completed
  by deterministic Gram-Schmidt against the standard basis, so `U` is always
  a real orthonormal set — verifiable via `orthonormality_defect`
  ([`qrschur`](qrschur.md)). A singular value at or below `1e-290` times the largest
  singular value counts as zero.
- **Determinism.** The shared kernel uses a fixed ascending pair order each
  sweep and a stable descending sort of `sigma`, with `U`/`V` columns carried
  under the same permutation. This module adds a fixed sign convention: each
  column's largest-magnitude entry (lowest index on ties) is made non-negative,
  negating the paired `U` and `V` columns together. Together these remove the
  usual sign and order nondeterminism of Jacobi-family SVD.

`exact_singular_value_squares` is a genuine **slice**: for a typical matrix
most or all of `sigma^2` are irrational and simply do not appear in the
result. It never approximates the missing entries and never reports a wrong
count as complete — callers must not assume the returned list is exhaustive.

## The shared Jacobi kernel

`svd` contains no rotations of its own. It calls `real_jacobi_svd(rows, cols, a, {tolerance, max_sweeps})`
from [`eigensolve`](eigensolve.md), the one SVD kernel of the library. The same kernel is behind
`jacobi_svd` in `nimblecas.eigensolve`, `thin_svd` in `nimblecas.linear_systems` and `complex_svd`
in `nimblecas.numeric_forms`. Its stopping rule is `JacobiLimits`: it stops when no two columns
have a cosine above `tolerance`, which is never taken below `4ε`, and it returns `not_converged`
after `max_sweeps` sweeps.

This module adds what the kernel does not: a zero singular value's column of `U` is completed to a
basis, and the signs are fixed as described above.

## API

All entry points are free functions in namespace `nimblecas`, `[[nodiscard]]`.

### Numeric SVD

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `svd` (span) | `auto svd(std::span<const double> a, std::size_t rows, std::size_t cols, double tol = 1e-12, std::size_t max_sweeps = 60) -> Result<NumericSvd>` | Thin SVD of the `rows x cols` row-major `a` by one-sided Jacobi. `k = min(rows, cols)`. `tol` is the largest cosine left between two columns, and never less than `4ε`. |
| `svd` (Matrix) | `auto svd(const Matrix& a, double tol = 1e-12, std::size_t max_sweeps = 60) -> Result<NumericSvd>` | Converts every exact `Rational` entry to `double` first — **lossy**; leaves the exact regime entirely. Use `gram_matrix`/`exact_singular_value_squares` to stay exact. |
| `svd_residual` | `auto svd_residual(const NumericSvd& d, std::span<const double> a) -> Result<double>` | Frobenius residual `‖U·diag(sigma)·Vᵀ − A‖_F`. |

```cpp
struct NumericSvd {
    std::size_t rows{}, cols{};
    std::vector<double> u{};                 // rows x k, orthonormal columns
    std::vector<double> singular_values{};    // length k, descending, >= 0
    std::vector<double> v{};                  // cols x k, orthonormal columns
};
```

### Numeric polar decomposition (square only)

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `polar` | `auto polar(std::span<const double> a, std::size_t n, double tol = 1e-12, std::size_t max_sweeps = 60) -> Result<NumericPolar>` | `A = U·P` of the `n x n` row-major `a`: `U = U_svd·V_svdᵀ` (orthogonal), `P = V_svd·diag(sigma)·V_svdᵀ` symmetrised (SPSD, `P² = AᵀA`). Built from `svd`, so it propagates `overflow`/`not_converged`. |
| `polar_residual` | `auto polar_residual(const NumericPolar& d, std::span<const double> a) -> Result<double>` | Frobenius residual `‖U·P − A‖_F`. |

```cpp
struct NumericPolar {
    std::size_t n{};
    std::vector<double> u{};  // n x n, orthogonal
    std::vector<double> p{};  // n x n, symmetric positive semidefinite
};
```

### Exact companions over `Q`

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `gram_matrix` | `auto gram_matrix(const Matrix& a) -> Result<Matrix>` | The exact `AᵀA` (via `Matrix::transpose`/`multiply`). |
| `exact_singular_value_squares` | `auto exact_singular_value_squares(const Matrix& a) -> Result<std::vector<std::pair<Rational, std::int64_t>>>` | The rational eigenvalues of `AᵀA` (`{sigma^2, multiplicity}`, descending) — a **slice**, never a claim of completeness. |
| `matrix_norm_2` | `auto matrix_norm_2(std::span<const double> a, std::size_t rows, std::size_t cols) -> Result<double>` | **Numeric** induced 2-norm, `sigma_max`. |
| `nuclear_norm` | `auto nuclear_norm(std::span<const double> a, std::size_t rows, std::size_t cols) -> Result<double>` | **Numeric** nuclear (trace) norm, the sum of the singular values. |
| `schatten_norm` | `auto schatten_norm(std::span<const double> a, std::size_t rows, std::size_t cols, double p) -> Result<double>` | **Numeric** Schatten-p norm, `1 <= p <= inf`; scaled by `sigma_max` so no power overflows. |

## Error model

| Condition | Error |
| :--- | :--- |
| `svd(span, ...)` / `polar(span, n, ...)`: buffer size does not match `rows*cols` / `n*n` | `MathError::domain_error` |
| `svd` / `polar` / the norms: a NaN or infinite entry | `MathError::domain_error` |
| `svd` / `polar` / the norms: a singular value, a polar factor or a residual is not a finite double | `MathError::overflow` |
| `svd` / `polar`: `tol` negative or NaN | `MathError::domain_error` |
| `schatten_norm`: `p < 1` or NaN | `MathError::domain_error` |
| Index-arithmetic (`rows*cols`, `rows*k`, `cols*k`, `n*n`) would wrap `std::size_t` | `MathError::overflow` |
| `svd` / `polar`: `max_sweeps` sweeps all still find a rotation to apply | `MathError::not_converged` |
| `gram_matrix` / `exact_singular_value_squares`: propagated `Matrix`/`eigen` errors | `MathError::domain_error` / `MathError::overflow` |

A `0x0` (or any `rows*cols == 0` / `n == 0`) input is **not** an error on any
path: it yields an empty decomposition.

## Worked examples

Running the `svd_two_by_two_matches_hand_eigenvalues` test in `tests/svd_tests.cpp` on `[[3,0],[4,5]]` checks that the singular values are `3·√5` and `√5`, and that the exact squares are `45` and `5`; the helpers at the top of that file are used as written.

```cpp
        .test("svd_two_by_two_matches_hand_eigenvalues",
              [](TestContext& t) {
                  // [[3,0],[4,5]]: A^T*A = [[25,20],[20,25]], eigenvalues 45 and 5, so
                  // sigma = (3*sqrt5, sqrt5) and sigma1*sigma2 = 15 = |det A|.
                  const auto a = mat({{ri(3), ri(0)}, {ri(4), ri(5)}});
                  const auto ad = to_doubles(a);
                  const auto d = svd(ad, 2, 2).value();
                  const double s1 = 3.0 * std::sqrt(5.0);
                  const double s2 = std::sqrt(5.0);
                  t.expect(std::abs(d.singular_values[0] - s1) < 1e-6, "sigma1 = 3*sqrt(5)");
                  t.expect(std::abs(d.singular_values[1] - s2) < 1e-6, "sigma2 = sqrt(5)");
                  t.expect(std::abs(d.singular_values[0] * d.singular_values[1] - 15.0) < 1e-6,
                           "sigma1*sigma2 = |det A| = 15");
                  t.expect(sigma_descending_nonneg(d.singular_values), "sigma descending & >= 0");
                  const double nrm = frob_norm(ad);
                  t.expect(svd_residual(d, ad).value() <= 1e-10 * nrm, "residual small");
                  t.expect(orthonormality_defect(d.u, d.rows, 2).value() <= 1e-10,
                           "U orthonormal");
                  t.expect(orthonormality_defect(d.v, d.cols, 2).value() <= 1e-10,
                           "V orthonormal");
                  t.expect(sign_convention_holds(d.u, d.rows, 2), "sign convention holds");

                  // exact_singular_value_squares offers NO exact sigma, only sigma^2.
                  const auto sq = exact_singular_value_squares(a).value();
                  t.expect(sq.size() == 2, "two exact sigma^2 values");
                  t.expect(sq[0].first == ri(45) && sq[0].second == 1,
                           "sigma^2 = 45 (mult 1), first (descending)");
                  t.expect(sq[1].first == ri(5) && sq[1].second == 1,
                           "sigma^2 = 5 (mult 1), second");
              })
```

Three further calls from the earlier example are restored here, on `A = [[3,0],[4,5]]` and on `diag(3,-2,0)`. The zero-singular-value and error cases are also checked by `svd_diagonal_zero_singular_value_and_sign_flip` and `svd_polar_error_cases_and_empty` in `tests/svd_tests.cpp`.

```cpp
// Polar decomposition of A: U orthogonal, P symmetric PSD, P^2 == A^T*A.
const std::vector<double> ad{3.0, 0.0, 4.0, 5.0};
const auto pd = polar(ad, 2).value();
polar_residual(pd, ad).value();   // ~1e-13 (||U*P - A||_F) (measurement conditions not stated)

// A zero singular value still yields a genuine orthonormal U: diag(3,-2,0), sigma=(3,2,0).
const std::vector<double> z{3, 0, 0, 0, -2, 0, 0, 0, 0};
const auto dz = svd(z, 3, 3).value();
dz.singular_values;                                // {3, 2, 0}: descending, non-negative
orthonormality_defect(dz.u, dz.rows, 3).value();   // ~0, even for the sigma=0 column (measurement conditions not stated)

// Error cases.
svd(std::vector<double>{1, 2, 3}, 2, 2).error();          // MathError::domain_error (size mismatch)
polar(std::vector<double>{1, 2, 3, 4, 5, 6}, 2).error();  // MathError::domain_error (non-square)
```

## See also

- [`nimblecas.qrschur`](qrschur.md) — the sibling numeric/exact-split module:
  exact Gram-Schmidt QR over `Q`, numeric Householder QR, and numeric real
  Schur form; supplies `orthonormality_defect` used to verify `U`/`V` here.
- [`nimblecas.eigen`](eigen.md) — the exact rational eigenvalues of `AᵀA` that
  `exact_singular_value_squares` reads off via `rational_eigenvalues`.
- [`nimblecas.matrix`](matrix.md) — the exact rational `Matrix`
  (`transpose`, `multiply`) `gram_matrix` is built from.
- [Documentation hub](../Index.md)
