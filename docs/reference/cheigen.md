# `nimblecas.cheigen` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/cheigen/cheigen.cppm`

The **complex** companion to [`numeigen`](numeigen.md). Where
[`numeigen`](numeigen.md) computes all eigenvalues of a **real** matrix, this
module computes all eigenvalues of an exact
[`ComplexMatrix`](cmatrix.md) — a matrix over the Gaussian rationals `Q + Qi`
— as `std::complex<double>`, exploiting the matrix's exact structure
(**Hermitian**, **skew-Hermitian**, **unitary**, **normal**) for both speed and
honesty. The Hermitian and skew-Hermitian routes reuse
[`numeigen`](numeigen.md)`::eigenvalues_qr` on a real embedding (ROADMAP §7.2
spectral). Other matrices go through the complex Schur decomposition of
[`eigensolve`](eigensolve.md).

```cpp
import nimblecas.cheigen;
```

Depends on [`core`](core.md) (`Result` / `MathError`), [`ratpoly`](ratpoly.md)
(`Rational`), [`complex`](complex.md) (`Complex`), [`cmatrix`](cmatrix.md)
(`ComplexMatrix` and its exact structural predicates), and
[`numeigen`](numeigen.md) (`eigenvalues_qr`, the reused real eigensolver), and
[`eigensolve`](eigensolve.md) (the complex Schur decomposition).
Eigenvalues are returned as `std::complex<double>` from `import std;`.

## The real-embedding trick

An `n×n` complex matrix `M = A + iB` (with `A = Re(M)`, `B = Im(M)`, both real
`n×n`) maps to the `2n×2n` **real** matrix

```
R = [ A  -B ]
    [ B   A ]
```

whose spectrum is exactly the spectrum of `M` **together with its complex
conjugate**: every eigenvalue `λ` of `M` appears in `R` alongside `λ̄`. Feeding
`R` to [`numeigen`](numeigen.md)`::eigenvalues_qr` yields all `2n` numbers using
the existing, battle-tested real Jacobi / Francis QR — no complex QR is written.

`M`'s own `n` eigenvalues are then **recovered** by one of three disjoint paths,
selected on the **exact** matrix (the first two use the embedding):

- **Hermitian `M`** — `A` is symmetric and `B` skew-symmetric, so `R` is
  **symmetric**. `numeigen` routes it through the **Jacobi** path, which returns
  real eigenvalues with imaginary part **exactly `0.0`**, each **doubled**. The
  doubled spectrum is sorted and collapsed pairwise back to `n` reals.
- **skew-Hermitian `M`** — recovered **exactly**, sidestepping the embedding
  entirely. `iM` is Hermitian when `M` is skew-Hermitian
  (`(iM)† = −i M† = −i(−M) = iM`), so the Hermitian path applied to `iM` yields
  its real eigenvalues `μₖ`, and `M`'s eigenvalues are the purely imaginary
  `λₖ = −i·μₖ` (real part **exactly `0.0`**). E.g. `diag(i, −i)` gives
  `iM = diag(−1, 1)`, so `μ = {−1, 1}` and `λ = {i, −i}`.
- **General `M`** (neither of the above; includes unitary and normal) — the
  complex Schur decomposition `M = U T U*` is computed, and the eigenvalues are
  the diagonal of `T`. The embedding is not used on this path.

## Honesty boundary

The eigenvalues of a general complex matrix are irrational / complex and have
**no exact Gaussian-rational representation**, so — exactly like
[`numeigen`](numeigen.md) — the results here are **NUMERIC**
(`std::complex<double>`) approximations, **never** presented as exact. The single
point where exactness is lost is the entrywise projection of each Gaussian-rational
`Complex` to a `double` when building the embedding `R` or the dense matrix for the
Schur form; everything downstream is floating point.

**Structure is decided on the EXACT matrix, before any float appears**, and drives
both correctness and the honesty of the output:

| Exact structure (checked on `ComplexMatrix`) | Spectrum guarantee | What the output does |
| :--- | :--- | :--- |
| **Hermitian** (`is_hermitian`) | real | imaginary part is **exactly `0.0`** (not "≈ 0") |
| **skew-Hermitian** (`is_skew_hermitian`) | purely imaginary | real part is **exactly `0.0`** — recovered exactly via the `iM`-Hermitian reduction |
| **unitary, normal, general** | complex | the diagonal of the complex Schur form, numeric |

A component is emitted as exactly zero **only** because the structure was *proven*
on the exact entries — never merely observed to be small in the float result. A
block that fails to converge on the Hermitian or skew-Hermitian route surfaces as an
honest `MathError::not_implemented` (inherited from [`numeigen`](numeigen.md)); the
general Schur route reports `MathError::not_converged`. Neither gives a partial or
invented spectrum.

**Repeated eigenvalues.** A repeated eigenvalue without a full set of eigenvectors
is found only to about the square root of the rounding unit, or a higher root.
Purely imaginary conjugate pairs from a *skew-Hermitian* matrix, such as `{i, −i}`,
are handled exactly by the dedicated skew-Hermitian path above.

## API

Both entry points are free functions in `namespace nimblecas`, `[[nodiscard]]`.

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `hermitian_eigenvalues` | `auto hermitian_eigenvalues(const ComplexMatrix& m, double tol = 1e-12, std::size_t max_iter = 1000) -> Result<std::vector<double>>` | Eigenvalues of a **Hermitian** matrix, returned **real and ascending**. The matrix is verified Hermitian on its exact entries first; a non-Hermitian matrix is a `domain_error` (its spectrum is not real — use `eigenvalues`). |
| `eigenvalues` | `auto eigenvalues(const ComplexMatrix& m, double tol = 1e-12, std::size_t max_iter = 1000) -> Result<std::vector<std::complex<double>>>` | All eigenvalues of a general complex matrix, with exact-structure dispatch: Hermitian → real (`0` imaginary); skew-Hermitian → imaginary (`0` real, via the `iM`-Hermitian reduction); otherwise the diagonal of the complex Schur form. |

`tol` and `max_iter` are forwarded verbatim to
[`numeigen`](numeigen.md)`::eigenvalues_qr` on the `2n×2n` embedding (the Hermitian
and skew-Hermitian routes): `tol` is the relative deflation / classification
threshold and `max_iter` caps the QR / Jacobi sweeps per deflated block. The general
path takes no tolerance, but a negative or NaN `tol` is still `domain_error`. A `0×0`
matrix yields an empty vector.

## Error model

| Condition | Error |
| :--- | :--- |
| `m` is non-square | `MathError::domain_error` |
| `hermitian_eigenvalues`: `m` is not Hermitian | `MathError::domain_error` |
| A negative or NaN `tol` | `MathError::domain_error` |
| General route: more than 2000 rows (`kMaxDenseSize`, from `eigensolve`) | `MathError::not_implemented` |
| Hermitian or skew-Hermitian route: more than 500 rows (the `2n` embedding exceeds `numeigen`'s 1000-row cap) | `MathError::not_implemented` |
| a deflation block (Hermitian or skew-Hermitian route) does not converge within `max_iter` | `MathError::not_implemented` (honest "not solved") |
| the general route's Schur decomposition does not converge | `MathError::not_converged` |
| index arithmetic for the `2n×2n` embedding would overflow `std::size_t` | `MathError::overflow` |
| entry-operation overflow while probing structure (e.g. `is_hermitian`) | propagated from [`cmatrix`](cmatrix.md) (`overflow`) |

A `0×0` matrix is **not** an error: its spectrum is the empty vector.

## Worked example

The check expects the Hermitian matrix `[[2, i], [-i, 2]]` to have the real eigenvalues `1` and `3`, with an imaginary part of exactly `0` from `eigenvalues`.

```cpp
        .test("hermitian_2x2_real_spectrum_one_three",
              [&](TestContext& t) {
                  // [[2, i], [-i, 2]] is Hermitian; eigenvalues are the reals {1, 3}.
                  const auto m = mat({{cx(2, 0), cx(0, 1)}, {cx(0, -1), cx(2, 0)}});
                  auto e = hermitian_eigenvalues(m);
                  t.expect(e.has_value(), "hermitian_eigenvalues([[2,i],[-i,2]]) succeeds");
                  if (!e) {
                      return;
                  }
                  const std::vector<double> expected = {1.0, 3.0};
                  t.expect(approx_set_real(*e, expected, kTol), "real spectrum {1, 3}");
                  // eigenvalues() must agree and carry an EXACTLY-zero imaginary part.
                  auto g = eigenvalues(m);
                  t.expect(g.has_value(), "eigenvalues([[2,i],[-i,2]]) succeeds");
                  if (g) {
                      const std::vector<cd> ce = {{1, 0}, {3, 0}};
                      t.expect(approx_set(*g, ce, kTol), "eigenvalues() agrees: {1, 3}");
                      t.expect(max_abs_imag(*g) == 0.0,
                               "Hermitian => imaginary part exactly zero");
                  }
              })
```

The plain calls below cover the skew-Hermitian, general, conjugate-pair and non-Hermitian cases. The check above covers the Hermitian case.

```cpp
import std;
import nimblecas.ratpoly;
import nimblecas.complex;
import nimblecas.cmatrix;
import nimblecas.cheigen;
using namespace nimblecas;

auto cx = [](std::int64_t re, std::int64_t im) {
    return Complex::make(Rational::from_int(re), Rational::from_int(im));
};

// skew-Hermitian diag(i, -i): purely imaginary CONJUGATE pair {i, -i}, real part exactly 0.
// Recovered exactly via the iM-Hermitian reduction (iM = diag(-1, 1)).
const auto S = ComplexMatrix::from_rows({{cx(0, 1), cx(0, 0)},
                                         {cx(0, 0), cx(0, -1)}}).value();
const auto se = eigenvalues(S).value();              // {i, -i}

// General upper-triangular [[1+i, 5], [0, 2-3i]]: eigenvalues are the diagonal {1+i, 2-3i}.
const auto G = ComplexMatrix::from_rows({{cx(1, 1), cx(5, 0)},
                                         {cx(0, 0), cx(2, -3)}}).value();
const auto ge = eigenvalues(G).value();              // {1+i, 2-3i}

// A real matrix with a complex-conjugate spectrum goes through the complex Schur form.
const auto R = ComplexMatrix::from_rows({{cx(1, 0), cx(-2, 0)},
                                         {cx(2, 0), cx(1, 0)}}).value();  // spectrum {1 ± 2i}
eigenvalues(R).value();                              // {1 + 2i, 1 - 2i}, in some order

// Asking for the real Hermitian spectrum of a non-Hermitian matrix is a category error.
hermitian_eigenvalues(G).error();                    // MathError::domain_error
```

## See also

- [`nimblecas.numeigen`](numeigen.md) — the **real** eigensolver this module
  reuses on the `2n×2n` embedding (structure-aware QR / Jacobi).
- [`nimblecas.eigensolve`](eigensolve.md) — the complex Schur decomposition used
  for the general path.
- [`nimblecas.cmatrix`](cmatrix.md) — the exact `ComplexMatrix` and its
  `is_hermitian` / `is_skew_hermitian` / `is_unitary` / `is_normal` predicates
  that drive the honest structural dispatch.
- [`nimblecas.complex`](complex.md) — the exact Gaussian-rational `Complex` entry
  type.
- [`nimblecas.eigen`](eigen.md) — the **exact** rational eigen-facilities for real
  matrices (rational spectrum, characteristic polynomial, eigenspaces).
- [Documentation hub](../Index.md)
```
