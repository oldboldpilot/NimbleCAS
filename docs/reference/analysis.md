# `nimblecas.analysis` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/analysis/analysis.cppm`

Numerical / exact analysis on top of the exact rational [`matrix`](matrix.md)
substrate and the [`dynamics`](dynamics.md) Routh–Hurwitz engine, grouping three
classical facilities — **condition numbers**, **series convergence tests**, and
**Lyapunov stability**. The module is scrupulously honest about which results are
**EXACT over the rationals `Q`** and which are **NUMERICAL** `double` estimates,
and it keeps the two kinds cleanly separated:

- **Exact over `Q`.** The `1`- and `∞`-norms and their condition numbers
  (`condition_1` / `condition_inf`); the ratio / Raabe / Gauss / Kummer limit
  *when the statistic is a constant rational across the sampled indices* (taken as
  the exact limit — a sampling determination, see the caveat below); the sharp
  `p`-series / Bertrand thresholds; the continuous Lyapunov and discrete Stein
  solves (by Kronecker-sum vectorization); Sylvester positive-definiteness; the
  Lyapunov stability verdict (`is_stable_lyapunov`) and its Routh–Hurwitz
  cross-check. Apart from the sampling of the constant-ratio inference, these never
  touch floating point.
- **Numerical (double), an estimate.** The spectral condition number
  `condition_2_estimate` (one-sided Jacobi SVD in double); the root / comparison /
  integral / alternating-series tests; the ratio test's *finite-`n` fallback*;
  and `lyapunov_exponent`. These carry sampling and
  floating-point error and are named or documented as estimates.

```cpp
import nimblecas.analysis;
```

Depends on [`core`](core.md), [`ratpoly`](ratpoly.md), [`matrix`](matrix.md),
[`dynamics`](dynamics.md), and [`eigensolve`](eigensolve.md).

Every fallible step is threaded on the [`Result`](core.md) railway. Dimension
violations surface as `MathError::domain_error`; an `int64`
numerator/denominator that would wrap in the exact arithmetic surfaces as
`MathError::overflow`. All symbols below live in namespace `nimblecas`.

## Condition number

Both operator norms are the usual induced norms — `‖A‖₁` the maximum absolute
column sum, `‖A‖∞` the maximum absolute row sum — computed with exact `Rational`
arithmetic, so the norms and the two condition numbers they build are **exact**.
The spectral condition number is the honest exception: it is a **numerical
estimate** and named `condition_2_estimate` to say so.

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `matrix_norm_1` | `[[nodiscard]] auto matrix_norm_1(const Matrix& a) -> Result<Rational>` | `‖A‖₁ = maxⱼ Σᵢ \|aᵢⱼ\|` (max absolute column sum), **exact over `Q`**. A matrix with zero rows or zero columns yields `domain_error`. |
| `matrix_norm_inf` | `[[nodiscard]] auto matrix_norm_inf(const Matrix& a) -> Result<Rational>` | `‖A‖∞ = maxᵢ Σⱼ \|aᵢⱼ\|` (max absolute row sum), **exact over `Q`**. A matrix with zero rows or zero columns yields `domain_error`. |
| `condition_1` | `[[nodiscard]] auto condition_1(const Matrix& a) -> Result<Rational>` | `κ₁(A) = ‖A‖₁ · ‖A⁻¹‖₁`, **exact over `Q`**. Requires a square, nonsingular `A`; a singular or non-square `A` yields `domain_error` (from the inverse). |
| `condition_inf` | `[[nodiscard]] auto condition_inf(const Matrix& a) -> Result<Rational>` | `κ∞(A) = ‖A‖∞ · ‖A⁻¹‖∞`, **exact over `Q`**. Same requirements as `condition_1`. |
| `condition_2_estimate` | `[[nodiscard]] auto condition_2_estimate(const Matrix& a) -> Result<double>` | The spectral condition number `κ₂(A) = σ_max / σ_min`, the singular values being the square roots of the eigenvalues of `AᵀA`. **NUMERICAL:** `A` and `A⁻¹` are bridged to `double`, and the largest singular value of each is found by one-sided Jacobi SVD; `κ₂` is their product — an **estimate**, not an exact rational value. Requires a square, nonsingular `A` (a singular `A` means `κ₂ = ∞` and surfaces as `domain_error`). |

## Convergence tests for a series `Σ aₙ`

Two sequence callables feed the tests — a `double`-valued term for the numerical
tests and an exact `Rational`-valued term for the ratio test — and every verdict
is one of three values.

```cpp
using RealSequence     = std::function<double(std::int64_t)>;    // aₙ, n ≥ 0
using RationalSequence = std::function<Rational(std::int64_t)>;  // exact aₙ, n ≥ 0

enum class Verdict : std::uint8_t { converges, diverges, inconclusive };

[[nodiscard]] auto to_string_view(Verdict v) noexcept -> std::string_view;
```

Both sequence aliases are **total by signature** (`n ≥ 0`) and never fail.
`kMaxSeriesSamples` (`2^20`) is the largest sample count the sampled tests accept; a larger request is inconclusive (or `not_implemented` for `cauchy_condensation_test`).
`to_string_view` renders a `Verdict` as `"converges"`, `"diverges"`, or
`"inconclusive"`.

### Ratio (d'Alembert) test — constant across the sampled indices

```cpp
struct RatioTest {
    Verdict verdict{Verdict::inconclusive};
    bool exact{false};                      // constant statistic across the sampled indices,
                                            //   taken as the exact rational limit (see caveat)
    std::optional<Rational> exact_limit{};  // the constant rational limit when `exact`
    double numeric_limit{0.0};              // a double view of the limit / finite-n estimate
};

[[nodiscard]] auto ratio_test(const RationalSequence& a) -> RatioTest;
```

`ratio_test` samples `|a_{n+1}/aₙ|` at **widely-spread small indices**
(`1, 2, 3, 4, 6, 8, 12, 16`; small keeps a geometric `rⁿ` inside `int64` before
it overflows). **If at least three computable ratios are the same exact
rational** — as for a geometric series `aₙ = c·rⁿ`, whose ratio is exactly `|r|`
at every `n` — that constant is **taken as the limit `L`** (`exact = true`,
`exact_limit = L`) and the verdict follows: `L < 1` converges, `L > 1` diverges,
`L == 1` inconclusive. **Otherwise** the limit is not pinned down and a
**NUMERICAL** finite-`n` estimate at the largest sampled index is reported
(`exact = false`) with an **inconclusive** verdict — a few samples cannot
distinguish a genuine `L < 1` from `L → 1` (the harmonic series has ratios
`n/(n+1) → 1` yet diverges). Zero terms are skipped, and an overflow in a single
exact ratio drops that one sample rather than failing. The spread indices reject a
non-constant ratio that merely agrees on adjacent points; the constant inference
is nonetheless a *sampling determination* (see the sampling caveat under the
extended battery), correct for bounded-degree rational ratios.

### Numerical tests

```cpp
struct NumericTest {
    Verdict verdict{Verdict::inconclusive};
    double numeric_limit{0.0};  // the computed test statistic (NUMERICAL estimate)
};
```

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `root_test` | `[[nodiscard]] auto root_test(const RealSequence& a, std::int64_t n = 64) -> NumericTest` | Root (Cauchy) test: estimate `L = \|aₙ\|^{1/n}` at the sample index `n` (**NUMERICAL**). `L < 1` converges, `L > 1` diverges, `L ≈ 1` inconclusive. `n < 2` is inconclusive, and `n < 1` also has statistic `0`. The verdict is given only when `L` is more than `0.1` from `1`, on the same side as at `n/2`, and its distance from `1` has not shrunk below `0.85` of its distance at `n/2`. |
| `comparison_test` | `[[nodiscard]] auto comparison_test(const RealSequence& a, const RealSequence& b, Verdict b_behaviour, std::int64_t samples = 200) -> Verdict` | Direct comparison test (**NUMERICAL**). Given the known `b_behaviour` of a non-negative reference `bₙ`, decide `aₙ` by term-wise domination over `n = 1..samples`: `b` converges and `0 ≤ aₙ ≤ bₙ` throughout ⇒ **converges**; `b` diverges and `aₙ ≥ bₙ ≥ 0` throughout ⇒ **diverges**; otherwise **inconclusive**. `samples < 1` ⇒ inconclusive. |
| `integral_test` | `[[nodiscard]] auto integral_test(const RealSequence& f, std::int64_t upper = 4096) -> NumericTest` | Integral-test hook (**NUMERICAL**). For a positive, decreasing `f`, `Σ aₙ` converges iff the improper integral of `f` converges; the integral is estimated by the trapezoidal rule on the integer grid, and convergence is inferred from how the increments over `[N/4, N/2]`, `[N/2, N]` and `[N, 2N]` shrink (`N` is `upper` rounded down to a multiple of 4). A sampled `f` that is negative, not finite, or rises on the grid is inconclusive. `numeric_limit` carries the partial integral. `upper < 16` or `upper > 2^20` ⇒ inconclusive with statistic `0`. |
| `alternating_series_test` | `[[nodiscard]] auto alternating_series_test(const RealSequence& magnitude, std::int64_t samples = 1000) -> Verdict` | Alternating-series (Leibniz) test (**NUMERICAL**). `magnitude` supplies `bₙ = \|aₙ\| ≥ 0` of `Σ(−1)ⁿ bₙ`. Converges when `bₙ` is non-increasing over `n = 1..samples` and `b_{2·samples}` is at most `0.85 b_samples` (or zero); diverges when `b_{2·samples}` equals `b_samples` and is positive; otherwise inconclusive. `samples < 2` or `samples > 2^20` ⇒ inconclusive. |

The alternating (Leibniz) test is exact in its logic but evaluated on sampled
doubles, so it is reported under the numerical family.

### Extended classical battery

Raabe, Kummer, Gauss, limit-comparison, Cauchy condensation, Dirichlet, Abel,
and the sharp `p`-series / Bertrand threshold wrappers. Each keeps the module's
honesty discipline: when a test's decisive statistic is a **constant rational
across the widely-spread sampled indices** it is **taken as** the exact rational
limit (carried in the `RatioTest` `exact` / `exact_limit` fields) and the verdict
follows from it — *including* the boundary cases a test is designed to resolve;
otherwise a **numerical** finite-`n` estimate is reported and the verdict is
**inconclusive whenever the estimate is too close to the threshold to certify a
strict inequality**. None of them ever reports converges/diverges on a genuinely
inconclusive (boundary) limit.

> **Sampling caveat (the `exact` flag).** "Constant across the sampled indices" is
> a *sampling determination*, not a proof of constancy. The indices are spread
> widely (e.g. `2, 3, 4, 5, 6, 8, 12, 16, 24`) so a statistic that merely agrees
> on a few adjacent points — such as the crafted `hₙ = 1 + (n−2)(n−3)(n−4)(n−5)(n−6)/D(n)`,
> which equals `1` only on `2..6` — is correctly rejected (it differs at `8, 12,
> 16, 24`). The inference is correct for the intended bounded-degree
> rational-function statistics, but a pathological high-degree sequence engineered
> to match at *every* sampled index yet differ elsewhere could still defeat it.

Raabe, Gauss, and Kummer reuse the `RatioTest` carrier (`verdict`, `exact`,
`exact_limit`, `numeric_limit`) — but note the **comparison direction differs
per test**: the ratio test compares `L` to `1` with `L < 1 ⇒ converges`; Raabe
and Gauss compare their limit to `1` with the *reversed* direction; Kummer
compares its limit to `0`.

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `raabe_test` | `[[nodiscard]] auto raabe_test(const RationalSequence& a) -> RatioTest` | Raabe's test: `l = lim n(aₙ/aₙ₊₁ − 1)`. `l > 1` **converges**, `l < 1` **diverges**, `l == 1` **inconclusive** (the boundary Raabe cannot resolve). Exact over `Q` when `l` is a constant rational on the samples (`aₙ = 1/(n(n+1)) ⇒ l = 2`; `aₙ = 1/n ⇒ l = 1`); else a numeric estimate with an inconclusive band of `0.1` about `1`. |
| `gauss_test` | `[[nodiscard]] auto gauss_test(const RationalSequence& a) -> RatioTest` | Gauss's test. **Assumes** `aₙ/aₙ₊₁ = 1 + h/n + O(1/n^{1+r})`, `r > 0` (an unverifiable precondition), extracts `h = lim n(aₙ/aₙ₊₁ − 1)`, and concludes **converges iff `h > 1`, diverges iff `h ≤ 1`**. Unlike Raabe it **resolves the `h == 1` boundary (to diverges)** — but only on the exact path, where `h` is a constant rational (harmonic `aₙ = 1/n ⇒ h = 1 ⇒` diverges). On the numeric path a near-1 estimate cannot certify the boundary and is **inconclusive**. Shares the `h` extraction with `raabe_test`. |
| `kummer_test` | `[[nodiscard]] auto kummer_test(const RationalSequence& a, const RationalSequence& b, bool one_over_b_diverges = false) -> RatioTest` | Kummer's general test with a positive auxiliary `bₙ`: `l = lim(bₙ·aₙ/aₙ₊₁ − bₙ₊₁)`. `l > 0` **converges**. `l < 0` **diverges only when `Σ 1/bₙ` diverges** — a side condition the caller certifies via `one_over_b_diverges`; without it a negative `l` is **inconclusive** (divergence not established). `l == 0` inconclusive. Exact when `l` is constant on the samples (`aₙ = 1/(n(n+1))`, `bₙ = n ⇒ l = 1`), else numeric with an inconclusive band about `0`. (`bₙ ≡ 1` recovers the d'Alembert ratio test as `l = lim(aₙ/aₙ₊₁ − 1)`.) |
| `limit_comparison_test` | `[[nodiscard]] auto limit_comparison_test(const RealSequence& a, const RealSequence& b, Verdict b_behaviour, std::int64_t samples = 200) -> NumericTest` | Limit-comparison test (**numerical**): `l = lim aₙ/bₙ`. When `0 < l < ∞` the series `Σ aₙ` shares the reference's `b_behaviour`, so the verdict echoes it; `numeric_limit` carries the finite-`n` estimate of `l`. **`0 < l < ∞` must be evidenced, not assumed:** the ratio is probed at geometrically spaced indices and only a settled positive **plateau** (successive probe ratios near `1`) echoes `b_behaviour`. A ratio drifting to `0` or `∞` — which stays finite and positive over any window (e.g. `qₙ = 1/(ln n)²`) — is **not** accepted and yields **inconclusive**, as does any non-finite/non-positive sampled ratio, or `samples < 8`. |
| `cauchy_condensation_test` | `[[nodiscard]] auto cauchy_condensation_test(const RealSequence& a, std::int64_t samples = 1000) -> Result<Verdict>` | Cauchy condensation (**numerical**): for `aₙ ≥ 0` monotonically non-increasing, `Σ aₙ` converges iff `Σ 2ᵏ a₍₂ᵏ₎` converges. The successive condensed-term ratios are examined over an asymptotic window: clear **geometric** decay ⇒ **converges**; terms **not tending to `0`** (flat/growing) ⇒ **diverges** (nth-term test); a **sub-geometric** decay that is neither — e.g. a logarithmic / Bertrand-rate condensed series `1/(n(ln n)ᵖ)`, whose condensed terms decay like `1/kᵖ` — is genuinely undecidable on the sampled window and is reported **inconclusive** (never a wrong definite verdict). The monotonicity / non-negativity precondition is **checked on `[1, samples]`** and yields `domain_error` if violated there (assumed, not checked, beyond that range). |
| `dirichlet_test` | `[[nodiscard]] auto dirichlet_test(const RealSequence& a, const RealSequence& b, std::int64_t samples = 1000) -> Verdict` | Dirichlet's test for `Σ aₙbₙ` (**numerical**). Certifies **convergence** from two hypotheses seen on the sampled range: the partial sums `A_N = Σ_{n≤N} aₙ` stay **bounded** (their largest size in the second half is at most `1.01` times that in the first), and `bₙ` is **monotone with `|b_samples| ≤ 0.85 |b_{samples/2}|`** (or `b_samples` is zero). Both hold ⇒ converges; otherwise **inconclusive** — it never certifies divergence. `samples < 4` or `samples > 2^20` ⇒ inconclusive. |
| `abel_test` | `[[nodiscard]] auto abel_test(const RealSequence& a, const RealSequence& b, std::int64_t samples = 1000) -> Verdict` | Abel's test for `Σ aₙbₙ` (**numerical**). Certifies **convergence** when `Σ aₙ` looks convergent over the sampled range (from `samples/2` to `samples` to `2·samples`, the increment of the partial sum, the largest `|aₙ|` and the increment of `bₙ` each shrink to `0.85` of their earlier value or are zero) and `bₙ` is **monotone**. Both hold ⇒ converges, otherwise **inconclusive**. Sampled over `n = 1..2·samples`; `samples < 4` or `samples > 2^20` ⇒ inconclusive. |
| `p_series_test` | `[[nodiscard]] auto p_series_test(const Rational& p) -> Verdict` | `p`-series threshold, **exact over `Q`**: `Σ 1/nᵖ` **converges iff `p > 1`**, else diverges. A sharp, decidable threshold — **never inconclusive**. |
| `bertrand_test` | `[[nodiscard]] auto bertrand_test(const Rational& p) -> Verdict` | Bertrand-series threshold, **exact over `Q`**: `Σ_{n≥2} 1/(n(ln n)ᵖ)` **converges iff `p > 1`**, else diverges (including `p == 1`, where `Σ 1/(n ln n)` diverges). The known logarithmic-scale threshold — sharp and decidable. |

**Honesty boundaries.** `p_series_test` / `bertrand_test` are pure exact-`Q`
threshold decisions (a rational `p` compared to `1`) and carry no sampling.
`raabe_test` / `gauss_test` / `kummer_test` are exact **only** when their limit
is a constant rational across the sample set `n = 2, 3, 4, 5, 6, 8, 12, 16, 24` (at least four
computable samples, all equal, pin a bounded-degree rational statistic); otherwise they fall to a
numeric estimate at the largest index whose exact statistic stays inside `int64`
and go **inconclusive within a band of the threshold**. `raabe`/`gauss` differ
*only* at the exact `l == 1` boundary — Raabe reports inconclusive, Gauss (whose
`O(1/n^{1+r})` premise resolves it) reports diverges. The four sampled
`RealSequence` tests (`limit_comparison`, `cauchy_condensation`, `dirichlet`,
`abel`) are numerical: they read boundedness / monotonicity / trend off a finite
sample and are honestly **inconclusive** whenever a hypothesis cannot be certified
there. In particular, both `cauchy_condensation` and `limit_comparison` return
**inconclusive on logarithmic / Bertrand-rate inputs** — a sub-geometric condensed
decay `1/(n(ln n)ᵖ)`, or a comparison ratio drifting to `0`/`∞` like `1/(ln n)²` —
rather than a wrong definite verdict, because a finite window cannot distinguish
those from the neighbouring convergent/divergent cases. Dirichlet and Abel certify
**only convergence**, never divergence.

## Lyapunov equations and stability

The two matrix equations are solved **exactly over `Q`** by vectorization
against a Kronecker-sum system, and the definiteness and stability verdicts that
consume them are likewise exact. The Lyapunov *exponent* is the honest numerical
outlier at the end.

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `lyapunov_solve` | `[[nodiscard]] auto lyapunov_solve(const Matrix& a, const Matrix& q) -> Result<Matrix>` | Solve the continuous Lyapunov equation `AᵀP + PA = −Q` for `P`, **EXACTLY over `Q`**, by column-major vectorization `(I ⊗ Aᵀ + Aᵀ ⊗ I) vec(P) = −vec(Q)`. `A` and `Q` must both be square and of the same size `n ≥ 1`, else `domain_error`; `n > 24` (`kMaxLyapunovSize`) is `not_implemented`. The Kronecker-sum system is singular exactly when two eigenvalues of `A` sum to zero (e.g. a zero or purely-imaginary eigenvalue) — that surfaces as `domain_error` from the underlying solve. |
| `stein_solve` | `[[nodiscard]] auto stein_solve(const Matrix& a, const Matrix& q) -> Result<Matrix>` | Solve the discrete Stein equation `AᵀPA − P = −Q` for `P`, **EXACTLY over `Q`**, via `(Aᵀ ⊗ Aᵀ − I) vec(P) = −vec(Q)`. Same shape requirements and the same limit of 24; the system is singular exactly when a product of two eigenvalues of `A` equals `1`. |
| `is_positive_definite` | `[[nodiscard]] auto is_positive_definite(const Matrix& p) -> Result<bool>` | Test `P ≻ 0` via **Sylvester's criterion**: all `n` leading principal minors strictly positive, each an **exact rational determinant**. The criterion needs a **symmetric** `P` (as produced by `lyapunov_solve` for a symmetric `Q`), so a non-symmetric `P` is `domain_error`. Requires a square matrix, else `domain_error`. |
| `is_stable_lyapunov` | `[[nodiscard]] auto is_stable_lyapunov(const Matrix& a) -> Result<bool>` | Continuous-LTI asymptotic stability of `dx/dt = A x`, decided **EXACTLY over `Q`**: pick `Q = I`, solve `AᵀP + PA = −I`, and return whether `P ≻ 0` by Sylvester's criterion. `A` is asymptotically stable iff such a `P` is positive definite. A singular Kronecker-sum system (an eigenvalue pair summing to zero — necessarily non-Hurwitz) is reported as **not stable** (`false`), not an error. Requires a square matrix with `n ≥ 1`, else `domain_error`; `n > 24` is `not_implemented`, as in `lyapunov_solve`. |
| `stability_cross_check` | `[[nodiscard]] auto stability_cross_check(const Matrix& a) -> Result<StabilityCrossCheck>` | Cross-check the exact Lyapunov/Sylvester verdict against the exact Routh–Hurwitz verdict (`is_asymptotically_stable` from [`dynamics`](dynamics.md)) on the characteristic polynomial. Both are exact over `Q`. The `agree` field says whether they match; a mismatch is not an error. Requires a square matrix `n ≥ 1`, else `domain_error`; `n > 24` is `not_implemented`, as in `lyapunov_solve`. |
| `lyapunov_exponent` | `[[nodiscard]] auto lyapunov_exponent(std::span<const Matrix> jacobians) -> Result<double>` | The leading Lyapunov exponent of a Jacobian product `J_count … J_1`: `(1/count)·log(‖J_count … J_1‖_F / √n)` (Frobenius norm), estimated in `double` by multiplying the Jacobians into a matrix renormalised to Frobenius norm 1 at each step, the scales accumulated as logarithms — **NUMERICAL, an estimate**. `jacobians` holds `J_1, J_2, …` in application order (`J_1` first). Requires a non-empty span of square matrices of one common size `n ≥ 1`, else `domain_error`. A product that becomes exactly zero yields `−∞` (total contraction). |

```cpp
struct StabilityCrossCheck {
    bool lyapunov_stable{false};      // exact: Sylvester on the Lyapunov solution (Q = I)
    bool routh_hurwitz_stable{false}; // exact: nimblecas.dynamics Routh–Hurwitz criterion
    bool agree{false};                // lyapunov_stable == routh_hurwitz_stable
};
```

## Error model

| Condition | Error |
| :--- | :--- |
| `matrix_norm_1` / `matrix_norm_inf`: empty (`0`-row or `0`-column) matrix | `MathError::domain_error` |
| `condition_1` / `condition_inf` / `condition_2_estimate`: `a` not square | `MathError::domain_error` |
| `condition_1` / `condition_inf` / `condition_2_estimate`: singular `A` (no inverse) | `MathError::domain_error` (from the inverse) |
| `cauchy_condensation_test`: `samples < 2` | `MathError::domain_error` |
| `cauchy_condensation_test`: `samples > 2^20` | `MathError::not_implemented` |
| `lyapunov_solve` / `stein_solve` (and so `is_stable_lyapunov`, `stability_cross_check`): `a.rows() > 24` | `MathError::not_implemented` |
| `is_positive_definite`: `p` not symmetric | `MathError::domain_error` |
| `cauchy_condensation_test`: a term is negative or the sequence is not non-increasing on `[1, samples]` | `MathError::domain_error` |
| `lyapunov_solve` / `stein_solve`: `a` not square, or `a.rows() < 1` | `MathError::domain_error` |
| `lyapunov_solve` / `stein_solve`: `q` not the same size as `a` | `MathError::domain_error` |
| `lyapunov_solve` / `stein_solve`: singular Kronecker-sum system | `MathError::domain_error` (from the solve) |
| `is_positive_definite`: `p` not square | `MathError::domain_error` |
| `is_stable_lyapunov` / `stability_cross_check`: `a` not square, or `a.rows() < 1` | `MathError::domain_error` |
| `lyapunov_exponent`: empty span, or a Jacobian not square / of a differing size | `MathError::domain_error` |
| An `int64` numerator/denominator computation wraps anywhere in the exact arithmetic | `MathError::overflow` |

Two outcomes are **results, not errors**: a singular Kronecker-sum system inside
`is_stable_lyapunov` (its `Q = I` Lyapunov solve failing with `domain_error`)
returns `false` — a non-Hurwitz `A` — and a Jacobian product that is exactly zero
returns `−∞` from `lyapunov_exponent`. The sequence callables
and `to_string_view` are total and never error. Note that `ratio_test`,
`root_test`, `comparison_test`, `integral_test`, `alternating_series_test`,
`raabe_test`, `gauss_test`, `kummer_test`, `limit_comparison_test`,
`dirichlet_test`, `abel_test`, `p_series_test`, and `bertrand_test` return their
verdict structs/enums directly (no `Result`): they cannot fail. The lone
extended-battery exception is `cauchy_condensation_test`, which returns
`Result<Verdict>` because its non-negativity / monotonicity precondition is
enforced (`domain_error` on violation).

## Worked examples

The check expects `condition_1` of `[[1,2],[0,1]]` to be exactly `9`.

```cpp
        .test("condition_1_hand_value",
              [](TestContext& t) {
                  // A = [[1,2],[0,1]], A^{-1} = [[1,-2],[0,1]].
                  // ||A||_1 = 3, ||A^{-1}||_1 = 3 -> kappa_1 = 9 (exact).
                  const Matrix a = mat({{1, 2}, {0, 1}});
                  const auto k1 = condition_1(a);
                  t.expect(k1.has_value(), "condition_1 succeeds");
                  t.expect(k1.value_or(ri(0)) == ri(9), "kappa_1([[1,2],[0,1]]) = 9 exactly");
                  const auto kinf = condition_inf(a);
                  t.expect(kinf.value_or(ri(0)) == ri(9), "kappa_inf = 9 exactly");
              })
```

Plain calls for the norms, the other convergence tests and the Lyapunov functions. The
`[[1,2],[0,1]]` condition numbers are in the check above and are not repeated.

```cpp
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.dynamics;
import nimblecas.analysis;
using namespace nimblecas;

auto ri = [](std::int64_t v) { return Rational::from_int(v); };
auto rr = [](std::int64_t n, std::int64_t d) { return Rational::make(n, d).value(); };
auto mat = [&](std::vector<std::vector<std::int64_t>> rows) {   // integer matrix
    std::vector<std::vector<Rational>> r;
    for (const auto& row : rows) {
        std::vector<Rational> q;
        for (std::int64_t v : row) q.push_back(ri(v));
        r.push_back(std::move(q));
    }
    return Matrix::from_rows(std::move(r)).value();
};
auto pow2 = [](std::int64_t n) { return static_cast<std::int64_t>(1) << n; };

// --- condition number -----------------------------------------------------
// A = [[1,-2],[3,4]]: col abs sums {4,6} => ‖A‖₁ = 6; row abs sums {3,7} => ‖A‖∞ = 7.
matrix_norm_1(mat({{1, -2}, {3, 4}})).value();     // 6
matrix_norm_inf(mat({{1, -2}, {3, 4}})).value();   // 7

// diag(2,4): ‖A‖₁ = 4, ‖A⁻¹‖₁ = 1/2 => κ₁ = 2 exactly; κ₂ ≈ 2 (numerical).
condition_1(mat({{2, 0}, {0, 4}})).value();          // 2
condition_2_estimate(mat({{2, 0}, {0, 4}})).value(); // ≈ 2.0

// Singular A => domain_error.
condition_1(mat({{1, 1}, {1, 1}})).error();        // MathError::domain_error

// --- convergence tests ----------------------------------------------------
// aₙ = (1/2)ⁿ: ratio 1/2 exactly => converges, exact limit L = 1/2.
auto g = ratio_test([&](std::int64_t n) { return rr(1, pow2(n)); });
g.exact;                                            // true
*g.exact_limit;                                     // 1/2
g.verdict;                                          // Verdict::converges

// aₙ = 2ⁿ: ratio 2 exactly => diverges, exact limit L = 2.
auto d = ratio_test([&](std::int64_t n) { return ri(pow2(n)); });
d.exact_limit.value();                              // 2
d.verdict;                                          // Verdict::diverges

// Root test on (1/3)ⁿ: statistic ≈ 1/3 => converges (NUMERICAL).
root_test([](std::int64_t n) { return std::pow(1.0 / 3.0, double(n)); }).verdict;
                                                    // Verdict::converges

// Alternating harmonic bₙ = 1/n: monotone down to 0 => Leibniz convergence.
alternating_series_test([](std::int64_t n) { return 1.0 / double(n); });
                                                    // Verdict::converges

// 0 <= 1/(n²+1) <= 1/n², and Σ 1/n² converges => converges.
comparison_test([](std::int64_t n) { return 1.0 / (double(n) * n + 1.0); },
                [](std::int64_t n) { return 1.0 / (double(n) * n); },
                Verdict::converges);                // Verdict::converges

to_string_view(Verdict::diverges);                  // "diverges"

// --- extended battery -----------------------------------------------------
// Raabe on aₙ = 1/(n(n+1)): aₙ/aₙ₊₁ = (n+2)/n, so n(aₙ/aₙ₊₁−1) = 2 exactly.
auto rb = raabe_test([&](std::int64_t n) { return rr(1, n * (n + 1)); });
rb.exact;  *rb.exact_limit;  rb.verdict;             // true, 2, Verdict::converges

// Raabe on the harmonic aₙ = 1/n: l = 1 exactly => inconclusive boundary.
raabe_test([&](std::int64_t n) { return rr(1, n); }).verdict;   // Verdict::inconclusive
// Gauss resolves the same boundary: h = 1 => diverges (harmonic diverges).
gauss_test([&](std::int64_t n) { return rr(1, n); }).verdict;   // Verdict::diverges

// Kummer with bₙ = n (Σ1/bₙ = Σ1/n diverges) on aₙ = 1/(n(n+1)): l = 1 > 0.
kummer_test([&](std::int64_t n) { return rr(1, n * (n + 1)); },
            [&](std::int64_t n) { return ri(n); }, /*one_over_b_diverges=*/true)
    .verdict;                                        // Verdict::converges

// Sharp thresholds, exact over Q.
p_series_test(ri(2));                                // Verdict::converges (p = 2 > 1)
p_series_test(ri(1));                                // Verdict::diverges  (harmonic)
bertrand_test(ri(1));                                // Verdict::diverges  (Σ 1/(n ln n))

// Cauchy condensation: 1/n diverges, 1/n² converges.
cauchy_condensation_test([](std::int64_t n) { return 1.0 / double(n); }).value();
                                                     // Verdict::diverges
cauchy_condensation_test([](std::int64_t n) { return 1.0 / (double(n) * n); }).value();
                                                     // Verdict::converges
// Bertrand 1/((n+1)(ln(n+1))²) converges, but sub-geometrically — honestly inconclusive.
cauchy_condensation_test([](std::int64_t n) {
    const double x = double(n) + 1.0, l = std::log(x); return 1.0 / (x * l * l);
}).value();                                          // Verdict::inconclusive

// Limit comparison of 1/(n²+1) against the convergent 1/n²: l → 1 in (0, ∞).
limit_comparison_test([](std::int64_t n) { return 1.0 / (double(n) * n + 1.0); },
                      [](std::int64_t n) { return 1.0 / (double(n) * n); },
                      Verdict::converges).verdict;    // Verdict::converges

// Dirichlet: aₙ = (−1)ⁿ (bounded partials), bₙ = 1/n ↓ 0 => Σ(−1)ⁿ/n converges.
dirichlet_test([](std::int64_t n) { return (n % 2 == 0) ? 1.0 : -1.0; },
               [](std::int64_t n) { return 1.0 / double(n); });   // Verdict::converges

// Abel: Σ(−1)ⁿ/n converges, bₙ = 1 + 1/n monotone & bounded => product converges.
abel_test([](std::int64_t n) { return ((n % 2 == 0) ? 1.0 : -1.0) / double(n); },
          [](std::int64_t n) { return 1.0 + 1.0 / double(n); });  // Verdict::converges

// --- Lyapunov equation & stability ----------------------------------------
// A = [[-1,1],[0,-1]] (Hurwitz), Q = I. Solve AᵀP + PA = -Q; the residual is -Q.
const Matrix a = mat({{-1, 1}, {0, -1}});
auto p = lyapunov_solve(a, Matrix::identity(2)).value();
// aᵀp + p·a reconstructs -I exactly, and P is positive definite.
is_positive_definite(p).value();                    // true

// Rotation (eigenvalues ±i): i + (-i) = 0 => singular Kronecker sum => domain_error.
lyapunov_solve(mat({{0, -1}, {1, 0}}), Matrix::identity(2)).error();
                                                    // MathError::domain_error

// Discrete Stein AᵀPA - P = -Q for Schur-stable A = diag(1/2, 1/3).
const Matrix as = Matrix::from_rows(
    {{rr(1, 2), ri(0)}, {ri(0), rr(1, 3)}}).value();
stein_solve(as, Matrix::identity(2)).has_value();   // true (residual == -I)

// Sylvester positive-definiteness (exact rational minors).
is_positive_definite(mat({{2, 1}, {1, 2}})).value();   // true  (minors 2, 3 > 0)
is_positive_definite(mat({{1, 2}, {2, 1}})).value();   // false (det = -3 < 0)

// Exact Lyapunov stability, cross-checked against exact Routh–Hurwitz.
is_stable_lyapunov(a).value();                      // true
auto x = stability_cross_check(a).value();
x.lyapunov_stable; x.routh_hurwitz_stable; x.agree; // true, true, true

// diag(1,2): positive eigenvalues => unstable; both exact verdicts agree false.
is_stable_lyapunov(mat({{1, 0}, {0, 2}})).value();  // false

// Rotation: singular Lyapunov system => not stable, matching Routh–Hurwitz.
is_stable_lyapunov(mat({{0, -1}, {1, 0}})).value(); // false

// --- Lyapunov exponent (NUMERICAL) ----------------------------------------
// Constant Jacobian 2·I repeated 12x: leading exponent = log 2 ≈ 0.6931.
std::vector<Matrix> expanding(12, mat({{2, 0}, {0, 2}}));
lyapunov_exponent(std::span<const Matrix>(expanding)).value();  // ≈ log 2

// Constant Jacobian (1/2)·I repeated 12x: leading exponent = log(1/2) ≈ -0.6931.
const Matrix half_i = Matrix::from_rows(
    {{rr(1, 2), ri(0)}, {ri(0), rr(1, 2)}}).value();
std::vector<Matrix> contracting(12, half_i);
lyapunov_exponent(std::span<const Matrix>(contracting)).value(); // ≈ log(1/2)
```

## See also

- [`nimblecas.matrix`](matrix.md) — the exact `Rational` matrices, the inverse
  and solve behind the condition numbers and the Kronecker-sum Lyapunov/Stein
  systems.
- [`nimblecas.dynamics`](dynamics.md) — the exact Routh–Hurwitz
  `is_asymptotically_stable` that `stability_cross_check` corroborates.
- [`nimblecas.ratpoly`](ratpoly.md) — the exact `Rational` field every norm,
  minor, and Lyapunov entry lives in.
- [`nimblecas.eigen`](eigen.md) — the rational spectrum underlying both the
  stability verdicts and the singular-value interpretation of `κ₂`.
- [Documentation hub](../Index.md)
