# `nimblecas.portfolio` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/portfolio/portfolio.cppm`

Integrated portfolio analytics layered on [`analytics`](analytics.md): a **one-call risk
report** and a **robust mean-variance optimizer**. Where `analytics` gives the primitives
(ratios, VaR, a Cholesky frontier that refuses a non-positive-definite matrix), this module
aggregates them and adds a Markowitz optimizer that stays well-posed on ill-conditioned or
singular sample covariance via **diagonal ridge regularization** (`Σ + λI`) solved with an
**LU-with-partial-pivoting** solver.

```cpp
import nimblecas.portfolio;
```

Depends on [`core`](core.md) and [`analytics`](analytics.md).

## Honesty boundary

NUMERICAL / STATISTICAL. Every figure is a sample estimate; failure rides the
`Result<T>`/`MathError` railway. The regularizer is **explicit** — `ridge_lambda` is an
argument, never a hidden fudge — and `analyze()` propagates the first primitive failure
rather than filling a partial report. `lu_solve_ridge` returns `nullopt` only when the
regularized matrix is still numerically singular (`λ == 0` on a singular `Σ`). It also returns `nullopt` for more than 1000 assets, a non-finite `ridge_lambda`,
a non-finite matrix or `rhs` entry, or a non-finite solution.

## Integrated risk report

| Symbol | Signature | Notes |
|---|---|---|
| `RiskReport` | struct: `sharpe, sortino, treynor, jensen_alpha, beta, max_drawdown, var_historical, cvar_historical, var_parametric, cvar_parametric, confidence` | The full one-shot scorecard. |
| `analyze` | `auto analyze(std::span<const double> returns, std::span<const double> market, double risk_free_per_period = 0.0, double confidence = 0.95, analytics::Annualisation annualisation = {}) -> Result<RiskReport>` | Computes all ten measures. The drawdown equity curve is reconstructed by compounding the returns from 1.0. Mismatched/short series → `domain_error`. |

## Robust mean-variance optimization

| Symbol | Signature | Notes |
|---|---|---|
| `lu_solve_ridge` | `auto lu_solve_ridge(std::span<const std::vector<double>> matrix, std::span<const double> rhs, double ridge_lambda) -> std::optional<std::vector<double>>` | Solves `(Σ + λI) x = rhs` by LU with partial pivoting. The reusable numerical core. |
| `min_variance_weights` | `auto min_variance_weights(std::span<const std::vector<double>> cov, double ridge_lambda = 0.0) -> Result<std::vector<double>>` | GMV weights `(Σ+λI)⁻¹1 / (1ᵀ(Σ+λI)⁻¹1)`, fully invested. |
| `tangency_weights` | `auto tangency_weights(std::span<const std::vector<double>> cov, std::span<const double> mean_returns, double risk_free, double ridge_lambda = 0.0) -> Result<std::vector<double>>` | Max-Sharpe weights `(Σ+λI)⁻¹(μ−rf)` normalised to sum 1. |
| `efficient_portfolio` | `auto efficient_portfolio(std::span<const std::vector<double>> cov, std::span<const double> mean_returns, double target_return, double ridge_lambda = 0.0) -> Result<FrontierPoint>` | Min-variance portfolio at a target return via the A/B/C/D two-fund closed form. |
| `efficient_frontier` | `auto efficient_frontier(std::span<const std::vector<double>> cov, std::span<const double> mean_returns, int points, double ridge_lambda = 0.0) -> Result<std::vector<FrontierPoint>>` | `points` frontier samples (at least 2) between the GMV return and the largest single-asset mean. |

`FrontierPoint` = `{ std::vector<double> weights; double risk; double ret; }`.

## Error model

| Error | When |
|---|---|
| `domain_error` | non-square, empty or non-symmetric covariance, more than 1000 assets, or one that is not positive definite once `ridge_lambda` is added; dimension mismatch; `confidence ∉ (0,1)`; fewer than 2 frontier points, or an empty mean-return vector, in `efficient_frontier`; a non-positive normaliser (`tangency_weights` with `risk_free` at or above the minimum-variance return); a degenerate (D≈0) frontier; a non-finite `ridge_lambda`, `risk_free` or `target_return`; or a propagated primitive failure. |
| `not_implemented` | more than 10 000 frontier points in `efficient_frontier`. |
| `overflow` | a frontier point whose variance or weights are not finite. |
| `division_by_zero` | a weight normaliser that is zero to rounding, or a zero-volatility/zero-beta ratio denominator inside `analyze`. |

The limits are the exported constants `kMaxAssets` (1000) and `kMaxFrontierPoints` (10000).

## Worked example

```cpp
import nimblecas.portfolio;
using namespace nimblecas::portfolio;

const std::array<double, 3> ret{-0.02, 0.01, 0.03};
const std::array<double, 3> mkt{-0.02, 0.01, 0.03};  // identical -> beta 1, alpha 0
auto rep = analyze(ret, mkt, 0.0, 0.95);
t.expect(close(rep->beta, 1.0), "beta(x,x) == 1");
t.expect(close(rep->max_drawdown, 0.02, 1e-9), "max drawdown == 2%");
```

These lines check a report on a series against itself: beta is 1 and the maximum drawdown is 2%.

A singular sample covariance (all zeros here) is unsolvable without regularization, but ridge
regularization rescues it:

```cpp
import std;
import nimblecas.portfolio;
using namespace nimblecas::portfolio;

const std::vector<std::vector<double>> singular{{0.0, 0.0}, {0.0, 0.0}};
auto bad  = min_variance_weights(singular, 0.0);   // error (singular)
auto good = min_variance_weights(singular, 0.1);   // [0.5, 0.5] (Σ+0.1I = 0.1·I)

// One-call risk report over a return series and its benchmark:
const std::array<double, 3> r{-0.02, 0.01, 0.03}, mkt{-0.02, 0.01, 0.03};
auto rep = analyze(r, mkt, 0.0, 0.95).value();
// rep.beta == 1, rep.jensen_alpha == 0, rep.max_drawdown == 0.02, rep.var_historical == 0.02.
```
