// NimbleCAS extended risk / portfolio numerics + French depreciation + annuity variants.
// @author Olumuyiwa Oluwasanmi
//
// SCOPE. A NUMERICAL/STATISTICAL companion to `nimblecas.analytics` and
// `nimblecas.portfolio`, covering three families the closed-form mean-variance layer
// leaves out:
//
//   SECTION D — RISK / PORTFOLIO
//     * corr2cov / cov2corr — the correlation<->covariance change of variables.
//     * lower_partial_moment (LPM_n) and downside_deviation — below-threshold risk.
//     * ew_mean / ew_cov — exponentially-weighted (RiskMetrics-style) moments with decay
//       lambda in (0,1]; lambda == 1 degenerates to the equal-weight (population) moment.
//     * simulate_correlated_returns — reproducible correlated Gaussian draws through a
//       robust Cholesky factor (the counter-based `nimblecas.rng` gives seed-reproducible,
//       partition-independent streams).
//     * constrained mean-variance optimisation with a BOX (0 <= w <= ub, fully invested)
//       via a primal ACTIVE-SET quadratic-program solver (Nocedal & Wright Alg. 16.3),
//       with a bounded iteration budget and an honest `not_converged` on failure.
//     * cvar_optimal_weights — CVaR-minimising portfolio via the Rockafellar-Uryasev
//       LINEAR PROGRAM, solved by a self-contained two-phase dense simplex (`linprog`).
//
//   SECTION E — SCALAR DEPRECIATION
//     * amorlinc / amordegrc — the French linear and degressive methods (Excel AMORLINC /
//       AMORDEGRC), the latter with the standard life-keyed coefficient table (documented
//       at `amordegrc_coefficient`) and half-up rounding.
//
//   SECTION F — RATE / ANNUITY VARIANTS
//     * effective_continuous / nominal_continuous — the force-of-interest (continuous
//       compounding) analogues of EFFECT / NOMINAL.
//     * amortize — a full level-payment amortisation schedule (interest/principal/balance).
//     * pay_per / pay_odd / pay_uni — the level payment, the odd-first-period interest, and
//       the odd-period-capitalised uniform payment of an annuity with an irregular first
//       period.
//
// HONESTY (config/cpp_details.txt Rule 32, AGENTS.md). Every fallible routine returns
// Result<T>; nothing throws and nothing returns a NaN/inf dressed as a value. A singular
// KKT system, a non-positive-definite covariance, an infeasible constrained program, or an
// exhausted iteration budget rides the railway as domain_error / not_converged. Every dense
// matrix routine REJECTS a non-finite entry rather than letting a NaN defeat a pivot test
// and flow silently into the output. DoS-sized inputs are refused, not allocated (matrix
// dimension caps and series/period-count caps are documented at each function). This layer
// is a SAMPLE-ESTIMATE / NUMERICAL layer: outputs carry the usual estimation and
// floating-point error and are documented as such, never claimed exact.

export module nimblecas.riskextra;

import std;
import nimblecas.core;

export namespace nimblecas::riskextra {

// ---------------------------------------------------------------------------
// Shared result records.
// ---------------------------------------------------------------------------

// One point on a (constrained) efficient frontier: the weight vector, its portfolio
// standard deviation, and its portfolio expected return.
struct FrontierPoint {
    std::vector<double> weights;
    double risk{0.0};
    double ret{0.0};
};

// ===========================================================================
// SECTION D — risk / portfolio.
// ===========================================================================

// corr2cov: Sigma_ij = R_ij * s_i * s_j. `stddevs` must be non-negative and match the
// dimension of the (square) correlation matrix. Non-finite / mismatched / oversized
// (> 4096) inputs -> domain_error.
[[nodiscard]] auto corr2cov(std::span<const std::vector<double>> corr,
                            std::span<const double> stddevs)
    -> Result<std::vector<std::vector<double>>>;

// cov2corr: R_ij = Sigma_ij / (s_i s_j) with s_i = sqrt(Sigma_ii). A non-positive diagonal
// entry (a zero/negative variance) makes the correlation undefined -> domain_error.
[[nodiscard]] auto cov2corr(std::span<const std::vector<double>> cov)
    -> Result<std::vector<std::vector<double>>>;

// Lower partial moment of `order` (>= 0) below `threshold`:
//   LPM_order(tau) = (1/N) * sum_k max(tau - r_k, 0)^order.
// Only strictly-below-threshold observations contribute (a zero shortfall contributes 0,
// so LPM_0 is the shortfall probability). Empty series / negative order -> domain_error.
[[nodiscard]] auto lower_partial_moment(std::span<const double> returns, double order,
                                        double threshold) -> Result<double>;
// Downside deviation below `mar` = sqrt(LPM_2(mar)) (population, divisor N).
[[nodiscard]] auto downside_deviation(std::span<const double> returns, double mar)
    -> Result<double>;

// Exponentially-weighted mean of `x` with decay lambda in (0,1]: the most-recent element
// x[N-1] has weight 1 and element x[t] has weight lambda^{(N-1-t)}, normalised by their sum.
// lambda == 1 recovers the ordinary (equal-weight) mean. Empty x / lambda out of (0,1] ->
// domain_error.
[[nodiscard]] auto ew_mean(std::span<const double> x, double lambda) -> Result<double>;
// Exponentially-weighted covariance of x,y under the same weighting, with the UNBIASED
// reliability-weights normalisation (divisor W1 - W2/W1, W1 = sum w, W2 = sum w^2), so
// lambda == 1 recovers the ordinary (n-1) SAMPLE covariance. Mismatched/short -> domain_error.
[[nodiscard]] auto ew_cov(std::span<const double> x, std::span<const double> y, double lambda)
    -> Result<double>;
// Exponentially-weighted covariance matrix of a set of series (assets in rows, observations
// in columns). lambda == 1 -> the (n-1) sample covariance matrix. Ragged/oversized (> 4096)
// -> domain_error.
[[nodiscard]] auto ew_covariance_matrix(std::span<const std::vector<double>> series,
                                        double lambda)
    -> Result<std::vector<std::vector<double>>>;

// Draw `n` correlated Gaussian return vectors x = mean + L z (z ~ N(0, I), Sigma = L L' the
// lower Cholesky factor), reproducible for a fixed `seed` via the counter-based RNG. Returns
// an n x d matrix (rows are samples, columns are assets). A non-positive-definite covariance
// is REJECTED (domain_error) rather than factored into garbage; a matrix that is not symmetric, a
// non-finite entry, a
// dimension mismatch, dimension > 4096, or n > 100000 -> domain_error.
[[nodiscard]] auto simulate_correlated_returns(std::span<const double> mean,
                                               std::span<const std::vector<double>> cov,
                                               std::size_t n, std::uint64_t seed)
    -> Result<std::vector<std::vector<double>>>;

// --- Linear program (self-contained two-phase dense simplex) ----------------
// Minimise c . x subject to  A_le x <= b_le,  A_eq x = b_eq,  x >= 0.
// Bland's rule guarantees termination; the tableau is dense so the dimensions are bounded
// (variables + constraints <= 8192) to keep a solve well-bounded. Also used internally to
// seed the active-set QP and to solve the CVaR program.
enum class LinProgStatus : std::uint8_t { optimal, infeasible, unbounded };
struct LinProgResult {
    LinProgStatus status{LinProgStatus::optimal};
    double objective{0.0};
    std::vector<double> x;
};
[[nodiscard]] auto linprog(std::span<const double> c,
                           std::span<const std::vector<double>> A_le,
                           std::span<const double> b_le,
                           std::span<const std::vector<double>> A_eq,
                           std::span<const double> b_eq) -> Result<LinProgResult>;

// --- Box-constrained mean-variance optimisation (active-set QP) --------------
// Global minimum-variance portfolio subject to a box (lower <= w <= upper, default lower 0; below 0
// it allows short positions)
// and full investment (sum w = 1). `upper` sizes the problem (== cov dimension). Infeasible
// box (e.g. sum of uppers < 1) or a singular/indefinite KKT -> domain_error / not_converged.
// Dimension is capped at 512 (the QP builds an O(n)-constraint dense KKT system).
[[nodiscard]] auto constrained_min_variance(std::span<const std::vector<double>> cov,
                                            std::span<const double> upper,
                                            std::span<const double> lower = {})
    -> Result<std::vector<double>>;
// Minimum-variance box-constrained portfolio achieving `target_return` (adds the equality
// mu . w = target_return). Infeasible target under the box -> domain_error. When all assets have
// the same mean return, as one asset alone has, that is the only target.
[[nodiscard]] auto constrained_efficient_portfolio(std::span<const std::vector<double>> cov,
                                                   std::span<const double> mean_returns,
                                                   double target_return,
                                                   std::span<const double> upper,
                                                   std::span<const double> lower = {})
    -> Result<FrontierPoint>;
// A box-constrained efficient frontier of `points` (>= 2) portfolios, sampled at target
// returns evenly spaced between the box-constrained global-min-variance return and the
// maximum return attainable under the box (both found honestly, the latter by an LP).
[[nodiscard]] auto constrained_frontier(std::span<const std::vector<double>> cov,
                                        std::span<const double> mean_returns, int points,
                                        std::span<const double> upper,
                                        std::span<const double> lower = {})
    -> Result<std::vector<FrontierPoint>>;

// --- CVaR-minimising portfolio (Rockafellar-Uryasev LP) ---------------------
// Given `scenarios` (S rows, each an N-vector of per-asset returns in that scenario) and a
// confidence `beta` in [0,1), minimise the beta-CVaR of the portfolio loss over fully
// invested long-only weights (optionally capped by `upper`). Returns the weights, the
// minimised CVaR (the RU objective value), and the optimal VaR (the RU alpha). The loss in
// scenario k is L_k = -(w . r_k); CVaR_beta is the mean of the worst (1-beta) tail. The dense
// simplex bounds the instance to S <= 1024 scenarios and N <= 128 assets.
struct CVaRResult {
    std::vector<double> weights;
    double cvar{0.0};
    double var{0.0};
};
[[nodiscard]] auto cvar_optimal_weights(std::span<const std::vector<double>> scenarios,
                                        double beta, std::span<const double> upper = {})
    -> Result<CVaRResult>;

// ===========================================================================
// SECTION E — French depreciation (AMORLINC / AMORDEGRC).
// ===========================================================================

// AMORDEGRC accelerates the straight-line rate 1/life by a coefficient keyed on the asset
// life (life == 1/rate). The standard French / Excel table (documented):
//     life < 3 years        -> 1.0   (no acceleration; safe fallback)
//     3 <= life <= 4 years  -> 1.5
//     5 <= life <= 6 years  -> 2.0
//     life > 6 years        -> 2.5
// (The 4 < life < 5 gap maps to 1.5, matching the LibreOffice/Excel `< 5` boundary.)
[[nodiscard]] auto amordegrc_coefficient(double asset_life) -> double;

// AMORLINC — French linear (prorated straight-line) depreciation for accounting `period`
// (0-based; period 0 is the first, partial period). `first_period_fraction` in (0,1] is the
// fraction of a full year the asset was held in that first period (what Excel derives from
// the purchase and first-period dates and the day-count basis). Each full period depreciates
// cost*rate; the first is prorated and the final period takes the remainder so the total is
// exactly cost - salvage. rate <= 0, cost <= 0, salvage < 0 or > cost, period < 0, or
// first_period_fraction outside (0,1] -> domain_error.
[[nodiscard]] auto amorlinc(double cost, double salvage, std::int64_t period, double rate,
                            double first_period_fraction) -> Result<double>;
// AMORDEGRC — French degressive depreciation for accounting `period` (0-based). The rate is
// the accelerated rate coefficient*rate (see amordegrc_coefficient); each period's charge is
// round-half-up(accelerated_rate * book), switching to straight-line over the remaining life
// once that deducts more, and never dropping the book value below salvage. Period 0 is
// prorated by first_period_fraction. Same domain guards as amorlinc.
[[nodiscard]] auto amordegrc(double cost, double salvage, std::int64_t period, double rate,
                             double first_period_fraction) -> Result<double>;

// ===========================================================================
// SECTION F — continuous-compounding rate conversion & annuity variants.
// ===========================================================================

// Effective annual rate under CONTINUOUS compounding (force of interest r): e^r - 1.
[[nodiscard]] auto effective_continuous(double nominal_rate) -> Result<double>;
// Inverse: the continuously-compounded nominal rate (force of interest) giving an effective
// annual rate: ln(1 + effective). effective <= -1 -> domain_error (log of a non-positive).
[[nodiscard]] auto nominal_continuous(double effective_rate) -> Result<double>;

// A level-payment amortisation schedule (ordinary annuity, end-of-period). `payment` is the
// constant payment; interest[t]/principal[t]/balance[t] are the split and the remaining
// balance AFTER payment t (balance.back() ~ 0). nper < 1, nper > 100000, principal <= 0, or
// rate <= -1 -> domain_error.
struct AmortSchedule {
    double payment{0.0};
    std::vector<double> interest;
    std::vector<double> principal;
    std::vector<double> balance;
};
[[nodiscard]] auto amortize(double rate, std::int64_t nper, double principal)
    -> Result<AmortSchedule>;

// pay_per — the level periodic payment fully amortising `pv` over `nper` periods at per-period
// `rate` (ordinary annuity, fv 0): pv*r/(1-(1+r)^-n), or pv/n when r == 0.
[[nodiscard]] auto pay_per(double rate, std::int64_t nper, double pv) -> Result<double>;
// pay_odd — the interest accruing over an IRREGULAR first period of length
// `odd_period_fraction` (in periods) before regular amortisation begins: simple interest
// pv*r*odd (default) or compounded pv*((1+r)^odd - 1). This is the "odd-days interest" of a
// loan whose first instalment is not a whole period away.
[[nodiscard]] auto pay_odd(double rate, double odd_period_fraction, double pv,
                           bool simple = true) -> Result<double>;
// pay_uni — the uniform (level) payment when the odd-period interest is CAPITALISED into the
// principal: pay_per(rate, nper, pv + pay_odd(...)). odd_period_fraction == 0 recovers
// pay_per(rate, nper, pv).
[[nodiscard]] auto pay_uni(double rate, std::int64_t nper, double pv,
                           double odd_period_fraction, bool simple = true) -> Result<double>;

}  // namespace nimblecas::riskextra
