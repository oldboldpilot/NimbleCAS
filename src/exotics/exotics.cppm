// NimbleCAS exotic-derivatives pricing — closed forms, lattices, PDE & Monte Carlo.
// @author Olumuyiwa Oluwasanmi
//
// SCOPE. The exotic-option companion to nimblecas.pricing. Everything here reuses that
// module's OptionSpec / OptionType / Exercise / McResult and its
// standard-normal helpers (norm_cdf / norm_pdf / inverse_norm_cdf), and the parallelisable
// counter-based RNG (nimblecas.rng) for the Monte Carlo pieces, rather than reinventing
// them. The tier is NUMERICAL / STATISTICAL:
//   * Cox-Ross-Rubinstein BINOMIAL lattice (European / American), plus an escrowed-spot
//     variant that handles discrete cash dividends via a dividend schedule;
//   * Reiner-Rubinstein CLOSED FORMS for all eight continuously-monitored single-barrier
//     options (up/down x in/out x call/put) — the analytic counterpart to the discrete
//     barrier Monte Carlo in nimblecas.pricing;
//   * the Goldman-Sosin-Gatto floating-strike LOOKBACK closed form (call & put);
//   * a Crank-Nicolson FINITE-DIFFERENCE PDE pricer with Rannacher startup (a few
//     fully-implicit steps that damp the payoff-kink oscillation) and American exercise
//     via projected SOR (PSOR);
//   * MARGRABE exchange, KIRK spread approximation, GESKE compound (with a Drezner-style
//     bivariate-normal CDF helper), a simple CHOOSER, and a correlated BASKET Monte Carlo
//     driven by a Cholesky factor of the correlation matrix.
//
// HONESTY (config/cpp_details.txt Rule 32, AGENTS.md). Nothing here claims exactness — an
// option price is a limit (of a lattice as steps -> infinity, a PDE grid as h -> 0, a
// sample mean as paths -> infinity), and every quantity rides on transcendental
// exp/log/erf. So:
//   * closed forms (barrier, lookback, Margrabe, Kirk, Geske, chooser) are
//     formulas evaluated in double, returning Result<double>;
//   * lattice / PDE prices carry discretization error that shrinks with steps / grid size;
//   * Monte Carlo returns the estimate AND its standard error (pricing::McResult), and is
//     bit-reproducible and partition-independent (every draw is a pure function of its
//     global index via nimblecas.rng's counter_u64).
// A NaN or infinity is NEVER returned as a value. Degenerate inputs (S<=0, vol<=0, T<=0, a
// barrier on the wrong side of spot, a non-positive-definite correlation) return
// domain_error; a non-convergent iteration (PSOR, a critical-price root) returns
// not_converged. Every grid / step / path size is bounded against a DoS blow-up.

export module nimblecas.exotics;

import std;
import nimblecas.core;
import nimblecas.pricing;

export namespace nimblecas::exotics {

using pricing::OptionSpec;
using pricing::OptionType;
using pricing::Exercise;
using pricing::McResult;

// ---------------------------------------------------------------------------
// 1. Cox-Ross-Rubinstein binomial lattice.
// ---------------------------------------------------------------------------

// CRR binomial price with `steps` time steps. u = e^{sigma sqrt(dt)}, d = 1/u, and the
// risk-neutral up-probability p = (e^{(r-q)dt} - d)/(u - d). American exercise takes
// max(continuation, intrinsic) at every node. Converges to Black-Scholes as steps grow
// (O(1/steps), with the classic even/odd oscillation). `steps` is capped: > 100000 (or
// < 1) -> domain_error; parameters with p outside [0,1] (far too few steps) ->
// not_converged rather than a silently-negative "probability".
[[nodiscard]] auto crr_binomial(const OptionSpec& spec, int steps, Exercise exercise)
    -> Result<double>;

// A discrete cash dividend: `amount` paid at time `time` (years from valuation).
struct CashDividend {
    double time{0.0};
    double amount{0.0};
};

// CRR binomial with DISCRETE cash dividends via the escrowed-spot approximation: the
// present value of every dividend paid on (0, T] is subtracted from the spot, and the
// lattice is grown from that reduced spot with dividend_yield forced to zero. Early exercise
// is at the full price: that of the node plus the value of the dividends still to come. This is
// the standard practitioner approximation (exact discrete-dividend trees need a
// non-recombining lattice); the honesty boundary is that it is an APPROXIMATION, quoted as
// such. If the escrowed spot goes non-positive (dividends exceed the spot) -> domain_error;
// a negative dividend time or amount -> domain_error. `steps` is capped as in crr_binomial.
[[nodiscard]] auto crr_binomial_discrete_div(const OptionSpec& spec, int steps,
                                             Exercise exercise,
                                             std::span<const CashDividend> dividends)
    -> Result<double>;

// ---------------------------------------------------------------------------
// 2. Reiner-Rubinstein single-barrier closed forms (continuous monitoring).
// ---------------------------------------------------------------------------

enum class Barrier : std::uint8_t { down, up };

// Analytic price of a single-barrier option under continuous monitoring (Reiner-Rubinstein
// / Merton). `side` selects down- vs up-barrier, `knock_in` selects in vs out, and the
// call/put flavour is taken from spec.type — together the eight standard types. `rebate` is
// an optional cash amount paid (out: at the knock time; in: at expiry if never knocked in);
// default 0. Cost of carry b = r - q. The in/out parity knock_in + knock_out == vanilla
// holds exactly for rebate 0. Preconditions: barrier > 0 and spot strictly on the LIVE side
// (spot > barrier for a down-barrier, spot < barrier for an up-barrier) — otherwise the
// contract is already knocked in/out and the continuous formula does not apply -> the
// wrong-side case returns domain_error. Degenerate spec (S/K/vol/T <= 0) -> domain_error.
// The rebate of a knock-out at a rate so negative that (b/vol - vol/2)^2 + 2r < 0 is an integral.
[[nodiscard]] auto barrier_analytic(const OptionSpec& spec, double barrier, Barrier side,
                                    bool knock_in, double rebate = 0.0) -> Result<double>;

// ---------------------------------------------------------------------------
// 3. Goldman-Sosin-Gatto floating-strike lookback closed form.
// ---------------------------------------------------------------------------

// Floating-strike lookback: a call pays S_T - min over the life, a put pays max - S_T.
// `running_extremum` is the extremum observed SO FAR (running minimum for a call, running
// maximum for a put); pass 0 to start a fresh lookback at the current spot. Closed form of
// Goldman, Sosin & Gatto (1979); cost of carry b = r - q. The formula divides by b; at and
// near b == 0 the value comes from the formula at six values of b around 0. Degenerate spec, a
// running minimum above spot (call), or a running maximum below spot (put) -> domain_error.
[[nodiscard]] auto lookback_price(const OptionSpec& spec, double running_extremum = 0.0)
    -> Result<double>;

// ---------------------------------------------------------------------------
// 4. Crank-Nicolson finite-difference PDE pricer (Rannacher startup; PSOR for American).
// ---------------------------------------------------------------------------

// Prices a vanilla European or American option by solving the Black-Scholes PDE on a
// uniform spot grid [0, S_max] with `n_space` intervals and `n_time` time steps.
// Crank-Nicolson in time with RANNACHER startup: the first two steps are fully implicit
// (backward Euler) to damp the oscillation the non-smooth payoff otherwise induces in pure
// CN. American exercise is enforced with projected SOR (PSOR) against the intrinsic value.
// The price at the requested spot is linearly interpolated between grid nodes. Grid sizes
// are bounded: n_space in [4, 20000], n_time in [1, 20000], and n_space*n_time <= 2e8.
// Degenerate spec -> domain_error; PSOR that fails to converge -> not_converged.
[[nodiscard]] auto fd_pde_price(const OptionSpec& spec, int n_space, int n_time,
                                Exercise exercise) -> Result<double>;

// ---------------------------------------------------------------------------
// 5. Multi-asset closed forms + basket Monte Carlo.
// ---------------------------------------------------------------------------

// Margrabe (1978): option to exchange asset 2 for asset 1, payoff max(S1 - S2, 0). The
// risk-free rate cancels; only the dividend yields q1, q2 and the effective volatility
// sqrt(sig1^2 + sig2^2 - 2 rho sig1 sig2) enter. With one asset's volatility set to zero
// (and its yield equal to r) this reduces to a Black-Scholes vanilla — a checked invariant.
// Preconditions: S1,S2 > 0, sig1,sig2 >= 0, |rho| <= 1, T > 0.
[[nodiscard]] auto margrabe_exchange(double spot1, double spot2, double div1, double div2,
                                     double vol1, double vol2, double rho, double time)
    -> Result<double>;

// Kirk (1995) approximation for a spread option, payoff max(S1 - S2 - K, 0). Treats
// (S2-forward + K) as a single lognormal and applies a Margrabe-style formula; exact when
// K == 0 (it reduces to Margrabe) and accurate for modest strikes. Preconditions:
// S1,S2 > 0, S2-forward + K > 0, sig1,sig2 >= 0, |rho| <= 1, T > 0.
[[nodiscard]] auto kirk_spread(double spot1, double spot2, double strike, double rate,
                               double div1, double div2, double vol1, double vol2,
                               double rho, double time) -> Result<double>;

// Standardised bivariate-normal CDF: P(X <= a, Y <= b) for a standard bivariate normal
// with correlation rho. Drezner reduction M(a,b;rho) = Phi(a)Phi(b) + integral_0^rho of the
// bivariate density in the correlation parameter, over its angle, and from |rho| = 1 with the
// series of Genz (2004) when |rho| >= 0.925. Within 3e-15 in the whole range. Special cases:
// rho == 0 factorises to Phi(a)Phi(b); rho == 1 gives Phi(min(a,b)); rho == -1 gives
// max(Phi(a) + Phi(b) - 1, 0). A NaN, or |rho| > 1, gives a NaN.
[[nodiscard]] auto bivariate_normal_cdf(double a, double b, double rho) -> double;

// Geske (1979) compound option: a call-on-call — the right, at t1 for premium `strike1`, to
// buy a Black-Scholes call struck at `strike2` expiring at spec.time_to_expiry (> t1) on the
// underlying described by spec. Uses the bivariate-normal CDF and a bracketed root for the
// critical spot at t1. As strike1 -> 0 the compound value collapses to the underlying call
// (a checked invariant). Preconditions: 0 < t1 < spec.time_to_expiry, strike1 >= 0,
// strike2 > 0, spec spot/vol > 0. A non-convergent critical-price root -> not_converged.
[[nodiscard]] auto geske_compound(const OptionSpec& spec, double strike1, double strike2,
                                  double t1) -> Result<double>;

// Simple chooser (Rubinstein 1991): at t1 the holder chooses call or put, both struck at
// spec.strike and expiring at spec.time_to_expiry. Value lies between max(call, put) and
// call + put (a straddle). Preconditions: 0 < t1 <= spec.time_to_expiry, spec spot/K/vol > 0.
[[nodiscard]] auto chooser_price(const OptionSpec& spec, double t1) -> Result<double>;

// One leg of a basket: its spot, volatility, continuous dividend yield and basket weight.
struct BasketAsset {
    double spot{100.0};
    double volatility{0.2};
    double dividend_yield{0.0};
    double weight{1.0};
};

// Correlated basket option by reproducible Monte Carlo. Payoff max(sum_i w_i S_i(T) - K, 0)
// for a call (or K - basket for a put). `correlation` is the row-major n*n correlation
// matrix; its Cholesky factor drives the correlated terminal draws. Antithetic variates
// halve the variance. Reuses nimblecas.rng: every normal is a pure function of its global
// index, so the estimate is bit-reproducible under a fixed seed and partition-independent.
// Returns the estimate and its standard error. Bounds: 1 <= n <= 256, paths in
// [1, 1e9] with n*paths <= 1e9. A matrix that is not symmetric, has a diagonal entry other than 1
// or is not positive definite, a size mismatch, or a degenerate leg -> domain_error.
[[nodiscard]] auto basket_mc(std::span<const BasketAsset> assets,
                             std::span<const double> correlation, double strike, double rate,
                             double time, OptionType type, std::uint64_t paths,
                             std::uint64_t seed) -> Result<McResult>;

}  // namespace nimblecas::exotics
