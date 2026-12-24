// NimbleCAS derivatives pricing — options & instrument valuation.
// @author Olumuyiwa Oluwasanmi
//
// SCOPE. Black-Scholes-Merton closed form with full Greeks (the analytic oracle);
// Kamrad-Ritchken TRINOMIAL trees for European / American / Bermudan exercise (a trinomial
// lattice converges faster and more smoothly than a binomial one — the accuracy the owner
// asked for); reproducible MONTE CARLO for European and Asian (arithmetic-average) payoffs
// with the geometric-average closed form as a control variate AND a validation oracle;
// Longstaff-Schwartz least-squares Monte Carlo for American exercise; a composable
// Portfolio that aggregates price and Greeks across positions; and probability-curve /
// payoff / price-sweep plotting (terminal risk-neutral density, payoff and P&L diagrams,
// price-vs-parameter curves) rendered through nimblecas.svgplot.
//
// HONESTY (config/cpp_details.txt Rule 32, AGENTS.md). This module is NUMERICAL /
// STATISTICAL by nature — an option price is a limit (of a lattice as steps -> infinity, of
// a sample mean as paths -> infinity), and the very first quantity a tree computes,
// exp(sigma*sqrt(dt)), is transcendental. So NOTHING here claims exactness. Instead:
//   * closed forms (Black-Scholes, geometric Asian) are correctly-rounded double formulas;
//   * lattice prices carry O(dt) discretization error that shrinks with `steps`;
//   * Monte Carlo returns the estimate AND its standard error, and is BIT-REPRODUCIBLE and
//     PARTITION-INDEPENDENT by construction — every draw is a pure function of its global
//     index via nimblecas.rng's counter_u64, inheriting the design guarantee documented in
//     nimblecas.montecarlo (no time/entropy seeding anywhere; equal seeds reproduce equal
//     results bit-for-bit, and any partition of the path range reproduces the serial mean).
// All failure rides the railway (Result<T> / MathError); nothing throws.

export module nimblecas.pricing;

import std;
import nimblecas.core;

export namespace nimblecas::pricing {

enum class OptionType : std::uint8_t { call, put };
enum class Exercise : std::uint8_t { european, american, bermudan };

// Immutable option contract + market state. Built fluently (Rules 15/47) via the with_*
// chain; every field has a sensible default so only the relevant ones need setting.
struct OptionSpec {
    double spot{100.0};              // S — current underlying price
    double strike{100.0};            // K
    double rate{0.0};                // r — continuously-compounded risk-free rate
    double dividend_yield{0.0};      // q — continuous dividend yield
    double volatility{0.2};          // sigma — annualised
    double time_to_expiry{1.0};      // T in years
    OptionType type{OptionType::call};

    [[nodiscard]] auto with_spot(double s) const -> OptionSpec { auto c = *this; c.spot = s; return c; }
    [[nodiscard]] auto with_strike(double k) const -> OptionSpec { auto c = *this; c.strike = k; return c; }
    [[nodiscard]] auto with_rate(double r) const -> OptionSpec { auto c = *this; c.rate = r; return c; }
    [[nodiscard]] auto with_dividend(double q) const -> OptionSpec { auto c = *this; c.dividend_yield = q; return c; }
    [[nodiscard]] auto with_volatility(double v) const -> OptionSpec { auto c = *this; c.volatility = v; return c; }
    [[nodiscard]] auto with_expiry(double t) const -> OptionSpec { auto c = *this; c.time_to_expiry = t; return c; }
    [[nodiscard]] auto with_type(OptionType t) const -> OptionSpec { auto c = *this; c.type = t; return c; }

    // Intrinsic payoff at underlying price s.
    [[nodiscard]] auto payoff(double s) const -> double {
        return type == OptionType::call ? std::max(s - strike, 0.0) : std::max(strike - s, 0.0);
    }
};

// Price plus first- and second-order Greeks. theta is per-year; vega/rho per unit (1.00)
// change in vol/rate (divide by 100 for per-percent).
struct Greeks {
    double price{0.0};
    double delta{0.0};
    double gamma{0.0};
    double vega{0.0};
    double theta{0.0};
    double rho{0.0};
};

// A Monte Carlo estimate with its sampling error and the antithetic/CV method used. The error is an
// estimate from the same paths: where only a few of them pay, it is often too small.
struct McResult {
    double price{0.0};
    double std_error{0.0};
    std::uint64_t paths{0};
    // A 95%-ish confidence half-width (1.96 * std_error), for reporting.
    [[nodiscard]] auto confidence_half_width() const -> double { return 1.96 * std_error; }
};

// --- Standard-normal helpers (exposed: useful to callers and to plotting) ---
[[nodiscard]] auto norm_pdf(double x) -> double;
// normal_cdf and normal_quantile of nimblecas.special; norm_cdf also takes infinities (0 and 1), and gives a NaN for one.
[[nodiscard]] auto norm_cdf(double x) -> double;
[[nodiscard]] auto inverse_norm_cdf(double p) -> Result<double>;

// --- Black-Scholes-Merton closed form (European) ---------------------------
// Every field of the spec must be finite (domain_error), and a result that does not fit a
// double is overflow. With no time or no volatility left the figures are the limits of the
// formula; the sensitivities have none where the forward equals the strike (domain_error).
[[nodiscard]] auto black_scholes_price(const OptionSpec& spec) -> Result<double>;
[[nodiscard]] auto black_scholes_greeks(const OptionSpec& spec) -> Result<Greeks>;
// Implied volatility from a market price (bracketed root of BS(vol) = market_price) between
// 1e-6 and 5. not_converged when no volatility there gives the price, and when the price
// depends so little on the volatility that it does not name one.
[[nodiscard]] auto implied_volatility(const OptionSpec& spec, double market_price) -> Result<double>;

// Higher-order ("exotic") Greeks — the full analytic sensitivity set beyond the first five.
// vanna = d delta / d vol; charm = -d delta / d time; vomma/volga = d vega / d vol;
// veta = d vega / d time; speed = d gamma / d spot; zomma = d gamma / d vol;
// color = d gamma / d time; lambda = delta * spot / price (elasticity/gearing);
// dual_delta = d price / d strike; dual_gamma = d^2 price / d strike^2;
// epsilon = d price / d dividend_yield; vera = d rho / d vol;
// ultima = d vomma / d vol (third-order vol).
struct ExtendedGreeks {
    double vanna{0.0};
    double charm{0.0};
    double vomma{0.0};   // == volga
    double veta{0.0};
    double speed{0.0};
    double zomma{0.0};
    double color{0.0};
    double lambda{0.0};
    double dual_delta{0.0};
    double dual_gamma{0.0};
    double epsilon{0.0};  // d price / d dividend_yield (a.k.a. psi)
    double vera{0.0};     // d rho / d vol (a.k.a. rhova)
    double ultima{0.0};   // d vomma / d vol == d^3 price / d vol^3
};
[[nodiscard]] auto black_scholes_extended_greeks(const OptionSpec& spec) -> Result<ExtendedGreeks>;

// Option profit/loss. pnl_at_expiry: realised P&L of a long option at underlying price s_T,
// net of the premium paid. mark_to_market_pnl: unrealised P&L = current BS value - premium.
[[nodiscard]] auto option_pnl_at_expiry(const OptionSpec& spec, double premium, double s_T)
    -> double;
[[nodiscard]] auto option_mark_to_market_pnl(const OptionSpec& spec, double premium)
    -> Result<double>;

// Black-76: option on a FORWARD/FUTURES price F (futures options, caps/floors substrate).
// price = e^{-rT}[F N(d1) - K N(d2)] for a call. Returns price and delta w.r.t. F.
[[nodiscard]] auto black76_price(bool is_call, double forward, double strike, double rate,
                                 double volatility, double time) -> Result<double>;

// European digital (binary) options, closed form. cash_or_nothing pays `cash` if in the
// money; asset_or_nothing pays the underlying if in the money.
[[nodiscard]] auto digital_cash_or_nothing(const OptionSpec& spec, double cash) -> Result<double>;
[[nodiscard]] auto digital_asset_or_nothing(const OptionSpec& spec) -> Result<double>;

// Single-barrier option by reproducible Monte Carlo with discrete monitoring at `steps`
// dates. `knock_in` selects in vs out; `barrier` is the level. Returns the estimate and its
// standard error. STATISTICAL: price carries MC error and monitoring bias (documented). The
// in/out parity in-price + out-price == vanilla holds up to MC error — a checked invariant.
[[nodiscard]] auto barrier_option_mc(const OptionSpec& spec, double barrier, bool knock_in,
                                     std::uint64_t paths, int steps, std::uint64_t seed)
    -> Result<McResult>;

// --- Trinomial lattice (Kamrad-Ritchken) -----------------------------------
// European/American use `steps` time steps. For Bermudan, `exercise_times` lists the years
// at which early exercise is permitted (mapped to the nearest step); an empty list with
// Exercise::bermudan behaves European. An exercise time outside [0, expiry] is domain_error;
// more than 20000 steps is not_implemented.
[[nodiscard]] auto trinomial_price(const OptionSpec& spec, int steps, Exercise exercise,
                                   std::span<const double> exercise_times = {}) -> Result<double>;

// --- Monte Carlo (reproducible, partition-independent) ---------------------
// European MC with antithetic variates. `paths` sample terminal prices; `seed` fully
// determines the draw stream.
[[nodiscard]] auto monte_carlo_european(const OptionSpec& spec, std::uint64_t paths,
                                        std::uint64_t seed) -> Result<McResult>;
// Parallel European MC: identical model/draws as monte_carlo_european, but the paths are priced
// in a FIXED block decomposition across the fork-join runtime and the block partials combined in
// index order. The result depends only on (spec, paths, seed) — NOT on thread count or scheduling
// (deterministic/reproducible). It equals monte_carlo_european to floating-point tolerance (the
// difference is FP non-associativity of the sum, far below the MC standard error), NOT bit-for-bit.
// perf shows European MC is compute/transcendental-bound, so this scales ~linearly with cores.
[[nodiscard]] auto monte_carlo_european_parallel(const OptionSpec& spec, std::uint64_t paths,
                                                 std::uint64_t seed) -> Result<McResult>;
// Arithmetic-average Asian option via MC, using the geometric-average price as a CONTROL
// VARIATE (exact closed form below), with the weight that is best for the sample: a large variance
// reduction near the money, and never a larger error than without. `steps` averaging dates. The price is
// not negative.
[[nodiscard]] auto monte_carlo_asian(const OptionSpec& spec, std::uint64_t paths, int steps,
                                     std::uint64_t seed, bool control_variate = true)
    -> Result<McResult>;
// Geometric-average Asian option CLOSED FORM (the CV control and a validation oracle).
[[nodiscard]] auto geometric_asian_price(const OptionSpec& spec, int steps) -> Result<double>;
// Longstaff-Schwartz least-squares MC for American exercise (polynomial basis {1,S,S^2}).
// paths * (steps + 1) above 5e7 is domain_error.
[[nodiscard]] auto longstaff_schwartz_american(const OptionSpec& spec, std::uint64_t paths,
                                               int steps, std::uint64_t seed) -> Result<McResult>;

// ===========================================================================
// Composable position / portfolio graph (fluent, reusable).
// ===========================================================================
// A signed quantity of an option (or, via a zero-vol/zero-strike trick, the underlying).
struct Position {
    OptionSpec spec{};
    double quantity{1.0};  // signed: long (+) / short (-)
};

// A portfolio is a composable bag of positions valued and risk-aggregated as a unit — the
// "computational graph" for a book of trades. Pricing/Greeks are the linear combination of
// the legs (bump-and-reprice would give cross-Greeks; the analytic legs suffice here).
class Portfolio {
public:
    [[nodiscard]] static auto create() -> Portfolio { return Portfolio{}; }
    [[nodiscard]] auto add(const OptionSpec& spec, double quantity) -> Portfolio& {
        legs_.push_back(Position{spec, quantity});
        return *this;
    }
    [[nodiscard]] auto with(const Position& p) -> Portfolio& { legs_.push_back(p); return *this; }
    [[nodiscard]] auto legs() const noexcept -> std::span<const Position> { return legs_; }

    // Aggregate Black-Scholes value and Greeks (sum of quantity-weighted legs).
    [[nodiscard]] auto value() const -> Result<double>;
    [[nodiscard]] auto greeks() const -> Result<Greeks>;
    // Aggregate payoff at expiry across all legs at underlying price s (for P&L diagrams).
    [[nodiscard]] auto payoff_at(double s) const -> double;

private:
    Portfolio() = default;
    std::vector<Position> legs_;
};

}  // namespace nimblecas::pricing
