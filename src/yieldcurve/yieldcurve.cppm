// NimbleCAS yield-curve / term-structure toolkit — the fixed-income curve layer that
// complements nimblecas.finance's single-instrument analytics.
// @author Olumuyiwa Oluwasanmi
//
// SCOPE. A pillar-based zero (spot) curve with selectable interpolation (LINEAR on zero
// rates, LOG-LINEAR on discount factors) and a selectable compounding convention
// (continuous / annual / semiannual / k-per-year); the four classical term-structure
// conversions (zero<->discount, zero<->forward); sequential bootstrapping of a zero curve
// from bond PRICES (zbtprice) or bond YIELDS (zbtyield); par-yield <-> zero conversion
// (par2zero / zero2par); parametric Nelson-Siegel and Svensson fits; and a Hull-White
// trinomial short-rate lattice calibrated to an initial discount curve.
//
// HONESTY CONTRACT (config/cpp_details.txt Rule 32, AGENTS.md honesty). This whole module
// is the NUMERICAL tier: times are years (double), rates/discount factors are double, and
// every fallible entry point returns Result<T>. A NaN/inf is NEVER returned as a value —
// an ill-posed or singular problem yields MathError::domain_error, and an iterative fit
// that exhausts its (bounded) budget without meeting tolerance yields not_converged. Every
// user-supplied size is bounded (kMaxPillars, kMaxSteps, kMaxJmax) so a hostile input
// count cannot drive an allocation/CPU DoS. Time is measured in YEARS as a double; this
// module deliberately does NOT reinvent a calendar — the optional date bridge
// (times_from_dates) reuses nimblecas.finance's Date / DayCount / year_fraction.
//
// RELATION TO nimblecas.finance. finance prices ONE instrument against a flat scalar
// yield; this module builds and manipulates the whole CURVE and discounts arbitrary
// cashflows against it. The two share the honesty discipline and the Date/DayCount types.

export module nimblecas.yieldcurve;

import std;
import nimblecas.core;
import nimblecas.finance;      // Date, DayCount, year_fraction — reused, not reinvented
import nimblecas.bigrational;  // year_fraction returns Result<BigRational>; we take .to_double()

export namespace nimblecas::yieldcurve {

// ---------------------------------------------------------------------------
// Conventions.
// ---------------------------------------------------------------------------

// How a value is interpolated between pillars.
//   linear_zero  — the zero (spot) rate is linear in t between pillars.
//   loglinear_df — ln(discount factor) is linear in t between pillars (equivalently the
//                  discount factor is log-linear), the standard bootstrapped-curve choice.
enum class Interp : std::uint8_t { linear_zero, loglinear_df };

// Compounding convention relating a zero rate z at time t to its discount factor DF:
//   continuous  : DF = exp(-z t),              z = -ln(DF)/t
//   annual      : DF = (1+z)^(-t),             m = 1
//   semiannual  : DF = (1+z/2)^(-2t),          m = 2
//   k_per_year  : DF = (1+z/k)^(-k t),         m = k (the `freq` argument)
enum class Compounding : std::uint8_t { continuous, annual, semiannual, k_per_year };

// ---------------------------------------------------------------------------
// Point conversions between a zero rate and a discount factor (free functions, so callers
// need not build a whole Curve for a single conversion).
// ---------------------------------------------------------------------------

// Discount factor for a zero rate `zero` quoted under `comp`/`freq` at time t (years).
// t == 0 -> 1. t < 0, a non-positive periodic base (1 + z/m <= 0), or a non-finite input
// -> domain_error (the result would be complex / non-finite; honesty forbids faking it).
[[nodiscard]] auto discount_from_zero(double zero, double t, Compounding comp, int freq = 1)
    -> Result<double>;

// Zero rate implied by a discount factor `df` (> 0) at time t (> 0) under `comp`/`freq`.
// df <= 0 or t <= 0 -> domain_error.
[[nodiscard]] auto zero_from_discount(double df, double t, Compounding comp, int freq = 1)
    -> Result<double>;

// ---------------------------------------------------------------------------
// The Curve object.
// ---------------------------------------------------------------------------
// A zero-rate term structure sampled at strictly increasing positive pillar times. The
// interpolation and compounding conventions are fixed at construction. No extrapolation:
// evaluating outside [t_first, t_last] is a domain_error, never a silent flat guess.
class Curve {
public:
    // Build a curve from parallel pillar-time / zero-rate arrays. Rejects (domain_error):
    // empty input, a size mismatch, more than kMaxPillars pillars (DoS guard), a
    // non-finite entry, a non-positive first time, non-strictly-increasing times, or an
    // invalid k_per_year frequency.
    [[nodiscard]] static auto create(std::vector<double> times, std::vector<double> zeros,
                                     Interp interp, Compounding comp, int freq = 1)
        -> Result<Curve>;

    // Discount factor DF(t) for t in [t_first, t_last]. Out of range -> domain_error.
    [[nodiscard]] auto discount_factor(double t) const -> Result<double>;
    // Zero (spot) rate z(t) under the curve's compounding convention. Out of range ->
    // domain_error. Consistent with discount_factor: z(t) = zero_from_discount(DF(t), t).
    [[nodiscard]] auto zero_rate(double t) const -> Result<double>;
    // Forward rate over [t1, t2] (t1 < t2, both in range) under the curve's compounding:
    // continuous -> ln(DF(t1)/DF(t2))/(t2-t1); periodic-m -> m*((DF(t1)/DF(t2))^(1/(m dt))-1).
    [[nodiscard]] auto forward_rate(double t1, double t2) const -> Result<double>;

    [[nodiscard]] auto pillar_times() const noexcept -> std::span<const double> { return times_; }
    [[nodiscard]] auto zero_rates() const noexcept -> std::span<const double> { return zeros_; }
    [[nodiscard]] auto interpolation() const noexcept -> Interp { return interp_; }
    [[nodiscard]] auto compounding() const noexcept -> Compounding { return comp_; }
    [[nodiscard]] auto frequency() const noexcept -> int { return freq_; }

private:
    Curve() = default;
    std::vector<double> times_;
    std::vector<double> zeros_;
    std::vector<double> df_;     // DF at each pillar (precomputed)
    std::vector<double> logdf_;  // ln(DF) at each pillar (for log-linear interpolation)
    Interp interp_ = Interp::linear_zero;
    Compounding comp_ = Compounding::continuous;
    int freq_ = 1;
    int m_ = 0;  // resolved periods/year; 0 == continuous
};

// ---------------------------------------------------------------------------
// Term-structure conversions on pillar arrays (MATLAB-style zero2disc etc.).
// ---------------------------------------------------------------------------
// Discount factors from zero rates at the given pillar times.
[[nodiscard]] auto zero2disc(std::span<const double> times, std::span<const double> zeros,
                             Compounding comp, int freq = 1) -> Result<std::vector<double>>;
// Zero rates from discount factors (exact inverse of zero2disc).
[[nodiscard]] auto disc2zero(std::span<const double> times, std::span<const double> discs,
                             Compounding comp, int freq = 1) -> Result<std::vector<double>>;
// Forward rates: element i is the forward over the interval (t_{i-1}, t_i] (with t_{-1}=0,
// so element 0 is the spot rate to t_0), all under `comp`/`freq`.
[[nodiscard]] auto zero2fwd(std::span<const double> times, std::span<const double> zeros,
                            Compounding comp, int freq = 1) -> Result<std::vector<double>>;
// Zero rates from those interval forwards (exact inverse of zero2fwd).
[[nodiscard]] auto fwd2zero(std::span<const double> times, std::span<const double> fwds,
                            Compounding comp, int freq = 1) -> Result<std::vector<double>>;

// ---------------------------------------------------------------------------
// Bootstrapping a zero curve from coupon-bond instruments.
// ---------------------------------------------------------------------------
// A (possibly coupon-bearing) bond used as a bootstrap instrument.
//   maturity     : years to the final cashflow (> 0)
//   coupon_rate  : annual coupon as a fraction of face (0 => zero-coupon / bill)
//   frequency    : coupons per year in {1,2,4}; ignored when coupon_rate == 0
//   face         : redemption paid with the final coupon (default 100)
struct CouponBond {
    double maturity{};
    double coupon_rate{};
    int frequency{2};
    double face{100.0};
};

// Sequential bootstrap of a zero curve from bond PRICES (dirty price per `face`, i.e. the
// present value of ALL cashflows). Instruments must have strictly increasing maturities.
// ASSUMPTION (documented, enforced): every NON-final coupon date of each bond must fall on
// or before an already-bootstrapped maturity, so its discount factor is known by
// interpolation on the curve built so far; otherwise the system is underdetermined and we
// return domain_error rather than inventing a value. When coupon dates coincide with
// pillar times (the textbook grid), re-pricing the inputs reproduces their prices exactly.
[[nodiscard]] auto zbtprice(std::span<const CouponBond> bonds, std::span<const double> prices,
                            Compounding comp, int freq = 1, Interp interp = Interp::loglinear_df)
    -> Result<Curve>;

// Sequential bootstrap from bond YIELDS to maturity: each yield is converted to a dirty
// price (cashflows discounted at that bond's own periodic yield; a zero-coupon bill is
// priced annually) and then zbtprice is applied. Same assumptions as zbtprice.
[[nodiscard]] auto zbtyield(std::span<const CouponBond> bonds, std::span<const double> yields,
                            Compounding comp, int freq = 1, Interp interp = Interp::loglinear_df)
    -> Result<Curve>;

// ---------------------------------------------------------------------------
// Par-yield <-> zero conversion.
// ---------------------------------------------------------------------------
// These treat the pillar times as the coupon dates of par bonds paying `couponfreq` times
// per year (one coupon per pillar interval); `comp`/`freq` is the compounding used to quote
// the resulting zero rates. par2zero and zero2par are exact inverses of one another.

// Zero rates from par (swap) yields: sequential bootstrap of the discount factors
// DF_i = (1 - (p_i/f) * sum_{k<i} DF_k) / (1 + p_i/f), then quoted as zero rates.
[[nodiscard]] auto par2zero(std::span<const double> times, std::span<const double> par_yields,
                            Compounding comp, int freq = 1, int couponfreq = 1)
    -> Result<std::vector<double>>;
// Par yields from zero rates: p_i = f * (1 - DF_i) / sum_{k<=i} DF_k.
[[nodiscard]] auto zero2par(std::span<const double> times, std::span<const double> zeros,
                            Compounding comp, int freq = 1, int couponfreq = 1)
    -> Result<std::vector<double>>;

// ---------------------------------------------------------------------------
// Parametric fits: Nelson-Siegel and Svensson.
// ---------------------------------------------------------------------------
// Nelson-Siegel zero-rate model:
//   z(t) = b0 + b1 * (1-e^{-u})/u + b2 * ((1-e^{-u})/u - e^{-u}),  u = t/tau,  tau > 0.
// The model is LINEAR in (b0,b1,b2) once tau is fixed, so the fit nests a linear
// least-squares solve inside a 1-D search over tau (coarse log grid + golden-section
// refine) — more robust than a full nonlinear Levenberg-Marquardt for this shape.
struct NelsonSiegel {
    double beta0{}, beta1{}, beta2{}, tau{1.0};
    [[nodiscard]] auto zero_rate(double t) const -> Result<double>;
    [[nodiscard]] auto discount_factor(double t, Compounding comp, int freq = 1) const
        -> Result<double>;
};

// Svensson extends Nelson-Siegel with a second hump:
//   z(t) = b0 + b1*(1-e^{-u1})/u1 + b2*((1-e^{-u1})/u1 - e^{-u1})
//              + b3*((1-e^{-u2})/u2 - e^{-u2}),  u1=t/tau1, u2=t/tau2, tau1,tau2 > 0.
// Fitted by a 2-D search over (tau1,tau2) with the inner 4-parameter linear least squares.
struct Svensson {
    double beta0{}, beta1{}, beta2{}, beta3{}, tau1{1.0}, tau2{3.0};
    [[nodiscard]] auto zero_rate(double t) const -> Result<double>;
    [[nodiscard]] auto discount_factor(double t, Compounding comp, int freq = 1) const
        -> Result<double>;
};

// Fit a Nelson-Siegel curve to observed (time, zero-rate) pairs (>= 4 points; times > 0).
// not_converged if no tau yields a solvable, finite least-squares system.
[[nodiscard]] auto fit_nelson_siegel(std::span<const double> times, std::span<const double> zeros)
    -> Result<NelsonSiegel>;
// Fit a Svensson curve (>= 6 points). not_converged as above.
[[nodiscard]] auto fit_svensson(std::span<const double> times, std::span<const double> zeros)
    -> Result<Svensson>;

// ---------------------------------------------------------------------------
// Hull-White one-factor trinomial short-rate lattice (P1).
// ---------------------------------------------------------------------------
// Short rate dr = (theta(t) - a r) dt + sigma dW, discretised on Hull's symmetric
// trinomial tree. Stage 1 builds the mean-reverting tree for the zero-drift process;
// stage 2 displaces each time slice by alpha_i via forward induction on Arrow-Debreu
// (state) prices so the tree EXACTLY reprices the input discount curve. Consequently the
// lattice zero-coupon price discount(iΔt) equals the curve's DF(iΔt) by construction — the
// honest self-consistency oracle used in the tests.
class HullWhiteLattice {
public:
    // Zero-coupon bond price to a node time T = n*dt (1 <= n <= steps). T must land on a
    // node (within tolerance) and within the built horizon; otherwise domain_error.
    [[nodiscard]] auto discount(double T) const -> Result<double>;
    // Price of a set of dated cashflows: sum_k cashflows[k] * discount(times[k]).
    [[nodiscard]] auto bond_price(std::span<const double> times,
                                  std::span<const double> cashflows) const -> Result<double>;

    // Price of a CALLABLE bond by one backward induction that carries the whole cashflow
    // stream (the call option couples the cashflows, so they cannot be discounted
    // independently as in bond_price). Each backward step discounts at the node short rate
    // PLUS the option-adjusted spread `oas` (a continuously-compounded per-step spread), and
    // on a call date the issuer redeems: the holder's ex-coupon continuation value is capped
    // at the call price. Convention: V_i = coupon_i + min(continuation_i, call_price_i) at a
    // call slice, V_i = coupon_i + continuation_i otherwise, so a coupon falling on a call
    // date is still received alongside the call price. `times`/`cashflows` are the bond's
    // dated cashflows (final entry carries the redemption; cashflows must be non-negative so
    // the price stays monotone in `oas`); `call_times`/`call_prices` are the Bermudan call
    // schedule on DISTINCT nodes (empty ⇒ a straight bond, and then this equals bond_price at
    // oas=0). Every time must land on a lattice node within [1, steps]; a coupon and a call on
    // the same node are both honoured. domain_error on a mismatch/off-node/negative/duplicate
    // input.
    [[nodiscard]] auto callable_bond_price(std::span<const double> times,
                                           std::span<const double> cashflows,
                                           std::span<const double> call_times,
                                           std::span<const double> call_prices,
                                           double oas = 0.0) const -> Result<double>;

    [[nodiscard]] auto dt() const noexcept -> double { return dt_; }
    [[nodiscard]] auto steps() const noexcept -> int { return steps_; }
    [[nodiscard]] auto j_max() const noexcept -> int { return jmax_; }

private:
    friend auto build_hull_white(const Curve&, double, double, double, int)
        -> Result<HullWhiteLattice>;
    HullWhiteLattice() = default;
    double a_{}, sigma_{}, dt_{}, dx_{};
    int jmax_{}, steps_{};
    std::vector<double> alpha_;  // slice displacements, index 0..steps-1
};

// Calibrate a Hull-White trinomial lattice to `curve` with mean reversion a>0, vol
// sigma>0, step dt>0 and `steps` steps (steps*dt must be within the curve's range). DoS
// guards: steps in [1, kMaxSteps], and the derived tree half-width jmax in [1, kMaxJmax]
// (a*dt too small explodes jmax -> domain_error). A negative branching probability from an
// out-of-range (a, dt) is surfaced as domain_error, never silently used.
[[nodiscard]] auto build_hull_white(const Curve& curve, double a, double sigma, double dt,
                                    int steps) -> Result<HullWhiteLattice>;

// Option-adjusted spread of a callable bond: the constant spread `oas` (continuously
// compounded, added to every node's short rate) for which the lattice model price of the
// callable bond equals `market_price`. Since the price is strictly decreasing in the spread,
// the root is bracketed on [-1, 1] (±10000 bp) and found by bisection; a `market_price`
// unreachable within that band, or any invalid schedule, returns not_converged / the
// underlying domain_error. `call_times`/`call_prices` empty ⇒ the OAS of a straight bond
// (its Z-spread over the lattice's fitted curve). Reuses `callable_bond_price` as the model.
[[nodiscard]] auto callable_bond_oas(const HullWhiteLattice& lattice,
                                     std::span<const double> times,
                                     std::span<const double> cashflows,
                                     std::span<const double> call_times,
                                     std::span<const double> call_prices, double market_price)
    -> Result<double>;

// ---------------------------------------------------------------------------
// Optional calendar bridge (reuses nimblecas.finance — no new date type).
// ---------------------------------------------------------------------------
// Year fractions from a settlement date to each pillar date under a day-count basis,
// suitable as the `times` argument to Curve::create. Dates must be strictly increasing and
// after settlement; anything else propagates finance's domain_error.
[[nodiscard]] auto times_from_dates(const finance::Date& settlement,
                                    std::span<const finance::Date> pillars, finance::DayCount basis)
    -> Result<std::vector<double>>;

}  // namespace nimblecas::yieldcurve
