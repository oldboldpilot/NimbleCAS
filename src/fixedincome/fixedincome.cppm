// NimbleCAS fixed-income analytics — sensitivities, dated cashflows, coupon-date functions,
// odd-period pricing, maturity-paying securities, z-spread, yield adapters, FRNs and amortization.
// @author Olumuyiwa Oluwasanmi
//
// SCOPE. A second-tier fixed-income layer built ON TOP OF nimblecas.finance. It reuses that
// module's Date / DayCount / year_fraction (dates are integers, so year fractions are exact
// rationals) and its bond PRICE / YIELD / MDURATION primitives, and adds:
//   A. Sensitivities — DV01 / PV01 (dollar value of a basis point), effective duration by
//      ±Δy reprice, and key-rate durations (tent-weighted bumps of a discount-factor curve).
//   B. Dated cashflow schedules — cfdates / cfamounts, with optional odd (stub) first period.
//   C. Coupon-date functions — COUPPCD / COUPNCD / COUPDAYBS / COUPDAYS / COUPDAYSNC.
//   D. Odd-period pricing — ODDFPRICE / ODDFYIELD / ODDLPRICE / ODDLYIELD.
//   E. Maturity-paying securities — PRICEMAT / YIELDMAT / ACCRINTM (interest at maturity).
//   F. Z-spread — the constant continuously-compounded spread over a supplied discount curve
//      that reprices a bond to a target, by bracketed root-finding.
//   G. Yield-convention adapters — simple↔compound, street↔true (stub discounting), and
//      nominal-rate compounding-frequency conversion (annual↔semiannual and general).
//   H. FRN valuation (projected-forward + margin over a discount curve) and level-payment
//      amortization schedules.
//
// HONESTY (config/cpp_details.txt Rule 32, AGENTS.md). This module is NUMERICAL: every output
// is a discounted-cashflow limit whose discount factor (1+y/f)^t carries a fractional (hence
// transcendental) power, so nothing here claims exactness — results are Result<double> /
// Result<std::vector<...>> with a stated tolerance. The two exceptions that ARE exact are the
// integer coupon-day counts of part C (calendar differences) — they return Result<std::int64_t>.
// Nothing returns NaN or infinity: a singular divisor, an out-of-domain power, or a
// non-bracketing root yields MathError::division_by_zero / domain_error / not_converged. All
// iteration is bounded and DoS-sized inputs (> 100000 cashflows/periods, absurd tenors) are
// refused, not allocated.
//
// CONVENTION NOTE (documented divergence, never hidden). The discounting exponent for a
// cashflow at date D is year_fraction(settlement, D, basis) * frequency — the "uniform-period"
// convention. For the 30/360 family this is identical to the street/SIA grid (each period is
// exactly 180/90 days), so odd_first_price/odd_last_price with a REGULAR stub reproduce
// finance::bond_price bit-for-bit on a 30/360 basis. For actual/actual and actual/365 it is the
// consistent "true-yield" convention rather than Excel's actual/actual-in-period street count,
// and will diverge from Excel's ODDFPRICE/ODDLPRICE in the low-order digits (same class of
// divergence finance already documents for DayCount::actual_actual_isda).

export module nimblecas.fixedincome;

import std;
import nimblecas.core;
import nimblecas.finance.date;

export namespace nimblecas::fixedincome {

// Parallel cashflow amounts (per the face convention supplied) and their calendar dates.
struct DatedCashflows {
    std::vector<double> amounts;
    std::vector<finance::Date> dates;
};

// Level-payment amortization output: the constant payment, and per-period interest, principal
// and end-of-period balance vectors (each of length nper). The final principal is set to the
// remaining balance so the schedule closes exactly (sum of principal == loan, final balance 0).
struct AmortizationSchedule {
    double payment{0.0};
    std::vector<double> interest;
    std::vector<double> principal;
    std::vector<double> balance;
};

// ===========================================================================
// A. Sensitivities.
// ===========================================================================

// DV01 (dollar value of a basis point), per 100 face: the price drop for a 1bp yield RISE,
// computed by a symmetric ±½bp reprice so DV01 ≈ modified_duration * price * 1e-4. Positive for
// an ordinary bond. Returns the underlying bond_price error on failure.
[[nodiscard]] auto dv01(const finance::Date& settlement, const finance::Date& maturity,
                        double coupon_rate, double yield, double redemption, int frequency,
                        finance::DayCount basis) -> Result<double>;

// PV01 (price value of a basis point), per 100 face: the one-sided price drop for a +1bp yield
// bump, P(y) - P(y + 1bp). Like DV01 it approximates modified_duration * price * 1e-4.
[[nodiscard]] auto pv01(const finance::Date& settlement, const finance::Date& maturity,
                        double coupon_rate, double yield, double redemption, int frequency,
                        finance::DayCount basis) -> Result<double>;

// Effective duration (years) by ±dy reprice: (P(y-dy) - P(y+dy)) / (2 * P(y) * dy). For an
// option-free bond this recovers the modified duration. dy defaults to 1bp.
[[nodiscard]] auto duration_from_price(const finance::Date& settlement,
                                       const finance::Date& maturity, double coupon_rate,
                                       double yield, double redemption, int frequency,
                                       finance::DayCount basis, double dy = 1e-4) -> Result<double>;

// Effective (parallel-shift) duration of an arbitrary cashflow set priced off a discount-factor
// curve df(t): -(P(+bump) - P(-bump)) / (2 * P0 * bump), where the whole zero curve is shifted by
// ±bump (df'(t) = df(t) * exp(-shift * t)). times are in years; amounts are absolute cashflows.
[[nodiscard]] auto effective_duration(std::span<const double> times, std::span<const double> amounts,
                                      const std::function<double(double)>& df, double bump = 1e-4)
    -> Result<double>;

// Key-rate (partial) durations: for each key tenor, bump ONLY that tenor's zero rate by ±bump
// using triangular (tent) weights that form a partition of unity over the key tenors, and
// reprice. The tents sum to 1 everywhere, so the key-rate durations sum to the effective
// duration above. key_tenors must be strictly increasing. Returns one duration per key tenor.
[[nodiscard]] auto key_rate_durations(std::span<const double> times, std::span<const double> amounts,
                                      const std::function<double(double)>& df,
                                      std::span<const double> key_tenors, double bump = 1e-4)
    -> Result<std::vector<double>>;

// ===========================================================================
// B. Dated cashflow schedule.
// ===========================================================================

// Coupon payment dates strictly after settlement through maturity (ascending), on the regular
// schedule anchored at maturity stepping back 12/frequency months.
[[nodiscard]] auto cfdates(const finance::Date& settlement, const finance::Date& maturity,
                           int frequency) -> Result<std::vector<finance::Date>>;

// Coupon + principal cashflows and their dates. Each regular coupon is face*coupon_rate/frequency;
// the final date adds `redemption`. If `issue` is supplied and precedes the first payment period,
// the first coupon is prorated over its (possibly odd/stub) accrual issue→first-payment via the
// day-count basis (a short stub pays less, a long stub more). redemption < 0 defaults to face.
[[nodiscard]] auto cfamounts(const finance::Date& settlement, const finance::Date& maturity,
                             double coupon_rate, int frequency, finance::DayCount basis,
                             double face = 100.0, double redemption = -1.0,
                             std::optional<finance::Date> issue = std::nullopt)
    -> Result<DatedCashflows>;

// ===========================================================================
// C. Coupon-date functions (exact integer day counts).
// ===========================================================================

// COUPPCD: the coupon date on or before settlement. COUPNCD: the coupon date strictly after
// settlement. Schedule anchored at maturity, stepping back 12/frequency months.
[[nodiscard]] auto coup_pcd(const finance::Date& settlement, const finance::Date& maturity,
                            int frequency) -> Result<finance::Date>;
[[nodiscard]] auto coup_ncd(const finance::Date& settlement, const finance::Date& maturity,
                            int frequency) -> Result<finance::Date>;
// COUPDAYBS: days from the previous coupon date to settlement. COUPDAYSNC: days from settlement to
// the next coupon date. COUPDAYS: days in the coupon period containing settlement. Under a 30/360
// basis a period is exactly 360/frequency days (180 semiannual); actual bases use calendar days.
// The three satisfy coup_days_bs + coup_days_nc == coup_days.
[[nodiscard]] auto coup_days_bs(const finance::Date& settlement, const finance::Date& maturity,
                                int frequency, finance::DayCount basis) -> Result<std::int64_t>;
[[nodiscard]] auto coup_days_nc(const finance::Date& settlement, const finance::Date& maturity,
                                int frequency, finance::DayCount basis) -> Result<std::int64_t>;
[[nodiscard]] auto coup_days(const finance::Date& settlement, const finance::Date& maturity,
                             int frequency, finance::DayCount basis) -> Result<std::int64_t>;

// ===========================================================================
// D. Odd-period pricing (ODDFPRICE / ODDFYIELD / ODDLPRICE / ODDLYIELD).
// ===========================================================================

// ODDFPRICE: clean price per 100 face of a bond with an odd (short or long) FIRST coupon period.
// `issue` is the dated/issue date, `first_coupon` the first (odd) coupon date; thereafter coupons
// are regular through maturity. With a REGULAR first period (issue == first_coupon - one period)
// this equals finance::bond_price on a 30/360 basis (see the module convention note).
[[nodiscard]] auto odd_first_price(const finance::Date& settlement, const finance::Date& maturity,
                                   const finance::Date& issue, const finance::Date& first_coupon,
                                   double coupon_rate, double yield, double redemption,
                                   int frequency, finance::DayCount basis) -> Result<double>;
// ODDFYIELD: yield to maturity implied by a clean price for an odd-first bond (bracketed root).
[[nodiscard]] auto odd_first_yield(const finance::Date& settlement, const finance::Date& maturity,
                                   const finance::Date& issue, const finance::Date& first_coupon,
                                   double coupon_rate, double clean_price, double redemption,
                                   int frequency, finance::DayCount basis) -> Result<double>;
// ODDLPRICE: clean price per 100 face of a bond with an odd LAST coupon period. `last_interest`
// is the last regular coupon date; the final period last_interest→maturity is odd.
[[nodiscard]] auto odd_last_price(const finance::Date& settlement, const finance::Date& maturity,
                                  const finance::Date& last_interest, double coupon_rate,
                                  double yield, double redemption, int frequency,
                                  finance::DayCount basis) -> Result<double>;
// ODDLYIELD: yield implied by a clean price for an odd-last bond (bracketed root).
[[nodiscard]] auto odd_last_yield(const finance::Date& settlement, const finance::Date& maturity,
                                  const finance::Date& last_interest, double coupon_rate,
                                  double clean_price, double redemption, int frequency,
                                  finance::DayCount basis) -> Result<double>;

// ===========================================================================
// E. Maturity-paying securities (interest paid once, at maturity).
// ===========================================================================

// PRICEMAT: clean price per 100 face of a security that pays interest at maturity, given the
// issue date, coupon rate and yield (simple discounting to maturity). Excel PRICEMAT.
[[nodiscard]] auto price_mat(const finance::Date& settlement, const finance::Date& maturity,
                             const finance::Date& issue, double coupon_rate, double yield,
                             finance::DayCount basis) -> Result<double>;
// YIELDMAT: the simple annual yield implied by a clean price (closed form; inverts price_mat).
[[nodiscard]] auto yield_mat(const finance::Date& settlement, const finance::Date& maturity,
                             const finance::Date& issue, double coupon_rate, double price,
                             finance::DayCount basis) -> Result<double>;
// ACCRINTM: accrued interest per 100 face at maturity = 100 * rate * year_fraction(issue, settle).
[[nodiscard]] auto accrint_mat(const finance::Date& issue, const finance::Date& settlement,
                               double coupon_rate, finance::DayCount basis, double par = 100.0)
    -> Result<double>;

// ===========================================================================
// F. Z-spread.
// ===========================================================================

// The constant continuously-compounded spread s such that discounting each cashflow at
// df(t)*exp(-s*t) reprices the bond to target_price: solve sum amounts_i*df(t_i)*exp(-s*t_i) ==
// target_price for s by bracketed root-finding. times in years, amounts absolute. Against a curve
// that already reprices the bond to target (e.g. the bond's own flat curve), s is ~0.
[[nodiscard]] auto z_spread(std::span<const double> times, std::span<const double> amounts,
                            const std::function<double(double)>& df, double target_price)
    -> Result<double>;

// ===========================================================================
// G. Yield-convention adapters.
// ===========================================================================

// Simple (money-market) rate over t periods/years to the equivalent compound rate and back:
// (1 + compound)^t == 1 + simple*t. This is also the street↔true relationship for one stub of
// length t (street = simple discounting of the stub, true = compound).
[[nodiscard]] auto simple_to_compound(double simple_rate, double t) -> Result<double>;
[[nodiscard]] auto compound_to_simple(double compound_rate, double t) -> Result<double>;
// Convert a nominal rate compounded from_m times/yr to the equivalent nominal compounded to_m
// times/yr: (1 + r/from_m)^from_m == (1 + r'/to_m)^to_m. from_m/to_m must be >= 1.
[[nodiscard]] auto nominal_convert(double rate, int from_m, int to_m) -> Result<double>;
// Convenience wrappers: annual-compounded nominal ↔ semiannual-compounded nominal.
[[nodiscard]] auto annual_to_semiannual_nominal(double annual_rate) -> Result<double>;
[[nodiscard]] auto semiannual_to_annual_nominal(double semi_rate) -> Result<double>;

// ===========================================================================
// H. FRN valuation and amortization.
// ===========================================================================

// Floating-rate note value: sum over periods of (forward_i + margin) * accrual_i * df_i, plus the
// principal df_last, all scaled by notional. accruals/forward_rates/discount_factors are parallel
// spans (one entry per period). A par floater (margin 0) priced off discount factors consistent
// with its own forwards values to par (notional).
[[nodiscard]] auto frn_value(std::span<const double> accruals, std::span<const double> forward_rates,
                             std::span<const double> discount_factors, double margin,
                             double notional = 100.0) -> Result<double>;

// Level-payment (fully amortizing) loan schedule for a principal at a fixed per-period rate over
// nper periods. Returns the constant payment and the per-period interest / principal / balance.
[[nodiscard]] auto amortizing_schedule(double principal, double rate_per_period, std::int64_t nper)
    -> Result<AmortizationSchedule>;

}  // namespace nimblecas::fixedincome
