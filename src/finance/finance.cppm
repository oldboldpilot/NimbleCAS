// NimbleCAS financial mathematics — the Excel/Mathematica/MATLAB/Maple function suite.
// @author Olumuyiwa Oluwasanmi
//
// SCOPE. Time value of money (PV, FV, PMT, IPMT, PPMT, NPER, RATE, CUMIPMT, CUMPRINC),
// cashflow analysis (NPV, XNPV, IRR, XIRR, MIRR, FVSCHEDULE), depreciation (SLN, SYD,
// DDB, DB, VDB), rate conversion (EFFECT, NOMINAL, RRI, PDURATION), dollar-fraction
// conversion (DOLLARDE, DOLLARFR), and fixed-income analytics (bond PRICE, YIELD,
// DURATION, MDURATION, plus DISC, INTRATE, RECEIVED, ACCRINT and the day-count layer they
// need). A fluent CashflowSchedule / TvmProblem builder layer composes these (Rules
// 15/47), mirroring Wolfram's Cashflow / TimeValue and exceeding a spreadsheet's fixed
// arity.
//
// THE TWO-TIER HONESTY CONTRACT (config/cpp_details.txt Rule 32, AGENTS.md honesty).
//   * TIER A — EXACT over Q. Every closed form whose result is a finite rational function
//     of rational inputs is computed on BigRational and is EXACT AND COMPLETE: PV, FV,
//     PMT, IPMT, PPMT, CUMIPMT, CUMPRINC, NPV, FVSCHEDULE, SLN, SYD, DDB, VDB, EFFECT.
//     These return Result<BigRational>; the only rounding is the caller's final quantize
//     to a BigDecimal money amount. This is MORE accurate than Excel/MATLAB, which
//     compute the same quantities in IEEE double.
//   * TIER B — NUMERICAL, with a stated tolerance. Functions whose answer is an algebraic
//     irrational (an nth root, a logarithm) or the root of a transcendental equation are
//     computed on double and return Result<double>: NPER, RATE, IRR, XIRR, MIRR, XNPV,
//     RRI, PDURATION, NOMINAL, bond PRICE/YIELD/DURATION/MDURATION. Exact iterates would
//     be wasted exactness on an irrational answer (and would blow up rational denominators
//     each Newton step), so root-finding runs on double via a bracketed Brent method that
//     returns MathError::not_converged rather than a silently-arbitrary root.
//   * DB is HYBRID: its rate is Excel-mandated to be ROUNDED to three decimals (a numeric
//     nth root, then an explicit BigDecimal quantize(3, half_up)); the depreciation
//     schedule is then exact given that rounded rate.
//
// EXCEL-COMPAT CAVEAT (documented, never hidden). Tier-A exact mode will disagree with
// Excel in low-order digits because Excel computes in double. The honest contract is
// "exact over Q — more accurate than Excel", never "exact" and "Excel-identical" in the
// same breath. Sign and timing conventions follow Excel (a cash *outflow* is negative;
// PaymentTiming::begin is Excel type 1). Where a reference implementation is followed
// verbatim (IPMT/PPMT after LibreOffice/Excel), it is cited at the function.

export module nimblecas.finance;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigdecimal;

export namespace nimblecas::finance {

// Annuity payment timing: end-of-period (ordinary annuity, Excel type 0) or
// start-of-period (annuity due, Excel type 1).
enum class PaymentTiming : std::uint8_t { end = 0, begin = 1 };

// Day-count conventions for the fixed-income layer. Year fractions are EXACT rationals
// because calendar dates are integers; only the subsequent power (1+y)^t with fractional
// t is numerical.
enum class DayCount : std::uint8_t {
    thirty_360,   // US (NASD) 30/360 — Excel basis 0
    // ISDA 2006: the days that fall in leap years over 366 plus the others over 365. This is
    // not Excel's basis-1 average-year rule. The ICMA rule needs the coupon period as well as
    // the two dates, so it is a function of its own: actual_actual_icma.
    actual_actual_isda,
    actual_360,   // Excel basis 2
    actual_365,   // Excel basis 3
    thirty_360e,  // European 30E/360 — Excel basis 4
};

// A proleptic Gregorian calendar date, stored as a serial day number so differences are
// exact integers. Construction validates the calendar (bad y/m/d -> domain_error).
struct Date {
    std::int64_t serial{0};  // days since 1899-12-31 (Excel-compatible epoch, day 1 = 1900-01-01)

    [[nodiscard]] static auto of(int year, int month, int day) -> Result<Date>;
    [[nodiscard]] auto ymd() const -> std::tuple<int, int, int>;
    [[nodiscard]] auto operator<=>(const Date& o) const noexcept -> std::strong_ordering {
        return serial <=> o.serial;
    }
    [[nodiscard]] auto operator==(const Date& o) const noexcept -> bool {
        return serial == o.serial;
    }
};

// Exact year-fraction between two dates under a day-count convention (dates are integers,
// so 30/360-family and actual/360 and actual/365 are exact rationals; actual/actual is
// rational per the ISDA/Excel act/act rule used here).
[[nodiscard]] auto year_fraction(const Date& start, const Date& end, DayCount basis)
    -> Result<BigRational>;

// Actual/actual ICMA (ISMA rule 251) for dates within one regular coupon period: the days from
// start to end over frequency times the days of the period. A long or short coupon is the sum of
// its pieces, one call for each regular period it covers. domain_error unless
// period_start <= start <= end <= period_end, the period is not empty and frequency >= 1.
[[nodiscard]] auto actual_actual_icma(const Date& start, const Date& end, const Date& period_start,
                                      const Date& period_end, std::int64_t frequency)
    -> Result<BigRational>;

// ===========================================================================
// TIER A — Time value of money, exact over Q.
// ===========================================================================
// The Excel TVM identity, for rate r per period, integer term n, level payment pmt,
// present value pv, future value fv, and timing t in {0,1}:
//
//     pv*(1+r)^n + pmt*(1 + r*t)*((1+r)^n - 1)/r + fv = 0        (r != 0)
//     pv + pmt*n + fv = 0                                        (r == 0, the limit)
//
// Each function below solves this identity for one unknown in exact rational arithmetic.
// nper is a non-negative integer count of periods.

// FV: future value. Never fails (all operations are total over Q).
[[nodiscard]] auto fv(const BigRational& rate, std::int64_t nper, const BigRational& pmt,
                      const BigRational& pv, PaymentTiming timing = PaymentTiming::end)
    -> Result<BigRational>;

// PV: present value.
[[nodiscard]] auto pv(const BigRational& rate, std::int64_t nper, const BigRational& pmt,
                      const BigRational& fv, PaymentTiming timing = PaymentTiming::end)
    -> Result<BigRational>;

// PMT: level payment. Fails division_by_zero only in the degenerate nper == 0 case.
[[nodiscard]] auto pmt(const BigRational& rate, std::int64_t nper, const BigRational& pv,
                       const BigRational& fv, PaymentTiming timing = PaymentTiming::end)
    -> Result<BigRational>;

// IPMT / PPMT: the interest and principal parts of the payment in period `per`
// (1 <= per <= nper). Follows the LibreOffice/Excel reference decomposition exactly and is
// exact over Q.
[[nodiscard]] auto ipmt(const BigRational& rate, std::int64_t per, std::int64_t nper,
                        const BigRational& pv, const BigRational& fv,
                        PaymentTiming timing = PaymentTiming::end) -> Result<BigRational>;
[[nodiscard]] auto ppmt(const BigRational& rate, std::int64_t per, std::int64_t nper,
                        const BigRational& pv, const BigRational& fv,
                        PaymentTiming timing = PaymentTiming::end) -> Result<BigRational>;

// CUMIPMT / CUMPRINC: cumulative interest / principal paid between periods start and end
// inclusive (1 <= start <= end <= nper), with fv == 0 as in Excel. Exact over Q.
[[nodiscard]] auto cumipmt(const BigRational& rate, std::int64_t nper, const BigRational& pv,
                           std::int64_t start, std::int64_t end,
                           PaymentTiming timing = PaymentTiming::end) -> Result<BigRational>;
[[nodiscard]] auto cumprinc(const BigRational& rate, std::int64_t nper, const BigRational& pv,
                            std::int64_t start, std::int64_t end,
                            PaymentTiming timing = PaymentTiming::end) -> Result<BigRational>;

// ===========================================================================
// TIER A — Cashflow analysis (NPV / FVSCHEDULE exact; IRR family numerical).
// ===========================================================================

// NPV: net present value of period-1..N cashflows at a per-period rate (Excel convention:
// the first value is discounted one period). Exact over Q. rate == -1 -> division_by_zero.
[[nodiscard]] auto npv(const BigRational& rate, std::span<const BigRational> cashflows)
    -> Result<BigRational>;

// FVSCHEDULE: compound a principal through a series of period rates. Exact over Q.
// not_implemented for more than 100000 rates, or when the exact value would pass 100000 bits.
[[nodiscard]] auto fvschedule(const BigRational& principal, std::span<const BigRational> rates)
    -> Result<BigRational>;

// ===========================================================================
// TIER B — numerical (nth roots, logs, transcendental roots). Return Result<double>.
// ===========================================================================

// NPER: number of periods (solves the TVM identity via logarithms). domain_error when no
// real solution (log of a non-positive), not_converged is not possible (closed form).
[[nodiscard]] auto nper(double rate, double pmt, double pv, double fv,
                        PaymentTiming timing = PaymentTiming::end) -> Result<double>;

// RATE: per-period rate solving the TVM identity, by bracketed root-finding from `guess`.
// not_converged if no sign change is bracketed within the search window.
[[nodiscard]] auto rate(std::int64_t nper, double pmt, double pv, double fv,
                        PaymentTiming timing = PaymentTiming::end, double guess = 0.1)
    -> Result<double>;

// IRR: internal rate of return of period-0..N cashflows (values[0] is the period-0 flow,
// as in Excel). Bracketed root of NPV(r) = 0 nearest `guess`. Sign-change (Descartes)
// hazards are surfaced as not_converged, never a silently-arbitrary root.
[[nodiscard]] auto irr(std::span<const double> values, double guess = 0.1) -> Result<double>;

// XNPV / XIRR: date-aware NPV / IRR with actual/365 fractional exponents (numerical).
[[nodiscard]] auto xnpv(double rate, std::span<const double> values,
                        std::span<const Date> dates) -> Result<double>;
[[nodiscard]] auto xirr(std::span<const double> values, std::span<const Date> dates,
                        double guess = 0.1) -> Result<double>;

// MIRR: modified IRR with distinct finance and reinvestment rates.
[[nodiscard]] auto mirr(std::span<const double> values, double finance_rate,
                        double reinvest_rate) -> Result<double>;

// ===========================================================================
// Rate conversion.
// ===========================================================================

// EFFECT: effective annual rate from a nominal rate compounded npery times per year.
// EXACT over Q (npery is an integer power). npery < 1 -> domain_error.
[[nodiscard]] auto effect(const BigRational& nominal_rate, std::int64_t npery)
    -> Result<BigRational>;
// NOMINAL: inverse of EFFECT (an npery-th root -> numerical).
[[nodiscard]] auto nominal(double effect_rate, std::int64_t npery) -> Result<double>;
// RRI: equivalent per-period growth rate to go from pv to fv over nper periods (numerical
// nth root). PDURATION: periods required to reach fv from pv at a fixed rate (numerical).
[[nodiscard]] auto rri(double nper, double pv, double fv) -> Result<double>;
[[nodiscard]] auto pduration(double rate, double pv, double fv) -> Result<double>;

// ===========================================================================
// Depreciation.
// ===========================================================================

// SLN: straight-line depreciation per period. Exact over Q. life <= 0 -> division_by_zero.
[[nodiscard]] auto sln(const BigRational& cost, const BigRational& salvage, std::int64_t life)
    -> Result<BigRational>;
// SYD: sum-of-years'-digits depreciation for period `per`. Exact over Q.
[[nodiscard]] auto syd(const BigRational& cost, const BigRational& salvage, std::int64_t life,
                       std::int64_t per) -> Result<BigRational>;
// DDB: double- (or factor-) declining-balance depreciation for period `per`, capped so the
// book value never drops below salvage. Exact over Q. factor defaults to 2.
[[nodiscard]] auto ddb(const BigRational& cost, const BigRational& salvage, std::int64_t life,
                       std::int64_t per, const BigRational& factor = BigRational::from_int(2))
    -> Result<BigRational>;
// VDB: variable declining balance from start_period to end_period, optionally switching to
// straight-line when that gives a larger deduction (Excel's default). Exact over Q.
[[nodiscard]] auto vdb(const BigRational& cost, const BigRational& salvage, std::int64_t life,
                       std::int64_t start_period, std::int64_t end_period,
                       const BigRational& factor = BigRational::from_int(2),
                       bool no_switch = false) -> Result<BigRational>;
// DB: fixed-declining-balance depreciation for `period`, with Excel's mandated 3-decimal
// rate rounding (HYBRID). `month` is the number of months in the first year (default 12).
[[nodiscard]] auto db(double cost, double salvage, std::int64_t life, std::int64_t period,
                      std::int64_t month = 12) -> Result<double>;

// ===========================================================================
// Dollar-fraction conversion (exact over Q).
// ===========================================================================
// DOLLARDE: a "fractional dollar" 1.02 read as 1 + 2/32 -> decimal. DOLLARFR: the inverse.
[[nodiscard]] auto dollarde(const BigRational& fractional_dollar, std::int64_t fraction)
    -> Result<BigRational>;
[[nodiscard]] auto dollarfr(const BigRational& decimal_dollar, std::int64_t fraction)
    -> Result<BigRational>;

// ===========================================================================
// Fixed income (numerical: fractional-period discounting).
// ===========================================================================

// Clean price per 100 face of a bond, given settlement/maturity dates, annual coupon rate,
// annual yield, redemption per 100, coupon frequency (1/2/4) and day-count basis.
[[nodiscard]] auto bond_price(const Date& settlement, const Date& maturity, double coupon_rate,
                              double yield, double redemption, int frequency, DayCount basis)
    -> Result<double>;
// Yield to maturity from a clean price (bracketed root of price(yield) = clean_price).
[[nodiscard]] auto bond_yield(const Date& settlement, const Date& maturity, double coupon_rate,
                              double clean_price, double redemption, int frequency, DayCount basis)
    -> Result<double>;
// Macaulay and modified duration (years).
[[nodiscard]] auto bond_duration(const Date& settlement, const Date& maturity, double coupon_rate,
                                 double yield, int frequency, DayCount basis) -> Result<double>;
[[nodiscard]] auto bond_mduration(const Date& settlement, const Date& maturity, double coupon_rate,
                                  double yield, int frequency, DayCount basis) -> Result<double>;

// Discount-security helpers (exact where the year-fraction is rational and no power is
// taken; DISC/INTRATE/RECEIVED are simple ratios). Prices are per 100 face.
[[nodiscard]] auto disc(const Date& settlement, const Date& maturity, double price,
                        double redemption, DayCount basis) -> Result<double>;
[[nodiscard]] auto intrate(const Date& settlement, const Date& maturity, double investment,
                           double redemption, DayCount basis) -> Result<double>;
[[nodiscard]] auto received(const Date& settlement, const Date& maturity, double investment,
                            double discount, DayCount basis) -> Result<double>;

// ===========================================================================
// Additional TVM & annuity variants (exact over Q).
// ===========================================================================
// ISPMT (Lotus-compatible straight-line interest in period `per`): -pv*rate*(nper-per)/nper.
[[nodiscard]] auto ispmt(const BigRational& rate, std::int64_t per, std::int64_t nper,
                         const BigRational& pv) -> Result<BigRational>;
// Growing annuity PV: first_payment discounted over nper periods growing at `growth`.
[[nodiscard]] auto growing_annuity_pv(const BigRational& rate, const BigRational& growth,
                                      std::int64_t nper, const BigRational& first_payment)
    -> Result<BigRational>;
// Perpetuity PV = payment/rate; growing perpetuity = payment/(rate-growth) (needs rate>growth).
[[nodiscard]] auto perpetuity_pv(const BigRational& rate, const BigRational& payment)
    -> Result<BigRational>;
[[nodiscard]] auto growing_perpetuity_pv(const BigRational& rate, const BigRational& growth,
                                         const BigRational& payment) -> Result<BigRational>;

// ===========================================================================
// Additional fixed income: convexity, accrued interest, discount & T-bill securities.
// ===========================================================================
// Number of coupons between settlement and maturity (Excel COUPNUM).
[[nodiscard]] auto coupon_num(const Date& settlement, const Date& maturity, int frequency)
    -> Result<std::int64_t>;
// Accrued interest per 100 face from the last coupon to settlement (Excel ACCRINT, single
// period). Exact given the day-count year fraction.
[[nodiscard]] auto accrued_interest(const Date& last_coupon, const Date& settlement,
                                    double coupon_rate, int frequency, DayCount basis,
                                    double par = 100.0) -> Result<double>;
// Bond convexity (years^2), the second-order price sensitivity to yield.
[[nodiscard]] auto bond_convexity(const Date& settlement, const Date& maturity, double coupon_rate,
                                  double yield, int frequency, DayCount basis) -> Result<double>;
// PRICEDISC / YIELDDISC: discounted (zero-coupon) securities, per 100 face.
[[nodiscard]] auto price_disc(const Date& settlement, const Date& maturity, double discount_rate,
                              double redemption, DayCount basis) -> Result<double>;
[[nodiscard]] auto yield_disc(const Date& settlement, const Date& maturity, double price,
                              double redemption, DayCount basis) -> Result<double>;
// TBILLPRICE / TBILLYIELD / TBILLEQ (actual/360 discount basis; TBILLEQ is the bond-equivalent
// yield, valid for maturities up to one year).
[[nodiscard]] auto tbill_price(const Date& settlement, const Date& maturity, double discount_rate)
    -> Result<double>;
[[nodiscard]] auto tbill_yield(const Date& settlement, const Date& maturity, double price)
    -> Result<double>;
[[nodiscard]] auto tbill_eq(const Date& settlement, const Date& maturity, double discount_rate)
    -> Result<double>;

// ===========================================================================
// Swaps (discount-factor based; NUMERICAL). Caller supplies the per-period accrual factors,
// discount factors to each payment date, and (for the floating leg) the forward rates.
// ===========================================================================
// Value of a PAYER interest-rate swap (pay fixed, receive floating), per unit notional:
//   sum_i df_i * accrual_i * (forward_i - fixed_rate).
[[nodiscard]] auto interest_rate_swap_value(double notional, double fixed_rate,
                                            std::span<const double> accruals,
                                            std::span<const double> discount_factors,
                                            std::span<const double> forward_rates) -> Result<double>;
// Par (fair) fixed rate that makes the swap value zero:
//   sum(df_i*accrual_i*forward_i) / sum(df_i*accrual_i).
[[nodiscard]] auto swap_par_rate(std::span<const double> accruals,
                                 std::span<const double> discount_factors,
                                 std::span<const double> forward_rates) -> Result<double>;
// Value of a fixed-for-fixed CURRENCY swap from the perspective of the domestic-leg receiver:
// PV(domestic leg) - fx_spot * PV(foreign leg), each leg discounted on its own curve. fx_spot
// is domestic units per one foreign unit.
[[nodiscard]] auto currency_swap_value(double domestic_leg_pv, double foreign_leg_pv,
                                       double fx_spot) -> Result<double>;

// ===========================================================================
// FLUENT LAYER (Rules 15/47) — composable builders that quantize to money at the boundary.
// ===========================================================================

// A dated cashflow schedule built by chaining .at(date, amount). Reusable across XNPV/XIRR
// and (via period indices) NPV/IRR. All amounts exact rationals; the schedule owns nothing
// mutable that a second thread could observe (values are copied in).
class CashflowSchedule {
public:
    [[nodiscard]] static auto create() -> CashflowSchedule { return CashflowSchedule{}; }
    // Append a dated flow. Returns *this for chaining.
    [[nodiscard]] auto at(const Date& when, const BigRational& amount) -> CashflowSchedule&;
    // Append an undated (period-indexed) flow — period is the append order.
    [[nodiscard]] auto flow(const BigRational& amount) -> CashflowSchedule&;

    [[nodiscard]] auto size() const noexcept -> std::size_t { return amounts_.size(); }
    [[nodiscard]] auto amounts() const noexcept -> std::span<const BigRational> { return amounts_; }

    // NPV of the period-indexed flows (flow 0 at period 0, discounted per Excel NPV by
    // shifting: here index i is discounted i periods, matching IRR's convention).
    [[nodiscard]] auto net_present_value(const BigRational& rate) const -> Result<BigRational>;
    // IRR / XIRR over the accumulated flows (numerical, on double).
    [[nodiscard]] auto internal_rate_of_return(double guess = 0.1) const -> Result<double>;
    [[nodiscard]] auto extended_irr(double guess = 0.1) const -> Result<double>;

private:
    CashflowSchedule() = default;
    std::vector<BigRational> amounts_;
    std::vector<Date> dates_;
    bool dated_{false};
};

// A fluent TVM problem: set the knowns, then solve for the one unknown. Money outputs are
// quantized to a caller-chosen scale and rounding at .solve_*_money(); the raw exact form
// is available via .solve_*() (Tier A) or the numeric solvers (Tier B).
class TvmProblem {
public:
    [[nodiscard]] static auto create() -> TvmProblem { return TvmProblem{}; }
    [[nodiscard]] auto rate(const BigRational& r) -> TvmProblem& { rate_ = r; return *this; }
    [[nodiscard]] auto nper(std::int64_t n) -> TvmProblem& { nper_ = n; return *this; }
    [[nodiscard]] auto pmt(const BigRational& p) -> TvmProblem& { pmt_ = p; return *this; }
    [[nodiscard]] auto present_value(const BigRational& v) -> TvmProblem& { pv_ = v; return *this; }
    [[nodiscard]] auto future_value(const BigRational& v) -> TvmProblem& { fv_ = v; return *this; }
    [[nodiscard]] auto timing(PaymentTiming t) -> TvmProblem& { timing_ = t; return *this; }

    [[nodiscard]] auto solve_fv() const -> Result<BigRational> {
        return finance::fv(rate_, nper_, pmt_, pv_, timing_);
    }
    [[nodiscard]] auto solve_pv() const -> Result<BigRational> {
        return finance::pv(rate_, nper_, pmt_, fv_, timing_);
    }
    [[nodiscard]] auto solve_pmt() const -> Result<BigRational> {
        return finance::pmt(rate_, nper_, pv_, fv_, timing_);
    }
    // Solve for FV and quantize to money at the given scale/rounding.
    [[nodiscard]] auto solve_fv_money(std::int32_t scale, Rounding mode) const
        -> Result<BigDecimal> {
        return solve_fv().transform([&](const BigRational& r) {
            return BigDecimal::from_bigrational(r, scale, mode);
        });
    }
    [[nodiscard]] auto solve_pv_money(std::int32_t scale, Rounding mode) const
        -> Result<BigDecimal> {
        return solve_pv().transform([&](const BigRational& r) {
            return BigDecimal::from_bigrational(r, scale, mode);
        });
    }
    [[nodiscard]] auto solve_pmt_money(std::int32_t scale, Rounding mode) const
        -> Result<BigDecimal> {
        return solve_pmt().transform([&](const BigRational& r) {
            return BigDecimal::from_bigrational(r, scale, mode);
        });
    }

private:
    TvmProblem() = default;
    BigRational rate_ = BigRational::from_int(0);
    std::int64_t nper_ = 0;
    BigRational pmt_ = BigRational::from_int(0);
    BigRational pv_ = BigRational::from_int(0);
    BigRational fv_ = BigRational::from_int(0);
    PaymentTiming timing_ = PaymentTiming::end;
};

}  // namespace nimblecas::finance
