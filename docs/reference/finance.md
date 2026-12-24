# `nimblecas.finance` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/finance/finance.cppm`, `src/finance/finance.cpp`

A comprehensive financial-function suite: time value of
money (PV, FV, PMT, IPMT, PPMT, NPER, RATE, CUMIPMT, CUMPRINC), cashflow analysis
(NPV, XNPV, IRR, XIRR, MIRR, FVSCHEDULE), depreciation (SLN, SYD, DDB, DB, VDB),
rate conversion (EFFECT, NOMINAL, RRI, PDURATION), dollar-fraction conversion,
fixed-income analytics (bond PRICE, YIELD, DURATION, MDURATION, convexity, accrued
interest, discount securities, T-bills), swaps, and a fluent
`CashflowSchedule` / `TvmProblem` builder layer that composes cashflows and time-value
problems without a fixed-arity function signature.

## Honesty boundary — the two-tier contract

This module keeps a **sharp, per-function honesty boundary**. Every function is
in exactly one of two tiers, and the return type tells you which:

- **Tier A — EXACT over Q.** Every closed form whose result is a finite rational
  function of rational inputs is computed on [`BigRational`](bigrational.md) and is
  **exact and complete**. These return `Result<BigRational>`; the only rounding is
  the caller's final quantize to a [`BigDecimal`](bigdecimal.md) money amount.
- **Tier B — NUMERICAL, with a stated tolerance.** Functions whose answer is an
  algebraic irrational (an nth root, a logarithm) or the root of a transcendental
  equation are computed on `double` and return `Result<double>`. Exact iterates
  would be *wasted exactness* on an irrational answer (and would blow up rational
  denominators every Newton step), so root-finding runs on `double` via a
  **bracketed Brent method** that returns `MathError::not_converged` rather than a
  silently-arbitrary root.
- **DB is HYBRID.** Its rate is, by the standard declining-balance definition,
  **rounded to three decimals** (a numeric nth root, then an explicit
  `BigDecimal::quantize(3, half_up)`); the depreciation schedule is then exact given
  that rounded rate.

**The exactness caveat, stated plainly and never hidden:** Tier-A exact mode is
exact over ℚ. A double-precision engine computing the same identity in IEEE double
will **disagree in low-order digits** — our result is the more accurate one. The
honest contract is *"exact over ℚ"*, never "exact" and "bit-identical to a
double-precision result" in the same breath. Sign and timing conventions are the
standard ones (a cash *outflow* is negative; `PaymentTiming::begin` is annuity-due,
"type 1"), and the `Date` type uses the 1899-12-31 serial epoch **without** the
legacy 1900-leap-year bug carried by some spreadsheet date systems — a documented,
deliberate divergence (see `Date` below).

### Per-function tier table

| Tier | Functions | Return | Why |
| :--- | :--- | :--- | :--- |
| **A (exact over Q)** | `fv`, `pv`, `pmt`, `ipmt`, `ppmt`, `cumipmt`, `cumprinc`, `npv`, `fvschedule`, `effect`, `sln`, `syd`, `ddb`, `vdb`, `ispmt`, `growing_annuity_pv`, `perpetuity_pv`, `growing_perpetuity_pv`, `dollarde`, `dollarfr`, `year_fraction`, `coupon_num`, `CashflowSchedule::net_present_value` | `Result<BigRational>` (or `Result<std::int64_t>` for `coupon_num`) | Finite rational function of rational inputs. |
| **B (numerical)** | `nper`, `rate`, `irr`, `xnpv`, `xirr`, `mirr`, `nominal`, `rri`, `pduration`, `db`, `bond_price`, `bond_yield`, `bond_duration`, `bond_mduration`, `bond_convexity`, `disc`, `intrate`, `received`, `accrued_interest`, `price_disc`, `yield_disc`, `tbill_price`, `tbill_yield`, `tbill_eq`, the swaps, `CashflowSchedule::internal_rate_of_return` / `extended_irr` | `Result<double>` | An nth root, a logarithm, or a transcendental root. |

All failure rides the railway (`Result<T>` / `MathError`); nothing throws.

```cpp
import nimblecas.finance;
```

Depends on [`core`](core.md), [`bigint`](bigint.md),
[`bigrational`](bigrational.md), and [`bigdecimal`](bigdecimal.md) (the exact
substrate and the money quantizer at the boundary). Everything lives in namespace
`nimblecas::finance`.

## Conventions — timing, day counts, and dates

The standard TVM identity, for per-period rate `r`, integer term `n`, level payment
`pmt`, present value `pv`, future value `fv`, timing `t ∈ {0, 1}`:

```
pv·(1+r)^n + pmt·(1 + r·t)·((1+r)^n − 1)/r + fv = 0        (r ≠ 0)
pv + pmt·n + fv = 0                                        (r == 0, the limit)
```

Each Tier-A TVM function solves this identity for one unknown in exact rational
arithmetic.

| Type | Definition |
| :--- | :--- |
| `PaymentTiming` | `enum class { end = 0, begin = 1 }` — end-of-period (ordinary annuity, "type 0") or start-of-period (annuity due, "type 1"). |
| `DayCount` | `enum class { thirty_360, actual_actual_isda, actual_360, actual_365, thirty_360e }` — the five standard day-count bases 0–4. Year fractions are **exact rationals** because calendar dates are integers; only a subsequent `(1+y)^t` with fractional `t` is numerical. `actual_actual_isda` puts the days of leap years over 366 and the others over 365; `actual_actual_icma(start, end, period_start, period_end, frequency)` is the ICMA rule within one coupon period. |

### `Date` — a serial-day calendar date

`Date` and `DayCount` are in the small interface `nimblecas.finance.date`, to import beside `nimblecas.finance`.

`struct Date { std::int64_t serial; }` — days since 1899-12-31, so `serial == 1`
is 1900-01-01. Differences are exact integers. The calendar is **proleptic
Gregorian throughout — the astronomical count, WITHOUT the legacy 1900-leap-year
bug** carried by some spreadsheet date systems (a documented divergence: those
systems treat 1900 as a leap year, this does not).

| Method | Signature | Behavior |
| :--- | :--- | :--- |
| `of` | `static auto of(int year, int month, int day) -> Result<Date>` | Validates the calendar; bad `y/m/d` → `domain_error`. |
| `ymd` | `auto ymd() const -> std::tuple<int, int, int>` | Back to `(year, month, day)`. |
| `on_calendar` | `auto on_calendar() const -> bool` | Whether the day lies in the years 1 to 9999, as every one that `of` makes does. |
| `operator<=>` / `operator==` | compare on `serial` | Chronological order. |
| `year_fraction` | `auto year_fraction(const Date& start, const Date& end, DayCount basis) -> Result<BigRational>` | Exact year-fraction between two dates under a day-count convention. `end < start` → `domain_error`. |
| `actual_actual_icma` | `auto actual_actual_icma(const Date& start, const Date& end, const Date& period_start, const Date& period_end, std::int64_t frequency) -> Result<BigRational>` | ICMA (ISMA rule 251) within one coupon period: the days from `start` to `end` over `frequency` times the days of the period. `domain_error` unless `period_start ≤ start ≤ end ≤ period_end`, the period is not empty, both period dates are on the calendar and `frequency ≥ 1`. A long or short coupon is the sum of its pieces. |

## Tier A — time value of money (exact over Q)

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `fv` | `auto fv(const BigRational& rate, std::int64_t nper, const BigRational& pmt, const BigRational& pv, PaymentTiming timing = end) -> Result<BigRational>` | Future value. Fails only at the size limits: `domain_error` for `|nper| > 100 000` (`kMaxPeriods`), `not_implemented` when the exact value is over `kMaxExactBits` bits. |
| `pv` | `auto pv(const BigRational& rate, std::int64_t nper, const BigRational& pmt, const BigRational& fv, PaymentTiming timing = end) -> Result<BigRational>` | Present value. Same limits as `fv`. |
| `pmt` | `auto pmt(const BigRational& rate, std::int64_t nper, const BigRational& pv, const BigRational& fv, PaymentTiming timing = end) -> Result<BigRational>` | Level payment. `division_by_zero` when `nper == 0` or the payment denominator is zero. Same size limits as `fv`. |
| `ipmt` / `ppmt` | `auto ipmt(const BigRational& rate, std::int64_t per, std::int64_t nper, const BigRational& pv, const BigRational& fv, PaymentTiming timing = end) -> Result<BigRational>` (and `ppmt`, same shape) | Interest / principal part of the payment in period `per`. Follows the standard interest/principal decomposition. `per < 1` or `per > nper` → `domain_error`. |
| `cumipmt` / `cumprinc` | `auto cumipmt(const BigRational& rate, std::int64_t nper, const BigRational& pv, std::int64_t start, std::int64_t end, PaymentTiming timing = end) -> Result<BigRational>` (and `cumprinc`) | Cumulative interest / principal between periods `start..end` inclusive, with `fv == 0`. `start < 1`, `end < start`, or `end > nper` → `domain_error`. |
| `ispmt` | `auto ispmt(const BigRational& rate, std::int64_t per, std::int64_t nper, const BigRational& pv) -> Result<BigRational>` | Lotus-compatible straight-line interest: `−pv·rate·(nper−per)/nper`. `nper == 0` → `division_by_zero`; `per` out of range → `domain_error`. |
| `growing_annuity_pv` | `auto growing_annuity_pv(const BigRational& rate, const BigRational& growth, std::int64_t nper, const BigRational& first_payment) -> Result<BigRational>` | PV of `nper` payments growing at `growth`. Handles the `rate == growth` limit `n·C₁/(1+r)` exactly. `nper < 0` → `domain_error`; `1+rate == 0` → `division_by_zero`. |
| `perpetuity_pv` | `auto perpetuity_pv(const BigRational& rate, const BigRational& payment) -> Result<BigRational>` | `payment / rate`. `rate == 0` → `division_by_zero`. |
| `growing_perpetuity_pv` | `auto growing_perpetuity_pv(const BigRational& rate, const BigRational& growth, const BigRational& payment) -> Result<BigRational>` | `payment / (rate − growth)`; requires `rate > growth` (else the series diverges) → `domain_error`. |

## Tier A — cashflow analysis and rate conversion (exact)

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `npv` | `auto npv(const BigRational& rate, std::span<const BigRational> cashflows) -> Result<BigRational>` | Net present value; the first value is discounted **one** period (the end-of-first-period convention). `rate == −1` → `division_by_zero`. |
| `fvschedule` | `auto fvschedule(const BigRational& principal, std::span<const BigRational> rates) -> Result<BigRational>` | Compound a principal through a series of period rates. `not_implemented` past 100000 rates or 100000 bits. |
| `effect` | `auto effect(const BigRational& nominal_rate, std::int64_t npery) -> Result<BigRational>` | Effective annual rate `(1 + nominal/npery)^npery − 1`, exact. `npery < 1` or `npery > 100 000` → `domain_error`. |

## Tier B — numerical solvers (root-finding, roots, logs)

All bracketed roots use a deterministic Brent method that expands a bounded search
window outward from a guess; failure to bracket a sign change is
`MathError::not_converged`, **never** a fabricated root.

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `nper` | `auto nper(double rate, double pmt, double pv, double fv, PaymentTiming timing = end) -> Result<double>` | Number of periods via logarithms (closed form, so `not_converged` is impossible). `domain_error` when no real solution (log of a non-positive ratio); `division_by_zero` in the degenerate `rate == 0, pmt == 0` case. |
| `rate` | `auto rate(std::int64_t nper, double pmt, double pv, double fv, PaymentTiming timing = end, double guess = 0.1) -> Result<double>` | Per-period rate solving the TVM identity, by bracketed root-finding. `not_converged` if no bracket; `nper < 1`, a non-finite input, `guess <= −1`, or all of `pmt`, `pv`, `fv` zero → `domain_error`. |
| `irr` | `auto irr(std::span<const double> values, double guess = 0.1) -> Result<double>` | IRR of period-0..N cashflows (`values[0]` is the period-0 flow). Descartes sign-change hazards surface as `not_converged`. Fewer than 2 values, a non-finite `guess`, `guess <= −1`, or all values zero → `domain_error`. |
| `xnpv` / `xirr` | `auto xnpv(double rate, std::span<const double> values, std::span<const Date> dates) -> Result<double>`; `auto xirr(std::span<const double> values, std::span<const Date> dates, double guess = 0.1) -> Result<double>` | Date-aware NPV / IRR with actual/365 fractional exponents. Length mismatch / too few points → `domain_error`. |
| `mirr` | `auto mirr(std::span<const double> values, double finance_rate, double reinvest_rate) -> Result<double>` | Modified IRR with distinct finance and reinvestment rates. No outflow or no inflow → `division_by_zero`; a non-positive ratio → `domain_error`. |
| `nominal` | `auto nominal(double effect_rate, std::int64_t npery) -> Result<double>` | Inverse of `effect` (an npery-th root). `npery < 1` or `effect_rate <= −1` → `domain_error`. |
| `rri` | `auto rri(double nper, double pv, double fv) -> Result<double>` | Equivalent per-period growth rate `(fv/pv)^(1/nper) − 1`. A non-finite input → `domain_error`; `nper == 0` or `pv == 0` → `division_by_zero`; a non-positive ratio → `domain_error`. |
| `pduration` | `auto pduration(double rate, double pv, double fv) -> Result<double>` | Periods to reach `fv` from `pv` at fixed `rate`. Non-positive `rate`/`pv`/`fv` → `domain_error`. |
| `db` | `auto db(double cost, double salvage, std::int64_t life, std::int64_t period, std::int64_t month = 12) -> Result<double>` | **Hybrid** fixed-declining-balance: rate `= 1 − (salvage/cost)^(1/life)` rounded to 3 decimals (half_up), then an exact schedule. `cost <= 0`, `salvage < 0`, `life <= 0`, `life > 100 000`, `period < 1`, `period > life + 1` or `month` outside 1–12 → `domain_error`. |

## Depreciation (exact over Q, except DB above)

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `sln` | `auto sln(const BigRational& cost, const BigRational& salvage, std::int64_t life) -> Result<BigRational>` | Straight-line per period. `life <= 0` → `division_by_zero`. |
| `syd` | `auto syd(const BigRational& cost, const BigRational& salvage, std::int64_t life, std::int64_t per) -> Result<BigRational>` | Sum-of-years'-digits for period `per`. `life <= 0` → `division_by_zero`; `per` out of `[1, life]` → `domain_error`. |
| `ddb` | `auto ddb(const BigRational& cost, const BigRational& salvage, std::int64_t life, std::int64_t per, const BigRational& factor = 2) -> Result<BigRational>` | Double- (or `factor`-) declining balance, capped so book value never drops below salvage. Same guards as `syd`. |
| `vdb` | `auto vdb(const BigRational& cost, const BigRational& salvage, std::int64_t life, std::int64_t start_period, std::int64_t end_period, const BigRational& factor = 2, bool no_switch = false) -> Result<BigRational>` | Variable declining balance from `start_period` to `end_period`, optionally switching to straight line when that deducts more (the standard VDB default). `life <= 0` → `division_by_zero`; a bad period range → `domain_error`. |

## Dollar-fraction conversion (exact over Q)

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `dollarde` | `auto dollarde(const BigRational& fractional_dollar, std::int64_t fraction) -> Result<BigRational>` | A "fractional dollar" `1.02` read as `1 + 2/fraction` → decimal. `fraction < 1` → `domain_error`. |
| `dollarfr` | `auto dollarfr(const BigRational& decimal_dollar, std::int64_t fraction) -> Result<BigRational>` | The inverse of `dollarde`. `fraction < 1` → `domain_error`. |

## Fixed income (numerical)

Prices are per 100 face. Coupon frequency must be 1, 2, or 4.

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `bond_price` | `auto bond_price(const Date& settlement, const Date& maturity, double coupon_rate, double yield, double redemption, int frequency, DayCount basis) -> Result<double>` | Clean price per 100 face, coupons discounted at their fractional-period offsets, minus accrued interest. A non-finite input or `1 + yield/frequency ≤ 0` → `domain_error`; schedule errors pass through. |
| `bond_yield` | `auto bond_yield(const Date& settlement, const Date& maturity, double coupon_rate, double clean_price, double redemption, int frequency, DayCount basis) -> Result<double>` | Yield to maturity: bracketed root of `price(yield) = clean_price`. |
| `bond_duration` / `bond_mduration` | `auto bond_duration(const Date& settlement, const Date& maturity, double coupon_rate, double yield, int frequency, DayCount basis) -> Result<double>` (and `bond_mduration`) | Macaulay and modified duration, in years. `bond_duration`: a non-finite input or `1 + yield/frequency ≤ 0` → `domain_error`; a zero price sum → `division_by_zero`. `bond_mduration` passes these errors through. |
| `bond_convexity` | `auto bond_convexity(const Date& settlement, const Date& maturity, double coupon_rate, double yield, int frequency, DayCount basis) -> Result<double>` | Convexity in years², the second-order price/yield sensitivity. A frequency other than 1, 2 or 4, or `maturity ≤ settlement` → `domain_error`; a non-finite input or `1 + yield/frequency ≤ 0` → `domain_error`; a zero price → `division_by_zero`. |
| `coupon_num` | `auto coupon_num(const Date& settlement, const Date& maturity, int frequency) -> Result<std::int64_t>` | Number of coupons between settlement and maturity (COUPNUM). Exact integer. |
| `accrued_interest` | `auto accrued_interest(const Date& last_coupon, const Date& settlement, double coupon_rate, int frequency, DayCount basis, double par = 100.0) -> Result<double>` | Accrued interest per 100 face, `par·coupon_rate·t`, with `t` the day-count year fraction from `last_coupon` to `settlement`. `frequency` other than 1, 2 or 4 → `domain_error`; year-fraction errors pass through. |
| `disc` | `auto disc(const Date& settlement, const Date& maturity, double price, double redemption, DayCount basis) -> Result<double>` | Discount rate `(redemption − price)/redemption/t`, with `t` the day-count year fraction. `t == 0` or `redemption == 0` → `division_by_zero`; year-fraction errors pass through. |
| `intrate` | `auto intrate(const Date& settlement, const Date& maturity, double investment, double redemption, DayCount basis) -> Result<double>` | Interest rate `(redemption − investment)/investment/t`. `t == 0` or `investment == 0` → `division_by_zero`; year-fraction errors pass through. |
| `received` | `auto received(const Date& settlement, const Date& maturity, double investment, double discount, DayCount basis) -> Result<double>` | Amount received at maturity, `investment/(1 − discount·t)`. `1 − discount·t == 0` → `division_by_zero`; a negative denominator (discount past zero) → `domain_error`. |
| `price_disc` | `auto price_disc(const Date& settlement, const Date& maturity, double discount_rate, double redemption, DayCount basis) -> Result<double>` | Price per 100 face, `redemption·(1 − discount_rate·t)`. Year-fraction errors pass through. |
| `yield_disc` | `auto yield_disc(const Date& settlement, const Date& maturity, double price, double redemption, DayCount basis) -> Result<double>` | Yield `(redemption − price)/price/t`. `t == 0` or `price == 0` → `division_by_zero`; year-fraction errors pass through. |
| `tbill_price` | `auto tbill_price(const Date& settlement, const Date& maturity, double discount_rate) -> Result<double>` | T-bill price per 100 face on the actual/360 discount basis, `100·(1 − discount_rate·days/360)`, where `days` is maturity minus settlement. Dates off the calendar, `days ≤ 0` or `days > 366` → `domain_error`. |
| `tbill_yield` | `auto tbill_yield(const Date& settlement, const Date& maturity, double price) -> Result<double>` | Yield `(100 − price)/price·360/days`. The date errors of `tbill_price` apply; `price ≤ 0` → `domain_error`. |
| `tbill_eq` | `auto tbill_eq(const Date& settlement, const Date& maturity, double discount_rate) -> Result<double>` | Bond-equivalent yield `365·discount_rate/(360 − discount_rate·days)`, the ≤182-day simple form. It **diverges from the piecewise long-bill convention for maturities > 182 days**, a documented convention divergence. The date errors of `tbill_price` apply; a zero denominator → `division_by_zero`. |

## Swaps (numerical, discount-factor based)

The caller supplies per-period accrual factors, discount factors to each payment
date, and (for the floating leg) forward rates. A length mismatch or empty span →
`domain_error`.

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `interest_rate_swap_value` | `auto interest_rate_swap_value(double notional, double fixed_rate, std::span<const double> accruals, std::span<const double> discount_factors, std::span<const double> forward_rates) -> Result<double>` | Payer swap (pay fixed, receive floating): `notional · Σ dfᵢ·accrualᵢ·(forwardᵢ − fixed_rate)`. |
| `swap_par_rate` | `auto swap_par_rate(std::span<const double> accruals, std::span<const double> discount_factors, std::span<const double> forward_rates) -> Result<double>` | Fair fixed rate making the swap value zero. Zero annuity → `division_by_zero`. |
| `currency_swap_value` | `auto currency_swap_value(double domestic_leg_pv, double foreign_leg_pv, double fx_spot) -> Result<double>` | `domestic_leg_pv − fx_spot · foreign_leg_pv`. |

## Fluent builders

| Type | Purpose |
| :--- | :--- |
| `CashflowSchedule` | Built by chaining `.at(date, amount)` (dated) or `.flow(amount)` (period-indexed). `net_present_value(rate)` is Tier A exact (flow `i` discounted `i` periods); `internal_rate_of_return(guess)` and `extended_irr(guess)` are Tier B numerical. `extended_irr` needs dated flows → `domain_error` otherwise. `size()` is the number of flows; `amounts()` gives them as a span of exact rationals. Static factory `create()`. |
| `TvmProblem` | Set the knowns fluently (`.rate` / `.nper` / `.pmt` / `.present_value` / `.future_value` / `.timing`), then solve one unknown: `.solve_fv()` / `.solve_pv()` / `.solve_pmt()` return the raw exact `Result<BigRational>`; `to_money` quantizes them to a `BigDecimal` at the boundary. Static factory `create()`. |

### Builder methods

| Method | Signature | Behavior |
| :--- | :--- | :--- |
| `CashflowSchedule::create` | `static auto create() -> CashflowSchedule` | An empty schedule. |
| `CashflowSchedule::at` | `auto at(const Date& when, const BigRational& amount) -> CashflowSchedule&` | Appends a dated flow and returns `*this`. Total. |
| `CashflowSchedule::flow` | `auto flow(const BigRational& amount) -> CashflowSchedule&` | Appends an undated (period-indexed) flow and returns `*this`. Total. |
| `CashflowSchedule::size` | `auto size() const noexcept -> std::size_t` | The number of flows. |
| `CashflowSchedule::amounts` | `auto amounts() const noexcept -> std::span<const BigRational>` | The flows in append order. |
| `CashflowSchedule::net_present_value` | `auto net_present_value(const BigRational& rate) const -> Result<BigRational>` | Flow `i` discounted `i` periods. `rate == −1` → `division_by_zero`; a schedule over the exact-size limit → `not_implemented`. |
| `CashflowSchedule::internal_rate_of_return` | `auto internal_rate_of_return(double guess = 0.1) const -> Result<double>` | IRR of the flows, as `irr`. Its errors apply. |
| `CashflowSchedule::extended_irr` | `auto extended_irr(double guess = 0.1) const -> Result<double>` | XIRR of the dated flows, as `xirr`. No dated flows → `domain_error`. |
| `TvmProblem::create` | `static auto create() -> TvmProblem` | A problem with no knowns set. |
| `TvmProblem` setters | `auto rate(const BigRational& r) -> TvmProblem&`; `nper(std::int64_t n)`; `pmt(const BigRational& p)`; `present_value(const BigRational& v)`; `future_value(const BigRational& v)`; `timing(PaymentTiming t)` | Each sets one known and returns `*this`. Total. |
| `TvmProblem::solve_fv` / `solve_pv` / `solve_pmt` | `auto solve_fv() const -> Result<BigRational>` (and `solve_pv`, `solve_pmt`) | The matching `fv`, `pv` or `pmt` with the knowns set; its errors apply. |
| `to_money` | `auto to_money(const Result<BigRational>& amount, std::int32_t scale, Rounding mode) -> Result<BigDecimal>` | `BigDecimal::from_bigrational` at `scale` with `mode`, for the exact result of a solve. An error of the amount is passed on; a scale that overflows `int32` → `overflow` (from `bigdecimal`). In the small interface `nimblecas.finance.money`. |

## Error model

| Condition | Error |
| :--- | :--- |
| `pmt`/`ispmt` with `nper == 0`; `sln`/`syd`/`ddb`/`vdb` with `life <= 0`; `npv` with `rate == −1`; `perpetuity_pv` with `rate == 0`; swap/duration/convexity with a zero denominator | `MathError::division_by_zero` |
| `ipmt`/`ppmt`/`cumipmt`/`cumprinc`/`syd`/`ddb`/`ispmt` with a period out of range; `effect`/`nominal` with `npery < 1`; `growing_perpetuity_pv` with `rate <= growth`; `dollarde`/`dollarfr` with `fraction < 1`; `Date::of` on a bad calendar date; `year_fraction` with `end < start`; bad frequency; span length mismatch; a numerical objective with no real solution | `MathError::domain_error` |
| `rate`/`irr`/`xirr`/`bond_yield` when no sign change can be bracketed | `MathError::not_converged` |
| A scale that overflows `int32` when quantizing to money | `MathError::overflow` (propagated from `bigdecimal`) |
| A non-finite input to a `double` function, a `NaN` result, or a dated input outside the years 1 to 9999 | `MathError::domain_error` |
| An infinite `double` result | `MathError::overflow` |
| A period count above `kMaxPeriods` (100 000): `|nper|` for `fv`, `pv`, `pmt`; `npery` for `effect`; `life` for `db`, `ddb`, `vdb`; `nper` for `growing_annuity_pv` | `MathError::domain_error` |
| An exact value of more than `kMaxExactBits` (100 000) bits, such as a power of a rate over many periods | `MathError::not_implemented` |

`fv`, `pv` and `fvschedule` never error on well-formed rational input, apart from the
size limits above. `pmt` also fails with `division_by_zero` when `nper == 0`.

## Worked examples

The check expects `FV(0, 10, -100, 0)` and `PV(0, 10, -100, 0)` to be `1000`, and `PMT(0, 10, 1000, 0)` to be `-100`.

```cpp
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigdecimal;
import nimblecas.finance;
using namespace nimblecas;
using namespace nimblecas::finance;

auto q  = [](std::string_view s) { return BigRational::from_string(s).value(); };
auto qi = [](std::int64_t v)     { return BigRational::from_int(v); };

// TIER A — exact identities (hold on the nose, not "to tolerance").
fv(qi(0), 10, qi(-100), qi(0)).value() == qi(1000);   // FV(0,10,-100,0) == 1000
fv(qi(1), 1, qi(0), qi(100)).value()  == qi(-200);    // 100 doubling at 100% -> -200

// FV then PV recovers the present value exactly (5%/period, 12 periods).
const auto f    = fv(q("1/20"), 12, qi(-100), qi(1000)).value();
pv(q("1/20"), 12, qi(-100), f).value() == qi(1000);   // true

// NPV at 100% of [100, 100]: 100/2 + 100/4 == 75.
const std::array<BigRational, 2> cf{qi(100), qi(100)};
npv(qi(1), cf).value() == qi(75);                      // true

// FVSCHEDULE: 100 * 1.1 * 1.2 == 132.
const std::array<BigRational, 2> rates{q("1/10"), q("1/5")};
fvschedule(qi(100), rates).value() == qi(132);         // true

// Depreciation and rate conversion, exact.
sln(qi(1000), qi(100), 5).value() == qi(180);          // SLN == 180
effect(q("1/10"), 2).value() == q("41/400");           // (21/20)^2 - 1 == 0.1025

// TIER B — numerical, recovered to tolerance.
const std::array<double, 2> flows{-100.0, 110.0};
irr(flows).value();                                    // ≈ 0.10
rate(2, 0.0, -100.0, 121.0).value();                   // ≈ 0.10 (100 -> 121 over 2 periods)
nper(0.10, 0.0, -100.0, 121.0).value();                // ≈ 2

// Fluent TvmProblem quantizes to money at the boundary.
auto prob = TvmProblem::create().rate(q("1/20")).nper(12)
                .pmt(qi(-100)).present_value(qi(1000));
prob.solve_fv().value();                               // raw exact BigRational
to_money(prob.solve_fv(), 2, Rounding::half_even).value();   // BigDecimal, rounded to cents
```

## See also

- [`nimblecas.bigrational`](bigrational.md) — the exact Tier-A substrate.
- [`nimblecas.bigdecimal`](bigdecimal.md) — the money quantizer the fluent layer
  rounds to at the boundary.
- [`nimblecas.currency`](currency.md) — exact FX rates, cross rates, and forwards,
  building `Money` on the same decimal core.
- [`nimblecas.pricing`](pricing.md) — the derivatives-pricing sibling (numerical
  by nature).
- [Documentation hub](../Index.md)
