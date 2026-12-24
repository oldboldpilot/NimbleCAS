# `nimblecas.optstrat` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/optstrat/optstrat.cppm`

A **composable, fluent option-strategy layer** over [`pricing`](pricing.md). A strategy is
a signed bag of `StrategyLeg`s (long/short calls, puts, and the underlying); the module
supplies the standard **named structures** as one-line builders and a general
**expiry-P&L analytics engine** that returns the net premium (debit/credit), max profit,
max loss, and every breakeven for *any* such structure. Aggregate Black-Scholes Greeks
are available by delegating each option leg to `pricing` against a market template.

## Honesty boundary

The expiry P&L of a vanilla option book is **exactly a continuous piecewise-linear
function** of the terminal price, with kinks only at the strikes. The analytics here are
therefore computed **exactly on that structure, not sampled**: max/min are attained at
strikes or at ±∞, and breakevens are the exact linear roots between kinks. When a payoff
direction is genuinely **unbounded** (a long call's upside, a short straddle's downside)
the analytics say so — `unbounded_profit` / `unbounded_loss` — rather than fabricating a
finite number. The Greeks bridge is **numerical** (Black-Scholes) and inherits pricing's
honesty boundary. All failure rides the railway; nothing throws.

```cpp
import nimblecas.optstrat;
```

Depends on [`core`](core.md) and [`pricing`](pricing.md) (`OptionSpec`, `OptionType`,
`Greeks`, `black_scholes_greeks`). Everything lives in namespace `nimblecas::optstrat`.
Premiums typically come from a [`marketdata`](marketdata.md) `OptionChain` or a
`pricing::black_scholes_price` theoretical.

## Types

| Type | Description |
| :--- | :--- |
| `LegKind` | `enum class { call, put, underlying }`. |
| `StrategyLeg` | One signed leg: `kind`, `strike` (ignored for `underlying`), `quantity` (signed), `premium` (per-unit price). `terminal_value(s)` = per-unit intrinsic; `cost()` = `quantity·premium`; `pnl_at(s)`. |
| `StrategyAnalytics` | `net_premium` (>0 debit, <0 credit), `unbounded_profit`, `unbounded_loss`, `max_profit`, `max_loss`, `breakevens` (ascending). |
| `OptionStrategy` | Composable bag of legs, valued at expiry as a unit. |

## `OptionStrategy`

Built fluently: `OptionStrategy::create().add_call(...).add_put(...).add_underlying(...)`,
or via a named builder.

| Method | Signature | Behavior |
| :--- | :--- | :--- |
| `create` | `static auto create() -> OptionStrategy` | An empty strategy to build on. |
| `add_call` / `add_put` | `auto add_call(double strike, double quantity, double premium) -> OptionStrategy&` (`add_put` takes the same arguments) | Append a signed option leg. |
| `add_underlying` | `auto add_underlying(double quantity, double entry_price) -> OptionStrategy&` | Append a linear underlying leg. |
| `with_leg` / `legs` / `size` | `auto with_leg(const StrategyLeg& leg) -> OptionStrategy&`; `auto legs() const noexcept -> std::span<const StrategyLeg>`; `auto size() const noexcept -> std::size_t` | Append a `StrategyLeg`; the legs; the count. |
| `payoff_at` | `auto payoff_at(double s) const noexcept -> double` | Gross terminal value `Σ q·terminal_value(s)` (payoff diagram, no premium). |
| `net_premium` | `auto net_premium() const noexcept -> double` | `Σ cost` (>0 debit, <0 credit). |
| `pnl_at` | `auto pnl_at(double s) const noexcept -> double` | `payoff_at(s) − net_premium`. |
| `analytics` | `auto analytics() const -> StrategyAnalytics` | The exact expiry-P&L profile via piecewise-linear analysis on the strikes. |
| `aggregate_greeks` | `auto aggregate_greeks(const OptionSpec& market) const -> Result<Greeks>` | Aggregate Black-Scholes Greeks: `market`'s rate/vol/dividend/expiry/spot apply to every option leg (each overriding strike + type); underlying legs contribute delta == quantity. A leg's domain error propagates. |

Each leg has these members, besides its fields:

| Name | Meaning |
| :--- | :--- |
| `StrategyLeg::slope_above()` | The slope of the leg's terminal value far above every strike: +1 for a call or the underlying, 0 for a put. |
| `StrategyLeg::with_quantity(q)`, `StrategyLeg::with_premium(p)` | A copy of the leg with its `quantity` or `premium` set. |

## Named builders

Every builder returns an `OptionStrategy` directly, with no `Result`. `lots` (default 1) scales
each option quantity. Premiums are the per-unit prices transacted. Underlying legs take the entry
price as their premium.

| Builder | Signature | Structure |
| :--- | :--- | :--- |
| `long_call` / `short_call` | `auto long_call(double strike, double premium, double lots = 1.0) -> OptionStrategy` | One long or short call. |
| `long_put` / `short_put` | `auto long_put(double strike, double premium, double lots = 1.0) -> OptionStrategy` | One long or short put. |
| `covered_call` | `auto covered_call(double spot_entry, double call_strike, double call_premium, double lots = 1.0) -> OptionStrategy` | Long underlying + short call. |
| `protective_put` | `auto protective_put(double spot_entry, double put_strike, double put_premium, double lots = 1.0) -> OptionStrategy` | Long underlying + long put. |
| `collar` | `auto collar(double spot_entry, double put_strike, double put_premium, double call_strike, double call_premium, double lots = 1.0) -> OptionStrategy` | Long underlying + long put + short call. |
| `bull_call_spread` / `bear_call_spread` / `bull_put_spread` / `bear_put_spread` | `auto bull_call_spread(double lo_strike, double lo_premium, double hi_strike, double hi_premium, double lots = 1.0) -> OptionStrategy` (same arguments for the other three) | Vertical spreads. |
| `long_straddle` / `short_straddle` | `auto long_straddle(double strike, double call_premium, double put_premium, double lots = 1.0) -> OptionStrategy` | Same-strike call + put. |
| `long_strangle` / `short_strangle` | `auto long_strangle(double put_strike, double put_premium, double call_strike, double call_premium, double lots = 1.0) -> OptionStrategy` | Put and call at different strikes. |
| `strip` / `strap` | `auto strip(double strike, double call_premium, double put_premium, double lots = 1.0) -> OptionStrategy` (same arguments for `strap`) | Long 1 call + 2 puts / long 2 calls + 1 put. |
| `long_call_butterfly` / `short_call_butterfly` | `auto long_call_butterfly(double lo, double lo_prem, double mid, double mid_prem, double hi, double hi_prem, double lots = 1.0) -> OptionStrategy` | Long: +1 lo, −2 mid, +1 hi calls. Short: the inverse. |
| `iron_butterfly` | `auto iron_butterfly(double put_wing, double put_wing_prem, double body_strike, double body_put_prem, double body_call_prem, double call_wing, double call_wing_prem, double lots = 1.0) -> OptionStrategy` | Short ATM straddle + long OTM strangle wings. |
| `long_call_condor` | `auto long_call_condor(double k1, double p1, double k2, double p2, double k3, double p3, double k4, double p4, double lots = 1.0) -> OptionStrategy` | +1, −1, −1, +1 calls at ascending strikes. |
| `iron_condor` | `auto iron_condor(double k1, double p1, double k2, double p2, double k3, double p3, double k4, double p4, double lots = 1.0) -> OptionStrategy` | Short put spread + short call spread (long put k1, short put k2, short call k3, long call k4). |
| `box_spread` | `auto box_spread(double lo_strike, double lo_call_prem, double lo_put_prem, double hi_strike, double hi_call_prem, double hi_put_prem, double lots = 1.0) -> OptionStrategy` | Bull call spread + bear put spread on the same strikes (synthetic fixed width). |
| `risk_reversal` | `auto risk_reversal(double put_strike, double put_premium, double call_strike, double call_premium, double lots = 1.0) -> OptionStrategy` | Long call + short put (synthetic long). |
| `ratio_call_spread` | `auto ratio_call_spread(double lo_strike, double lo_premium, double hi_strike, double hi_premium, double ratio = 2.0, double lots = 1.0) -> OptionStrategy` | Long 1 lo call, short `ratio` hi calls. |

## Error model

`aggregate_greeks` propagates a leg's `pricing::black_scholes_greeks` error (e.g.
`domain_error` on a non-physical `market`). `payoff_at`, `net_premium`, `pnl_at`, and
`analytics` are total on finite inputs. A leg with a non-finite strike, quantity or premium makes
the `net_premium`, `max_profit` and `max_loss` fields of `analytics()` NaN, and leaves no breakevens.
In `aggregate_greeks`, a non-finite or non-positive spot, or a non-finite Greek, is `domain_error`.
**Unbounded profit/loss is reported as unbounded, never as a finite number.**

## Worked examples

```cpp
import nimblecas.optstrat;

[[nodiscard]] auto close(double a, double b, double tol) -> bool { return std::abs(a - b) < tol; }
[[nodiscard]] auto has_be(const StrategyAnalytics& a, double s) -> bool {
    return std::ranges::any_of(a.breakevens, [&](double e) { return std::abs(e - s) < 1e-6; });
}

using namespace nimblecas::optstrat;

// Long 100 call @5, short 110 call @2. Net debit 3.
const auto s = bull_call_spread(100.0, 5.0, 110.0, 2.0);
const auto a = s.analytics();
t.expect(close(a.net_premium, 3.0, 1e-9), "net debit == 3");
t.expect(close(a.max_profit, 7.0, 1e-9), "max profit == width − debit == 7");
t.expect(close(a.max_loss, -3.0, 1e-9), "max loss == −debit == −3");
t.expect(a.breakevens.size() == 1 && has_be(a, 103.0), "breakeven == 103");
```

The bull call spread test checks a net debit of 3, a maximum profit of 7, a maximum loss of 3 and one breakeven at 103.

The next examples use the same accessors on other structures. Each value matches `tests/optstrat_tests.cpp`.

```cpp
import nimblecas.pricing;
using namespace nimblecas::optstrat;

// Long straddle: unbounded upside, two breakevens.
const auto st = long_straddle(100, 5, 4).analytics();
st.unbounded_profit;   // true
st.max_loss;           // −9
st.breakevens;         // { 91, 109 }

// Iron condor: net credit, capped both ways.
const auto ic = iron_condor(90, 1, 95, 3, 105, 3, 110, 1).analytics();
ic.net_premium;   // −4  (credit)
ic.max_profit;    // 4
ic.max_loss;      // −1

// Aggregate Greeks against a market template (reuses pricing's Black-Scholes).
const auto mkt = OptionSpec{}.with_spot(100).with_strike(100).with_rate(0.05)
                     .with_volatility(0.2).with_expiry(1.0);
long_straddle(100, 10.45, 5.57).aggregate_greeks(mkt).value().delta;   // ≈ 0.2737
```

## See also

- [`nimblecas.pricing`](pricing.md) — the Black-Scholes / Greeks engine this reuses, and
  its composable `Portfolio` for premium calculation.
- [`nimblecas.marketdata`](marketdata.md) — the `OptionChain` supplying strikes/premiums.
- [`nimblecas.futures`](futures.md) — the futures-strategy sibling.
- [Documentation hub](../Index.md)
