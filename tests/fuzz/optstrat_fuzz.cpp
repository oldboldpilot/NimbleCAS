// Fuzz tests for nimblecas.optstrat.
// @author Olumuyiwa Oluwasanmi
//
// The extrema and breakevens of a book against its P&L walked price by price, each named
// strategy against its payoff written out, and the Greeks of a synthetic forward.

import std;
import nimblecas.core;
import nimblecas.pricing;
import nimblecas.optstrat;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::optstrat;

namespace {

using Ints = std::vector<std::int64_t>;

[[nodiscard]] auto call(double s, double k) -> double { return std::max(s - k, 0.0); }
[[nodiscard]] auto put(double s, double k) -> double { return std::max(k - s, 0.0); }

[[nodiscard]] auto close(double a, double b) -> bool {
    return std::abs(a - b) <= 1e-9 * (1.0 + std::abs(a) + std::abs(b));
}

[[nodiscard]] auto same(const OptionStrategy& s, const std::function<double(double)>& pnl) -> bool {
    for (int i = 0; i <= 40; ++i) {
        const double at = 5.0 * i;
        if (!close(s.pnl_at(at), pnl(at))) {
            return false;
        }
    }
    return true;
}

// Legs of (kind, strike, quantity in tenths, premium), strikes on the integers.
[[nodiscard]] auto book(const Ints& v, double unit) -> OptionStrategy {
    OptionStrategy s = OptionStrategy::create();
    for (std::size_t i = 0; i + 3 < v.size(); i += 4) {
        const auto kind = std::abs(v.at(i)) % 3;
        const double strike = 10.0 + static_cast<double>(v.at(i + 1));
        const double quantity = static_cast<double>(v.at(i + 2)) * unit;
        const double premium = static_cast<double>(std::abs(v.at(i + 3)));
        if (kind == 0) {
            std::ignore = s.add_call(strike, quantity, premium);  // the builder adds to itself
        } else if (kind == 1) {
            std::ignore = s.add_put(strike, quantity, premium);
        } else {
            std::ignore = s.add_underlying(quantity, premium);
        }
    }
    return s;
}

auto figures(const Ints& v, std::int64_t scale) -> fuzz::Verdict {
    const double unit = scale == 0 ? 0.1 : scale == 1 ? 1.0 : 1.0e6;
    const OptionStrategy s = book(v, unit);
    const StrategyAnalytics a = s.analytics();
    // The slope beyond the last strike, in whole quantities: strikes end at 19.
    std::int64_t slope = 0;
    for (std::size_t i = 0; i + 3 < v.size(); i += 4) {
        if (std::abs(v.at(i)) % 3 != 1) {
            slope += v.at(i + 2);
        }
    }
    if (a.unbounded_profit != (slope > 0) || a.unbounded_loss != (slope < 0)) {
        return std::format("unbounded with a slope of {} tenths", slope);
    }
    const double tol = 1e-7 * unit;
    double high = s.pnl_at(0.0);
    double low = high;
    double before = high;
    // Kinks sit on the integers, so a walk in halves finds every extreme.
    for (int i = 1; i <= 80; ++i) {
        const double at = 0.5 * i;
        const double y = s.pnl_at(at);
        high = std::max(high, y);
        low = std::min(low, y);
        if ((before < -tol && y > tol) || (before > tol && y < -tol)) {
            const bool found = std::ranges::any_of(a.breakevens, [&](double b) {
                return b >= at - 0.5 && b <= at;
            });
            if (!found) {
                return std::format("no breakeven in [{}, {}]", at - 0.5, at);
            }
        }
        before = y;
    }
    for (const double b : a.breakevens) {
        if (!(b >= 0.0) || std::abs(s.pnl_at(b)) > tol * (1.0 + b)) {
            return std::format("P&L at breakeven {} is {}", b, s.pnl_at(b));
        }
    }
    if ((!a.unbounded_profit && std::abs(a.max_profit - high) > tol) ||
        (!a.unbounded_loss && std::abs(a.max_loss - low) > tol)) {
        return std::format("extremes {} {} against {} {}", a.max_profit, a.max_loss, high, low);
    }
    double premium = 0.0;
    for (const StrategyLeg& leg : s.legs()) {
        premium += leg.quantity * leg.premium;
    }
    return close(a.net_premium, premium) && close(s.payoff_at(7.0) - premium, s.pnl_at(7.0))
               ? fuzz::pass()
               : fuzz::Verdict{"premium"};
}

auto named(const Ints& v) -> fuzz::Verdict {
    const auto x = [&](std::size_t i) { return static_cast<double>(v.at(i)); };
    const double k1 = 60.0 + x(0);
    const double k2 = 90.0 + x(1);
    const double k3 = 120.0 + x(2);
    const double k4 = 150.0 + x(3);
    const double p = x(4);
    const double q = x(5);
    const double r = x(6);
    const double t = x(7);
    const double n = 1.0 + x(8);
    const auto bad = [](std::string which) { return fuzz::Verdict{std::move(which)}; };
#define IS(name, strategy, formula)                                  \
    if (!same(strategy, [&](double s) -> double { return formula; })) { \
        return bad(name);                                            \
    }
    IS("long_call", long_call(k1, p, n), n * (call(s, k1) - p))
    IS("long_put", long_put(k1, p, n), n * (put(s, k1) - p))
    IS("short_call", short_call(k1, p, n), n * (p - call(s, k1)))
    IS("short_put", short_put(k1, p, n), n * (p - put(s, k1)))
    IS("covered_call", covered_call(k2, k3, p, n), n * (s - k2 + p - call(s, k3)))
    IS("protective_put", protective_put(k2, k1, p, n), n * (s - k2 + put(s, k1) - p))
    IS("collar", collar(k2, k1, p, k3, q, n),
       n * (s - k2 + put(s, k1) - p - call(s, k3) + q))
    IS("bull_call_spread", bull_call_spread(k1, p, k2, q, n),
       n * (call(s, k1) - call(s, k2) - p + q))
    IS("bear_call_spread", bear_call_spread(k1, p, k2, q, n),
       n * (call(s, k2) - call(s, k1) + p - q))
    IS("bull_put_spread", bull_put_spread(k1, p, k2, q, n),
       n * (put(s, k1) - put(s, k2) - p + q))
    IS("bear_put_spread", bear_put_spread(k1, p, k2, q, n),
       n * (put(s, k2) - put(s, k1) + p - q))
    IS("long_straddle", long_straddle(k2, p, q, n), n * (std::abs(s - k2) - p - q))
    IS("short_straddle", short_straddle(k2, p, q, n), n * (p + q - std::abs(s - k2)))
    IS("long_strangle", long_strangle(k1, p, k3, q, n),
       n * (put(s, k1) + call(s, k3) - p - q))
    IS("short_strangle", short_strangle(k1, p, k3, q, n),
       n * (p + q - put(s, k1) - call(s, k3)))
    IS("strip", strip(k2, p, q, n), n * (call(s, k2) + 2.0 * put(s, k2) - p - 2.0 * q))
    IS("strap", strap(k2, p, q, n), n * (2.0 * call(s, k2) + put(s, k2) - 2.0 * p - q))
    IS("long_call_butterfly", long_call_butterfly(k1, p, k2, q, k3, r, n),
       n * (call(s, k1) - 2.0 * call(s, k2) + call(s, k3) - p + 2.0 * q - r))
    IS("short_call_butterfly", short_call_butterfly(k1, p, k2, q, k3, r, n),
       -n * (call(s, k1) - 2.0 * call(s, k2) + call(s, k3) - p + 2.0 * q - r))
    IS("iron_butterfly", iron_butterfly(k1, p, k2, q, r, k3, t, n),
       n * (put(s, k1) - put(s, k2) - call(s, k2) + call(s, k3) - p + q + r - t))
    IS("long_call_condor", long_call_condor(k1, p, k2, q, k3, r, k4, t, n),
       n * (call(s, k1) - call(s, k2) - call(s, k3) + call(s, k4) - p + q + r - t))
    IS("iron_condor", iron_condor(k1, p, k2, q, k3, r, k4, t, n),
       n * (put(s, k1) - put(s, k2) - call(s, k3) + call(s, k4) - p + q + r - t))
    // A box is worth the gap between its strikes whatever the price does.
    IS("box_spread", box_spread(k1, p, q, k2, r, t, n), n * (k2 - k1 - (p - r + t - q)))
    IS("risk_reversal", risk_reversal(k1, p, k3, q, n),
       n * (call(s, k3) - put(s, k1) - q + p))
    IS("ratio_call_spread", ratio_call_spread(k1, p, k2, q, 3.0, n),
       n * (call(s, k1) - 3.0 * call(s, k2) - p + 3.0 * q))
#undef IS
    return fuzz::pass();
}

// A call bought and a put sold at one strike is a forward: its Greeks need no model.
auto synthetic(double strike, double r, double q, double vol, double t) -> fuzz::Verdict {
    const OptionSpec market = OptionSpec{}
                                  .with_spot(100.0)
                                  .with_rate(r / 1000.0)
                                  .with_dividend(q / 1000.0)
                                  .with_volatility(0.05 + vol / 200.0)
                                  .with_expiry(t / 20.0);
    OptionStrategy s = OptionStrategy::create();
    std::ignore = s.add_call(strike, 1.0, 0.0).add_put(strike, -1.0, 0.0);
    const auto g = s.aggregate_greeks(market);
    const double dr = std::exp(-market.rate * market.time_to_expiry);
    const double dq = std::exp(-market.dividend_yield * market.time_to_expiry);
    return g && std::abs(g->price - (100.0 * dq - strike * dr)) <= 1e-8 &&
                   std::abs(g->delta - dq) <= 1e-9 && std::abs(g->gamma) <= 1e-9 &&
                   std::abs(g->vega) <= 1e-7 &&
                   std::abs(g->rho - strike * market.time_to_expiry * dr) <= 1e-7
               ? fuzz::pass()
               : fuzz::Verdict{"synthetic forward"};
}

}  // namespace

auto main() -> int {
    const auto reals = fuzz::one_of(std::vector<double>{
        0.0, 1.0, -1.0, 0.1, 50.0, 100.0, 110.0, 1e300, 1e-300,
        std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()});
    const auto legs = fuzz::vectors_of(fuzz::integers(-9, 9), 0, 20);
    const auto plain = fuzz::mapped(fuzz::integers(1, 200),
                                    [](std::int64_t v) { return static_cast<double>(v) / 2.0; });
    const auto shape = [](const OptionStrategy& s) {
        return std::tuple{s.size(), s.net_premium(), s.payoff_at(100.0)};
    };
    const auto one = [shape](auto build) {
        return [shape, build](double a, double b) { return shape(build(a, b)); };
    };

    return fuzz::Suite("fuzz: nimblecas.optstrat", 500)
        .function("long_call", one([](double a, double b) { return long_call(a, b); }), plain,
                  plain)
        .function("long_put", one([](double a, double b) { return long_put(a, b); }), plain,
                  plain)
        .function("short_call", one([](double a, double b) { return short_call(a, b); }), plain,
                  plain)
        .function("short_put", one([](double a, double b) { return short_put(a, b); }), plain,
                  plain)
        .function("covered_call",
                  one([](double a, double b) { return covered_call(a, b, 1.0); }), plain, plain)
        .function("protective_put",
                  one([](double a, double b) { return protective_put(a, b, 1.0); }), plain,
                  plain)
        .function("collar", one([](double a, double b) { return collar(a, b, 1.0, a, 2.0); }),
                  plain, plain)
        .function("bull_call_spread",
                  one([](double a, double b) { return bull_call_spread(a, 2.0, b, 1.0); }), plain,
                  plain)
        .function("bear_call_spread",
                  one([](double a, double b) { return bear_call_spread(a, 2.0, b, 1.0); }), plain,
                  plain)
        .function("bull_put_spread",
                  one([](double a, double b) { return bull_put_spread(a, 1.0, b, 2.0); }), plain,
                  plain)
        .function("bear_put_spread",
                  one([](double a, double b) { return bear_put_spread(a, 1.0, b, 2.0); }), plain,
                  plain)
        .function("long_straddle",
                  one([](double a, double b) { return long_straddle(a, b, b); }), plain, plain)
        .function("short_straddle",
                  one([](double a, double b) { return short_straddle(a, b, b); }), plain, plain)
        .function("long_strangle",
                  one([](double a, double b) { return long_strangle(a, 1.0, b, 1.0); }), plain,
                  plain)
        .function("short_strangle",
                  one([](double a, double b) { return short_strangle(a, 1.0, b, 1.0); }), plain,
                  plain)
        .function("strip", one([](double a, double b) { return strip(a, b, b); }), plain, plain)
        .function("strap", one([](double a, double b) { return strap(a, b, b); }), plain, plain)
        .function("long_call_butterfly",
                  one([](double a, double b) {
                      return long_call_butterfly(a, 3.0, b, 2.0, a + b, 1.0);
                  }),
                  plain, plain)
        .function("short_call_butterfly",
                  one([](double a, double b) {
                      return short_call_butterfly(a, 3.0, b, 2.0, a + b, 1.0);
                  }),
                  plain, plain)
        .function("iron_butterfly",
                  one([](double a, double b) {
                      return iron_butterfly(a, 1.0, b, 2.0, 2.0, a + b, 1.0);
                  }),
                  plain, plain)
        .function("long_call_condor",
                  one([](double a, double b) {
                      return long_call_condor(a, 4.0, b, 3.0, a + b, 2.0, 2.0 * b, 1.0);
                  }),
                  plain, plain)
        .function("iron_condor",
                  one([](double a, double b) {
                      return iron_condor(a, 1.0, b, 2.0, a + b, 2.0, 2.0 * b, 1.0);
                  }),
                  plain, plain)
        .function("box_spread",
                  one([](double a, double b) { return box_spread(a, 3.0, 1.0, b, 1.0, 3.0); }),
                  plain, plain)
        .function("risk_reversal",
                  one([](double a, double b) { return risk_reversal(a, 1.0, b, 1.0); }), plain,
                  plain)
        .function("ratio_call_spread",
                  one([](double a, double b) { return ratio_call_spread(a, 3.0, b, 1.0); }),
                  plain, plain)
        .function("StrategyLeg::terminal_value",
                  [](double a) {
                      return StrategyLeg{LegKind::put, 100.0, 1.0, 0.0}.terminal_value(a);
                  },
                  plain)
        .function("StrategyLeg::cost",
                  [](double a) { return StrategyLeg{LegKind::call, 1.0, 2.0, a}.cost(); }, plain)
        .function("StrategyLeg::pnl_at",
                  [](double a) { return StrategyLeg{LegKind::call, 50.0, 2.0, 1.0}.pnl_at(a); },
                  plain)
        .function("StrategyLeg::slope_above",
                  [](double a) { return StrategyLeg{LegKind::underlying, a}.slope_above(); },
                  plain)
        .function("StrategyLeg::with_quantity",
                  [](double a) { return StrategyLeg{}.with_quantity(a).quantity; }, plain)
        .function("StrategyLeg::with_premium",
                  [](double a) { return StrategyLeg{}.with_premium(a).premium; }, plain)
        .function("OptionStrategy::create",
                  [shape](double) { return shape(OptionStrategy::create()); }, plain)
        .function("OptionStrategy::with_leg",
                  [shape](double a) {
                      OptionStrategy s = OptionStrategy::create();
                      return shape(s.with_leg(StrategyLeg{LegKind::call, a}));
                  },
                  plain)
        .function("OptionStrategy::add_call",
                  [shape](double a) {
                      OptionStrategy s = OptionStrategy::create();
                      return shape(s.add_call(a, 1.0, 1.0));
                  },
                  plain)
        .function("OptionStrategy::add_put",
                  [shape](double a) {
                      OptionStrategy s = OptionStrategy::create();
                      return shape(s.add_put(a, 1.0, 1.0));
                  },
                  plain)
        .function("OptionStrategy::add_underlying",
                  [shape](double a) {
                      OptionStrategy s = OptionStrategy::create();
                      return shape(s.add_underlying(1.0, a));
                  },
                  plain)
        .function("OptionStrategy::legs", [](double a) { return long_call(a, 1.0).legs().size(); },
                  plain)
        .function("OptionStrategy::size", [](double a) { return long_call(a, 1.0).size(); },
                  plain)
        .function("OptionStrategy::payoff_at",
                  [](double a) { return long_call(50.0, 1.0).payoff_at(a); }, plain)
        .function("OptionStrategy::net_premium",
                  [](double a) { return long_call(50.0, a).net_premium(); }, plain)
        .function("OptionStrategy::pnl_at",
                  [](double a) { return long_call(50.0, 1.0).pnl_at(a); }, plain)
        .function("OptionStrategy::analytics",
                  [](double k, double n, double p) {
                      const StrategyAnalytics a = long_call(k, p, n).analytics();
                      return std::tuple{a.unbounded_profit, a.unbounded_loss, a.breakevens.size()};
                  },
                  reals, reals, reals)
        .function("OptionStrategy::aggregate_greeks",
                  [](double spot, double k, double n) {
                      OptionStrategy s = long_call(k, 1.0, n);
                      std::ignore = s.add_underlying(1.0, 100.0);
                      return s.aggregate_greeks(OptionSpec{}.with_spot(spot))
                          .transform([](const Greeks& g) {
                              return std::vector<double>{g.price, g.delta, g.gamma, g.vega,
                                                         g.theta, g.rho};
                          });
                  },
                  reals, reals, reals)
        .law("figures", figures, legs, fuzz::integers(0, 2))
        .law("named", named, fuzz::vectors_of(fuzz::integers(0, 20), 9, 9))
        .law("synthetic", synthetic, plain, plain, plain, plain, plain)
        .run();
}
