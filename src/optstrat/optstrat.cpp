// Implementation of nimblecas.optstrat.
// @author Olumuyiwa Oluwasanmi

module nimblecas.optstrat;

import std;
import nimblecas.core;
import nimblecas.pricing;

namespace nimblecas::optstrat {

auto OptionStrategy::payoff_at(double s) const noexcept -> double {
    // FP-contraction is disabled here so the per-leg accumulation is a sequence of
    // separately-rounded IEEE-754 doubles (no fused multiply-add). This makes payoff_at
    // the exact bit-for-bit reference for the nimblecas.gpu strategy-sweep kernels, which
    // deliberately use the non-contracted __dmul_rn/__dadd_rn intrinsics — pinning both
    // sides to the same rounding sequence guarantees GPU==CPU regardless of the compiler's
    // default contraction (Rule 55 FP-parity discipline). Representable integer P&L values
    // (the analytics oracle) are unaffected.
#pragma clang fp contract(off)
    double total = 0.0;
    for (const auto& leg : legs_) { total += leg.quantity * leg.terminal_value(s); }
    return total;
}

auto OptionStrategy::net_premium() const noexcept -> double {
    // Non-contracted for the same GPU bit-for-bit parity reason as payoff_at above.
#pragma clang fp contract(off)
    double total = 0.0;
    for (const auto& leg : legs_) { total += leg.cost(); }
    return total;
}

auto OptionStrategy::analytics() const -> StrategyAnalytics {
    StrategyAnalytics a{};
    a.net_premium = net_premium();
    const bool usable = std::ranges::all_of(legs_, [](const StrategyLeg& leg) {
        return std::isfinite(leg.strike) && std::isfinite(leg.quantity) &&
               std::isfinite(leg.premium);
    });
    if (!usable) {
        a.net_premium = a.max_profit = a.max_loss = std::numeric_limits<double>::quiet_NaN();
        return a;
    }

    // Collect the distinct option strikes — the only kinks of the piecewise-linear P&L.
    std::vector<double> knots;
    knots.reserve(legs_.size() + 1);
    for (const auto& leg : legs_) {
        if (leg.kind != LegKind::underlying) { knots.push_back(leg.strike); }
    }
    std::ranges::sort(knots);
    knots.erase(std::ranges::unique(knots).begin(), knots.end());

    // Evaluation abscissae: 0 (the left boundary; s >= 0) plus every strike. The P&L is
    // linear between consecutive abscissae and on the ray beyond the largest strike.
    std::vector<double> xs;
    xs.reserve(knots.size() + 1);
    xs.push_back(0.0);
    for (const double k : knots) {
        if (k > 0.0) { xs.push_back(k); }
    }
    std::ranges::sort(xs);
    xs.erase(std::ranges::unique(xs).begin(), xs.end());

    // Slope of total P&L for s ABOVE every strike (all calls & underlying legs count +q).
    double right_slope = 0.0;
    for (const auto& leg : legs_) { right_slope += leg.quantity * leg.slope_above(); }

    // P&L at each abscissa.
    std::vector<double> ys;
    ys.reserve(xs.size());
    for (const double x : xs) { ys.push_back(pnl_at(x)); }

    // What counts as zero is relative to the sizes that were added: a lot count and a money
    // amount have units of their own.
    double lots = 0.0;
    double money = 0.0;
    for (const auto& leg : legs_) {
        lots += std::abs(leg.quantity);
        money += std::abs(leg.quantity) * (std::abs(leg.strike) + std::abs(leg.premium));
    }
    const double slope_noise = 1e-12 * lots;
    const double value_noise = 1e-12 * money;
    // Extrema: attained at abscissae, plus ±infinity along the right ray by its slope sign.
    a.max_profit = *std::ranges::max_element(ys);
    a.max_loss = *std::ranges::min_element(ys);
    if (right_slope > slope_noise) { a.unbounded_profit = true; }
    else if (right_slope < -slope_noise) { a.unbounded_loss = true; }
    // (No unbounded LEFT side: s is floored at 0, and ys[0] == pnl_at(0) captures it.)

    // Breakevens: exact roots of the piecewise-linear P&L.
    const auto push_be = [&](double s) {
        if (std::ranges::none_of(a.breakevens, [&](double e) { return std::abs(e - s) <= 1e-9 * std::max(std::abs(e), std::abs(s)); })) {
            a.breakevens.push_back(s);
        }
    };
    for (std::size_t i = 0; i + 1 < xs.size(); ++i) {
        const double y0 = ys[i];
        const double y1 = ys[i + 1];
        if (std::abs(y0) <= value_noise) { push_be(xs[i]); }
        if ((y0 < -value_noise && y1 > value_noise) || (y0 > value_noise && y1 < -value_noise)) {  // strict sign change -> interior root
            push_be(xs[i] + (xs[i + 1] - xs[i]) * (-y0) / (y1 - y0));
        }
    }
    // Last abscissa itself, and the right ray beyond it.
    const double xr = xs.back();
    const double yr = ys.back();
    if (std::abs(yr) <= value_noise) { push_be(xr); }
    if (std::abs(right_slope) > slope_noise) {
        const double root = xr - yr / right_slope;      // pnl(xr) + slope*(s-xr) == 0
        if (root > xr && std::abs(yr) > value_noise) { push_be(root); }
    }
    std::ranges::sort(a.breakevens);
    return a;
}

auto OptionStrategy::aggregate_greeks(const OptionSpec& market) const -> Result<Greeks> {
    if (!std::isfinite(market.spot) || !(market.spot > 0.0)) {
        return make_error<Greeks>(MathError::domain_error);
    }
    Greeks agg{};
    for (const auto& leg : legs_) {
        if (leg.kind == LegKind::underlying) {
            agg.price += leg.quantity * market.spot;   // mark the underlying at spot
            agg.delta += leg.quantity;                 // delta of the underlying is 1
            continue;
        }
        const auto spec = market.with_strike(leg.strike)
                              .with_type(leg.kind == LegKind::call ? OptionType::call : OptionType::put);
        auto g = pricing::black_scholes_greeks(spec);
        if (!g) { return make_error<Greeks>(g.error()); }
        agg.price += leg.quantity * g->price;
        agg.delta += leg.quantity * g->delta;
        agg.gamma += leg.quantity * g->gamma;
        agg.vega  += leg.quantity * g->vega;
        agg.theta += leg.quantity * g->theta;
        agg.rho   += leg.quantity * g->rho;
    }
    for (const double v : {agg.price, agg.delta, agg.gamma, agg.vega, agg.theta, agg.rho}) {
        if (!std::isfinite(v)) { return make_error<Greeks>(MathError::domain_error); }
    }
    return agg;
}

// --- Named builders ---------------------------------------------------------

auto long_call(double strike, double premium, double lots) -> OptionStrategy {
    return OptionStrategy::create().add_call(strike, lots, premium);
}
auto long_put(double strike, double premium, double lots) -> OptionStrategy {
    return OptionStrategy::create().add_put(strike, lots, premium);
}
auto short_call(double strike, double premium, double lots) -> OptionStrategy {
    return OptionStrategy::create().add_call(strike, -lots, premium);
}
auto short_put(double strike, double premium, double lots) -> OptionStrategy {
    return OptionStrategy::create().add_put(strike, -lots, premium);
}

auto covered_call(double spot_entry, double call_strike, double call_premium, double lots)
    -> OptionStrategy {
    return OptionStrategy::create().add_underlying(lots, spot_entry).add_call(call_strike, -lots, call_premium);
}
auto protective_put(double spot_entry, double put_strike, double put_premium, double lots)
    -> OptionStrategy {
    return OptionStrategy::create().add_underlying(lots, spot_entry).add_put(put_strike, lots, put_premium);
}
auto collar(double spot_entry, double put_strike, double put_premium, double call_strike,
            double call_premium, double lots) -> OptionStrategy {
    return OptionStrategy::create()
        .add_underlying(lots, spot_entry)
        .add_put(put_strike, lots, put_premium)
        .add_call(call_strike, -lots, call_premium);
}

auto bull_call_spread(double lo_strike, double lo_premium, double hi_strike, double hi_premium,
                      double lots) -> OptionStrategy {
    return OptionStrategy::create().add_call(lo_strike, lots, lo_premium).add_call(hi_strike, -lots, hi_premium);
}
auto bear_call_spread(double lo_strike, double lo_premium, double hi_strike, double hi_premium,
                      double lots) -> OptionStrategy {
    return OptionStrategy::create().add_call(lo_strike, -lots, lo_premium).add_call(hi_strike, lots, hi_premium);
}
auto bull_put_spread(double lo_strike, double lo_premium, double hi_strike, double hi_premium,
                     double lots) -> OptionStrategy {
    return OptionStrategy::create().add_put(lo_strike, lots, lo_premium).add_put(hi_strike, -lots, hi_premium);
}
auto bear_put_spread(double lo_strike, double lo_premium, double hi_strike, double hi_premium,
                     double lots) -> OptionStrategy {
    return OptionStrategy::create().add_put(lo_strike, -lots, lo_premium).add_put(hi_strike, lots, hi_premium);
}

auto long_straddle(double strike, double call_premium, double put_premium, double lots)
    -> OptionStrategy {
    return OptionStrategy::create().add_call(strike, lots, call_premium).add_put(strike, lots, put_premium);
}
auto short_straddle(double strike, double call_premium, double put_premium, double lots)
    -> OptionStrategy {
    return OptionStrategy::create().add_call(strike, -lots, call_premium).add_put(strike, -lots, put_premium);
}
auto long_strangle(double put_strike, double put_premium, double call_strike, double call_premium,
                   double lots) -> OptionStrategy {
    return OptionStrategy::create().add_put(put_strike, lots, put_premium).add_call(call_strike, lots, call_premium);
}
auto short_strangle(double put_strike, double put_premium, double call_strike, double call_premium,
                    double lots) -> OptionStrategy {
    return OptionStrategy::create().add_put(put_strike, -lots, put_premium).add_call(call_strike, -lots, call_premium);
}
auto strip(double strike, double call_premium, double put_premium, double lots) -> OptionStrategy {
    return OptionStrategy::create().add_call(strike, lots, call_premium).add_put(strike, 2.0 * lots, put_premium);
}
auto strap(double strike, double call_premium, double put_premium, double lots) -> OptionStrategy {
    return OptionStrategy::create().add_call(strike, 2.0 * lots, call_premium).add_put(strike, lots, put_premium);
}

auto long_call_butterfly(double lo, double lo_prem, double mid, double mid_prem, double hi,
                         double hi_prem, double lots) -> OptionStrategy {
    return OptionStrategy::create()
        .add_call(lo, lots, lo_prem)
        .add_call(mid, -2.0 * lots, mid_prem)
        .add_call(hi, lots, hi_prem);
}
auto short_call_butterfly(double lo, double lo_prem, double mid, double mid_prem, double hi,
                          double hi_prem, double lots) -> OptionStrategy {
    return OptionStrategy::create()
        .add_call(lo, -lots, lo_prem)
        .add_call(mid, 2.0 * lots, mid_prem)
        .add_call(hi, -lots, hi_prem);
}
auto iron_butterfly(double put_wing, double put_wing_prem, double body_strike, double body_put_prem,
                    double body_call_prem, double call_wing, double call_wing_prem, double lots)
    -> OptionStrategy {
    return OptionStrategy::create()
        .add_put(put_wing, lots, put_wing_prem)
        .add_put(body_strike, -lots, body_put_prem)
        .add_call(body_strike, -lots, body_call_prem)
        .add_call(call_wing, lots, call_wing_prem);
}
auto long_call_condor(double k1, double p1, double k2, double p2, double k3, double p3, double k4,
                      double p4, double lots) -> OptionStrategy {
    return OptionStrategy::create()
        .add_call(k1, lots, p1)
        .add_call(k2, -lots, p2)
        .add_call(k3, -lots, p3)
        .add_call(k4, lots, p4);
}
auto iron_condor(double k1, double p1, double k2, double p2, double k3, double p3, double k4,
                 double p4, double lots) -> OptionStrategy {
    return OptionStrategy::create()
        .add_put(k1, lots, p1)
        .add_put(k2, -lots, p2)
        .add_call(k3, -lots, p3)
        .add_call(k4, lots, p4);
}
auto box_spread(double lo_strike, double lo_call_prem, double lo_put_prem, double hi_strike,
                double hi_call_prem, double hi_put_prem, double lots) -> OptionStrategy {
    // Bull call spread (long lo call, short hi call) + bear put spread (short lo put, long hi put).
    return OptionStrategy::create()
        .add_call(lo_strike, lots, lo_call_prem)
        .add_call(hi_strike, -lots, hi_call_prem)
        .add_put(hi_strike, lots, hi_put_prem)
        .add_put(lo_strike, -lots, lo_put_prem);
}
auto risk_reversal(double put_strike, double put_premium, double call_strike, double call_premium,
                   double lots) -> OptionStrategy {
    return OptionStrategy::create().add_call(call_strike, lots, call_premium).add_put(put_strike, -lots, put_premium);
}
auto ratio_call_spread(double lo_strike, double lo_premium, double hi_strike, double hi_premium,
                       double ratio, double lots) -> OptionStrategy {
    return OptionStrategy::create().add_call(lo_strike, lots, lo_premium).add_call(hi_strike, -ratio * lots, hi_premium);
}

}  // namespace nimblecas::optstrat
