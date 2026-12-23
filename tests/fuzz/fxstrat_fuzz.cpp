// Fuzz tests for nimblecas.fxstrat.
// @author Olumuyiwa Oluwasanmi
//
// Put-call parity for Garman-Kohlhagen, the call against quadrature of its payoff, and the
// carry trade against its own breakeven.

import std;
import nimblecas.core;
import nimblecas.fxstrat;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::fxstrat;

namespace {

[[nodiscard]] auto close(double a, double b) -> bool {
    return std::abs(a - b) <= 1e-9 * (1.0 + std::abs(a) + std::abs(b));
}

// The discounted expectation of the payoff under the lognormal law, by Simpson's rule.
[[nodiscard]] auto integrated(double s, double k, double rd, double rf, double vol, double t)
    -> double {
    const double drift = std::log(s) + (rd - rf - 0.5 * vol * vol) * t;
    const double spread = vol * std::sqrt(t);
    const double from = std::max((std::log(k) - drift) / spread, -12.0);
    const double to = std::max(from, 12.0 + spread);
    constexpr int steps = 2000;
    const double h = (to - from) / steps;
    double sum = 0.0;
    for (int i = 0; i <= steps; ++i) {
        const double z = from + h * i;
        const double w = i == 0 || i == steps ? 1.0 : (i % 2 == 1 ? 4.0 : 2.0);
        sum += w * (std::exp(drift + spread * z) - k) * std::exp(-0.5 * z * z);
    }
    return std::exp(-rd * t) * sum * h / 3.0 / std::sqrt(2.0 * std::numbers::pi);
}

auto options(double spot, double strike, double a, double b, double v, double time)
    -> fuzz::Verdict {
    const double rd = a / 1000.0;
    const double rf = b / 1000.0;
    const double vol = 0.05 + v / 200.0;
    const double t = time / 20.0;
    const auto call = garman_kohlhagen(true, spot, strike, rd, rf, vol, t);
    const auto put = garman_kohlhagen(false, spot, strike, rd, rf, vol, t);
    const auto forward = cip_forward(spot, rd, rf, t);
    const auto points = forward_points(spot, rd, rf, t);
    const auto gap = covered_interest_arbitrage(spot, strike, rd, rf, t);
    if (!call || !put || !forward || !points || !gap) {
        return "refused";
    }
    if (std::abs((*call - *put) - std::exp(-rd * t) * (*forward - strike)) >
        1e-9 * (spot + strike)) {
        return "put-call parity";
    }
    if (!close(*points, *forward - spot) || !close(*gap, strike - *forward)) {
        return "forward figures";
    }
    const double want = integrated(spot, strike, rd, rf, vol, t);
    return std::abs(*call - want) <= 1e-6 * (spot + strike)
               ? fuzz::pass()
               : fuzz::Verdict{std::format("call {} integral {}", *call, want)};
}

auto carry(double n, double a, double b, double s, double time) -> fuzz::Verdict {
    const CarryTrade trade = CarryTrade{}
                                 .with_notional(n)
                                 .with_borrow(a / 1000.0)
                                 .with_invest(b / 1000.0)
                                 .with_spot(s)
                                 .with_time(time / 20.0);
    const double be = trade.breakeven_spot();
    const auto forward = cip_forward(s, a / 1000.0, b / 1000.0, time / 20.0);
    // The trade breaks even exactly at the covered forward.
    return forward && close(be, *forward) && std::abs(trade.pnl_at(be)) <= 1e-9 * n &&
                   close(trade.carry_rate(), (b - a) / 1000.0) && trade.pnl_at(be * 1.01) > 0.0
               ? fuzz::pass()
               : fuzz::Verdict{"carry"};
}

}  // namespace

auto main() -> int {
    constexpr double inf = std::numeric_limits<double>::infinity();
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    const auto any = fuzz::one_of(std::vector<double>{
        -inf, inf, nan, -1e300, 1e300, -100.0, -1.0, -0.5, 0.0, 1e-300, 0.05, 0.5, 1.0, 2.0,
        90.0, 100.0, 360.0, 1000.0});
    const auto plain = fuzz::mapped(fuzz::integers(1, 400),
                                    [](std::int64_t v) { return static_cast<double>(v) / 4.0; });
    const auto make = [](auto f) {
        return [f](double a, double b, double c, double d, double e) { return f(a, b, c, d, e); };
    };

    return fuzz::Suite("fuzz: nimblecas.fxstrat", 500)
        .function("garman_kohlhagen",
                  [](bool call, double s, double k, double rd, double vol, double t) {
                      return garman_kohlhagen(call, s, k, rd, 0.01, vol, t);
                  },
                  fuzz::one_of(std::vector<bool>{true, false}), any, any, any, any, any)
        .function("cip_forward",
                  [](double a, double b, double c, double d) { return cip_forward(a, b, c, d); },
                  any, any, any, any)
        .function("forward_points",
                  [](double a, double b, double c, double d) {
                      return forward_points(a, b, c, d);
                  },
                  any, any, any, any)
        .function("covered_interest_arbitrage",
                  make([](double a, double b, double c, double d, double e) {
                      return covered_interest_arbitrage(a, b, c, d, e);
                  }),
                  any, any, any, any, any)
        .function("CarryTrade::carry_rate",
                  [](double a) { return CarryTrade{}.with_invest(a).carry_rate(); }, plain)
        .function("CarryTrade::pnl_at",
                  [](double a) { return CarryTrade{}.pnl_at(a); }, plain)
        .function("CarryTrade::breakeven_spot",
                  [](double a) { return CarryTrade{}.with_spot(a).breakeven_spot(); }, plain)
        .function("CarryTrade::with_notional",
                  [](double a) { return CarryTrade{}.with_notional(a).notional; }, plain)
        .function("CarryTrade::with_borrow",
                  [](double a) { return CarryTrade{}.with_borrow(a).rate_borrow; }, plain)
        .function("CarryTrade::with_invest",
                  [](double a) { return CarryTrade{}.with_invest(a).rate_invest; }, plain)
        .function("CarryTrade::with_spot",
                  [](double a) { return CarryTrade{}.with_spot(a).spot_entry; }, plain)
        .function("CarryTrade::with_time",
                  [](double a) { return CarryTrade{}.with_time(a).time; }, plain)
        .law("options", options, plain, plain, plain, plain, plain, plain)
        .law("carry", carry, plain, plain, plain, plain, plain)
        .run();
}
