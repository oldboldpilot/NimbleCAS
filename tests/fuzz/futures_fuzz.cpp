// Fuzz tests for nimblecas.futures.
// @author Olumuyiwa Oluwasanmi
//
// Carry relations inverted, the P&L of a strategy as the sum of its legs, and the profile
// against the P&L it describes.

import std;
import nimblecas.core;
import nimblecas.futures;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::futures;

namespace {

[[nodiscard]] auto close(double a, double b) -> bool {
    return std::abs(a - b) <= 1e-9 * (1.0 + std::abs(a) + std::abs(b));
}

auto carry(double spot, double a, double b, double c, double y, double time) -> fuzz::Verdict {
    const double t = time / 20.0;
    const FuturesSpec spec = FuturesSpec{}
                                 .with_spot(spot)
                                 .with_rate(a / 1000.0)
                                 .with_dividend(b / 1000.0)
                                 .with_storage(c / 1000.0)
                                 .with_convenience(y / 1000.0)
                                 .with_expiry(t);
    const auto f = forward_price(spec);
    const auto g = futures_price(spec);
    if (!f || !g || *f != *g || !close(*f, spot * std::exp((a - b + c - y) / 1000.0 * t))) {
        return "forward price";
    }
    const auto carried = implied_cost_of_carry(spot, *f, t);
    const auto yield = implied_convenience_yield(spec, *f);
    const auto value = forward_contract_value(spec, spot);
    if (!carried || !close(*carried, spec.carry_rate()) || !yield || !close(*yield, y / 1000.0) ||
        !value || !close(*value, (*f - spot) * std::exp(-a / 1000.0 * t))) {
        return "implied figures";
    }
    const MarketState state = market_state(spot, *f);
    const double gap = basis(spot, *f);
    return (state == MarketState::contango) == (gap < 0.0) &&
                   (state == MarketState::backwardation) == (gap > 0.0)
               ? fuzz::pass()
               : fuzz::Verdict{"market state"};
}

auto profiles(const std::vector<std::int64_t>& v) -> fuzz::Verdict {
    FuturesStrategy s = FuturesStrategy::create();
    std::vector<double> at;
    double net = 0.0;
    double total = 0.0;
    double sum = 0.0;
    const double price = 100.0;
    for (std::size_t i = 0; i + 1 < v.size(); i += 2) {
        // Quantities in tenths, so that matched books leave rounding behind.
        const double q = static_cast<double>(v.at(i)) / 10.0;
        const double entry = 100.0 + static_cast<double>(v.at(i + 1));
        std::ignore = s.with_leg(FuturesLeg{}.with_entry(entry).with_quantity(q).with_contract_size(1.0));  // the builder adds to itself
        at.push_back(price);
        total += q * (price - entry);
        sum += -q * entry;
        net += static_cast<double>(v.at(i));
    }
    const auto p = s.pnl_at(at);
    const StrategyProfile prof = s.profile();
    if (!p || !close(*p, total) || !close(s.pnl_at_uniform(price), total)) {
        return "pnl";
    }
    if (net == 0.0) {
        return !prof.unbounded_profit && !prof.unbounded_loss && !prof.breakeven &&
                       std::abs(prof.locked_pnl - sum) <= 1e-9
                   ? fuzz::pass()
                   : fuzz::Verdict{"a matched book"};
    }
    return prof.unbounded_profit && prof.unbounded_loss && prof.breakeven &&
                   std::abs(s.pnl_at_uniform(*prof.breakeven)) <= 1e-6
               ? fuzz::pass()
               : fuzz::Verdict{"an open book"};
}

auto named(double a, double b, double q, double size, double at) -> fuzz::Verdict {
    const double near_ = q * size * (at - a);
    const double far_ = q * size * (at - b);
    const auto is = [&](const FuturesStrategy& s, double want) {
        return close(s.pnl_at_uniform(at), want);
    };
    return is(long_futures("x", a, q, size), near_) && is(short_futures("x", a, q, size), -near_) &&
                   is(long_hedge("x", a, q, size), near_) &&
                   is(short_hedge("x", a, q, size), -near_) &&
                   is(calendar_spread("n", a, "f", b, q, size), near_ - far_) &&
                   is(cash_and_carry("s", a, "f", b, q, size), near_ - far_) &&
                   is(inter_commodity_spread("l", a, q, "s", b, q, size), near_ - far_)
               ? fuzz::pass()
               : fuzz::Verdict{"a named strategy"};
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
    const auto words = fuzz::one_of(std::vector<double>{0.0, 1.0, -1.0, 2.5});
    const auto spec = [](double s, double r, double t) {
        return FuturesSpec{}.with_spot(s).with_rate(r).with_expiry(t);
    };
    const auto shape = [](const FuturesStrategy& s) {
        return std::tuple{s.size(), s.net_quantity(), s.notional()};
    };
    const auto book = [](double a, double b) {
        return calendar_spread("n", a, "f", b);
    };

    return fuzz::Suite("fuzz: nimblecas.futures", 500)
        .function("forward_price",
                  [spec](double a, double b, double c) { return forward_price(spec(a, b, c)); },
                  any, any, any)
        .function("futures_price",
                  [spec](double a, double b, double c) { return futures_price(spec(a, b, c)); },
                  any, any, any)
        .function("forward_price_discrete_income",
                  [](double a, double b, double c, double d) {
                      return forward_price_discrete_income(a, b, c, d);
                  },
                  any, any, any, any)
        .function("basis", [](double a, double b) { return basis(a, b); }, plain, plain)
        .function("market_state",
                  [](double a, double b) { return static_cast<int>(market_state(a, b)); }, any,
                  any)
        .function("implied_cost_of_carry",
                  [](double a, double b, double c) { return implied_cost_of_carry(a, b, c); }, any,
                  any, any)
        .function("implied_convenience_yield",
                  [spec](double a, double b, double c, double d) {
                      return implied_convenience_yield(spec(a, b, c), d);
                  },
                  any, any, any, any)
        .function("forward_contract_value",
                  [spec](double a, double b, double c, double d) {
                      return forward_contract_value(spec(a, b, c), d);
                  },
                  any, any, any, any)
        .function("mark_to_market_pnl",
                  [](double a, double b, double c, double d) {
                      return mark_to_market_pnl(a, b, c, d);
                  },
                  plain, plain, plain, words)
        .function("notional_value",
                  [](double a, double b, double c) { return notional_value(a, b, c); }, plain,
                  plain, words)
        .function("tick_value", [](double a, double b) { return tick_value(a, b); }, plain, plain)
        .function("long_futures",
                  [shape](double a) { return shape(long_futures("x", a)); }, plain)
        .function("short_futures",
                  [shape](double a) { return shape(short_futures("x", a)); }, plain)
        .function("calendar_spread",
                  [shape, book](double a, double b) { return shape(book(a, b)); }, plain, plain)
        .function("inter_commodity_spread",
                  [shape](double a, double b) {
                      return shape(inter_commodity_spread("l", a, 2.0, "s", b, 3.0));
                  },
                  plain, plain)
        .function("short_hedge",
                  [shape](double a) { return shape(short_hedge("x", a, 4.0)); }, plain)
        .function("long_hedge", [shape](double a) { return shape(long_hedge("x", a, 4.0)); },
                  plain)
        .function("cash_and_carry",
                  [shape](double a, double b) { return shape(cash_and_carry("s", a, "f", b)); },
                  plain, plain)
        .function("FuturesSpec::carry_rate",
                  [](double a) { return FuturesSpec{}.with_rate(a).carry_rate(); }, plain)
        .function("FuturesSpec::with_spot",
                  [](double a) { return FuturesSpec{}.with_spot(a).spot; }, plain)
        .function("FuturesSpec::with_rate",
                  [](double a) { return FuturesSpec{}.with_rate(a).rate; }, plain)
        .function("FuturesSpec::with_dividend",
                  [](double a) { return FuturesSpec{}.with_dividend(a).dividend_yield; }, plain)
        .function("FuturesSpec::with_storage",
                  [](double a) { return FuturesSpec{}.with_storage(a).storage_cost; }, plain)
        .function("FuturesSpec::with_convenience",
                  [](double a) { return FuturesSpec{}.with_convenience(a).convenience_yield; },
                  plain)
        .function("FuturesSpec::with_expiry",
                  [](double a) { return FuturesSpec{}.with_expiry(a).time_to_expiry; }, plain)
        .function("FuturesSpec::with_contract_size",
                  [](double a) { return FuturesSpec{}.with_contract_size(a).contract_size; },
                  plain)
        .function("FuturesSpec::with_tick_size",
                  [](double a) { return FuturesSpec{}.with_tick_size(a).tick_size; }, plain)
        .function("FuturesLeg::pnl_at",
                  [](double a) { return FuturesLeg{}.pnl_at(a); }, plain)
        .function("FuturesLeg::notional",
                  [](double a) { return FuturesLeg{}.with_entry(a).notional(); }, plain)
        .function("FuturesLeg::with_label",
                  [](double a) { return FuturesLeg{}.with_label(std::format("{}", a)).label; },
                  plain)
        .function("FuturesLeg::with_entry",
                  [](double a) { return FuturesLeg{}.with_entry(a).entry_price; }, plain)
        .function("FuturesLeg::with_quantity",
                  [](double a) { return FuturesLeg{}.with_quantity(a).quantity; }, plain)
        .function("FuturesLeg::with_contract_size",
                  [](double a) { return FuturesLeg{}.with_contract_size(a).contract_size; },
                  plain)
        .function("FuturesLeg::with_tick_size",
                  [](double a) { return FuturesLeg{}.with_tick_size(a).tick_size; }, plain)
        .function("FuturesStrategy::create",
                  [shape](double) { return shape(FuturesStrategy::create()); }, plain)
        .function("FuturesStrategy::with_leg",
                  [shape](double a) {
                      FuturesStrategy s = FuturesStrategy::create();
                      return shape(s.with_leg(FuturesLeg{}.with_entry(a)));
                  },
                  plain)
        .function("FuturesStrategy::legs",
                  [book](double a) { return book(a, a).legs().size(); }, plain)
        .function("FuturesStrategy::size", [book](double a) { return book(a, a).size(); }, plain)
        .function("FuturesStrategy::pnl_at",
                  [book](double a, const std::vector<double>& p) { return book(a, a).pnl_at(p); },
                  plain, fuzz::vectors_of(any, 1, 3))
        .function("FuturesStrategy::pnl_at_uniform",
                  [book](double a) { return book(a, a + 1.0).pnl_at_uniform(a); }, plain)
        .function("FuturesStrategy::net_quantity",
                  [book](double a) { return book(a, a).net_quantity(); }, plain)
        .function("FuturesStrategy::notional",
                  [book](double a) { return book(a, a).notional(); }, plain)
        .function("FuturesStrategy::profile",
                  [book](double a) { return book(a, a + 1.0).profile().locked_pnl; }, plain)
        .law("carry", carry, plain, plain, plain, plain, plain, plain)
        .law("profiles", profiles, fuzz::vectors_of(fuzz::integers(-9, 9), 2, 10))
        .law("named", named, plain, plain, plain, plain, plain)
        .run();
}
