// Implementation of nimblecas.futures.
// @author Olumuyiwa Oluwasanmi

module nimblecas.futures;

import std;
import nimblecas.core;

namespace nimblecas::futures {

namespace {
[[nodiscard]] auto finite_result(double value) -> Result<double> {
    if (std::isnan(value)) { return make_error<double>(MathError::domain_error); }
    if (std::isinf(value)) { return make_error<double>(MathError::overflow); }
    return value;
}
}  // namespace

auto forward_price(const FuturesSpec& spec) -> Result<double> {
    if (!(spec.spot > 0.0) || !(spec.time_to_expiry >= 0.0) || !std::isfinite(spec.spot) ||
        !std::isfinite(spec.time_to_expiry) || !std::isfinite(spec.carry_rate())) {
        return make_error<double>(MathError::domain_error);
    }
    return finite_result(spec.spot * std::exp(spec.carry_rate() * spec.time_to_expiry));
}

auto futures_price(const FuturesSpec& spec) -> Result<double> { return forward_price(spec); }

auto forward_price_discrete_income(double spot, double pv_income, double rate, double time)
    -> Result<double> {
    if (!(time >= 0.0) || !(spot - pv_income > 0.0) || !std::isfinite(spot - pv_income) ||
        !std::isfinite(rate) || !std::isfinite(time)) {
        return make_error<double>(MathError::domain_error);
    }
    return finite_result((spot - pv_income) * std::exp(rate * time));
}

auto basis(double spot, double futures) noexcept -> double { return spot - futures; }

auto market_state(double spot, double futures) noexcept -> MarketState {
    if (futures > spot) { return MarketState::contango; }
    if (futures < spot) { return MarketState::backwardation; }
    return MarketState::flat;
}

auto implied_cost_of_carry(double spot, double futures, double time) -> Result<double> {
    if (!(spot > 0.0) || !(futures > 0.0) || !(time > 0.0) || !std::isfinite(spot) ||
        !std::isfinite(futures) || !std::isfinite(time)) {
        return make_error<double>(MathError::domain_error);
    }
    // A difference of logarithms: the quotient of two prices can overflow where this cannot.
    return finite_result((std::log(futures) - std::log(spot)) / time);
}

auto implied_convenience_yield(const FuturesSpec& spec, double market_futures) -> Result<double> {
    // From F = S·e^{(r − q + u − y)T}: y = r − q + u − ln(F/S)/T.
    auto b = implied_cost_of_carry(spec.spot, market_futures, spec.time_to_expiry);
    if (!b) { return make_error<double>(b.error()); }
    return finite_result(spec.rate - spec.dividend_yield + spec.storage_cost - *b);
}

auto forward_contract_value(const FuturesSpec& spec, double delivery_price) -> Result<double> {
    auto f = forward_price(spec);
    if (!f) { return make_error<double>(f.error()); }
    return finite_result((*f - delivery_price) * std::exp(-spec.rate * spec.time_to_expiry));
}

auto mark_to_market_pnl(double entry_price, double current_price, double contract_size,
                        double quantity) noexcept -> double {
    return quantity * contract_size * (current_price - entry_price);
}

auto notional_value(double price, double contract_size, double quantity) noexcept -> double {
    return price * contract_size * std::abs(quantity);
}

auto tick_value(double tick_size, double contract_size) noexcept -> double {
    return tick_size * contract_size;
}

// --- FuturesStrategy --------------------------------------------------------

auto FuturesStrategy::pnl_at(std::span<const double> settlement_prices) const -> Result<double> {
    if (settlement_prices.size() != legs_.size()) { return make_error<double>(MathError::domain_error); }
    double total = 0.0;
    for (std::size_t i = 0; i < legs_.size(); ++i) { total += legs_[i].pnl_at(settlement_prices[i]); }
    return finite_result(total);
}

auto FuturesStrategy::pnl_at_uniform(double p) const noexcept -> double {
    double total = 0.0;
    for (const auto& leg : legs_) { total += leg.pnl_at(p); }
    return total;
}

auto FuturesStrategy::net_quantity() const noexcept -> double {
    double net = 0.0;
    for (const auto& leg : legs_) { net += leg.quantity * leg.contract_size; }
    return net;
}

auto FuturesStrategy::notional() const noexcept -> double {
    double total = 0.0;
    for (const auto& leg : legs_) { total += leg.notional(); }
    return total;
}

auto FuturesStrategy::profile() const -> StrategyProfile {
    StrategyProfile prof{};
    prof.net_quantity = net_quantity();
    // Under the single-price interpretation, P&L(p) = net_quantity·p − Σ qᵢ·cᵢ·entryᵢ, a
    // straight line. Non-zero slope -> unbounded both ways, with a breakeven at the root.
    // Zero slope -> a flat P&L (a pure spread with matched exposure): the constant is both
    // the max profit and max loss, and there is no single breakeven price.
    double intercept = 0.0;  // P&L at p == 0
    for (const auto& leg : legs_) { intercept += leg.quantity * leg.contract_size * (0.0 - leg.entry_price); }
    // 0.1 + 0.2 - 0.3 contracts is matched: what is left of the sum is rounding.
    double gross = 0.0;
    for (const auto& leg : legs_) { gross += std::abs(leg.quantity * leg.contract_size); }
    const double rounding = 4.0 * static_cast<double>(legs_.size()) *
                            std::numeric_limits<double>::epsilon() * gross;
    if (std::abs(prof.net_quantity) <= rounding) { prof.net_quantity = 0.0; }
    if (prof.net_quantity != 0.0) {
        prof.unbounded_profit = true;
        prof.unbounded_loss = true;
        prof.breakeven = -intercept / prof.net_quantity;  // P&L(p*) == 0
    } else {
        // Matched spread: P&L is the constant `intercept` (the locked convergence spread).
        // Split it into the profit/loss fields so max_profit >= 0 >= max_loss holds.
        prof.unbounded_profit = false;
        prof.unbounded_loss = false;
        prof.locked_pnl = intercept;
        prof.max_profit = std::max(intercept, 0.0);
        prof.max_loss = std::min(intercept, 0.0);
    }
    return prof;
}

// --- Named builders ---------------------------------------------------------

namespace {
[[nodiscard]] auto leg(std::string label, double entry, double qty, double size, double tick)
    -> FuturesLeg {
    return FuturesLeg{std::move(label), entry, qty, size, tick};
}
}  // namespace

auto long_futures(std::string label, double entry, double quantity, double contract_size,
                  double tick_size) -> FuturesStrategy {
    return FuturesStrategy::create().with_leg(leg(std::move(label), entry, quantity, contract_size, tick_size));
}

auto short_futures(std::string label, double entry, double quantity, double contract_size,
                   double tick_size) -> FuturesStrategy {
    return FuturesStrategy::create().with_leg(leg(std::move(label), entry, -quantity, contract_size, tick_size));
}

auto calendar_spread(std::string near_label, double near_entry, std::string far_label,
                     double far_entry, double quantity, double contract_size) -> FuturesStrategy {
    return FuturesStrategy::create()
        .with_leg(leg(std::move(near_label), near_entry, quantity, contract_size, 0.0))
        .with_leg(leg(std::move(far_label), far_entry, -quantity, contract_size, 0.0));
}

auto inter_commodity_spread(std::string long_label, double long_entry, double long_qty,
                            std::string short_label, double short_entry, double short_qty,
                            double contract_size) -> FuturesStrategy {
    return FuturesStrategy::create()
        .with_leg(leg(std::move(long_label), long_entry, long_qty, contract_size, 0.0))
        .with_leg(leg(std::move(short_label), short_entry, -short_qty, contract_size, 0.0));
}

auto short_hedge(std::string futures_label, double futures_entry, double contracts,
                 double contract_size) -> FuturesStrategy {
    return FuturesStrategy::create().with_leg(leg(std::move(futures_label), futures_entry, -contracts, contract_size, 0.0));
}

auto long_hedge(std::string futures_label, double futures_entry, double contracts,
                double contract_size) -> FuturesStrategy {
    return FuturesStrategy::create().with_leg(leg(std::move(futures_label), futures_entry, contracts, contract_size, 0.0));
}

auto cash_and_carry(std::string spot_label, double spot_entry, std::string futures_label,
                    double futures_entry, double quantity, double contract_size) -> FuturesStrategy {
    // Long the cash leg, short the futures leg: the classic arbitrage that locks in the
    // basis. Both legs are modelled as futures-style linear positions so pnl_at can take
    // each leg's own settlement (spot converges to futures at delivery -> the locked basis).
    return FuturesStrategy::create()
        .with_leg(leg(std::move(spot_label), spot_entry, quantity, contract_size, 0.0))
        .with_leg(leg(std::move(futures_label), futures_entry, -quantity, contract_size, 0.0));
}

}  // namespace nimblecas::futures
