// Implementation of nimblecas.currency.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>  // assert is a macro, which import std does not have
#include <utility>

module nimblecas.currency;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigdecimal;

namespace nimblecas::currency {

auto RateTable::add(std::string base, std::string quote, const BigRational& rate,
                    bool add_reciprocal) -> Result<std::reference_wrapper<RateTable>> {
    if (rate.sign() <= 0) {
        return make_error<std::reference_wrapper<RateTable>>(MathError::domain_error);
    }
    adj_[base].emplace_back(quote, rate);
    if (add_reciprocal) {
        auto inv = rate.reciprocal();
        assert(inv.has_value() && "positive rate has a reciprocal");
        adj_[quote].emplace_back(base, *inv);
    }
    return std::ref(*this);
}

auto RateTable::direct_rate(std::string_view base, std::string_view quote) const
    -> std::optional<BigRational> {
    const auto it = adj_.find(std::string{base});
    if (it == adj_.end()) { return std::nullopt; }
    for (const auto& [to, rate] : it->second) {
        if (to == quote) { return rate; }
    }
    return std::nullopt;
}

auto RateTable::cross_rate(std::string_view base, std::string_view quote) const
    -> Result<BigRational> {
    const std::string from{base};
    const std::string to{quote};
    if (from == to) { return BigRational::from_int(1); }
    // BFS over currencies, accumulating the exact product of edge rates to each node. The
    // first time `to` is dequeued we have a shortest-hop path; deterministic because
    // neighbours are visited in insertion order and nodes are marked on first discovery.
    std::unordered_map<std::string, BigRational> product;
    std::deque<std::string> queue;
    product.emplace(from, BigRational::from_int(1));
    queue.push_back(from);
    while (!queue.empty()) {
        const std::string cur = queue.front();
        queue.pop_front();
        const BigRational cur_rate = product.at(cur);
        const auto it = adj_.find(cur);
        if (it == adj_.end()) { continue; }
        for (const auto& [next, rate] : it->second) {
            if (product.contains(next)) { continue; }
            BigRational next_rate = cur_rate.multiply(rate);
            if (next == to) { return next_rate; }
            product.emplace(next, std::move(next_rate));
            queue.push_back(next);
        }
    }
    return make_error<BigRational>(MathError::not_implemented);  // no route through the graph
}

auto RateTable::convert(const Money& amount, std::string_view to_code, std::int32_t scale,
                        Rounding mode) const -> Result<Money> {
    auto rate = cross_rate(amount.code(), to_code);
    if (!rate) { return make_error<Money>(rate.error()); }
    // A scale of magnitude S costs a 10^S integer (the bound BigDecimal's parser applies).
    if (scale > 1'000'000 || scale < -1'000'000) {
        return make_error<Money>(MathError::overflow);
    }
    const BigRational converted = amount.amount().to_bigrational().multiply(*rate);
    return Money::of(BigDecimal::from_bigrational(converted, scale, mode), std::string{to_code});
}

auto RateTable::triangular_product(std::string_view a, std::string_view b, std::string_view c) const
    -> Result<BigRational> {
    // Use the DIRECTLY QUOTED legs, not cross rates. Routing a missing leg through the graph
    // would collapse the cycle to a tautology (R(a->c)*R(c->a) == 1), silently masking real
    // arbitrage or fabricating a "no-arbitrage" verdict for a triangle that was never quoted.
    auto ab = direct_rate(a, b);
    auto bc = direct_rate(b, c);
    auto ca = direct_rate(c, a);
    if (!ab || !bc || !ca) { return make_error<BigRational>(MathError::not_implemented); }
    return ab->multiply(*bc).multiply(*ca);
}

auto RateTable::has_triangular_arbitrage(std::string_view a, std::string_view b, std::string_view c,
                                         const BigRational& tolerance) const -> Result<bool> {
    auto prod = triangular_product(a, b, c);
    if (!prod) { return make_error<bool>(prod.error()); }
    const BigRational deviation = prod->subtract(BigRational::from_int(1));
    // |deviation| > tolerance.
    const BigRational mag = deviation.sign() < 0 ? deviation.negate() : deviation;
    return mag > tolerance;
}

auto forward_rate(const BigRational& spot, const BigRational& rate_base,
                  const BigRational& rate_quote, const BigRational& year_fraction)
    -> Result<BigRational> {
    const BigRational one = BigRational::from_int(1);
    const BigRational base_leg = one.add(rate_base.multiply(year_fraction));
    if (base_leg.is_zero()) { return make_error<BigRational>(MathError::division_by_zero); }
    const BigRational quote_leg = one.add(rate_quote.multiply(year_fraction));
    return spot.multiply(quote_leg).divide(base_leg);
}

}  // namespace nimblecas::currency
