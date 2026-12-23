// Fuzz tests for nimblecas.currency (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Money is checked against BigRational sums. A rate table is checked against its own list of
// quotes: the hop distance by relaxation, and the rate as a product along some shortest path.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigdecimal;
import nimblecas.currency;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;

using namespace nimblecas;
using currency::Money;
using currency::RateTable;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto integer(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto code(std::int64_t i) -> std::string { return std::string(1, static_cast<char>('A' + i)); }

struct Edge {
    std::string from;
    std::string to;
    BigRational rate;
};

// Each quote is (from, to, numerator, both directions).
auto build(const std::vector<std::int64_t>& v, RateTable& table) -> std::optional<std::vector<Edge>> {
    std::vector<Edge> edges;
    for (auto it = v.begin(); std::distance(it, v.end()) >= 4; std::advance(it, 4)) {
        const auto from = code(*it);
        const auto to = code(*std::next(it));
        const auto rate = *integer(*std::next(it, 2)).divide(integer(4));
        const bool both = *std::next(it, 3) != 0;
        const auto added = table.add(from, to, rate, both);
        if (rate.sign() <= 0) {
            if (added || added.error() != MathError::domain_error) {
                return std::nullopt;
            }
            continue;
        }
        if (!added || &added->get() != &table) {
            return std::nullopt;
        }
        edges.push_back({from, to, rate});
        if (both) {
            edges.push_back({to, from, *rate.reciprocal()});
        }
    }
    return edges;
}

auto quoted(const std::vector<Edge>& edges, const std::string& a, const std::string& b)
    -> std::optional<BigRational> {
    for (const Edge& e : edges) {
        if (e.from == a && e.to == b) {
            return e.rate;
        }
    }
    return std::nullopt;
}

auto routes(const std::vector<std::int64_t>& v, std::int64_t i, std::int64_t j, const Money& money,
            std::int64_t places) -> fuzz::Verdict {
    auto table = RateTable::create();
    const auto edges = build(v, table);
    if (!edges) {
        return "add";
    }
    const auto a = code(i);
    const auto b = code(j);
    const auto direct = table.direct_rate(a, b);
    if (direct != quoted(*edges, a, b)) {
        return "direct_rate";
    }
    // The products of all the fewest-hop paths from a, level by level.
    std::map<std::string, std::vector<BigRational>> level{{a, {integer(1)}}};
    std::set<std::string> seen{a};
    while (!level.empty() && !level.contains(b)) {
        std::map<std::string, std::vector<BigRational>> next;
        for (const Edge& e : *edges) {
            const auto it = level.find(e.from);
            if (it == level.end() || seen.contains(e.to)) {
                continue;
            }
            for (const BigRational& r : it->second) {
                auto& list = next[e.to];
                const auto value = r.multiply(e.rate);
                if (std::ranges::find(list, value) == list.end()) {
                    list.push_back(value);
                }
            }
        }
        for (const auto& [name, list] : next) {
            seen.insert(name);
        }
        level = std::move(next);
    }
    const auto rate = table.cross_rate(a, b);
    const auto converted = table.convert(Money::of(money.amount(), a), b,
                                         static_cast<std::int32_t>(places), Rounding::half_even);
    if (!level.contains(b)) {
        return holds(!rate && !converted && rate == std::unexpected(MathError::not_implemented) &&
                         converted == std::unexpected(MathError::not_implemented),
                     "found a route that does not exist");
    }
    const auto& allowed = level.at(b);
    if (!rate || std::ranges::find(allowed, *rate) == allowed.end()) {
        return "cross_rate is not the product along a shortest path";
    }
    const auto expected = BigDecimal::from_bigrational(
        money.amount().to_bigrational().multiply(*rate), static_cast<std::int32_t>(places),
        Rounding::half_even);
    return holds(converted && converted->code() == b &&
                     converted->amount().same_representation(expected),
                 "convert");
}

auto triangles(const std::vector<std::int64_t>& v, std::int64_t i, std::int64_t j, std::int64_t k,
               const BigRational& tolerance) -> fuzz::Verdict {
    auto table = RateTable::create();
    const auto edges = build(v, table);
    if (!edges) {
        return "add";
    }
    const auto ab = quoted(*edges, code(i), code(j));
    const auto bc = quoted(*edges, code(j), code(k));
    const auto ca = quoted(*edges, code(k), code(i));
    const auto product = table.triangular_product(code(i), code(j), code(k));
    const auto arbitrage = table.has_triangular_arbitrage(code(i), code(j), code(k), tolerance);
    if (!ab || !bc || !ca) {
        return holds(!product && !arbitrage && product == std::unexpected(MathError::not_implemented) &&
                         arbitrage == std::unexpected(MathError::not_implemented),
                     "a triangle with an unquoted leg");
    }
    const auto loop = ab->multiply(*bc).multiply(*ca);
    auto gap = loop.subtract(integer(1));
    if (gap.sign() < 0) {
        gap = integer(0).subtract(gap);
    }
    return holds(product && *product == loop && arbitrage && *arbitrage == (tolerance < gap),
                 "triangle");
}

auto money(const Money& a, const Money& b, std::int64_t places, std::int64_t mode)
    -> fuzz::Verdict {
    const auto sum = a.add(b);
    const auto difference = a.subtract(b);
    if (a.code() != b.code()) {
        return holds(!sum && !difference && sum == std::unexpected(MathError::domain_error) &&
                         difference == std::unexpected(MathError::domain_error),
                     "added two currencies");
    }
    const auto x = a.amount().to_bigrational();
    const auto y = b.amount().to_bigrational();
    const auto scale = static_cast<std::int32_t>(places);
    const auto m = static_cast<Rounding>(mode);
    const auto rounded = a.rounded(scale, m);
    const auto negated = a.negate();
    const auto parsed = Money::parse(a.amount().to_string(), a.code());
    return holds(sum && sum->amount().to_bigrational() == x.add(y) && sum->code() == a.code() &&
                     difference && difference->amount().to_bigrational() == x.subtract(y) &&
                     rounded.amount().same_representation(a.amount().quantize(scale, m)) &&
                     rounded.code() == a.code() &&
                     negated.amount().to_bigrational() == integer(0).subtract(x) &&
                     a.is_zero() == x.is_zero() &&
                     a.to_string() == a.amount().to_string() + " " + a.code() && parsed &&
                     parsed->amount().to_bigrational() == x,
                 "money");
}

auto forward(const BigRational& spot, const BigRational& base, const BigRational& quote,
             const BigRational& t) -> fuzz::Verdict {
    const auto f = currency::forward_rate(spot, base, quote, t);
    const auto bottom = integer(1).add(base.multiply(t));
    if (bottom.is_zero()) {
        return holds(!f && f == std::unexpected(MathError::division_by_zero), "divided by zero");
    }
    return holds(f && f->multiply(bottom) == spot.multiply(integer(1).add(quote.multiply(t))),
                 "forward_rate");
}

auto far(const Money& money, std::int32_t scale) -> fuzz::Verdict {
    auto table = RateTable::create();
    const auto r = table.convert(money, money.code(), scale, Rounding::down);
    return holds(!r && r == std::unexpected(MathError::overflow), "a scale that cannot be held");
}

}  // namespace

auto main() -> int {
    const fuzz::Domain<std::vector<std::int64_t>> quotes{.draw = [](fuzz::Source& s) {
        std::vector<std::int64_t> v;
        for (std::size_t n = s.below(9); n > 0; --n) {
            v.push_back(static_cast<std::int64_t>(s.below(5)));
            v.push_back(static_cast<std::int64_t>(s.below(5)));
            v.push_back(static_cast<std::int64_t>(s.below(14)) - 1);
            v.push_back(static_cast<std::int64_t>(s.below(2)));
        }
        return v;
    }};
    const fuzz::Domain<Money> m{.draw = [](fuzz::Source& s) {
        const auto units = static_cast<std::int64_t>(s.below(2'000'001)) - 1'000'000;
        return Money::of(BigDecimal::from_i64(units, static_cast<std::int32_t>(s.below(5))),
                         s.chance(0.7) ? "USD" : "EUR");
    }};
    const auto node = fuzz::integers(0, 4);
    const auto r = fuzz::big_rationals(2);
    const auto rate = fuzz::mixed(r, fuzz::one_of(std::vector<BigRational>{
                                         integer(0), integer(1), integer(-1), integer(-2)}),
                                  0.4);
    return fuzz::Suite("fuzz: nimblecas.currency", 2000)
        .function("forward_rate", currency::forward_rate, r, rate, rate, rate)
        .law("routes", routes, quotes, node, node, m, fuzz::integers(0, 6))
        .law("triangles", triangles, quotes, node, node, node,
             fuzz::mapped(fuzz::integers(0, 4),
                          [](std::int64_t v) { return *integer(v).divide(integer(8)); }))
        .law("money", money, m, m, fuzz::integers(-2, 6), fuzz::integers(0, 6))
        .law("forward", forward, r, rate, rate, rate)
        .law("far", far, m,
             fuzz::one_of(std::vector<std::int32_t>{
                 2'000'000, std::numeric_limits<std::int32_t>::max(),
                 std::numeric_limits<std::int32_t>::min()}))
        .run();
}
