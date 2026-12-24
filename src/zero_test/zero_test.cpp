// The implementation of nimblecas.zero_test.
// @author Olumuyiwa Oluwasanmi

module nimblecas.zero_test;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ball_evaluation;
import nimblecas.elementary_tower;

namespace nimblecas {
namespace {

// More absolute values than this are not split into cases.
constexpr std::size_t kMaxSigns = 6;
constexpr std::int64_t kMaxBits = 4096;
// After the first point without a sign the others are evaluated with fewer bits.
constexpr std::int64_t kFurtherBits = 1024;
constexpr std::size_t kPointsWanted = 4;

using Interval = std::optional<SymbolInterval>;

auto symbols_in(const Expr& e, std::set<std::string>& out) -> void {
    const auto all = [&](const std::vector<Expr>& parts) { std::ranges::for_each(parts, [&](const Expr& p) { symbols_in(p, out); }); };
    std::visit(
        [&]<typename T>(const T& n) {
            if constexpr (std::is_same_v<T, SymbolNode>) {
                if (n.name != "pi" && n.name != "e") {
                    out.insert(n.name);
                }
            } else if constexpr (std::is_same_v<T, AddNode>) {
                all(n.terms);
            } else if constexpr (std::is_same_v<T, MulNode>) {
                all(n.factors);
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                symbols_in(n.base, out);
                symbols_in(n.exponent, out);
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                all(n.args);
            }
        },
        e.node().value);
}

enum class FieldAnswer : std::uint8_t { zero, nonzero, unknown };

// 0 in every case, an element other than 0 of an independent field in every case, or neither.
auto in_the_field(const Expr& e, const Interval& interval) -> Result<FieldAnswer> {
    std::vector<std::vector<bool>> open{{}};  // signs still to be tried
    std::size_t zeros = 0;
    std::size_t others = 0;
    std::size_t impossible = 0;
    while (!open.empty()) {
        const std::vector<bool> signs = open.back();
        open.pop_back();
        const auto reading = read_tower(std::array{e}, signs, interval);
        if (reading == std::unexpected(MathError::not_implemented)) {
            return FieldAnswer::unknown;
        }
        const auto more = reading.transform([&](const TowerReading& t) {
            if (t.signs_asked > kMaxSigns) {
                return false;
            }
            if (!t.possible) {
                ++impossible;
            } else if (t.elements.front().is_zero()) {
                ++zeros;
            } else if (t.independent) {
                ++others;
            } else {
                return false;
            }
            // The signs that were taken as +1 without being given.
            for (std::size_t k = signs.size(); k < t.signs_asked; ++k) {
                std::vector<bool> flipped = signs;
                flipped.resize(k, false);
                flipped.push_back(true);
                open.push_back(std::move(flipped));
            }
            return true;
        });
        if (!more.value_or(false)) {
            return more.transform([](bool) { return FieldAnswer::unknown; });
        }
    }
    if (impossible > 0 && zeros + others == 0) {
        return make_error<FieldAnswer>(MathError::domain_error);
    }
    return others == 0 ? FieldAnswer::zero : zeros == 0 ? FieldAnswer::nonzero : FieldAnswer::unknown;
}

auto ratio(std::int64_t n, std::int64_t d) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }

// Points of all signs and sizes, different for the symbols; inside the interval for its symbol.
auto sample_points(const std::set<std::string>& names, const Interval& interval) -> std::vector<RationalPoint> {
    static const std::vector<BigRational> values{ratio(5, 16), ratio(45, 32), ratio(-7, 16), ratio(83, 32),  ratio(-13, 8), ratio(19, 32), ratio(117, 16), ratio(3, 64),
                                                 ratio(-59, 16), ratio(1337, 8), ratio(29, 32), ratio(-3, 128), ratio(37, 16), ratio(-201, 8), ratio(9001, 4), ratio(77, 16)};
    std::vector<RationalPoint> out;
    for (std::size_t k = 0; k < values.size(); ++k) {
        RationalPoint at;
        std::size_t place = k;
        for (const std::string& name : names) {
            at.emplace(name, values.at(place % values.size()));
            place += 3 + 2 * (k / 8);
        }
        if (interval) {
            // (k + 1) / (n + 1) of the way, in an order that jumps.
            const auto n = static_cast<std::int64_t>(values.size());
            const auto step = static_cast<std::int64_t>(k) * 5 % n + 1;
            at.insert_or_assign(interval->symbol, interval->lower.add(interval->upper.subtract(interval->lower).multiply(ratio(step, n + 1))));
        }
        out.push_back(std::move(at));
        if (names.empty()) {
            break;
        }
    }
    return out;
}

// A point with a proved sign, or the evidence.
auto by_values(const Expr& e, const Interval& interval) -> ZeroDecision {
    std::set<std::string> names;
    symbols_in(e, names);
    ZeroDecision out;
    std::int64_t bits = std::numeric_limits<std::int64_t>::max();
    for (const RationalPoint& at : sample_points(names, interval)) {
        const auto s = separate_from_zero(e, at, out.points == 0 ? kMaxBits : kFurtherBits);
        const bool settled = s.transform([&](const Separation& x) {
            out.sample_value = x.value;
            out.sample_radius = x.radius;
            if (x.sign != 0) {
                return true;
            }
            ++out.points;
            bits = std::min(bits, x.zero_bits);
            return false;
        }).value_or(false);
        if (settled) {
            return {.verdict = ZeroVerdict::nonzero, .proved = true, .sample_value = out.sample_value, .sample_radius = out.sample_radius};
        }
        if (out.points == kPointsWanted) {
            break;
        }
    }
    out.digits = out.points == 0 ? 0 : static_cast<std::int64_t>(static_cast<double>(bits) * 0.30102);  // below log10(2)
    return out;
}

auto decide(const Expr& e, const Interval& interval) -> Result<ZeroDecision> {
    return in_the_field(e, interval).transform([&](FieldAnswer field) {
        if (field == FieldAnswer::zero) {
            return ZeroDecision{.verdict = ZeroVerdict::zero, .proved = true};
        }
        ZeroDecision values = by_values(e, interval);
        if (values.verdict == ZeroVerdict::undecided && values.points == 0 && field == FieldAnswer::nonzero) {
            return ZeroDecision{.verdict = ZeroVerdict::nonzero, .proved = true};
        }
        return values;
    });
}

}  // namespace

auto to_string_view(ZeroVerdict v) -> std::string_view {
    switch (v) {
        case ZeroVerdict::zero:      return "zero";
        case ZeroVerdict::nonzero:   return "nonzero";
        case ZeroVerdict::undecided: return "undecided";
    }
    return "undecided";
}

auto decide_zero(const Expr& e) -> Result<ZeroDecision> { return decide(e, std::nullopt); }

auto decide_zero_on(const Expr& e, const std::string& symbol, const BigRational& lower, const BigRational& upper) -> Result<ZeroDecision> {
    return lower < upper ? decide(e, SymbolInterval{.symbol = symbol, .lower = lower, .upper = upper}) : make_error<ZeroDecision>(MathError::domain_error);
}

auto is_zero_proved(const Expr& e) -> bool {
    return decide_zero(e).transform([](const ZeroDecision& d) { return d.verdict == ZeroVerdict::zero; }).value_or(false);
}

}  // namespace nimblecas
