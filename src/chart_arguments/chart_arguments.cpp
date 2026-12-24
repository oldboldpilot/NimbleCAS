// Implementation of nimblecas.chart_arguments.
// @author Olumuyiwa Oluwasanmi

module nimblecas.chart_arguments;

import std;
import nimblecas.symbolic;
import nimblecas.library;
import nimblecas.library.symbolic;
import nimblecas.charts;

namespace nimblecas {

auto Conversion<charts::Interval>::from(const Value& v) -> std::optional<charts::Interval> {
    const auto end = [](const Value& one) -> std::optional<double> {
        const auto e = one.get<Expr>();
        const std::string text = e ? e->to_string() : std::string{};
        constexpr double none = std::numeric_limits<double>::infinity();
        return text == "infinity" ? std::optional{none} : text == "(-1 * infinity)" ? std::optional{-none} : as_double(one);
    };
    charts::Interval out;
    const auto list = v.get<List>().value_or(List{});
    const bool listed = list.size() == 2 || list.size() == 4;
    if (!listed && !has_only_members(v, {"low", "high", "with_low", "with_high"})) {
        return std::nullopt;
    }
    const auto low = listed ? end(list.at(0)) : member_as<Value>(v, "low").and_then(end);
    const auto high = listed ? end(list.at(1)) : member_as<Value>(v, "high").and_then(end);
    const auto flag = [&](std::size_t i, std::string_view name) -> std::optional<bool> {
        return list.size() == 4 ? list.at(i).get<bool>() : has_member(v, name) ? member_as<bool>(v, name) : std::optional{true};
    };
    const auto with_low = flag(2, "with_low");
    const auto with_high = flag(3, "with_high");
    if (!low || !high || !with_low || !with_high) {
        return std::nullopt;
    }
    return charts::Interval{*low, *high, *with_low && std::isfinite(*low), *with_high && std::isfinite(*high)};
}
auto Conversion<charts::Interval>::to(const charts::Interval& x) -> Value {
    const auto end = [](double v) {
        return std::isfinite(v) ? Value{v} : v > 0.0 ? Value{Expr::symbol("infinity")} : Value{Expr::product({Expr::integer(-1), Expr::symbol("infinity")})};
    };
    return Value{List{end(x.low), end(x.high), Value{x.with_low}, Value{x.with_high}}};
}

}  // namespace nimblecas
