// Intervals of histograms as arguments and results of functions that text calls.
// @author Olumuyiwa Oluwasanmi
//
// A module of its own, so that a change of these types compiles only the bindings that name them.

export module nimblecas.chart_arguments;

import std;
import nimblecas.library;
import nimblecas.charts;

export namespace nimblecas {

// [low, high], [low, high, with_low, with_high] or a record of these, where infinity and -infinity stand for no end.
template <>
struct Conversion<charts::Interval> {
    static constexpr std::string_view name = "an interval, such as [0, infinity]";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<charts::Interval>;
    [[nodiscard]] static auto to(const charts::Interval& x) -> Value;
};

}  // namespace nimblecas
