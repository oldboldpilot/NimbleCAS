// Dates as arguments and results of functions that text calls.
// @author Olumuyiwa Oluwasanmi
//
// A module of its own, so that a change of these types compiles only the bindings that name them.

export module nimblecas.date_arguments;

import std;
import nimblecas.library;
import nimblecas.finance.date;

export namespace nimblecas {

// Text "2026-12-23", or [2026, 12, 23].
template <>
struct Conversion<finance::Date> {
    static constexpr std::string_view name = "a date, such as \"2026-12-23\"";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<finance::Date>;
    [[nodiscard]] static auto to(const finance::Date& x) -> Value;
};

}  // namespace nimblecas
