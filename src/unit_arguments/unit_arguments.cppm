// Quantities and units as arguments and results of functions that text calls.
// @author Olumuyiwa Oluwasanmi
//
// A module of its own, so that a change of these types compiles only the bindings that name them.

export module nimblecas.unit_arguments;

import std;
import nimblecas.library;
import nimblecas.units;

export namespace nimblecas {

// Text such as "12.5 km/h", in the units of units::UnitTable::standard(), or a number.
template <>
struct Conversion<units::Quantity> {
    static constexpr std::string_view name = "a quantity, such as \"12.5 km/h\"";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<units::Quantity>;
    [[nodiscard]] static auto to(const units::Quantity& x) -> Value;
};
template <>
struct Conversion<units::Unit> {
    static constexpr std::string_view name = "a unit, such as \"km/h\"";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<units::Unit>;
    [[nodiscard]] static auto to(const units::Unit& x) -> Value;
};

}  // namespace nimblecas
