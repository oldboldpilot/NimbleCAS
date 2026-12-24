// Implementation of nimblecas.unit_arguments.
// @author Olumuyiwa Oluwasanmi

module nimblecas.unit_arguments;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.library;
import nimblecas.library.bigrational;
import nimblecas.units;
import nimblecas.quantities;

namespace nimblecas {

auto Conversion<units::Quantity>::from(const Value& v) -> std::optional<units::Quantity> {
    const auto number = exact_number(v);
    const auto text = number ? std::optional{number->to_string()} : Conversion<std::string>::from(v);
    if (!text || text->size() > 1000) {
        return std::nullopt;
    }
    const auto out = units::UnitTable::standard().parse_quantity(*text);
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<units::Quantity>::to(const units::Quantity& x) -> Value { return Value{quantities::quantity_text(x)}; }

auto Conversion<units::Unit>::from(const Value& v) -> std::optional<units::Unit> {
    const auto text = Conversion<std::string>::from(v);
    if (!text || text->size() > 1000) {
        return std::nullopt;
    }
    const auto out = units::UnitTable::standard().parse(*text);
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<units::Unit>::to(const units::Unit& x) -> Value { return Value{x.to_string()}; }

}  // namespace nimblecas
