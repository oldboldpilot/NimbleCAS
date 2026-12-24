// Rationals of 64 bits as values of nimblecas.library.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.library.rational;

import std;
import nimblecas.ratpoly.rational;
import nimblecas.library;

export namespace nimblecas {

template <>
struct Conversion<Rational> {
    static constexpr std::string_view name = "an exact number within 64 bits";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<Rational>;
    [[nodiscard]] static auto to(const Rational& x) -> Value;
};

}  // namespace nimblecas
