// Rationals of 64 bits, and polynomials with them, as values of nimblecas.library: a polynomial is the list of its
// coefficients, constant term first.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.library.ratpoly;

import std;
import nimblecas.ratpoly;
import nimblecas.library;

export namespace nimblecas {

template <>
struct Conversion<Rational> {
    static constexpr std::string_view name = "an exact number within 64 bits";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<Rational>;
    [[nodiscard]] static auto to(const Rational& x) -> Value;
};
template <>
struct Conversion<RationalPoly> {
    static constexpr std::string_view name = "a list of coefficients, constant term first, within 64 bits";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<RationalPoly>;
    [[nodiscard]] static auto to(const RationalPoly& x) -> Value;
};

}  // namespace nimblecas
