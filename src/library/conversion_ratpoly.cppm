// Polynomials with rational coefficients of 64 bits as values of nimblecas.library: the list of the coefficients, constant
// term first.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.library.ratpoly;

import std;
import nimblecas.ratpoly;
import nimblecas.library;
export import nimblecas.library.rational;

export namespace nimblecas {

template <>
struct Conversion<RationalPoly> {
    static constexpr std::string_view name = "a list of coefficients, constant term first, within 64 bits";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<RationalPoly>;
    [[nodiscard]] static auto to(const RationalPoly& x) -> Value;
};

}  // namespace nimblecas
