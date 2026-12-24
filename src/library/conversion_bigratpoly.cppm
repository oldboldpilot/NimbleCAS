// Polynomials with exact coefficients as values of nimblecas.library: the list of the coefficients, constant term first.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.library.bigratpoly;

import std;
import nimblecas.bigratpoly;
import nimblecas.library;

export namespace nimblecas {

template <>
struct Conversion<BigRationalPoly> {
    static constexpr std::string_view name = "a list of coefficients, constant term first";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<BigRationalPoly>;
    [[nodiscard]] static auto to(const BigRationalPoly& x) -> Value;
};

}  // namespace nimblecas
