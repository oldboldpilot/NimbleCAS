// Implementation of nimblecas.library.ratpoly.
// @author Olumuyiwa Oluwasanmi

module nimblecas.library.ratpoly;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly;
import nimblecas.library;
import nimblecas.library.bigrational;

namespace nimblecas {

auto Conversion<Rational>::from(const Value& v) -> std::optional<Rational> {
    const auto number = exact_number(v);
    if (!number) {
        return std::nullopt;
    }
    const auto num = Conversion<std::int64_t>::from(Conversion<BigInt>::to(number->numerator()));
    const auto den = Conversion<std::int64_t>::from(Conversion<BigInt>::to(number->denominator()));
    const auto out = num && den ? Rational::make(*num, *den) : make_error<Rational>(MathError::overflow);
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<Rational>::to(const Rational& x) -> Value {
    return to_value(BigRational::from_string(x.to_string()).value_or(BigRational{}));
}

auto Conversion<RationalPoly>::from(const Value& v) -> std::optional<RationalPoly> {
    return Conversion<std::vector<Rational>>::from(v).transform(
        [](auto c) { return RationalPoly::from_coeffs(std::move(c)); });
}
auto Conversion<RationalPoly>::to(const RationalPoly& x) -> Value {
    return Conversion<std::vector<Rational>>::to(x.coefficients() | std::ranges::to<std::vector>());
}

}  // namespace nimblecas
