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

auto Conversion<RationalPoly>::from(const Value& v) -> std::optional<RationalPoly> {
    return Conversion<std::vector<Rational>>::from(v).transform(
        [](auto c) { return RationalPoly::from_coeffs(std::move(c)); });
}
auto Conversion<RationalPoly>::to(const RationalPoly& x) -> Value {
    return Conversion<std::vector<Rational>>::to(x.coefficients() | std::ranges::to<std::vector>());
}

}  // namespace nimblecas
