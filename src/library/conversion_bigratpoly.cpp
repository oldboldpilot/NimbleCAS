// Implementation of nimblecas.library.bigratpoly.
// @author Olumuyiwa Oluwasanmi

module nimblecas.library.bigratpoly;

import std;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.library;
import nimblecas.library.bigrational;

namespace nimblecas {

auto Conversion<BigRationalPoly>::from(const Value& v) -> std::optional<BigRationalPoly> {
    return Conversion<std::vector<BigRational>>::from(v).transform(
        [](auto c) { return BigRationalPoly::from_coeffs(std::move(c)); });
}
auto Conversion<BigRationalPoly>::to(const BigRationalPoly& x) -> Value {
    return Conversion<std::vector<BigRational>>::to(x.coefficients() | std::ranges::to<std::vector>());
}

}  // namespace nimblecas
