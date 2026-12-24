// Implementation of nimblecas.bigratpoly.ratpoly.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bigratpoly.ratpoly;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly;
import nimblecas.bigratpoly;

namespace nimblecas {

auto to_bigratpoly(const RationalPoly& p) -> BigRationalPoly {
    return BigRationalPoly::from_coeffs(p.coefficients() | std::views::transform([](const Rational& q) {
                                            // The denominator is above 0.
                                            return BigRational::make(BigInt::from_i64(q.numerator()), BigInt::from_i64(q.denominator())).value_or(BigRational{});
                                        }) |
                                        std::ranges::to<std::vector>());
}

auto to_ratpoly(const BigRationalPoly& p) -> Result<RationalPoly> {
    return try_transform(p.coefficients(), [](const BigRational& q) {
        const auto num = q.numerator().to_i64();
        const auto den = q.denominator().to_i64();
        return num && den ? Rational::make(*num, *den) : make_error<Rational>(MathError::overflow);
    }).transform(RationalPoly::from_coeffs);
}

}  // namespace nimblecas
