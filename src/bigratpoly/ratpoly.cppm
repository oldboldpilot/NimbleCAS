// Polynomials with 64-bit coefficients as polynomials without bounds on them, and back.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.bigratpoly.ratpoly;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.bigratpoly;

export namespace nimblecas {

// The same polynomial with coefficients of any size.
[[nodiscard]] auto to_bigratpoly(const RationalPoly& p) -> BigRationalPoly;
// overflow when a numerator or a denominator does not fit 64 bits.
[[nodiscard]] auto to_ratpoly(const BigRationalPoly& p) -> Result<RationalPoly>;

}  // namespace nimblecas
