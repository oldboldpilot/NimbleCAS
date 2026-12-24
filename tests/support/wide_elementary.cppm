// The elementary functions of a complex number with the 512 bits of nimblecas.widefloat: the reference of the fuzz tests of
// nimblecas.big_elementary and nimblecas.elementary, which use other formulas and other numbers.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.wide_elementary;

import std;
import nimblecas.big_elementary;
import nimblecas.widefloat;

export namespace nimblecas {

// f(z) from the exponential and the logarithm. On a cut of an inverse circular or hyperbolic function the signs of the
// parts are those of either side. Near a zero of f the relative error
// grows, and a part that is 0 can come out tiny; for sizes from 2^-60 to 2^10 of the parts it stays below 2^-250.
[[nodiscard]] auto wide_elementary(ElementaryFunction f, const WideComplex& z) -> std::optional<WideComplex>;

// Whether each part of v is the double nearest to that of w. A part that is exactly 0 may be below 2^-200 in w, or that
// much smaller than the other one.
[[nodiscard]] auto is_rounded(std::complex<double> v, const WideComplex& w) -> bool;

}  // namespace nimblecas
