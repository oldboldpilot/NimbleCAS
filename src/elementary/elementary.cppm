// The elementary functions of real and complex doubles, correctly rounded and with the same bits on every platform.
// @author Olumuyiwa Oluwasanmi
//
// A function is computed as a sum of two doubles with a bound of its error. When the bound does not decide how to round, less
// than once in two million values, nimblecas.big_elementary computes the value with more bits. Every part of a result is therefore the double
// nearest to the exact value, ties to even, over the whole range, unless a function says otherwise. No function of the system
// library is called, and nothing depends on whether the processor has fused multiply-adds or wide vectors.
//
// The names are those of <cmath> and <complex>. Call them with their namespace, elementary::exp(z): an argument std::complex
// would otherwise find the functions of the standard library too.
//
// Branch cuts and signs of zeros follow C99, Annex G, and W. Kahan (1987): each function is continuous on both sides of its
// cut, and the sign of the part that is 0 says which side is meant. So log(-1 + 0i) = pi i and log(-1 - 0i) = -pi i.
//
//     log, sqrt, cbrt, pow, arg                  x < 0, y = 0
//     log1p                                      x < -1, y = 0
//     asin, acos, atanh                          |x| > 1, y = 0
//     acosh                                      x < 1, y = 0
//     asinh, atan                                x = 0, |y| > 1
//     acsc, asec, acoth                          |x| < 1, y = 0
//     asech                                      x < 0 or x > 1, y = 0
//     acsch, acot                                x = 0, |y| < 1
//
// The inverse functions of cot, sec, csc and their kin are those of the reciprocal: acot(z) = atan(1/z). A point with a zero of
// the wrong sign belongs to the other side of the cut: nimblecas.complex_expressions, which has no signs of zeros, takes the
// values that belong to +0 here.
//
// Infinite and undefined arguments give what Annex G gives. At a pole the result is infinite; no function fails.

export module nimblecas.elementary;

import std;
import nimblecas.core;
export import nimblecas.big_elementary;

#pragma STDC FP_CONTRACT OFF

export namespace nimblecas::elementary {

using Complex = std::complex<double>;

// --- Real functions ---------------------------------------------------------------

[[nodiscard]] auto exp(double x) -> double;
[[nodiscard]] auto expm1(double x) -> double;
[[nodiscard]] auto log(double x) -> double;    // -infinity at 0, NaN for x < 0
[[nodiscard]] auto log1p(double x) -> double;  // -infinity at -1, NaN for x < -1
[[nodiscard]] auto cbrt(double x) -> double;
[[nodiscard]] auto hypot(double x, double y) -> double;  // sqrt(x^2 + y^2) without overflow
[[nodiscard]] auto pow(double x, double y) -> double;
[[nodiscard]] auto sin(double x) -> double;
[[nodiscard]] auto cos(double x) -> double;
[[nodiscard]] auto tan(double x) -> double;
[[nodiscard]] auto sinh(double x) -> double;
[[nodiscard]] auto cosh(double x) -> double;
[[nodiscard]] auto tanh(double x) -> double;
[[nodiscard]] auto asin(double x) -> double;  // NaN for |x| > 1
[[nodiscard]] auto acos(double x) -> double;  // NaN for |x| > 1
[[nodiscard]] auto atan(double x) -> double;
[[nodiscard]] auto atan2(double y, double x) -> double;
[[nodiscard]] auto asinh(double x) -> double;
[[nodiscard]] auto acosh(double x) -> double;  // NaN for x < 1
[[nodiscard]] auto atanh(double x) -> double;  // NaN for |x| > 1
[[nodiscard]] auto sin_pi(double x) -> double;  // sin(pi x), exactly 0 at the integers
[[nodiscard]] auto cos_pi(double x) -> double;

struct SineCosine {
    double sin;
    double cos;
};
struct HyperbolicPair {
    double sinh;
    double cosh;
};
[[nodiscard]] auto sincos(double x) -> SineCosine;
[[nodiscard]] auto sinhcosh(double x) -> HyperbolicPair;

// --- Complex functions ------------------------------------------------------------

// Any of the functions below by its name.
[[nodiscard]] auto apply(ElementaryFunction f, Complex z) -> Complex;

[[nodiscard]] auto exp(Complex z) -> Complex;
[[nodiscard]] auto expm1(Complex z) -> Complex;
[[nodiscard]] auto log(Complex z) -> Complex;
[[nodiscard]] auto log1p(Complex z) -> Complex;
[[nodiscard]] auto sqrt(Complex z) -> Complex;
[[nodiscard]] auto cbrt(Complex z) -> Complex;
[[nodiscard]] auto sin(Complex z) -> Complex;
[[nodiscard]] auto cos(Complex z) -> Complex;
[[nodiscard]] auto tan(Complex z) -> Complex;
[[nodiscard]] auto cot(Complex z) -> Complex;
[[nodiscard]] auto sec(Complex z) -> Complex;
[[nodiscard]] auto csc(Complex z) -> Complex;
[[nodiscard]] auto sinh(Complex z) -> Complex;
[[nodiscard]] auto cosh(Complex z) -> Complex;
[[nodiscard]] auto tanh(Complex z) -> Complex;
[[nodiscard]] auto coth(Complex z) -> Complex;
[[nodiscard]] auto sech(Complex z) -> Complex;
[[nodiscard]] auto csch(Complex z) -> Complex;
[[nodiscard]] auto asin(Complex z) -> Complex;
[[nodiscard]] auto acos(Complex z) -> Complex;
[[nodiscard]] auto atan(Complex z) -> Complex;
[[nodiscard]] auto acot(Complex z) -> Complex;
[[nodiscard]] auto asec(Complex z) -> Complex;
[[nodiscard]] auto acsc(Complex z) -> Complex;
[[nodiscard]] auto asinh(Complex z) -> Complex;
[[nodiscard]] auto acosh(Complex z) -> Complex;
[[nodiscard]] auto atanh(Complex z) -> Complex;
[[nodiscard]] auto acoth(Complex z) -> Complex;
[[nodiscard]] auto asech(Complex z) -> Complex;
[[nodiscard]] auto acsch(Complex z) -> Complex;
[[nodiscard]] auto sin_pi(Complex z) -> Complex;
[[nodiscard]] auto cos_pi(Complex z) -> Complex;

// z^w = exp(w log z), with z^0 = 1 and 0^w = 0 for Re w > 0; an infinity for 0^w with Re w < 0.
[[nodiscard]] auto pow(Complex z, Complex w) -> Complex;
[[nodiscard]] auto pow(Complex z, double w) -> Complex;
[[nodiscard]] auto pow(Complex z, int n) -> Complex;

[[nodiscard]] auto abs(Complex z) -> double;
[[nodiscard]] auto arg(Complex z) -> double;
[[nodiscard]] auto log_abs(Complex z) -> double;  // log |z|, exact near |z| = 1 too
// r e^(i angle), and e^(i x): an error below 0.501 units in the last place of each part.
[[nodiscard]] auto polar(double r, double angle) -> Complex;
[[nodiscard]] auto exp_i(double x) -> Complex;

// --- Arithmetic -------------------------------------------------------------------

// These have a fixed sequence of operations too. An error is given for each part, in units of its last place, for results above
// 2^-960; a part that is exactly 0 comes out as 0.
namespace detail {
[[nodiscard]] auto product_far(Complex a, Complex b) -> Complex;
[[nodiscard]] auto quotient_far(Complex a, Complex b) -> Complex;
// a b - c d with an error below 1.5 units, by Kahan's method (Jeannerod, Louvet and Muller 2013).
[[nodiscard]] constexpr auto difference_of_products(double a, double b, double c, double d) -> double {
    const double w = c * d;
    const double error = __builtin_elementwise_fma(-c, d, w);
    const double rest = __builtin_elementwise_fma(a, b, -w);
    return rest + error;
}
}  // namespace detail

// a b: below 1.5 units. Without an overflow in between, and with infinities as in Annex G.
[[nodiscard]] constexpr auto product(Complex a, Complex b) -> Complex {
    const double re = detail::difference_of_products(a.real(), b.real(), a.imag(), b.imag());
    const double im = detail::difference_of_products(a.real(), b.imag(), -a.imag(), b.real());
    return re - re == 0.0 && im - im == 0.0 ? Complex{re, im} : detail::product_far(a, b);
}
// z^2: below 1.5 units.
[[nodiscard]] constexpr auto square(Complex z) -> Complex {
    const double re = detail::difference_of_products(z.real(), z.real(), z.imag(), z.imag());
    const double half = z.real() * z.imag();
    const double im = half + half;
    return re - re == 0.0 && im - im == 0.0 ? Complex{re, im} : detail::product_far(z, z);
}
// |z|^2: below 1 unit; infinite above the range of double.
[[nodiscard]] constexpr auto norm(Complex z) -> double {
    const double y2 = z.imag() * z.imag();
    return __builtin_elementwise_fma(z.real(), z.real(), y2);
}
// a / b: below 4 units. Without an overflow in between; an infinity for a / 0.
[[nodiscard]] constexpr auto quotient(Complex a, Complex b) -> Complex {
    const double n = norm(b);
    const double size = norm(a);
    // The common case needs no scaling: no part is so small that a product loses bits.
    const auto usual = [](double v) { return v == 0.0 || v >= 0x1p-450 || v <= -0x1p-450; };
    if (n >= 0x1p-400 && n <= 0x1p400 && size >= 0x1p-400 && size <= 0x1p400 && usual(a.real()) && usual(a.imag()) && usual(b.real()) && usual(b.imag())) {
        return {detail::difference_of_products(a.real(), b.real(), -a.imag(), b.imag()) / n, detail::difference_of_products(a.imag(), b.real(), a.real(), b.imag()) / n};
    }
    return detail::quotient_far(a, b);
}
// a[0] b[0] + a[1] b[1] + ..: as if computed with 106 bits and then rounded. domain_error when the lengths differ.
[[nodiscard]] auto sum_of_products(std::span<const Complex> a, std::span<const Complex> b) -> Result<Complex>;

// --- Many arguments ---------------------------------------------------------------

// The same values as one at a time, with the vectors of the processor. The number of values, or domain_error when the lengths
// differ. `in` and `out` may be the same.
[[nodiscard]] auto apply_into(ElementaryFunction f, std::span<const Complex> in, std::span<Complex> out) -> Result<std::size_t>;
// The real functions exp, expm1, log, log1p, cbrt, sin, cos, tan, sinh, cosh, tanh, asin, acos, atan, asinh, acosh, atanh,
// sin_pi and cos_pi; not_implemented for the others.
[[nodiscard]] auto apply_into(ElementaryFunction f, std::span<const double> in, std::span<double> out) -> Result<std::size_t>;

}  // namespace nimblecas::elementary
