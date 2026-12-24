// The elementary functions of a complex number to any number of bits, each part correctly rounded.
// @author Olumuyiwa Oluwasanmi
//
// A value is computed as a number with a bound of its error, from formulas in which no difference of close numbers is
// left. When the bound does not decide how to round, the computation is repeated with more bits (Ziv's strategy). A part is 0
// only where the function is exactly 0: that follows from the formulas, which keep an exact 0 exact, and not from a tolerance.
//
// The parts of these functions at numbers with finitely many bits are transcendental or 0, by the theorems of Lindemann and
// Weierstrass and of Baker, so that the repetition ends. Square roots, cube roots and powers can be exactly half way
// between two results: a value that agrees with such a point to 8 prec + 12000 bits is taken for it, and rounded to even.
//
// Branch cuts and signs of zeros are those of C99, Annex G: a function is continuous on both sides of its cut, and the sign of
// the part that is 0 says which side is meant. A BigFloat has no sign of zero, so that a point on a cut belongs to the side
// where that part is +0. A part that is exactly 0 has the sign that it has beside the point.
//
// Errors: domain_error at a pole or a logarithmic branch point, for 0^w with Re w <= 0, and for a precision below 2; overflow when the exponent of a
// result or of an argument is out of reach (about 2^58, and 2^20 for the argument of sin and cos); not_converged when the
// limit of the repetition is reached; not_implemented above 16000 bits and for an exponent of z^w beyond 2^40000.

export module nimblecas.big_elementary;

import std;
import nimblecas.core;
import nimblecas.bigfloat;

export namespace nimblecas {

enum class ElementaryFunction : std::uint8_t {
    exp, expm1, log, log1p, sqrt, cbrt,
    sin, cos, tan, cot, sec, csc,
    sinh, cosh, tanh, coth, sech, csch,
    asin, acos, atan, acot, asec, acsc,        // acot(z) = atan(1/z), asec(z) = acos(1/z), acsc(z) = asin(1/z)
    asinh, acosh, atanh, acoth, asech, acsch,  // acoth(z) = atanh(1/z), asech(z) = acosh(1/z), acsch(z) = asinh(1/z)
    sin_pi, cos_pi,                            // sin(pi z), cos(pi z)
};
constexpr std::size_t kElementaryFunctions = 32;
[[nodiscard]] auto to_string_view(ElementaryFunction f) -> std::string_view;

struct BigComplex {
    BigFloat re;
    BigFloat im;
};
[[nodiscard]] auto to_big_complex(std::complex<double> z, std::int64_t prec) -> Result<BigComplex>;

// f(z), with each part rounded to `prec` bits, ties to even.
[[nodiscard]] auto big_elementary(ElementaryFunction f, const BigComplex& z, std::int64_t prec) -> Result<BigComplex>;
// z^w = exp(w log z) with the principal log; z^0 = 1, and 0^w = 0 for Re w > 0.
[[nodiscard]] auto big_power(const BigComplex& z, const BigComplex& w, std::int64_t prec) -> Result<BigComplex>;
// |z|, and the argument in (-pi, pi], which is 0 at 0.
[[nodiscard]] auto big_modulus(const BigComplex& z, std::int64_t prec) -> Result<BigFloat>;
[[nodiscard]] auto big_argument(const BigComplex& z, std::int64_t prec) -> Result<BigFloat>;

// The double nearest to each part, ties to even, for finite z: the signs of zeros count and are given back, and a part beyond
// the range of double is an infinity. `rounds` is the number of precisions that were tried, 0 for a power that needs no computation.
struct RoundedValue {
    std::complex<double> value;
    int rounds = 1;
};
[[nodiscard]] auto rounded_elementary(ElementaryFunction f, std::complex<double> z) -> Result<RoundedValue>;
[[nodiscard]] auto rounded_power(std::complex<double> z, std::complex<double> w) -> Result<RoundedValue>;
[[nodiscard]] auto rounded_modulus(std::complex<double> z) -> Result<RoundedValue>;  // |z|, with the imaginary part 0
// a b, and a / b for b != 0.
[[nodiscard]] auto rounded_product(std::complex<double> a, std::complex<double> b) -> RoundedValue;
[[nodiscard]] auto rounded_quotient(std::complex<double> a, std::complex<double> b) -> Result<RoundedValue>;

}  // namespace nimblecas
