// NimbleCAS: the factorization f = I F of a function of the unit disc into an inner and an outer function: exactly for rational functions, with any number of
// digits for their values, and from values on the circle by the integral of Schwarz.
// @author Olumuyiwa Oluwasanmi
//
// I is inner: |I| <= 1 in the disc and |I| = 1 on the circle. F is outer: log |F(0)| is the mean of log |F| on the circle; then F has no zero in the disc
// and is given by |F| = |f| on the circle up to a constant of modulus 1 (Garnett, Bounded Analytic Functions, chapter II). For a
// rational f without a pole in the closed disc I is a finite Blaschke product and F has the other zeros and the poles.

export module nimblecas.inner_outer;

import std;
import nimblecas.core;
import nimblecas.big_complex;
import nimblecas.exact_complex;
import nimblecas.polynomial_zeros;

export namespace nimblecas {

// --- Rational functions --------------------------------------------------------------------------------

// I = the product of ((z - a) / (1 - conj(a) z))^multiplicity over the zeros a in the disc, and F = f / I.
struct RationalInnerOuter {
    std::vector<PolynomialZero> zeros;     // of I
    std::vector<PolynomialZero> boundary;  // the zeros of F on the circle, exactly there; those outside are not listed
    // Both, where the coefficients are rational; else nothing, and that is proved.
    std::optional<ExactComplexQuotient> inner;
    std::optional<ExactComplexQuotient> outer;
};
// The zeros with radii of 2^-prec. domain_error for f = 0, a pole with |z| <= 1 and prec < 2, division_by_zero for the denominator 0; the other
// errors of zeros_by_circle.
[[nodiscard]] auto rational_inner_outer(const ExactComplexQuotient& f, std::int64_t prec) -> Result<RationalInnerOuter>;

struct InnerOuterValues {
    balls::ComplexBounded inner;
    balls::ComplexBounded outer;
};
// I(z) and F(z) for the same factorization, with the errors of to_precision in nimblecas.big_zeta. domain_error at a pole of I or F.
[[nodiscard]] auto inner_outer_values(const ExactComplexQuotient& f, const balls::ComplexBall& z, std::int64_t prec) -> Result<InnerOuterValues>;

// --- Values on the circle, in double precision --------------------------------------------------------------

// F(z) = exp(c_0 + c_1 z + c_2 z^2 + ..), c_0 real: the outer function with F(0) > 0 and a given |F| on the circle.
class OuterFunction {
public:
    OuterFunction() = default;  // 1
    OuterFunction(std::vector<std::complex<double>> logarithm, double error) : logarithm_(std::move(logarithm)), error_(error) {}

    [[nodiscard]] auto logarithm() const noexcept -> const std::vector<std::complex<double>>& { return logarithm_; }
    // An estimate of the relative error of values in the closed disc: from the last coefficients, no proof.
    [[nodiscard]] auto error() const noexcept -> double { return error_; }
    // domain_error for |z| > 1 and a z that is not finite, overflow out of the range of double.
    [[nodiscard]] auto value(std::complex<double> z) const -> Result<std::complex<double>>;

private:
    std::vector<std::complex<double>> logarithm_;
    double error_ = 0.0;
};
// modulus(t) > 0 is |F| at exp(i t), 0 <= t < 2 pi. The integral of Schwarz is taken by the trapezoidal rule with up to 2^18 points, until the coefficients fall
// below `tolerance` (1e-14 to 1). domain_error for a value that is not finite and above 0, and for another tolerance; not_converged where they do not
// fall, as for a modulus with a zero or a jump.
[[nodiscard]] auto outer_function(const std::function<double(double)>& modulus, double tolerance = 1e-12) -> Result<OuterFunction>;

struct BoundaryInnerOuter {
    OuterFunction outer;
    std::vector<std::complex<double>> inner;  // the Taylor coefficients of I at 0
};
// For the values f(exp(i t)) of an f that is analytic in the disc and has no zero on the circle. domain_error where the coefficients of exp(-i n t), n > 0, show that f
// is not analytic in the disc; the errors of outer_function.
[[nodiscard]] auto boundary_inner_outer(const std::function<std::complex<double>(double)>& f, double tolerance = 1e-12) -> Result<BoundaryInnerOuter>;

}  // namespace nimblecas
