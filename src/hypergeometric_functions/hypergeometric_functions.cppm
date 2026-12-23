// The hypergeometric functions of Kummer, Tricomi and Gauss, and the convergent pFq, with complex
// parameters and a complex argument (DLMF 13, 15, 16.2), in the forms of Olver, which are entire in the
// parameters.
// @author Olumuyiwa Oluwasanmi
//
//     M(a, b, z) = sum (a)_n z^n / (Gamma(b + n) n!)              = 1F1(a; b; z) / Gamma(b),
//     F(a, b; c; z) = sum (a)_n (b)_n z^n / (Gamma(c + n) n!)     = 2F1(a, b; c; z) / Gamma(c).
//
// The arithmetic has 512 bits, and every operation carries a bound for its error. A value of which fewer
// than 56 bits are certain is refused, so the relative error of a modulus is a few units of 2^-53, near
// zeros and at integer parameters too, for the arguments as given. A value that
// is smaller than its error is 0 when that error is below 2^-400.
//
// domain_error: an argument that is not finite, or a singularity. overflow: the modulus is above the range
// of double; below it the value is 0. not_implemented: too many terms, or too few certain bits: that
// happens for parameters or arguments beyond some hundreds.

export module nimblecas.hypergeometric_functions;

import std;
import nimblecas.core;
import nimblecas.widefloat;

export namespace nimblecas {

[[nodiscard]] auto olver_m(std::complex<double> a, std::complex<double> b, std::complex<double> z) -> Result<std::complex<double>>;
// U(a, b, z), principal branch: the cut is (-inf, 0], and its values are those from above.
[[nodiscard]] auto tricomi_u(std::complex<double> a, std::complex<double> b, std::complex<double> z) -> Result<std::complex<double>>;
// Principal branch: the cut is [1, inf), and its values are those from below. At z = 1 the limit, when
// Re(c - a - b) > 0 or the series ends.
[[nodiscard]] auto olver_f(std::complex<double> a, std::complex<double> b, std::complex<double> c, std::complex<double> z)
    -> Result<std::complex<double>>;
// pFq(a; b; z): the series 16.2.1 for p <= q, for p = q + 1 and |z| <= 0.95, and when an a_j is 0, -1, .. . For
// p = q + 1 and larger |z| its continuation, with the cut [1, inf) and the values from below on it; at z = 1 the limit,
// and domain_error unless Re(sum b_j - sum a_j) > 0. not_implemented there for p > 12 and for 0 < |z - 1| below about
// 1e-35. For p > q + 1 a series that does not end is a domain_error, and
// so is a b_j that is 0, -1, .. unless an a_j ends no later.
[[nodiscard]] auto complex_hypergeom_pfq(std::span<const std::complex<double>> a, std::span<const std::complex<double>> b,
                                         std::complex<double> z) -> Result<std::complex<double>>;

// --- For other modules -------------------------------------------------------------

// A number of 512 bits with a bound for its error: the true value differs by less than 2^error, a
// first-order estimate with a margin. An undefined value stands for an overflow; the constructor from an
// error keeps that error through every operation.
class WideBall {
public:
    static constexpr std::int64_t kExact = -(std::int64_t{1} << 60);

    WideBall() = default;
    WideBall(WideComplex v, std::int64_t error = kExact) : value_(std::move(v)), error_(error) {}
    WideBall(double v) : value_(v) {}
    WideBall(MathError e) : failure_(e) {}

    [[nodiscard]] auto value() const noexcept -> const WideComplex& { return value_; }
    [[nodiscard]] auto error() const noexcept -> std::int64_t { return error_; }
    [[nodiscard]] auto failure() const noexcept -> std::optional<MathError> { return failure_; }
    [[nodiscard]] auto exponent() const noexcept -> std::int64_t { return value_.exponent(); }
    // The certain bits; none after a failure.
    [[nodiscard]] auto bits() const -> std::int64_t;
    [[nodiscard]] auto widened(std::int64_t error) const -> WideBall;
    [[nodiscard]] auto scaled(std::int64_t n) const -> WideBall;
    [[nodiscard]] auto operator-() const -> WideBall;

    [[nodiscard]] auto rounded() const -> Result<std::complex<double>>;
    [[nodiscard]] auto rounded_real() const -> Result<double>;  // of the real part

    friend auto operator+(const WideBall& a, const WideBall& b) -> WideBall;
    friend auto operator-(const WideBall& a, const WideBall& b) -> WideBall;
    friend auto operator*(const WideBall& a, const WideBall& b) -> WideBall;
    friend auto operator/(const WideBall& a, const WideBall& b) -> WideBall;  // domain_error for an exact 0

private:
    WideComplex value_;
    std::int64_t error_ = kExact;
    std::optional<MathError> failure_;
};

// Functions of exact arguments.
[[nodiscard]] auto ball_pi() -> WideBall;
[[nodiscard]] auto ball_exp(const WideComplex& z) -> WideBall;
[[nodiscard]] auto ball_log(const WideComplex& z) -> WideBall;                         // domain_error at 0
[[nodiscard]] auto ball_pow(const WideComplex& z, const WideComplex& a) -> WideBall;  // 0^a: 1, 0 or domain_error
[[nodiscard]] auto ball_sin_pi(const WideComplex& z) -> WideBall;
[[nodiscard]] auto ball_reciprocal_gamma(const WideComplex& z) -> WideBall;
[[nodiscard]] auto ball_gamma(const WideComplex& z) -> WideBall;  // domain_error at the poles
[[nodiscard]] auto ball_digamma(const WideComplex& z) -> WideBall;
[[nodiscard]] auto ball_real(const WideBall& z) -> WideBall;
[[nodiscard]] auto ball_imag(const WideBall& z) -> WideBall;

[[nodiscard]] auto ball_olver_m(const WideComplex& a, const WideComplex& b, const WideComplex& z) -> WideBall;
[[nodiscard]] auto ball_tricomi_u(const WideComplex& a, const WideComplex& b, const WideComplex& z) -> WideBall;
[[nodiscard]] auto ball_olver_f(const WideComplex& a, const WideComplex& b, const WideComplex& c, const WideComplex& z) -> WideBall;
[[nodiscard]] auto ball_pfq(std::span<const WideComplex> a, std::span<const WideComplex> b, const WideComplex& z) -> WideBall;
// sum (a_1)_n .. z^n / ((b_1)_n .. Gamma(c + n) n!): the series with one lower parameter in Olver's form.
// domain_error when a b_j is 0, -1, ..
[[nodiscard]] auto ball_regularized_pfq(std::span<const WideComplex> a, std::span<const WideComplex> b, const WideComplex& c, const WideComplex& z) -> WideBall;
// The formal series sum (a_1)_n .. x^n / n! up to its smallest term or to 2^-300. The error is 2^40 times the
// first term left out: the caller has to know that the function differs from the series by less.
[[nodiscard]] auto ball_asymptotic(std::span<const WideComplex> a, const WideComplex& x) -> WideBall;

// The mean of f(d) and f(-d) for d = 2^-150: the limit at d = 0 of an f that is analytic there but whose
// formula is 0 / 0. The error is that of f and of the second derivative, estimated from the difference.
template <class F>
[[nodiscard]] auto ball_limit(F f) -> WideBall {
    const WideComplex d{WideReal{1.0}.scaled(-150)};
    const WideBall up = f(d);
    const WideBall down = f(-d);
    return (up + down).scaled(-1).widened(std::max((up - down).exponent(), up.exponent() - 140) - 120);
}

}  // namespace nimblecas

namespace nimblecas {
// pFq with p = q + 1 for |z| > 0.95, no a_j and no b_j being 0, -1, .. .
auto pfq_continued(std::span<const WideComplex> a, std::span<const WideComplex> b, const WideComplex& z) -> WideBall;
}  // namespace nimblecas
