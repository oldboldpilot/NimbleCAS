// Real and complex numbers of 512 bits, with the elementary functions and Gamma.
// @author Olumuyiwa Oluwasanmi
//
// The working precision of the special function modules: a power series or a difference of
// connection terms may lose 400 bits to cancellation and still give a double. nimblecas.bigfloat
// has any precision and correct rounding, but it allocates and has no transcendental functions;
// nimblecas.doubledouble has 106 bits. WideReal is a value of fixed size with ordinary operators.
//
// The operations are not correctly rounded. + - * / and sqrt have a relative error below 2^-508,
// the functions below 2^-480, except where a comment says otherwise. An exact cancellation gives 0.
//
// A number may be undefined (`defined()` is false): it comes from a non-finite double, a division
// by zero, a function outside its domain, or a binary exponent beyond +-2^40. Every operation on
// an undefined number is undefined, and rounded() turns it into an error. A magnitude below
// 2^-(2^40) becomes 0.

export module nimblecas.widefloat;

import std;
import nimblecas.core;
import nimblecas.fixed_integer;

export namespace nimblecas {

class WideReal {
public:
    static constexpr int kLimbs = 8;
    static constexpr int kBits = 64 * kLimbs;

    WideReal() = default;  // 0
    // Exact. Implicit, so that constants can be written in formulas.
    WideReal(double v);
    // n / d, for constants that no double holds. Undefined for d = 0.
    [[nodiscard]] static auto ratio(std::int64_t n, std::int64_t d) -> WideReal;
    // Decimal such as "-1.25e-3", rounded within 4 units of 2^-512. Undefined when malformed.
    [[nodiscard]] static auto parse(std::string_view text) -> WideReal;

    [[nodiscard]] auto defined() const noexcept -> bool { return defined_; }
    [[nodiscard]] auto is_zero() const noexcept -> bool { return defined_ && !nonzero_; }
    [[nodiscard]] auto negative() const noexcept -> bool { return negative_; }
    // e with 2^(e-1) <= |x| < 2^e; -2^60 for 0 and for an undefined number, so that exponents can be
    // subtracted safely.
    [[nodiscard]] auto exponent() const noexcept -> std::int64_t;

    // The nearest double: 0 below its range, an infinity above it, NaN when undefined.
    [[nodiscard]] auto to_double() const -> double;
    // The same as a Result: domain_error when undefined, overflow above the range of double.
    [[nodiscard]] auto rounded() const -> Result<double>;

    [[nodiscard]] auto abs() const -> WideReal;
    [[nodiscard]] auto operator-() const -> WideReal;
    // x * 2^n, exact.
    [[nodiscard]] auto scaled(std::int64_t n) const -> WideReal;
    // x without the bits below its highest 64 `words`, so |result| <= |x|. Products of such numbers take less time: the
    // working precision of a computation that needs fewer bits.
    [[nodiscard]] auto truncated(int words) const -> WideReal;
    // The integer nearest to x, a half away from 0. Exact.
    [[nodiscard]] auto nearest_integer() const -> WideReal;

    friend auto operator+(const WideReal& a, const WideReal& b) -> WideReal;
    friend auto operator-(const WideReal& a, const WideReal& b) -> WideReal;
    friend auto operator*(const WideReal& a, const WideReal& b) -> WideReal;
    friend auto operator/(const WideReal& a, const WideReal& b) -> WideReal;
    auto operator+=(const WideReal& o) -> WideReal& { return *this = *this + o; }
    auto operator-=(const WideReal& o) -> WideReal& { return *this = *this - o; }
    auto operator*=(const WideReal& o) -> WideReal& { return *this = *this * o; }
    auto operator/=(const WideReal& o) -> WideReal& { return *this = *this / o; }
    // By value. Undefined numbers are unordered, and not equal to anything.
    friend auto operator<=>(const WideReal& a, const WideReal& b) -> std::partial_ordering;
    friend auto operator==(const WideReal& a, const WideReal& b) -> bool { return (a <=> b) == 0; }

private:
    using Fraction = FixedInteger<kLimbs>;
    static auto undefined() -> WideReal;
    // v / 2^(64 Words) * 2^exponent, where the highest bits of v may be 0. Bits that do not fit are dropped.
    template <std::size_t Words>
    static auto normalized(bool negative, std::int64_t exponent, const FixedInteger<Words>& v) -> WideReal;
    // The same for a fraction whose highest bit is set.
    static auto make(bool negative, std::int64_t exponent, const Fraction& v) -> WideReal;
    static auto add_magnitudes(const WideReal& a, const WideReal& b) -> WideReal;       // |a| >= |b|
    static auto subtract_magnitudes(const WideReal& a, const WideReal& b) -> WideReal;  // |a| >= |b|
    static auto compare_magnitudes(const WideReal& a, const WideReal& b) -> std::strong_ordering;

    Fraction fraction_;  // times 2^-kBits, in [1/2, 1) when nonzero
    std::int64_t exponent_ = 0;
    bool negative_ = false;
    bool nonzero_ = false;
    bool defined_ = true;
};

struct WideComplex {
    WideReal re;
    WideReal im;

    WideComplex() = default;
    WideComplex(WideReal real, WideReal imag = {}) : re(std::move(real)), im(std::move(imag)) {}
    WideComplex(double real) : re(real) {}
    WideComplex(std::complex<double> z) : re(z.real()), im(z.imag()) {}

    [[nodiscard]] auto defined() const noexcept -> bool { return re.defined() && im.defined(); }
    [[nodiscard]] auto is_zero() const noexcept -> bool { return re.is_zero() && im.is_zero(); }
    // The larger exponent of the parts: |z| lies in [2^(e-1), 2^(e+1/2)).
    [[nodiscard]] auto exponent() const noexcept -> std::int64_t { return std::max(re.exponent(), im.exponent()); }
    [[nodiscard]] auto rounded() const -> Result<std::complex<double>>;
    [[nodiscard]] auto conj() const -> WideComplex { return {re, -im}; }
    [[nodiscard]] auto norm() const -> WideReal { return re * re + im * im; }  // |z|^2
    [[nodiscard]] auto scaled(std::int64_t n) const -> WideComplex { return {re.scaled(n), im.scaled(n)}; }
    [[nodiscard]] auto truncated(int words) const -> WideComplex { return {re.truncated(words), im.truncated(words)}; }
    [[nodiscard]] auto operator-() const -> WideComplex { return {-re, -im}; }

    friend auto operator+(const WideComplex& a, const WideComplex& b) -> WideComplex { return {a.re + b.re, a.im + b.im}; }
    friend auto operator-(const WideComplex& a, const WideComplex& b) -> WideComplex { return {a.re - b.re, a.im - b.im}; }
    friend auto operator*(const WideComplex& a, const WideComplex& b) -> WideComplex;
    friend auto operator/(const WideComplex& a, const WideComplex& b) -> WideComplex;
    auto operator+=(const WideComplex& o) -> WideComplex& { return *this = *this + o; }
    auto operator-=(const WideComplex& o) -> WideComplex& { return *this = *this - o; }
    auto operator*=(const WideComplex& o) -> WideComplex& { return *this = *this * o; }
    auto operator/=(const WideComplex& o) -> WideComplex& { return *this = *this / o; }
    friend auto operator==(const WideComplex& a, const WideComplex& b) -> bool = default;
};

[[nodiscard]] auto wide_pi() -> const WideReal&;
[[nodiscard]] auto wide_ln2() -> const WideReal&;
[[nodiscard]] auto wide_euler_gamma() -> const WideReal&;

// Undefined for x < 0. With fewer `words` the relative error is below 2^(8 - 64 words), in less time.
[[nodiscard]] auto wide_sqrt(const WideReal& x, int words = WideReal::kLimbs) -> WideReal;
[[nodiscard]] auto wide_exp(const WideReal& x) -> WideReal;
[[nodiscard]] auto wide_log(const WideReal& x) -> WideReal;  // undefined for x <= 0
[[nodiscard]] auto wide_pow(const WideReal& x, const WideReal& y) -> WideReal;  // x > 0; for x <= 0 the result is undefined (defined() is false), with no error
// Relative error below 2^-480, near the zeros too.
[[nodiscard]] auto wide_sinh(const WideReal& x) -> WideReal;
[[nodiscard]] auto wide_cosh(const WideReal& x) -> WideReal;

// sin and cos. The absolute error is below 2^-500 max(1, |x|); undefined for |x| >= 2^128.
struct WideSinCos {
    WideReal sin;
    WideReal cos;
};
[[nodiscard]] auto wide_sincos(const WideReal& x) -> WideSinCos;
// sin(pi x) and cos(pi x), exactly 0 at their zeros and with a relative error below 2^-480 near them.
[[nodiscard]] auto wide_sincos_pi(const WideReal& x) -> WideSinCos;
// The angle of the point (x, y) in (-pi, pi]; 0 at the origin.
[[nodiscard]] auto wide_atan2(const WideReal& y, const WideReal& x) -> WideReal;

[[nodiscard]] auto wide_abs(const WideComplex& z) -> WideReal;
// Principal values: the cut is (-inf, 0], and belongs to the upper half plane.
[[nodiscard]] auto wide_sqrt(const WideComplex& z, int words = WideReal::kLimbs) -> WideComplex;  // `words` as for a real x
[[nodiscard]] auto wide_log(const WideComplex& z) -> WideComplex;                         // undefined at 0
[[nodiscard]] auto wide_pow(const WideComplex& z, const WideComplex& a) -> WideComplex;  // exp(a log z); 0^0 = 1, and 0 for Re a > 0
[[nodiscard]] auto wide_exp(const WideComplex& z) -> WideComplex;
[[nodiscard]] auto wide_sin(const WideComplex& z) -> WideComplex;
[[nodiscard]] auto wide_cos(const WideComplex& z) -> WideComplex;
[[nodiscard]] auto wide_sin_pi(const WideComplex& z) -> WideComplex;  // sin(pi z), exactly 0 at the integers
// z^n by squaring.
[[nodiscard]] auto wide_power(const WideComplex& z, std::int64_t n) -> WideComplex;

// The n-point Gauss rule for the integral from -1 to 1: exact for polynomials of degree up to 2n - 1. Nodes and weights
// have an absolute error below 2^-490. The rules are computed once and kept. There are no nodes for n = 0 and n > 1000.
struct WideGaussRule {
    std::vector<WideReal> nodes;  // ascending
    std::vector<WideReal> weights;
};
[[nodiscard]] auto wide_gauss_legendre(std::size_t n) -> std::shared_ptr<const WideGaussRule>;

// 1 / Gamma(z), entire: exactly 0 at the poles of Gamma.
[[nodiscard]] auto wide_reciprocal_gamma(const WideComplex& z) -> WideComplex;
[[nodiscard]] auto wide_gamma(const WideComplex& z) -> WideComplex;  // undefined at the poles
// psi(z) = Gamma'(z) / Gamma(z); undefined at the poles. Relative to max(1, |psi|).
[[nodiscard]] auto wide_digamma(const WideComplex& z) -> WideComplex;

}  // namespace nimblecas
