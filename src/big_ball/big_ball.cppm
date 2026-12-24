// Real numbers of any precision with a bound of their error, and the elementary functions of them.
// @author Olumuyiwa Oluwasanmi
//
// A Ball is a middle m 2^e and a radius: the number that is meant lies within it. Every operation gives a ball that holds the
// result for all numbers in its operands, so that a computation proves its own accuracy; when that is not enough, it is
// repeated with more bits (`decided` tells when a rounding is certain). No function of the system library takes part, so that
// the results are the same on every platform.
//
// For the modules that need a proved bound. nimblecas.big_elementary has the functions of a complex number, rounded
// correctly; nimblecas.interval_arithmetic has intervals of doubles; nimblecas.widefloat is faster, with 512 bits and no bounds.
//
// Errors travel in the balls: `failure` is division_by_zero, domain_error (the logarithm of a number that is not positive,
// the root of a negative one), overflow (an exponent beyond 2^60, or 2^20 for the argument of sin and cos) or not_implemented
// (constants beyond 65000 bits). `lost` means that the bits were too few to say anything.

export module nimblecas.big_ball;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigfloat;

export namespace nimblecas::balls {

// An upper bound m 2^e with m < 2^32, which every maker of one has to keep: every operation rounds up.
struct Radius {
    std::uint64_t m = 0;
    std::int64_t e = 0;

    [[nodiscard]] auto is_zero() const noexcept -> bool { return m == 0; }
    // An e' with m 2^e < 2^e'.
    [[nodiscard]] auto top() const noexcept -> std::int64_t { return m == 0 ? -(std::int64_t{1} << 61) : e + std::bit_width(m); }
};
auto operator+(const Radius& a, const Radius& b) -> Radius;
auto operator*(const Radius& a, const Radius& b) -> Radius;
// b must not be 0.
auto operator/(const Radius& a, const Radius& b) -> Radius;
[[nodiscard]] auto power_of_two(std::int64_t e) -> Radius;

// A number within r of m 2^e. An exact 0 has a sign, as in IEEE 754. `lost` says that nothing is known but that more bits may
// help, and `failure` that they do not.
struct Ball {
    BigInt m;
    std::int64_t e = 0;
    Radius r;
    bool minus = false;  // the sign of an exact 0
    bool lost = false;
    std::optional<MathError> failure;

    [[nodiscard]] auto exact_zero() const -> bool { return m.is_zero() && r.is_zero() && !lost && !failure; }
    [[nodiscard]] auto usable() const -> bool { return !lost && !failure; }
    // |m 2^e| < 2^top().
    [[nodiscard]] auto top() const -> std::int64_t { return m.is_zero() ? -(std::int64_t{1} << 61) : e + m.bit_length(); }
    // Whether the sign is certain; an exact 0 has its own.
    [[nodiscard]] auto has_sign() const -> bool;
    [[nodiscard]] auto negative() const -> bool { return m.is_zero() ? minus : m.is_negative(); }
};
[[nodiscard]] auto whole(std::int64_t v) -> Ball;
[[nodiscard]] auto whole(BigInt v) -> Ball;
[[nodiscard]] auto from_double(double v) -> Ball;         // exact; a failure unless v is finite
[[nodiscard]] auto from_bigfloat(const BigFloat& v) -> Ball;  // exact
[[nodiscard]] auto fails(MathError e) -> Ball;
auto operator-(Ball a) -> Ball;
[[nodiscard]] auto magnitude(Ball a) -> Ball;
[[nodiscard]] auto with_sign(Ball a, bool negative) -> Ball;  // for a >= 0
[[nodiscard]] auto scaled(Ball a, std::int64_t n) -> Ball;     // a 2^n
// The ball about a's middle with the radius a.r + r.
[[nodiscard]] auto widened(Ball a, const Radius& r) -> Ball;

// The middle, exactly, and the radius. The failure of the ball, or not_converged when it is lost.
struct Bounded {
    BigFloat middle;
    BigFloat radius;
};
[[nodiscard]] auto to_bigfloat(const Ball& a) -> Result<Bounded>;

struct SineCosine {
    Ball sin;
    Ball cos;
};

// Arithmetic with a number of bits, at least 8. A result that fits into them and is known exactly has the radius 0.
class Arithmetic {
public:
    explicit constexpr Arithmetic(std::int64_t bits) : bits_(std::max<std::int64_t>(bits, 8)) {}

    [[nodiscard]] auto add(const Ball& a, const Ball& b) const -> Ball;
    [[nodiscard]] auto subtract(const Ball& a, const Ball& b) const -> Ball { return add(a, -b); }
    [[nodiscard]] auto multiply(const Ball& a, const Ball& b) const -> Ball;
    [[nodiscard]] auto divide(const Ball& a, const Ball& b) const -> Ball;  // a failure for b = 0
    [[nodiscard]] auto sqrt(const Ball& a) const -> Ball;                    // for a >= 0; what is below 0 in a is cut off
    [[nodiscard]] auto square(const Ball& a) const -> Ball { return multiply(a, a); }

    [[nodiscard]] auto exp(const Ball& x) const -> Ball;
    [[nodiscard]] auto expm1(const Ball& x) const -> Ball;
    [[nodiscard]] auto sinh(const Ball& x) const -> Ball;
    [[nodiscard]] auto cosh(const Ball& x) const -> Ball;
    [[nodiscard]] auto log(const Ball& x) const -> Ball;    // for x > 0
    [[nodiscard]] auto log1p(const Ball& x) const -> Ball;  // for x > -1
    [[nodiscard]] auto sincos(const Ball& x) const -> SineCosine;
    [[nodiscard]] auto sincos_pi(const Ball& x) const -> SineCosine;  // sin(pi x) and cos(pi x)
    [[nodiscard]] auto atan2(const Ball& y, const Ball& x) const -> Ball;
    [[nodiscard]] auto pi() const -> Ball;
    [[nodiscard]] auto ln2() const -> Ball;

private:
    [[nodiscard]] auto trimmed(Ball a) const -> Ball;
    [[nodiscard]] auto atan_of_ratio(const Ball& small, const Ball& large) const -> Ball;  // 0 <= small <= large

    std::int64_t bits_;
};

// m 2^e, |m 2^e| of a ball rounded to `prec` bits and to a multiple of 2^lowest, ties to even.
struct Rounded {
    BigInt m;
    std::int64_t e = 0;
    bool minus = false;
};
// Nothing when the bound does not decide. With `patient` false a ball around a point half way between two results, with a radius
// below 2^-(prec + 1000) of it, is taken for that point: for numbers that can be algebraic, when more bits do not help.
[[nodiscard]] auto decided(const Ball& a, std::int64_t prec, std::int64_t lowest, bool patient) -> std::optional<Rounded>;

}  // namespace nimblecas::balls
