// NimbleCAS: complex numbers of any precision with a bound of their error.
// @author Olumuyiwa Oluwasanmi
//
// A ComplexBall is a real and an imaginary part, each a Ball of nimblecas.big_ball: the number that is meant lies in both. Every operation gives
// a ball that holds the result for all numbers in its operands. For the special functions with any number of digits;
// nimblecas.big_elementary rounds the elementary functions correctly.
//
// `lost` in a part means that more bits may help, `failure` that they do not: division_by_zero, domain_error for the logarithm of 0.
// The arguments of log, arg, sqrt and pow have to keep away from the cut (-inf, 0]: a ball that touches it and is not real is lost.
// A real number below 0 belongs to the side above, with the argument pi.

export module nimblecas.big_complex;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.bigrational;
import nimblecas.big_ball;

export namespace nimblecas::balls {

struct ComplexBall {
    Ball re;
    Ball im;

    [[nodiscard]] auto usable() const -> bool { return re.usable() && im.usable(); }
    [[nodiscard]] auto failure() const -> std::optional<MathError> { return re.failure ? re.failure : im.failure; }
    [[nodiscard]] auto is_real() const -> bool { return im.exact_zero(); }
    [[nodiscard]] auto exact_zero() const -> bool { return re.exact_zero() && im.exact_zero(); }
    // Whether 0 lies in the ball, as far as can be told.
    [[nodiscard]] auto may_be_zero() const -> bool;
};
[[nodiscard]] auto real_ball(Ball a) -> ComplexBall;
[[nodiscard]] auto complex_ball(std::int64_t re, std::int64_t im = 0) -> ComplexBall;
[[nodiscard]] auto complex_ball(std::complex<double> z) -> ComplexBall;  // exact; a failure unless z is finite
[[nodiscard]] auto complex_failure(MathError e) -> ComplexBall;
// An upper bound of |z| for all z of the ball. The ball has to be usable.
[[nodiscard]] auto upper_bound(const Ball& a) -> Radius;
[[nodiscard]] auto upper_bound(const ComplexBall& z) -> Radius;
// Each part with the radius increased by r.
[[nodiscard]] auto widened(ComplexBall z, const Radius& r) -> ComplexBall;

// The middles, exactly, and a radius for each part. The failure, or not_converged for a ball that is lost.
struct ComplexBounded {
    BigFloat re;
    BigFloat im;
    BigFloat radius;
};
[[nodiscard]] auto to_bounded(const ComplexBall& z) -> Result<ComplexBounded>;
// Whether the two can stand for one number: their parts overlap. False for one that is not usable.
[[nodiscard]] auto overlap(const ComplexBall& a, const ComplexBall& b) -> bool;

class ComplexArithmetic {
public:
    explicit constexpr ComplexArithmetic(std::int64_t bits) : bits_(std::max<std::int64_t>(bits, 8)), real_(bits) {}

    [[nodiscard]] auto bits() const noexcept -> std::int64_t { return bits_; }
    [[nodiscard]] auto real() const noexcept -> const Arithmetic& { return real_; }

    [[nodiscard]] auto rational(const BigRational& q) const -> Ball;
    [[nodiscard]] auto add(const ComplexBall& a, const ComplexBall& b) const -> ComplexBall;
    [[nodiscard]] auto subtract(const ComplexBall& a, const ComplexBall& b) const -> ComplexBall;
    [[nodiscard]] auto multiply(const ComplexBall& a, const ComplexBall& b) const -> ComplexBall;
    [[nodiscard]] auto multiply(const ComplexBall& a, const Ball& b) const -> ComplexBall;
    [[nodiscard]] auto divide(const ComplexBall& a, const ComplexBall& b) const -> ComplexBall;
    [[nodiscard]] auto divide(const ComplexBall& a, const Ball& b) const -> ComplexBall;
    [[nodiscard]] auto power(const ComplexBall& z, std::int64_t n) const -> ComplexBall;  // z^0 = 1

    [[nodiscard]] auto norm(const ComplexBall& z) const -> Ball;      // |z|^2
    [[nodiscard]] auto modulus(const ComplexBall& z) const -> Ball;   // |z|
    [[nodiscard]] auto argument(const ComplexBall& z) const -> Ball;  // in (-pi, pi]; domain_error for 0

    [[nodiscard]] auto exp(const ComplexBall& z) const -> ComplexBall;
    [[nodiscard]] auto log(const ComplexBall& z) const -> ComplexBall;
    [[nodiscard]] auto sqrt(const ComplexBall& z) const -> ComplexBall;
    [[nodiscard]] auto sin_pi(const ComplexBall& z) const -> ComplexBall;  // sin(pi z)
    [[nodiscard]] auto cos_pi(const ComplexBall& z) const -> ComplexBall;
    [[nodiscard]] auto pow(const ComplexBall& z, const ComplexBall& w) const -> ComplexBall;  // exp(w log z)
    [[nodiscard]] auto root_of_unity(std::int64_t k, std::int64_t n) const -> ComplexBall;    // exp(2 pi i k / n), 1 <= n <= 2^40

private:
    std::int64_t bits_;
    Arithmetic real_;
};
[[nodiscard]] auto operator-(ComplexBall z) -> ComplexBall;
[[nodiscard]] auto conjugate(ComplexBall z) -> ComplexBall;

}  // namespace nimblecas::balls
