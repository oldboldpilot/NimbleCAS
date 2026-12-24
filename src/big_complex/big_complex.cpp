// Complex numbers with a bound of their error: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.big_complex;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.bigrational;
import nimblecas.big_ball;

namespace nimblecas::balls {
namespace {

auto lost_ball() -> Ball {
    Ball b;
    b.lost = true;
    return b;
}
// An exact 0 times any number is 0: the sign of the zero does not matter here.
auto times(const Arithmetic& a, const Ball& x, const Ball& y) -> Ball {
    return x.usable() && y.usable() && (x.exact_zero() || y.exact_zero()) ? Ball{} : a.multiply(x, y);
}
// arctan(q) for a small q: |arctan(q) - q| <= |q|^3 / 3.
auto small_angle(const Ball& q) -> Ball {
    if (!q.usable()) {
        return q;
    }
    const Radius u = upper_bound(q);
    return widened(q, u * u * u);
}
auto certain(const Ball& a) -> bool { return a.has_sign() && !a.exact_zero(); }

}  // namespace

auto ComplexBall::may_be_zero() const -> bool { return !certain(re) && !certain(im); }
auto real_ball(Ball a) -> ComplexBall { return {std::move(a), Ball{}}; }
auto complex_ball(std::int64_t re, std::int64_t im) -> ComplexBall { return {whole(re), whole(im)}; }
auto complex_ball(std::complex<double> z) -> ComplexBall { return {from_double(z.real()), from_double(z.imag())}; }
auto complex_failure(MathError e) -> ComplexBall { return {fails(e), fails(e)}; }
auto operator-(ComplexBall z) -> ComplexBall { return {-std::move(z.re), -std::move(z.im)}; }
auto conjugate(ComplexBall z) -> ComplexBall { return {std::move(z.re), -std::move(z.im)}; }

auto upper_bound(const Ball& a) -> Radius {
    if (a.m.is_zero()) {
        return a.r;
    }
    // The highest 31 bits, rounded up where some are left out, and the radius.
    const std::int64_t skipped = std::max<std::int64_t>(a.m.bit_length() - 31, 0);
    const std::uint64_t head = a.m.abs().shifted_right(static_cast<std::uint64_t>(skipped)).to_u64().value_or(0);
    return Radius{skipped > 0 ? head + 1 : head, a.e + skipped} + a.r;
}
auto upper_bound(const ComplexBall& z) -> Radius { return upper_bound(z.re) + upper_bound(z.im); }
auto widened(ComplexBall z, const Radius& r) -> ComplexBall { return {widened(std::move(z.re), r), widened(std::move(z.im), r)}; }

auto to_bounded(const ComplexBall& z) -> Result<ComplexBounded> {
    return zip_results(to_bigfloat(z.re), to_bigfloat(z.im)).transform([](const auto& parts) {
        const auto& [re, im] = parts;
        return ComplexBounded{re.middle, im.middle, re.radius < im.radius ? im.radius : re.radius};
    });
}
auto overlap(const ComplexBall& a, const ComplexBall& b) -> bool {
    const auto meet = [](const Ball& x, const Ball& y) {
        // The difference of the middles, exactly.
        const std::int64_t low = std::min(x.e, y.e);
        const auto at = [&](const Ball& v) { return v.m.shifted_left(static_cast<std::uint64_t>(v.e - low)); };
        const Ball gap{at(x).subtract(at(y)), low, x.r + y.r};
        return gap.m.is_zero() || !gap.has_sign();
    };
    return a.usable() && b.usable() && meet(a.re, b.re) && meet(a.im, b.im);
}

auto ComplexArithmetic::rational(const BigRational& q) const -> Ball { return real_.divide(whole(q.numerator()), whole(q.denominator())); }

auto ComplexArithmetic::add(const ComplexBall& a, const ComplexBall& b) const -> ComplexBall { return {real_.add(a.re, b.re), real_.add(a.im, b.im)}; }
auto ComplexArithmetic::subtract(const ComplexBall& a, const ComplexBall& b) const -> ComplexBall { return add(a, -b); }
auto ComplexArithmetic::multiply(const ComplexBall& a, const ComplexBall& b) const -> ComplexBall {
    return {real_.subtract(times(real_, a.re, b.re), times(real_, a.im, b.im)), real_.add(times(real_, a.re, b.im), times(real_, a.im, b.re))};
}
auto ComplexArithmetic::multiply(const ComplexBall& a, const Ball& b) const -> ComplexBall { return {times(real_, a.re, b), times(real_, a.im, b)}; }
auto ComplexArithmetic::divide(const ComplexBall& a, const Ball& b) const -> ComplexBall { return {real_.divide(a.re, b), real_.divide(a.im, b)}; }
auto ComplexArithmetic::divide(const ComplexBall& a, const ComplexBall& b) const -> ComplexBall {
    return b.is_real() ? divide(a, b.re) : divide(multiply(a, conjugate(b)), norm(b));
}
auto ComplexArithmetic::power(const ComplexBall& z, std::int64_t n) const -> ComplexBall {
    ComplexBall result = complex_ball(1);
    ComplexBall square = z;
    for (std::uint64_t k = n < 0 ? 0 - static_cast<std::uint64_t>(n) : static_cast<std::uint64_t>(n); k != 0; k /= 2) {
        if (k % 2 == 1) {
            result = multiply(result, square);
        }
        if (k > 1) {
            square = multiply(square, square);
        }
    }
    return n < 0 ? divide(complex_ball(1), result) : result;
}

auto ComplexArithmetic::norm(const ComplexBall& z) const -> Ball { return z.is_real() ? real_.square(z.re) : real_.add(real_.square(z.re), real_.square(z.im)); }
auto ComplexArithmetic::modulus(const ComplexBall& z) const -> Ball { return z.is_real() && z.re.has_sign() ? magnitude(z.re) : real_.sqrt(norm(z)); }
auto ComplexArithmetic::argument(const ComplexBall& z) const -> Ball {
    if (!z.usable()) {
        return z.re.usable() ? z.im : z.re;
    }
    if (z.exact_zero()) {
        return fails(MathError::domain_error);
    }
    const bool x = certain(z.re);
    const bool y = certain(z.im);
    if (z.is_real()) {
        return !x ? lost_ball() : z.re.negative() ? real_.pi() : Ball{};
    }
    if (x && !y) {
        // About the positive axis; at the negative one the argument jumps.
        return z.re.negative() ? lost_ball() : small_angle(real_.divide(z.im, z.re));
    }
    if (y && !x) {
        const Ball quarter = with_sign(scaled(real_.pi(), -1), z.im.negative());
        return z.re.exact_zero() ? quarter : real_.subtract(quarter, small_angle(real_.divide(z.re, z.im)));
    }
    return x && y ? real_.atan2(z.im, z.re) : lost_ball();
}

auto ComplexArithmetic::exp(const ComplexBall& z) const -> ComplexBall {
    const Ball size = real_.exp(z.re);
    if (z.is_real()) {
        return real_ball(size);
    }
    const SineCosine turn = real_.sincos(z.im);
    return {times(real_, size, turn.cos), times(real_, size, turn.sin)};
}
auto ComplexArithmetic::log(const ComplexBall& z) const -> ComplexBall {
    if (z.usable() && z.exact_zero()) {
        return complex_failure(MathError::domain_error);
    }
    if (z.usable() && z.is_real() && !z.re.has_sign()) {
        return {lost_ball(), lost_ball()};
    }
    return {z.is_real() ? real_.log(magnitude(z.re)) : scaled(real_.log(norm(z)), -1), argument(z)};
}
auto ComplexArithmetic::sqrt(const ComplexBall& z) const -> ComplexBall {
    if (!z.usable() || z.exact_zero()) {
        return z;
    }
    const bool left = certain(z.re) && z.re.negative();
    if (z.is_real()) {
        return left ? ComplexBall{Ball{}, real_.sqrt(-z.re)} : real_ball(real_.sqrt(z.re));
    }
    if (left && !z.im.has_sign()) {
        return {lost_ball(), lost_ball()};
    }
    // The larger part from a sum that does not cancel, the other one from 2 re im = Im z.
    const Ball large = real_.sqrt(scaled(real_.add(modulus(z), left ? -z.re : z.re), -1));
    const Ball small = real_.divide(scaled(z.im, -1), large);
    return left ? ComplexBall{magnitude(small), with_sign(large, z.im.negative())} : ComplexBall{large, small};
}

auto ComplexArithmetic::sin_pi(const ComplexBall& z) const -> ComplexBall {
    const SineCosine x = real_.sincos_pi(z.re);
    if (z.is_real()) {
        return real_ball(x.sin);
    }
    const Ball y = times(real_, real_.pi(), z.im);
    return {times(real_, x.sin, real_.cosh(y)), times(real_, x.cos, real_.sinh(y))};
}
auto ComplexArithmetic::cos_pi(const ComplexBall& z) const -> ComplexBall {
    const SineCosine x = real_.sincos_pi(z.re);
    if (z.is_real()) {
        return real_ball(x.cos);
    }
    const Ball y = times(real_, real_.pi(), z.im);
    return {times(real_, x.cos, real_.cosh(y)), -times(real_, x.sin, real_.sinh(y))};
}
auto ComplexArithmetic::pow(const ComplexBall& z, const ComplexBall& w) const -> ComplexBall {
    // More bits, for the size of the exponent.
    const std::int64_t size = w.usable() ? std::clamp<std::int64_t>(upper_bound(w).top(), 0, 4096) : 0;
    const ComplexArithmetic more{bits_ + 32 + size};
    return add(more.exp(more.multiply(w, more.log(z))), ComplexBall{});
}
auto ComplexArithmetic::root_of_unity(std::int64_t k, std::int64_t n) const -> ComplexBall {
    if (n < 1 || n > (std::int64_t{1} << 40)) {
        return complex_failure(MathError::domain_error);
    }
    // In lowest terms, so that the multiples of a quarter turn are exact.
    const std::int64_t rest = k % n;
    const std::int64_t g = std::gcd(rest, n);
    const SineCosine turn = real_.sincos_pi(real_.divide(whole(2 * (rest / g)), whole(n / g)));
    return {turn.cos, turn.sin};
}

}  // namespace nimblecas::balls
