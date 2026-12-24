// Fuzz tests for nimblecas.big_ball (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The law of a ball: f of it holds f of every number in it. The number is drawn in the ball and f is computed again with many
// more bits. The values themselves are compared with nimblecas.widefloat, which has other formulas and other integers.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.big_ball;
import nimblecas.widefloat;
import nimblecas.fuzz;

using namespace nimblecas;
using balls::Arithmetic;
using balls::Ball;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

constexpr Arithmetic kExact{20000};
constexpr std::array<std::string_view, 15> kNames{"exp", "expm1", "sinh", "cosh", "log", "log1p", "sin", "cos", "sin_pi", "cos_pi", "sqrt", "add", "multiply", "divide", "atan2"};
auto value(std::string_view f, const Ball& x, const Ball& y, std::int64_t bits) -> Ball {
    const Arithmetic a{bits};
    return f == "exp"        ? a.exp(x)
           : f == "expm1"    ? a.expm1(x)
           : f == "sinh"     ? a.sinh(x)
           : f == "cosh"     ? a.cosh(x)
           : f == "log"      ? a.log(x)
           : f == "log1p"    ? a.log1p(x)
           : f == "sin"      ? a.sincos(x).sin
           : f == "cos"      ? a.sincos(x).cos
           : f == "sin_pi"   ? a.sincos_pi(x).sin
           : f == "cos_pi"   ? a.sincos_pi(x).cos
           : f == "sqrt"     ? a.sqrt(x)
           : f == "add"      ? a.add(x, y)
           : f == "multiply" ? a.multiply(x, y)
           : f == "divide"   ? a.divide(x, y)
                             : a.atan2(x, y);
}
auto name_of(std::int64_t i) -> std::string_view { return kNames[static_cast<std::size_t>(i)]; }
auto exact_ball(const balls::Radius& r) -> Ball { return {BigInt::from_u64(r.m), r.e, {}}; }
auto apart(const Ball& a, const Ball& b) -> bool {
    const Ball distance = balls::magnitude(kExact.subtract(Ball{a.m, a.e, {}}, Ball{b.m, b.e, {}}));
    return kExact.subtract(kExact.add(exact_ball(a.r), exact_ball(b.r)), distance).m.is_negative();
}

// The ball about x with the radius 2^-k |x|, or 2^-k about 0, and the point x + t r in it.
struct Drawn {
    Ball ball;
    Ball point;
};
auto drawn(double x, std::int64_t k, double t) -> Drawn {
    const Ball middle = balls::from_double(x);
    const balls::Radius r = k > 200 ? balls::Radius{} : balls::power_of_two((middle.exact_zero() ? 0 : middle.top()) - k);
    // Without a radius the point is the middle, with the sign of a zero.
    return {balls::widened(middle, r), r.is_zero() ? middle : kExact.add(middle, kExact.multiply(balls::from_double(t), exact_ball(r)))};
}

auto encloses(std::int64_t which, double x, std::int64_t kx, double tx, double y, std::int64_t ky, double ty, std::int64_t bits) -> fuzz::Verdict {
    const std::string_view f = name_of(which);
    const Drawn a = drawn(x, kx, tx);
    const Drawn b = drawn(y, ky, ty);
    const Ball wide = value(f, a.ball, b.ball, bits);
    const Ball sharp = value(f, a.point, b.point, 400);
    if (!wide.usable()) {
        // A failure says that no number of bits helps, so that the point must fail as well.
        return holds(wide.lost || !sharp.usable(), std::format("{}: gave up", f));
    }
    if (!sharp.usable()) {
        return sharp.failure == MathError::domain_error ? holds(f == "sqrt", std::format("{}: the point fails", f)) : fuzz::skip();
    }
    return holds(!apart(wide, sharp), std::format("{}: the ball does not hold the value", f));
}

auto wide_number(const Ball& a) -> WideReal {
    constexpr std::uint64_t kPiece = 50;
    const auto pieces = static_cast<std::uint64_t>(a.m.bit_length()) / kPiece + 1;
    const BigInt m = a.m.abs();
    const WideReal sum = std::ranges::fold_left(std::views::iota(std::uint64_t{0}, pieces), WideReal{}, [&](const WideReal& s, std::uint64_t i) {
        const BigInt above = m.shifted_right(i * kPiece);
        const BigInt piece = above.subtract(above.shifted_right(kPiece).shifted_left(kPiece));
        return s + WideReal{static_cast<double>(piece.to_i64().value_or(0))}.scaled(static_cast<std::int64_t>(i * kPiece));
    });
    return (a.m.is_negative() ? -sum : sum).scaled(a.e);
}
auto reference(std::string_view f, const WideReal& x, const WideReal& y) -> WideReal {
    return f == "exp"        ? wide_exp(x)
           : f == "expm1"    ? wide_exp(x) - 1.0
           : f == "sinh"     ? wide_sinh(x)
           : f == "cosh"     ? wide_cosh(x)
           : f == "log"      ? wide_log(x)
           : f == "log1p"    ? wide_log(x + 1.0)
           : f == "sin"      ? wide_sincos(x).sin
           : f == "cos"      ? wide_sincos(x).cos
           : f == "sin_pi"   ? wide_sincos_pi(x).sin
           : f == "cos_pi"   ? wide_sincos_pi(x).cos
           : f == "sqrt"     ? wide_sqrt(x)
           : f == "add"      ? x + y
           : f == "multiply" ? x * y
           : f == "divide"   ? x / y
                             : wide_atan2(x, y);
}
// Exact arguments: the value is that of widefloat, and the bound is within a few units of the last bit.
auto agrees_with_widefloat(std::int64_t which, double x, double y) -> fuzz::Verdict {
    constexpr std::int64_t kBits = 260;
    const std::string_view f = name_of(which);
    const auto minus_zero = [](double v) { return v == 0.0 && std::signbit(v); };
    if (f == "atan2" && (minus_zero(x) || minus_zero(y))) {
        return fuzz::skip();  // a WideReal has no -0
    }
    const Ball a = value(f, balls::from_double(x), balls::from_double(y), kBits);
    const WideReal w = reference(f, x, y);
    if (!a.usable() || !w.defined()) {
        return holds(!a.lost && a.usable() == w.defined(), std::format("{}: one refuses", f));
    }
    if (a.exact_zero() || w.is_zero()) {
        return holds(a.exact_zero() && w.is_zero(), std::format("{}: one is 0", f));
    }
    const WideReal bound = wide_number(exact_ball(a.r)) + w.abs().scaled(-400);
    // Near a zero of sin and cos the bound is that of a number of size 1.
    const std::int64_t loss = f == "cos" || f == "sin" || f == "cos_pi" || f == "sin_pi" ? 70 : 12;
    if ((wide_number(a) - w).abs() > bound) {
        return std::format("{}: another value", f);
    }
    return holds(a.r.is_zero() || a.r.top() <= a.top() - kBits + loss, std::format("{}: a wide bound", f));
}

// Both ends of the ball round to what is given, and to different numbers when nothing is given.
auto rounds_both_ends(double x, double tail, std::int64_t k, std::int64_t prec) -> fuzz::Verdict {
    const Ball middle = kExact.add(balls::from_double(x), balls::from_double(tail));
    if (middle.exact_zero()) {
        return fuzz::skip();
    }
    const Ball radius = exact_ball(balls::power_of_two(middle.top() - k));
    const auto rounded = [prec](const Ball& v) { return BigFloat::from_parts(v.m, v.e, prec); };
    if (k > 1000) {
        const auto only = balls::decided(balls::widened(middle, balls::power_of_two(middle.top() - k)), prec, -(std::int64_t{1} << 61), true);
        const bool tie = BigFloat::from_parts(middle.m, middle.e, prec + 1) == BigFloat::from_parts(middle.m, middle.e, 4000) && rounded(middle) != BigFloat::from_parts(middle.m, middle.e, 4000);
        return holds(tie ? !only : only && BigFloat::from_parts(only->minus ? only->m.negate() : only->m, only->e, prec) == rounded(middle), "a tiny radius");
    }
    const auto below = rounded(kExact.subtract(middle, radius));
    const auto above = rounded(kExact.add(middle, radius));
    const auto given = balls::decided(balls::widened(middle, balls::power_of_two(middle.top() - k)), prec, -(std::int64_t{1} << 61), true);
    if (!given) {
        return holds(below != above, "nothing, though both ends round to one number");
    }
    const auto result = BigFloat::from_parts(given->minus ? given->m.negate() : given->m, given->e, prec);
    return holds(result == below && result == above, "not what the ends round to");
}

auto equal(const Ball& a, const Ball& b) -> bool { return a.usable() && b.usable() && a.r.is_zero() && b.r.is_zero() && kExact.subtract(a, b).exact_zero(); }

// Making and changing balls is exact.
auto exact_parts(double x, std::int64_t n, std::int64_t k) -> fuzz::Verdict {
    const Ball a = balls::from_double(x);
    const Ball size = balls::magnitude(a);
    if (!equal(balls::whole(n), balls::from_double(static_cast<double>(n))) || !equal(balls::whole(n), balls::whole(BigInt::from_i64(n)))) {
        return "an integer";
    }
    if (!equal(size, balls::from_double(std::abs(x))) || size.negative() || a.negative() != std::signbit(x)) {
        return "the magnitude and the sign";
    }
    const Ball again = balls::with_sign(size, a.negative());
    if (!equal(again, a) || again.negative() != a.negative()) {
        return "the sign and the magnitude do not make the number";
    }
    if (!equal(balls::scaled(a, k), kExact.multiply(a, exact_ball(balls::power_of_two(k)))) || !equal(kExact.square(a), kExact.multiply(a, a))) {
        return "a power of two or a square";
    }
    const auto big = BigFloat::from_double(x, 53);
    if (!big.transform([&](const BigFloat& v) { return equal(balls::from_bigfloat(v), a); }).value_or(false)) {
        return "from a BigFloat";
    }
    return holds(balls::to_bigfloat(a).transform([&](const balls::Bounded& b) { return b.middle.to_double() == x && b.radius.is_zero(); }).value_or(false), "to a BigFloat");
}
// The sign is certain when the radius is smaller than the number, up to a rounding of the bounds.
auto certain_signs(double x, std::int64_t k) -> fuzz::Verdict {
    const Ball a = balls::widened(balls::from_double(x), balls::power_of_two(k));
    const double r = std::ldexp(1.0, static_cast<int>(k));
    return holds(a.has_sign() ? std::abs(x) > r : std::abs(x) <= r * (1.0 + 0x1p-20) + std::abs(x) * 0x1p-20, "the sign");
}
auto failures_go_on(std::int64_t which, std::int64_t code, double y) -> fuzz::Verdict {
    const auto error = static_cast<MathError>(code);
    const Ball bad = balls::fails(error);
    return holds(value(name_of(which), bad, balls::from_double(y), 60).failure == error && !bad.usable() && !bad.has_sign(), std::format("{}: another failure", name_of(which)));
}
auto constants(std::int64_t bits) -> fuzz::Verdict {
    const Arithmetic a{bits};
    const Arithmetic more{bits + 40};
    const Ball half_turn = a.sincos(a.pi()).sin;
    if (half_turn.has_sign() || half_turn.r.top() > 8 - bits || apart(a.pi(), more.pi())) {
        return "pi";
    }
    return holds(!apart(a.exp(a.ln2()), balls::whole(2)) && !apart(a.ln2(), more.log(balls::whole(2))), "ln 2");
}

auto image(std::int64_t which, double x, double y, std::int64_t bits) -> Result<double> {
    return balls::to_bigfloat(value(name_of(which), balls::from_double(x), balls::from_double(y), bits)).and_then([](const balls::Bounded& b) -> Result<double> {
        const double v = b.middle.to_double();
        return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::overflow);
    });
}

}  // namespace

auto main() -> int {
    const auto functions = fuzz::integers(0, static_cast<std::int64_t>(kNames.size()) - 1);
    const auto numbers = fuzz::mixed(fuzz::reals(-4.0, 4.0), fuzz::magnitudes(-12.0, 3.0, true), 0.5);
    const auto widths = fuzz::mixed(fuzz::integers(0, 12), fuzz::integers(13, 260), 0.5);
    const auto places = fuzz::reals(-1.0, 1.0);
    return fuzz::Suite("fuzz: nimblecas.big_ball", 3000)
        .function("to_bigfloat", image, functions, fuzz::any_real(), fuzz::any_real(), fuzz::integers(-5, 300))
        .law("a ball holds the values of its numbers", encloses, functions, numbers, widths, places, numbers, widths, places, fuzz::integers(8, 200))
        .law("agrees with widefloat", agrees_with_widefloat, functions, numbers, numbers)
        .law("whole", exact_parts, numbers, fuzz::integers(-1000000, 1000000), fuzz::integers(-500, 500))
        .law("from_double", exact_parts, numbers, fuzz::integers(-9, 9), fuzz::integers(-5, 5))
        .law("from_bigfloat", exact_parts, numbers, fuzz::integers(-9, 9), fuzz::integers(-5, 5))
        .law("magnitude", exact_parts, numbers, fuzz::integers(-9, 9), fuzz::integers(-5, 5))
        .law("with_sign", exact_parts, numbers, fuzz::integers(-9, 9), fuzz::integers(-5, 5))
        .law("scaled", exact_parts, numbers, fuzz::integers(-9, 9), fuzz::integers(-900, 900))
        .law("power_of_two", exact_parts, numbers, fuzz::integers(-9, 9), fuzz::integers(-900, 900))
        .law("widened", certain_signs, numbers, fuzz::integers(-40, 12))
        .law("fails", failures_go_on, fuzz::integers(0, 10), fuzz::integers(0, 5), numbers)
        .law("constants", constants, fuzz::integers(8, 700))
        .law("decided", rounds_both_ends, numbers, fuzz::mixed(fuzz::magnitudes(-40.0, -3.0, true), fuzz::one_of(std::vector<double>{0.0}), 0.3), fuzz::mixed(fuzz::integers(3, 90), fuzz::integers(1001, 1000000), 0.4), fuzz::integers(2, 60))
        .run();
}
