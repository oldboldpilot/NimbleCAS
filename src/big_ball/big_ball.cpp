// Implementation of nimblecas.big_ball.
// @author Olumuyiwa Oluwasanmi
//
// The series are summed in fixed point with F bits after the point. A comment "n units" means n 2^-F.

module nimblecas.big_ball;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.constants;

namespace nimblecas::balls {
namespace {

constexpr std::int64_t kFar = std::int64_t{1} << 60;        // exponents beyond it are an overflow
constexpr std::int64_t kMostTurns = std::int64_t{1} << 20;  // of the exponent of an argument of sin
constexpr std::int64_t kLeast = -(std::int64_t{1} << 61);    // no bound of an error is smaller

auto radius_of(std::uint64_t m, std::int64_t e) -> Radius {
    if (m == 0) {
        return {};
    }
    e = std::max(e, kLeast);
    const int excess = std::bit_width(m) - 32;
    if (excess <= 0) {
        return {m << -excess, e + excess};
    }
    const std::uint64_t kept = m >> excess;
    const Radius up{kept + ((kept << excess) == m ? 0U : 1U), e + excess};
    return std::bit_width(up.m) > 32 ? Radius{up.m >> 1, up.e + 1} : up;
}

auto one() -> Ball { return whole(1); }
auto lost() -> Ball {
    Ball b;
    b.lost = true;
    return b;
}
// The first argument that cannot be used.
auto spoiled(const Ball& a, const Ball& b) -> Ball { return !a.failure && b.failure ? b : a.usable() ? b : a; }

// The highest 32 bits of |m| as m' 2^e', rounded down.
auto leading(const Ball& a) -> Radius {
    if (a.m.is_zero()) {
        return {};
    }
    const std::int64_t skipped = std::max<std::int64_t>(a.m.bit_length() - 32, 0);
    const std::uint64_t head = a.m.abs().shifted_right(static_cast<std::uint64_t>(skipped)).to_u64().value_or(0);
    const int up = 32 - std::bit_width(head);
    return {head << up, a.e + skipped - up};
}
// Bounds of |a|. The lower one is missing when a can be 0.
auto upper(const Ball& a) -> Radius {
    const Radius r = leading(a);
    return (a.m.is_zero() ? Radius{} : radius_of(r.m + 1, r.e)) + a.r;
}
auto lower(const Ball& a) -> std::optional<Radius> {
    const Radius r = leading(a);
    if (r.is_zero()) {
        return std::nullopt;
    }
    const std::int64_t gap = r.e - a.r.e;
    const std::uint64_t taken = a.r.is_zero() ? 0 : gap >= 33 ? 1 : gap >= 0 ? (a.r.m >> gap) + 1 : gap > -31 ? a.r.m << -gap : ~0ULL;
    return taken >= r.m ? std::nullopt : std::optional{Radius{r.m - taken, r.e}};
}

// a in fixed point, rounded toward 0: an error below 1 unit without that of a.
auto fixed(const Ball& a, std::int64_t point) -> BigInt {
    const std::int64_t by = a.e + point;
    return by >= 0 ? a.m.shifted_left(static_cast<std::uint64_t>(by)) : a.m.shifted_right(static_cast<std::uint64_t>(-by));
}
auto units(std::int64_t count, std::int64_t point) -> Radius { return radius_of(static_cast<std::uint64_t>(count), -point); }
auto product(const BigInt& a, const BigInt& b, std::int64_t point) -> BigInt { return a.multiply(b).shifted_right(static_cast<std::uint64_t>(point)); }
auto divided(const BigInt& a, std::int64_t by) -> BigInt { return a.divide(BigInt::from_i64(by)).value_or(BigInt{}); }

// first + first x / d(1) + first x^2 / (d(1) d(2)) + ..; `terms` is their number. Every term has an error below 2 units.
template <class Divisor>
auto sum_of_terms(const BigInt& first, const BigInt& x, std::int64_t point, Divisor divisor, std::int64_t& terms) -> BigInt {
    BigInt term = first;
    BigInt sum = first;
    terms = 1;
    while (!term.is_zero()) {
        term = divided(product(term, x, point), divisor(terms));
        sum = sum.add(term);
        ++terms;
    }
    return sum;
}

// The integer nearest to the middle of a.
auto nearest(const Ball& a) -> BigInt {
    if (a.e >= 0) {
        return a.m.shifted_left(static_cast<std::uint64_t>(a.e));
    }
    const auto by = static_cast<std::uint64_t>(-a.e);
    const BigInt doubled = a.m.abs().shifted_right(by - 1).add(BigInt::from_i64(1)).shifted_right(1);
    return a.m.is_negative() ? doubled.negate() : doubled;
}

// floor(sqrt(n)), from the root of the higher half of the bits.
auto integer_root(const BigInt& n) -> BigInt {
    const std::int64_t length = n.bit_length();
    if (length <= 52) {
        return BigInt::from_u64(static_cast<std::uint64_t>(std::sqrt(static_cast<double>(n.to_u64().value_or(0)))));
    }
    const auto dropped = static_cast<std::uint64_t>(length / 4);
    // Above the root, so that Newton's iteration falls to it.
    BigInt x = integer_root(n.shifted_right(2 * dropped)).add(BigInt::from_i64(1)).shifted_left(dropped);
    while (true) {
        BigInt next = x.add(n.divide(x).value_or(BigInt{})).shifted_right(1);
        if (next >= x) {
            return x;
        }
        x = std::move(next);
    }
}

// A constant of nimblecas.constants, kept with the most bits that were asked for.
template <class Compute>
auto constant(std::int64_t bits, Compute compute) -> Ball {
    thread_local std::int64_t known = 0;
    thread_local Ball value;
    if (known < bits) {
        const std::int64_t wanted = std::max<std::int64_t>(bits + bits / 2, 256);
        value = compute(wanted)
                    .transform([wanted](const BigFloat& v) {
                        Ball b{v.mantissa(), v.exponent(), {}};
                        b.r = power_of_two(b.top() - wanted);
                        return b;
                    })
                    .or_else([](MathError) -> Result<Ball> { return fails(MathError::not_implemented); })
                    .value_or(Ball{});
        known = value.failure ? 0 : wanted;
    }
    return value;
}

}  // namespace

// --- Radii -----------------------------------------------------------------------

auto power_of_two(std::int64_t e) -> Radius { return radius_of(1, e); }
auto operator+(const Radius& a, const Radius& b) -> Radius {
    if (a.is_zero() || b.is_zero()) {
        return a.is_zero() ? b : a;
    }
    // With all 32 bits in use, so that little is lost by rounding up.
    const Radius first = radius_of(a.m, a.e);
    const Radius second = radius_of(b.m, b.e);
    const auto& [big, small] = first.e >= second.e ? std::tie(first, second) : std::tie(second, first);
    const std::int64_t gap = big.e - small.e;
    return radius_of(big.m + (gap >= 33 ? 1 : (small.m >> gap) + 1), big.e);
}
auto operator*(const Radius& a, const Radius& b) -> Radius { return radius_of(a.m * b.m, a.e + b.e); }
auto operator/(const Radius& a, const Radius& b) -> Radius { return a.is_zero() ? a : radius_of((a.m << 31) / b.m + 1, a.e - b.e - 31); }

// --- Balls -----------------------------------------------------------------------

auto Ball::has_sign() const -> bool { return usable() && (exact_zero() || lower(*this).has_value()); }
auto whole(std::int64_t v) -> Ball { return {BigInt::from_i64(v), 0, {}}; }
auto whole(BigInt v) -> Ball { return {std::move(v), 0, {}}; }
auto from_bigfloat(const BigFloat& v) -> Ball {
    const bool near = v.exponent() < kFar && v.exponent() > -kFar && v.exponent() + v.mantissa().bit_length() < kFar;
    return near ? Ball{v.mantissa(), v.exponent(), {}} : fails(MathError::overflow);
}
auto widened(Ball a, const Radius& r) -> Ball {
    a.r = a.r + r;
    return a.usable() && a.r.top() > kFar ? lost() : a;
}
auto to_bigfloat(const Ball& a) -> Result<Bounded> {
    if (!a.usable()) {
        return make_error<Bounded>(a.failure.value_or(MathError::not_converged));
    }
    return zip_results(BigFloat::from_parts(a.m, a.e, std::max<std::int64_t>(a.m.bit_length(), 1)), BigFloat::from_parts(BigInt::from_u64(a.r.m), a.r.e, 32)).transform([](const auto& v) {
        return Bounded{std::get<0>(v), std::get<1>(v)};
    });
}
auto fails(MathError e) -> Ball {
    Ball b;
    b.failure = e;
    return b;
}
auto from_double(double v) -> Ball {
    Ball b;
    b.minus = std::signbit(v);
    if (!std::isfinite(v)) {
        return fails(MathError::domain_error);
    }
    if (v != 0.0) {
        const auto bits = std::bit_cast<std::uint64_t>(v);
        const auto field = static_cast<std::int64_t>(bits >> 52U & 0x7FFU);
        const std::uint64_t fraction = bits & 0xF'FFFF'FFFF'FFFFULL;
        const std::uint64_t mantissa = field == 0 ? fraction : fraction | 1ULL << 52U;
        const int zeros = std::countr_zero(mantissa);
        const BigInt m = BigInt::from_u64(mantissa >> zeros);
        b.m = v < 0.0 ? m.negate() : m;
        b.e = std::max<std::int64_t>(field, 1) - 1075 + zeros;
    }
    return b;
}
auto operator-(Ball a) -> Ball {
    a.m = a.m.negate();
    a.minus = !a.minus;
    return a;
}
auto magnitude(Ball a) -> Ball { return a.negative() ? -std::move(a) : a; }
auto with_sign(Ball a, bool negative) -> Ball { return negative ? -std::move(a) : a; }
auto scaled(Ball a, std::int64_t n) -> Ball {
    if (a.exact_zero() || !a.usable()) {
        return a;
    }
    if (n > kFar || n < -kFar || (!a.m.is_zero() && (a.top() + n > kFar || a.top() + n < -kFar))) {
        return fails(MathError::overflow);
    }
    a.e = a.m.is_zero() ? 0 : a.e + n;
    a.r = radius_of(a.r.m, a.r.e + n);
    return a;
}

auto Arithmetic::trimmed(Ball a) const -> Ball {
    if (a.r.top() > kFar) {
        return lost();
    }
    if (a.m.is_zero()) {
        a.e = 0;
        return a;
    }
    if (a.top() > kFar || a.top() < -kFar) {
        return fails(MathError::overflow);
    }
    const std::int64_t excess = a.m.bit_length() - bits_;
    if (excess > 0) {
        const bool exact = a.m.trailing_zeros() >= excess;
        a.m = a.m.shifted_right(static_cast<std::uint64_t>(excess));
        a.e += excess;
        a.r = exact ? a.r : a.r + power_of_two(a.e);
    }
    return a;
}

auto Arithmetic::add(const Ball& a, const Ball& b) const -> Ball {
    if (!a.usable() || !b.usable()) {
        return spoiled(a, b);
    }
    if (a.exact_zero() || b.exact_zero()) {
        if (a.exact_zero() && b.exact_zero()) {
            Ball zero;
            zero.minus = a.minus && b.minus;
            return zero;
        }
        return trimmed(a.exact_zero() ? b : a);
    }
    const auto& [big, small] = a.top() >= b.top() ? std::tie(a, b) : std::tie(b, a);
    if (small.top() < big.top() - bits_ - 32) {
        // Below the last bit that is kept.
        Ball sum = trimmed(big);
        sum.r = sum.r + (small.m.is_zero() ? Radius{} : power_of_two(small.top())) + small.r;
        return sum;
    }
    const std::int64_t low = std::min(a.e, b.e);
    const auto aligned = [low](const Ball& v) { return v.m.shifted_left(static_cast<std::uint64_t>(v.e - low)); };
    return trimmed({aligned(a).add(aligned(b)), low, a.r + b.r});
}

auto Arithmetic::multiply(const Ball& a, const Ball& b) const -> Ball {
    if (!a.usable() || !b.usable()) {
        return spoiled(a, b);
    }
    if (a.exact_zero() || b.exact_zero()) {
        if (!a.has_sign() || !b.has_sign()) {
            return lost();
        }
        Ball zero;
        zero.minus = a.negative() != b.negative();
        return zero;
    }
    const Radius error = a.r.is_zero() && b.r.is_zero() ? Radius{} : upper(a) * b.r + upper(b) * a.r;
    return trimmed({a.m.multiply(b.m), a.e + b.e, error});
}

auto Arithmetic::divide(const Ball& a, const Ball& b) const -> Ball {
    if (!a.usable() || !b.usable()) {
        return spoiled(a, b);
    }
    if (b.exact_zero()) {
        return fails(MathError::division_by_zero);
    }
    const auto least = lower(b);
    if (!least) {
        return lost();
    }
    if (a.exact_zero()) {
        Ball zero;
        zero.minus = a.minus != b.m.is_negative();
        return zero;
    }
    const std::int64_t shift = std::max<std::int64_t>(bits_ + 2 - a.m.bit_length() + b.m.bit_length(), 0);
    const auto [quotient, rest] = a.m.shifted_left(static_cast<std::uint64_t>(shift)).divmod(b.m).value_or(std::pair<BigInt, BigInt>{});
    Ball q{quotient, a.e - b.e - shift, {}};
    // |a / b - a' / b'| <= (r_a + |a' / b'| r_b) / |b|
    const Radius carried = (a.r + upper(q) * b.r + (b.r.is_zero() ? Radius{} : power_of_two(q.e) * b.r)) / *least;
    q.r = (rest.is_zero() ? Radius{} : power_of_two(q.e)) + carried;
    return trimmed(std::move(q));
}

auto Arithmetic::sqrt(const Ball& a) const -> Ball {
    if (!a.usable() || a.exact_zero()) {
        return a;
    }
    if (a.m.is_negative() && lower(a)) {
        return fails(MathError::domain_error);
    }
    if (a.m.is_negative() || a.m.is_zero()) {
        return {BigInt{}, 0, power_of_two((a.r.top() + 1) / 2 + 1)};
    }
    std::int64_t shift = std::max<std::int64_t>(2 * bits_ + 4 - a.m.bit_length(), 0);
    shift += (a.e - shift) % 2 != 0 ? 1 : 0;
    const BigInt square = a.m.shifted_left(static_cast<std::uint64_t>(shift));
    Ball root{integer_root(square), (a.e - shift) / 2, {}};
    const bool exact = root.m.multiply(root.m) == square;
    // |sqrt(a) - sqrt(a')| <= r / sqrt(a')
    root.r = (exact ? Radius{} : power_of_two(root.e)) + (a.r.is_zero() ? Radius{} : a.r / leading(root));
    return trimmed(std::move(root));
}

// --- Constants -------------------------------------------------------------------

auto Arithmetic::pi() const -> Ball {
    return trimmed(constant(bits_ + 8, [](std::int64_t bits) { return nimblecas::pi(bits); }));
}
auto Arithmetic::ln2() const -> Ball {
    return trimmed(constant(bits_ + 8, [](std::int64_t bits) { return nimblecas::ln2(bits); }));
}

// --- Exponential functions --------------------------------------------------------

auto Arithmetic::exp(const Ball& x) const -> Ball {
    if (!x.usable()) {
        return x;
    }
    if (x.exact_zero()) {
        return one();
    }
    const std::int64_t top = std::max<std::int64_t>(x.top(), 0);
    if (top > 58) {
        return fails(MathError::overflow);
    }
    if (x.r.top() > -1) {
        return lost();
    }
    // x = k ln 2 + rest, then exp(rest) = exp(rest / 2^s)^(2^s).
    const std::int64_t want = bits_ + 16;
    const std::int64_t fine = want + top + 8;
    const Ball log = Arithmetic{fine}.ln2();
    if (!log.usable()) {
        return log;
    }
    const BigInt unit = fixed(log, fine);
    const auto [turns, rest] = fixed(x, fine).divmod(unit).value_or(std::pair<BigInt, BigInt>{});
    const std::int64_t k = turns.to_i64().value_or(0);
    const auto s = static_cast<std::int64_t>(std::sqrt(static_cast<double>(want)) / 2.0);
    const std::int64_t point = want + s + 8;
    // `rest` has an error below 2^(top + 2) units of 2^-fine, less than one of 2^-want.
    const BigInt small = fixed(Ball{rest, -fine - s, {}}, point);
    std::int64_t terms = 0;
    BigInt y = sum_of_terms(BigInt::from_i64(1).shifted_left(static_cast<std::uint64_t>(point)), small, point, [](std::int64_t n) { return n; }, terms);
    for (std::int64_t i = 0; i < s; ++i) {
        y = product(y, y, point);
    }
    // Every squaring doubles the relative error, and y stays below 2.
    Ball out{std::move(y), k - point, {}};
    out.r = scaled(Ball{BigInt{}, 0, units(4 * (3 * terms + 12), point)}, k + s).r;
    out.r = out.r + (x.r.is_zero() ? Radius{} : upper(out) * x.r * power_of_two(1));
    return trimmed(std::move(out));
}

auto Arithmetic::expm1(const Ball& x) const -> Ball {
    if (!x.usable() || x.exact_zero()) {
        return x;
    }
    if (x.top() >= 0) {
        return subtract(exp(x), one());
    }
    if (x.r.top() > -1) {
        return lost();
    }
    // |x| < 1/2 and the radius is below 1/2: the slope is at most e, and below 2 when x is tiny.
    if (x.m.is_zero() || x.top() < -bits_) {
        Ball out = trimmed(x);
        out.r = out.r * power_of_two(1) + (x.m.is_zero() ? Radius{} : power_of_two(2 * x.top()));
        return out;
    }
    const std::int64_t point = bits_ + 16 - x.top();
    const BigInt v = fixed(x, point);
    std::int64_t terms = 0;
    BigInt sum = sum_of_terms(v, v, point, [](std::int64_t n) { return n + 1; }, terms);
    return trimmed({std::move(sum), -point, units(3 * terms + 4, point) + x.r * power_of_two(2)});
}

auto Arithmetic::sinh(const Ball& x) const -> Ball {
    if (!x.usable() || x.exact_zero()) {
        return x;
    }
    // (E + E / (E + 1)) / 2 with E = e^|x| - 1
    const Ball e = expm1(magnitude(x));
    return with_sign(scaled(add(e, divide(e, add(e, one()))), -1), x.negative());
}
auto Arithmetic::cosh(const Ball& x) const -> Ball {
    const Ball e = exp(magnitude(x));
    return scaled(add(e, divide(one(), e)), -1);
}

// --- Logarithms -----------------------------------------------------------------

namespace {
// atanh(y) or atan(y) for |y| < 1/4.
auto inverse_tangent(const Ball& y, std::int64_t bits, bool hyperbolic) -> Ball {
    if (!y.usable() || y.exact_zero()) {
        return y;
    }
    // The slope of atanh is below 2 for |y| < 0.7.
    if (hyperbolic && y.r.top() > -2) {
        return lost();
    }
    if (y.m.is_zero() || y.top() < -bits) {
        Ball out = y;
        out.r = out.r * power_of_two(1) + (y.m.is_zero() ? Radius{} : power_of_two(3 * y.top()));
        return out;
    }
    const std::int64_t point = bits + 16 - y.top();
    const BigInt v = fixed(y, point);
    const BigInt square = hyperbolic ? product(v, v, point) : product(v, v, point).negate();
    BigInt power = v;
    BigInt sum = v;
    std::int64_t terms = 1;
    while (!power.is_zero()) {
        power = product(power, square, point);
        sum = sum.add(divided(power, 2 * terms + 1));
        ++terms;
    }
    return {std::move(sum), -point, units(4 * terms + 4, point) + y.r * power_of_two(1)};
}
}  // namespace

auto Arithmetic::log(const Ball& x) const -> Ball {
    if (!x.usable()) {
        return x;
    }
    if (!lower(x)) {
        return x.exact_zero() ? fails(MathError::domain_error) : lost();
    }
    if (x.m.is_negative()) {
        return fails(MathError::domain_error);
    }
    // x = m 2^n with 11/16 <= m < 11/8
    std::int64_t n = x.top();
    if (leading(x).m < 11ULL << 28U) {
        --n;
    }
    const Ball m = scaled(x, -n);
    const Ball y = divide(subtract(m, one()), add(m, one()));
    const Ball value = trimmed(scaled(inverse_tangent(y, bits_, true), 1));
    if (n == 0) {
        return value;
    }
    const Arithmetic more{bits_ + 64};
    return add(value, more.multiply(whole(n), more.ln2()));
}
auto Arithmetic::log1p(const Ball& x) const -> Ball {
    if (!x.usable() || x.exact_zero()) {
        return x;
    }
    if (x.top() > -2) {
        return log(add(one(), x));
    }
    return trimmed(scaled(inverse_tangent(divide(x, add(whole(2), x)), bits_, true), 1));
}

// --- Circular functions -----------------------------------------------------------

namespace {
// sin and cos of k pi / 2 + x for |x| < 1.
auto by_quadrant(const Ball& x, const BigInt& k, std::int64_t bits) -> SineCosine {
    if (!x.usable()) {
        return {x, x};
    }
    if (x.r.top() > 0) {
        return {lost(), lost()};
    }
    SineCosine at;
    if (x.m.is_zero() || x.top() < -bits) {
        const Radius size = upper(x);
        at.sin = x;
        at.sin.r = x.r + (x.r.is_zero() && x.m.is_zero() ? Radius{} : size * size * size);
        at.cos = one();
        at.cos.r = size * size;
    } else {
        const auto series = [&](const BigInt& first, std::int64_t point, std::int64_t shift) {
            const BigInt v = fixed(x, point);
            std::int64_t terms = 0;
            BigInt sum = sum_of_terms(first, product(v, v, point).negate(), point, [shift](std::int64_t n) { return (2 * n - 1 + shift) * (2 * n + shift); }, terms);
            return Ball{std::move(sum), -point, units(4 * terms + 4, point)};
        };
        const std::int64_t point = bits + 16 - std::min<std::int64_t>(x.top(), 0);
        at.sin = series(fixed(x, point), point, 1);
        at.sin.r = at.sin.r + x.r;
        at.cos = series(BigInt::from_i64(1).shifted_left(static_cast<std::uint64_t>(bits + 16)), bits + 16, 0);
        at.cos.r = at.cos.r + (x.r.is_zero() ? Radius{} : x.r * upper(x));
    }
    switch (k.subtract(k.shifted_right(2).shifted_left(2)).to_i64().value_or(0)) {
        case 1:
        case -3: return {at.cos, -at.sin};
        case 2:
        case -2: return {-at.sin, -at.cos};
        case 3:
        case -1: return {-at.cos, at.sin};
        default: return at;
    }
}
}  // namespace

auto Arithmetic::sincos(const Ball& x) const -> SineCosine {
    if (!x.usable()) {
        return {x, x};
    }
    if (x.exact_zero()) {
        return {x, one()};
    }
    if (x.top() < 0) {
        return by_quadrant(x, {}, bits_);
    }
    if (x.top() > kMostTurns) {
        return {fails(MathError::overflow), fails(MathError::overflow)};
    }
    const Arithmetic more{bits_ + x.top() + 16};
    const Ball half_pi = scaled(more.pi(), -1);
    const BigInt k = nearest(more.divide(x, half_pi));
    return by_quadrant(trimmed(more.subtract(x, more.multiply({k, 0, {}}, half_pi))), k, bits_);
}

auto Arithmetic::sincos_pi(const Ball& x) const -> SineCosine {
    if (!x.usable()) {
        return {x, x};
    }
    if (!x.r.is_zero()) {
        const auto [s, c] = sincos_pi(Ball{x.m, x.e, {}});
        const Radius r = x.r * power_of_two(2);  // pi < 4
        return {widened(s, r), widened(c, r)};
    }
    const Ball zero{BigInt{}, 0, {}, x.negative()};
    if (x.m.is_zero() || x.e >= 1) {
        return {zero, one()};
    }
    const BigInt k = nearest(scaled(x, 1));
    const Ball rest = Arithmetic{std::max<std::int64_t>(x.m.bit_length(), 0) + 70}.subtract(x, {k, -1, {}});
    if (rest.exact_zero()) {
        const std::int64_t quadrant = k.subtract(k.shifted_right(2).shifted_left(2)).to_i64().value_or(0);
        const bool turned = quadrant == 2 || quadrant == -2;
        // sin(pi n) has the sign of n, and cos(pi (n + 1/2)) is +0.
        return quadrant % 2 == 0 ? SineCosine{zero, turned ? -one() : one()} : SineCosine{quadrant == 1 || quadrant == -3 ? one() : -one(), Ball{}};
    }
    return by_quadrant(multiply(rest, pi()), k, bits_);
}

auto Arithmetic::atan_of_ratio(const Ball& small, const Ball& large) const -> Ball {
    Ball t = divide(small, large);
    if (!t.usable() || t.exact_zero()) {
        return t;
    }
    // atan(t) = 2 atan(t / (1 + sqrt(1 + t^2)))
    std::int64_t doubled = 0;
    while (t.usable() && t.top() > -3) {
        t = divide(t, add(one(), sqrt(add(one(), square(t)))));
        ++doubled;
    }
    return trimmed(scaled(inverse_tangent(t, bits_, false), doubled));
}

auto Arithmetic::atan2(const Ball& y, const Ball& x) const -> Ball {
    if (!y.usable() || !x.usable()) {
        return spoiled(y, x);
    }
    if (!y.has_sign() || !x.has_sign()) {
        return lost();
    }
    const Ball a = magnitude(y);
    const Ball b = magnitude(x);
    if (a.exact_zero() || (a.top() <= b.top() && !(a.top() == b.top() && Arithmetic{64}.subtract(a, b).m.sign() > 0))) {
        const Ball angle = b.exact_zero() ? Ball{} : atan_of_ratio(a, b);
        return with_sign(x.negative() ? subtract(pi(), angle) : angle, y.negative());
    }
    const Ball angle = atan_of_ratio(b, a);
    const Ball quarter = scaled(pi(), -1);
    return with_sign(x.negative() ? add(quarter, angle) : subtract(quarter, angle), y.negative());
}

// --- Rounding --------------------------------------------------------------------

namespace {
// n 2^unit, the nearest multiple; a tie goes to the even n.
struct Multiple {
    BigInt n;
    std::int64_t unit = 0;
    [[nodiscard]] auto same(const Multiple& o) const -> bool {
        const std::int64_t low = std::min(unit, o.unit);
        return n.shifted_left(static_cast<std::uint64_t>(unit - low)) == o.n.shifted_left(static_cast<std::uint64_t>(o.unit - low));
    }
};
auto rounded(const BigInt& m, std::int64_t e, std::int64_t prec, std::int64_t lowest) -> Multiple {
    const std::int64_t length = m.bit_length();
    const std::int64_t unit = std::max(e + length - prec, lowest);
    if (unit <= e) {
        return {m, e};
    }
    const std::int64_t by = unit - e;
    if (by > length + 1) {
        return {BigInt{}, unit};
    }
    const BigInt half_units = m.shifted_right(static_cast<std::uint64_t>(by - 1));
    const bool tie = half_units.trailing_zeros() == 0 && !half_units.is_zero() && m.trailing_zeros() == by - 1;
    const BigInt down = half_units.shifted_right(1);
    const bool odd = !down.is_zero() && down.trailing_zeros() == 0;
    const bool up = !half_units.is_zero() && half_units.trailing_zeros() == 0 && (!tie || odd);
    return {up ? down.add(BigInt::from_i64(1)) : down, unit};
}
}  // namespace

auto decided(const Ball& a, std::int64_t prec, std::int64_t lowest, bool patient) -> std::optional<Rounded> {
    if (!a.usable()) {
        return std::nullopt;
    }
    if (a.exact_zero()) {
        return Rounded{{}, 0, a.minus};
    }
    if (!lower(a)) {
        return std::nullopt;
    }
    const BigInt m = a.m.abs();
    const auto given = [&](const Multiple& v) { return Rounded{v.n, v.unit, a.m.is_negative()}; };
    if (a.r.is_zero()) {
        return given(rounded(m, a.e, prec, lowest));
    }
    // A smaller error may grow to this, far below the last bits of m and of the result.
    const std::int64_t negligible = std::min(a.e, std::max(a.top() - prec, lowest)) - 64;
    const Radius r = a.r.top() < negligible ? power_of_two(negligible) : a.r;
    const std::int64_t low = std::min(a.e, r.e);
    const BigInt middle = m.shifted_left(static_cast<std::uint64_t>(a.e - low));
    const BigInt error = BigInt::from_u64(r.m).shifted_left(static_cast<std::uint64_t>(r.e - low));
    const Multiple below = rounded(middle.subtract(error), low, prec, lowest);
    const Multiple above = rounded(middle.add(error), low, prec, lowest);
    if (below.same(above)) {
        return given(below);
    }
    if (patient || a.r.top() > a.top() - prec - 1000) {
        return std::nullopt;
    }
    return given(!below.n.is_zero() && below.n.trailing_zeros() == 0 && below.unit <= above.unit ? above : below);
}

}  // namespace nimblecas::balls
