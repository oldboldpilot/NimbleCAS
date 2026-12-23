// Implementation of nimblecas.widefloat.
// @author Olumuyiwa Oluwasanmi

module nimblecas.widefloat;

import std;
import nimblecas.core;
import nimblecas.fixed_integer;

namespace nimblecas {
namespace {

using Word = std::uint64_t;
constexpr int kBits = WideReal::kBits;
constexpr std::size_t kLimbs = WideReal::kLimbs;
constexpr std::int64_t kExponentLimit = std::int64_t{1} << 40;
constexpr std::int64_t kNoExponent = -(std::int64_t{1} << 60);
// Taylor series stop at terms this far below the sum.
constexpr std::int64_t kStop = WideReal::kBits + 8;

// A fraction with one word below for the bits that fall out, and one above.
using Guarded = FixedInteger<kLimbs + 2>;
auto guarded(const FixedInteger<kLimbs>& v) -> Guarded { return v.part<kLimbs + 2>() << 64; }

// sum of terms until they do not matter. next(k) gives term k, from k = 1.
template <class T, class F>
auto taylor(T sum, F next) -> T {
    for (int k = 1; k < 2000; ++k) {
        const T term = next(k);
        sum += term;
        if (term.is_zero() || !term.defined() || term.exponent() < sum.exponent() - kStop) {
            break;
        }
    }
    return sum;
}

// atanh(1 / n) for an integer n > 1.
auto inverse_series(double n, bool alternating) -> WideReal {
    const WideReal step = WideReal{alternating ? -1.0 : 1.0} / WideReal{n * n};
    WideReal power = WideReal{1.0} / WideReal{n};
    return taylor(power, [&](int k) {
        power *= step;
        return power / WideReal{2.0 * k + 1.0};
    });
}

}  // namespace

// --- WideReal ----------------------------------------------------------------

auto WideReal::undefined() -> WideReal {
    WideReal r;
    r.defined_ = false;
    return r;
}

template <std::size_t Words>
auto WideReal::normalized(bool negative, std::int64_t exponent, const FixedInteger<Words>& v) -> WideReal {
    const int shift = v.leading_zeros();
    if (shift == v.kBits) {
        return {};
    }
    return make(negative, exponent - shift, (v << shift).template part<kLimbs, Words - kLimbs>());
}

auto WideReal::make(bool negative, std::int64_t exponent, const Fraction& v) -> WideReal {
    if (exponent > kExponentLimit) {
        return undefined();
    }
    WideReal r;
    if (exponent >= -kExponentLimit) {
        r.fraction_ = v;
        r.exponent_ = exponent;
        r.negative_ = negative;
        r.nonzero_ = true;
    }
    return r;
}

WideReal::WideReal(double v) {
    if (!std::isfinite(v)) {
        defined_ = false;
        return;
    }
    if (v == 0.0) {
        return;
    }
    int e = 0;
    const double fraction = std::frexp(std::abs(v), &e);
    fraction_ = Fraction{static_cast<Word>(std::ldexp(fraction, 64))} << (kBits - 64);
    exponent_ = e;
    negative_ = v < 0.0;
    nonzero_ = true;
}

auto WideReal::ratio(std::int64_t n, std::int64_t d) -> WideReal {
    // Two parts, because a double does not hold every int64.
    const auto exact = [](std::int64_t v) {
        const std::int64_t upper = v / (std::int64_t{1} << 32);
        return WideReal{static_cast<double>(upper)}.scaled(32) +
               WideReal{static_cast<double>(v - upper * (std::int64_t{1} << 32))};
    };
    return exact(n) / exact(d);
}

auto WideReal::parse(std::string_view text) -> WideReal {
    const bool minus = text.starts_with('-');
    if (minus || text.starts_with('+')) {
        text.remove_prefix(1);
    }
    const auto mark = text.find_first_of("eE");
    const std::string_view digits = text.substr(0, mark);
    std::int64_t exponent = 0;
    if (mark != std::string_view::npos) {
        std::string_view tail = text.substr(mark + 1);
        if (tail.starts_with('+')) {
            tail.remove_prefix(1);
        }
        const auto read = parse_number(tail, exponent);
        if (read.ec != std::errc{} || read.length != tail.size() || std::abs(exponent) > 1'000'000) {
            return undefined();
        }
    }
    WideReal value;
    bool point = false;
    bool any = false;
    for (const char c : digits) {
        if (c == '.' && !point) {
            point = true;
        } else if (c >= '0' && c <= '9') {
            value = value * WideReal{10.0} + WideReal{static_cast<double>(c - '0')};
            exponent -= point ? 1 : 0;
            any = true;
        } else {
            return undefined();
        }
    }
    if (!any) {
        return undefined();
    }
    const WideReal power = wide_power(WideComplex{10.0}, std::abs(exponent)).re;
    value = exponent < 0 ? value / power : value * power;
    return minus ? -value : value;
}

auto WideReal::exponent() const noexcept -> std::int64_t { return nonzero_ ? exponent_ : kNoExponent; }

auto WideReal::to_double() const -> double {
    if (!defined_) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (!nonzero_ || exponent_ < -1100) {
        return 0.0;
    }
    if (exponent_ > 1024) {
        return negative_ ? -std::numeric_limits<double>::infinity() : std::numeric_limits<double>::infinity();
    }
    // Round to 53 bits, or fewer for a subnormal, to nearest with ties to even.
    const std::int64_t bits = std::min<std::int64_t>(53, exponent_ + 1074);
    if (bits < 0) {
        return 0.0;
    }
    const auto top = fraction_.highest();
    const auto drop = static_cast<unsigned>(64 - bits);
    Word kept = drop == 64 ? 0 : top >> drop;
    const Word rest = drop == 64 ? top : top & ((Word{1} << drop) - 1);
    const Word half = Word{1} << (drop - 1);
    const bool below = !(fraction_ << 64).is_zero();
    if (rest > half || (rest == half && (below || (kept & 1U) != 0))) {
        ++kept;
    }
    const double magnitude = std::ldexp(static_cast<double>(kept), static_cast<int>(exponent_ - bits));
    return negative_ ? -magnitude : magnitude;
}

auto WideReal::rounded() const -> Result<double> {
    const double v = to_double();
    if (std::isnan(v)) {
        return make_error<double>(MathError::domain_error);
    }
    return std::isinf(v) ? make_error<double>(MathError::overflow) : Result<double>{v};
}

auto WideReal::abs() const -> WideReal {
    WideReal r = *this;
    r.negative_ = false;
    return r;
}

auto WideReal::operator-() const -> WideReal {
    WideReal r = *this;
    r.negative_ = nonzero_ && !negative_;
    return r;
}

auto WideReal::scaled(std::int64_t n) const -> WideReal {
    if (!nonzero_) {
        return *this;
    }
    n = std::clamp(n, -3 * kExponentLimit, 3 * kExponentLimit);
    return make(negative_, exponent_ + n, fraction_);
}

auto WideReal::nearest_integer() const -> WideReal {
    if (!nonzero_ || exponent_ >= kBits) {
        return *this;
    }
    if (exponent_ < 0) {
        return {};
    }
    // |x| + 1/2, whose bits below the point are then cleared.
    WideReal r = abs() + WideReal{0.5};
    if (r.exponent_ <= 0) {
        return {};
    }
    if (r.exponent_ < kBits) {
        const int below = kBits - static_cast<int>(r.exponent_);
        r.fraction_ = r.fraction_ >> below << below;
    }
    r.negative_ = negative_;
    return r;
}

auto WideReal::compare_magnitudes(const WideReal& a, const WideReal& b) -> std::strong_ordering {
    if (a.nonzero_ != b.nonzero_) {
        return a.nonzero_ ? std::strong_ordering::greater : std::strong_ordering::less;
    }
    if (a.exponent_ != b.exponent_) {
        return a.nonzero_ ? a.exponent_ <=> b.exponent_ : std::strong_ordering::equal;
    }
    return a.fraction_ <=> b.fraction_;
}

auto operator<=>(const WideReal& a, const WideReal& b) -> std::partial_ordering {
    if (!a.defined_ || !b.defined_) {
        return std::partial_ordering::unordered;
    }
    if (a.negative_ != b.negative_) {
        return a.negative_ ? std::partial_ordering::less : std::partial_ordering::greater;
    }
    return a.negative_ ? WideReal::compare_magnitudes(b, a) : WideReal::compare_magnitudes(a, b);
}

auto WideReal::add_magnitudes(const WideReal& a, const WideReal& b) -> WideReal {
    const std::int64_t gap = a.exponent_ - b.exponent_;
    if (gap > kBits) {
        return a;
    }
    const Guarded sum = guarded(a.fraction_) + (guarded(b.fraction_) >> static_cast<int>(gap));
    return normalized(a.negative_, a.exponent_ + 64, sum);
}

auto WideReal::subtract_magnitudes(const WideReal& a, const WideReal& b) -> WideReal {
    const std::int64_t gap = a.exponent_ - b.exponent_;
    if (gap > kBits + 1) {
        return a;
    }
    const Guarded difference = guarded(a.fraction_) - (guarded(b.fraction_) >> static_cast<int>(gap));
    return normalized(a.negative_, a.exponent_ + 64, difference);
}

auto operator+(const WideReal& a, const WideReal& b) -> WideReal {
    if (!a.defined_ || !b.defined_) {
        return WideReal::undefined();
    }
    if (!a.nonzero_) {
        return b;
    }
    if (!b.nonzero_) {
        return a;
    }
    const bool larger = WideReal::compare_magnitudes(a, b) >= 0;
    const WideReal& x = larger ? a : b;
    const WideReal& y = larger ? b : a;
    return a.negative_ == b.negative_ ? WideReal::add_magnitudes(x, y) : WideReal::subtract_magnitudes(x, y);
}

auto operator-(const WideReal& a, const WideReal& b) -> WideReal { return a + (-b); }

auto operator*(const WideReal& a, const WideReal& b) -> WideReal {
    if (!a.defined_ || !b.defined_) {
        return WideReal::undefined();
    }
    if (!a.nonzero_ || !b.nonzero_) {
        return {};
    }
    return WideReal::normalized(a.negative_ != b.negative_, a.exponent_ + b.exponent_, a.fraction_ * b.fraction_);
}

auto operator/(const WideReal& a, const WideReal& b) -> WideReal {
    if (!a.defined_ || !b.defined_ || !b.nonzero_) {
        return WideReal::undefined();
    }
    if (!a.nonzero_) {
        return {};
    }
    // Long division (Knuth 4.3.1 D) with 16 digits of 32 bits: the quotient, rounded down.
    using Rest = FixedInteger<kLimbs + 1>;
    const Rest divisor = b.fraction_.part<kLimbs + 1>();
    const Word top = b.fraction_.highest() >> 32;
    Rest rest = a.fraction_.part<kLimbs + 1>();
    const bool above_one = rest >= divisor;
    if (above_one) {
        rest.subtract(divisor);
    }
    std::array<Word, kLimbs> digits{};
    for (Word& two : digits | std::views::reverse) {
        for (int half = 0; half < 2; ++half) {
            rest = rest << 32;
            // At most 2 too large.
            const Word leading = rest.highest() << 32 | rest.part<1, kLimbs - 1>().highest() >> 32;
            Word digit = std::min<Word>(leading / top, 0xFFFF'FFFF);
            for (Word missing = rest.subtract_product(divisor, digit); missing != 0; --digit) {
                missing -= rest.add(divisor);
            }
            two = two << 32 | digit;
        }
    }
    const WideReal::Fraction quotient{digits};
    const bool negative = a.negative_ != b.negative_;
    const std::int64_t exponent = a.exponent_ - b.exponent_;
    if (above_one) {
        constexpr auto kOne = WideReal::Fraction{1} << (kBits - 1);
        return WideReal::make(negative, exponent + 1, kOne + (quotient >> 1));
    }
    return WideReal::make(negative, exponent, quotient);  // more than 1/2
}

// --- Constants ---------------------------------------------------------------

auto wide_pi() -> const WideReal& {
    static const WideReal pi = (inverse_series(5.0, true).scaled(2) - inverse_series(239.0, true)).scaled(2);
    return pi;
}

auto wide_ln2() -> const WideReal& {
    static const WideReal ln2 = inverse_series(3.0, false).scaled(1);
    return ln2;
}

auto wide_euler_gamma() -> const WideReal& {
    // Brent and McMillan (1980): gamma = A / B - ln n with an error below 4 exp(-4 n).
    static const WideReal gamma = [] {
        constexpr double n = 128.0;
        const WideReal square{n * n};
        WideReal u{-wide_ln2() * WideReal{7.0}};
        WideReal v{1.0};
        WideReal a = u;
        WideReal b = v;
        for (int k = 1; k < 1000; ++k) {
            const WideReal kk{static_cast<double>(k)};
            v = v * square / (kk * kk);
            u = (u * square / kk + v) / kk;
            a += u;
            b += v;
        }
        return a / b;
    }();
    return gamma;
}

// --- Real functions ----------------------------------------------------------

auto wide_sqrt(const WideReal& x) -> WideReal {
    if (!x.defined() || x.is_zero()) {
        return x;
    }
    if (x.negative()) {
        return WideReal{1.0} / WideReal{};
    }
    // x = m 4^k with m in [1/4, 1); Newton for 1 / sqrt(m).
    const std::int64_t k = (x.exponent() + (x.exponent() > 0 ? 1 : 0)) / 2;
    const WideReal m = x.scaled(-2 * k);
    WideReal y{1.0 / std::sqrt(m.to_double())};
    for (int i = 0; i < 3; ++i) {
        y += (y * (WideReal{1.0} - m * y * y)).scaled(-1);
    }
    WideReal r = m * y;
    r += ((m - r * r) * y).scaled(-1);
    return r.scaled(k);
}

auto wide_exp(const WideReal& x) -> WideReal {
    if (!x.defined()) {
        return x;
    }
    if (x.exponent() > 41) {
        return x.negative() ? WideReal{} : WideReal{1.0} / WideReal{};
    }
    // x = n ln 2 + 2^12 r, |r| < 2^-13.
    constexpr int kHalvings = 12;
    const WideReal n = (x / wide_ln2()).nearest_integer();
    const WideReal r = (x - n * wide_ln2()).scaled(-kHalvings);
    // e^r - 1, whose doubling (1 + y)^2 - 1 = y (y + 2) keeps the digits.
    WideReal term = r;
    WideReal y = taylor(r, [&](int k) { return term *= r / WideReal{k + 1.0}; });
    for (int i = 0; i < kHalvings; ++i) {
        y *= y + WideReal{2.0};
    }
    return (WideReal{1.0} + y).scaled(static_cast<std::int64_t>(n.to_double()));
}

auto wide_log(const WideReal& x) -> WideReal {
    if (!x.defined()) {
        return x;
    }
    if (x.negative() || x.is_zero()) {
        return WideReal{1.0} / WideReal{};
    }
    const WideReal one{1.0};
    if (const WideReal d = x - one; d.exponent() < -6) {
        // 2 atanh(t), so that the digits of x - 1 are kept.
        const WideReal t = d / (x + one);
        const WideReal square = t * t;
        WideReal power = t;
        return taylor(t, [&](int k) {
                   power *= square;
                   return power / WideReal{2.0 * k + 1.0};
               }).scaled(1);
    }
    const std::int64_t k = x.exponent();
    const WideReal m = x.scaled(-k);
    WideReal y{std::log(m.to_double())};
    for (int i = 0; i < 3; ++i) {
        const WideReal e = wide_exp(y);
        y += ((m - e) / (m + e)).scaled(1);
    }
    return y + WideReal{static_cast<double>(k)} * wide_ln2();
}

auto wide_pow(const WideReal& x, const WideReal& y) -> WideReal { return wide_exp(y * wide_log(x)); }

auto wide_sinh(const WideReal& x) -> WideReal {
    if (x.exponent() < 0) {
        const WideReal square = x * x;
        WideReal term = x;
        return taylor(x, [&](int k) { return term *= square / WideReal{2.0 * k * (2.0 * k + 1.0)}; });
    }
    const WideReal e = wide_exp(x);
    return (e - WideReal{1.0} / e).scaled(-1);
}

auto wide_cosh(const WideReal& x) -> WideReal {
    const WideReal e = wide_exp(x.abs());
    return (e + WideReal{1.0} / e).scaled(-1);
}

auto wide_sincos(const WideReal& x) -> WideSinCos {
    if (!x.defined() || x.exponent() > 128) {
        const WideReal none = WideReal{1.0} / WideReal{};
        return {none, none};
    }
    // x = n pi/2 + 2^6 r.
    constexpr int kHalvings = 6;
    const WideReal quarter = wide_pi().scaled(-1);
    const WideReal n = (x / quarter).nearest_integer();
    const WideReal r = (x - n * quarter).scaled(-kHalvings);
    const WideReal square = -(r * r);
    WideReal term = r;
    WideReal s = taylor(r, [&](int k) { return term *= square / WideReal{2.0 * k * (2.0 * k + 1.0)}; });
    // c is cos - 1.
    term = square.scaled(-1);
    WideReal c = taylor(term, [&](int k) { return term *= square / WideReal{(2.0 * k + 1.0) * (2.0 * k + 2.0)}; });
    for (int i = 0; i < kHalvings; ++i) {
        s = (s * (WideReal{1.0} + c)).scaled(1);
        c = (c * (c + WideReal{2.0})).scaled(1);
    }
    c += WideReal{1.0};
    const WideReal turns = n - (n.scaled(-2) - WideReal{0.5}).nearest_integer().scaled(2);
    switch (((static_cast<int>(turns.to_double()) % 4) + 4) % 4) {
        case 1: return {c, -s};
        case 2: return {-s, -c};
        case 3: return {-c, s};
        default: return {s, c};
    }
}

auto wide_sincos_pi(const WideReal& x) -> WideSinCos {
    if (!x.defined()) {
        return {x, x};
    }
    // x = n / 2 + r, both exact, and only n mod 4 matters.
    const WideReal n = x.scaled(1).nearest_integer();
    const WideReal r = x - n.scaled(-1);
    const WideSinCos f = wide_sincos(r * wide_pi());
    const WideReal rest = n - n.scaled(-2).nearest_integer().scaled(2);  // -2 .. 2
    switch ((static_cast<int>(rest.to_double()) + 4) % 4) {
        case 1: return {f.cos, -f.sin};
        case 2: return {-f.sin, -f.cos};
        case 3: return {-f.cos, f.sin};
        default: return f;
    }
}

auto wide_atan2(const WideReal& y, const WideReal& x) -> WideReal {
    if (!x.defined() || !y.defined() || (x.is_zero() && y.is_zero())) {
        return x + y;
    }
    if (y.is_zero()) {
        return x.negative() ? wide_pi() : WideReal{};
    }
    const std::int64_t e = std::max(x.exponent(), y.exponent());
    const WideReal a = x.scaled(-e);
    const WideReal b = y.scaled(-e);
    // t - t^3/3 + t^5/5 - .. for a small angle, which keeps the digits of a small y / x.
    const auto small = [](const WideReal& t) {
        const WideReal square = -(t * t);
        WideReal power = t;
        return taylor(t, [&](int k) {
            power *= square;
            return power / WideReal{2.0 * k + 1.0};
        });
    };
    if (b.exponent() < -16 && !a.negative()) {
        return small(b / a);
    }
    const WideReal guess{std::atan2(b.to_double(), a.to_double())};
    const WideSinCos f = wide_sincos(guess);
    return guess + small((b * f.cos - a * f.sin) / (a * f.cos + b * f.sin));
}

// --- Complex functions -------------------------------------------------------

auto WideComplex::rounded() const -> Result<std::complex<double>> {
    return re.rounded().and_then([&](double a) {
        return im.rounded().transform([&](double b) { return std::complex<double>{a, b}; });
    });
}

auto operator*(const WideComplex& a, const WideComplex& b) -> WideComplex {
    return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}

auto operator/(const WideComplex& a, const WideComplex& b) -> WideComplex {
    if (b.im.is_zero()) {
        return {a.re / b.re, a.im / b.re};
    }
    // Scaled, so that |b|^2 stays in the range of exponents.
    const WideComplex d = b.scaled(-b.exponent());
    const WideReal norm = d.norm();
    const WideComplex q = a * d.conj();
    return WideComplex{q.re / norm, q.im / norm}.scaled(-b.exponent());
}

auto wide_abs(const WideComplex& z) -> WideReal {
    if (z.im.is_zero()) {
        return z.re.abs();
    }
    if (!z.defined()) {
        return z.re + z.im;
    }
    const std::int64_t e = z.exponent();
    return wide_sqrt(z.scaled(-e).norm()).scaled(e);
}

auto wide_sqrt(const WideComplex& z) -> WideComplex {
    if (z.im.is_zero()) {
        return z.re.negative() ? WideComplex{{}, wide_sqrt(-z.re)} : WideComplex{wide_sqrt(z.re)};
    }
    // The larger part first: no cancellation.
    const WideReal s = wide_sqrt((wide_abs(z) + z.re.abs()).scaled(-1));
    const WideReal t = (z.im / s).scaled(-1);
    if (!z.re.negative()) {
        return {s, t};
    }
    return z.im.negative() ? WideComplex{-t, -s} : WideComplex{t, s};
}

auto wide_log(const WideComplex& z) -> WideComplex {
    if (z.im.is_zero() && !z.re.negative()) {
        return wide_log(z.re);
    }
    const std::int64_t e = z.exponent();
    if (!z.defined()) {
        return z;
    }
    // Near |z| = 1 the modulus is taken from |z|^2 - 1, summed without rounding first.
    if (e >= 0 && e <= 1) {
        const WideReal a = z.re.abs();
        const WideReal b = z.im.abs();
        const WideReal x = a > b ? a : b;
        const WideReal y = a > b ? b : a;
        const WideReal d = (x - WideReal{1.0}) * (x + WideReal{1.0}) + y * y;
        if (d.exponent() < -8) {
            const WideReal t = d / (d + WideReal{2.0});
            const WideReal square = t * t;
            WideReal power = t;
            const WideReal sum = taylor(t, [&](int k) {
                power *= square;
                return power / WideReal{2.0 * k + 1.0};
            });
            return {sum, wide_atan2(z.im, z.re)};
        }
    }
    const WideReal modulus = wide_log(z.scaled(-e).norm()).scaled(-1) + WideReal{static_cast<double>(e)} * wide_ln2();
    return {modulus, wide_atan2(z.im, z.re)};
}

auto wide_exp(const WideComplex& z) -> WideComplex {
    const WideReal r = wide_exp(z.re);
    if (z.im.is_zero()) {
        return r;
    }
    const WideSinCos f = wide_sincos(z.im);
    return {r * f.cos, r * f.sin};
}

auto wide_pow(const WideComplex& z, const WideComplex& a) -> WideComplex {
    if (z.is_zero()) {
        if (a.is_zero()) {
            return 1.0;
        }
        return a.re > WideReal{} ? WideComplex{} : WideComplex{WideReal{1.0} / WideReal{}};
    }
    return wide_exp(a * wide_log(z));
}

auto wide_sin(const WideComplex& z) -> WideComplex {
    const WideSinCos f = wide_sincos(z.re);
    return z.im.is_zero() ? WideComplex{f.sin} : WideComplex{f.sin * wide_cosh(z.im), f.cos * wide_sinh(z.im)};
}

auto wide_cos(const WideComplex& z) -> WideComplex {
    const WideSinCos f = wide_sincos(z.re);
    return z.im.is_zero() ? WideComplex{f.cos} : WideComplex{f.cos * wide_cosh(z.im), -(f.sin * wide_sinh(z.im))};
}

auto wide_sin_pi(const WideComplex& z) -> WideComplex {
    const WideSinCos f = wide_sincos_pi(z.re);
    if (z.im.is_zero()) {
        return f.sin;
    }
    const WideReal y = z.im * wide_pi();
    return {f.sin * wide_cosh(y), f.cos * wide_sinh(y)};
}

auto wide_power(const WideComplex& z, std::int64_t n) -> WideComplex {
    WideComplex base = n < 0 ? WideComplex{1.0} / z : z;
    WideComplex result{1.0};
    for (auto k = n < 0 ? Word{0} - static_cast<Word>(n) : static_cast<Word>(n); k != 0; k >>= 1U) {
        if ((k & 1U) != 0) {
            result *= base;
        }
        base *= base;
    }
    return result;
}

// --- Gamma -------------------------------------------------------------------

namespace {

// Stirling's series is used from |z| = kFar on, where term kTerms is below 2^-520.
constexpr double kFar = 100.0;
constexpr std::size_t kTerms = 78;

// B_2, B_4, ..., from the tangent numbers T_n: B_2n = (-1)^(n-1) 2n T_n / (4^n (4^n - 1)).
// T is computed by additions of positive numbers only (Brent and Harvey, 2011).
auto bernoulli_numbers() -> const std::vector<WideReal>& {
    static const std::vector<WideReal> table = [] {
        std::vector<WideReal> t(kTerms);
        t.front() = 1.0;
        for (std::size_t k = 1; k < kTerms; ++k) {
            const auto before = k - 1;
            t[k] = WideReal{static_cast<double>(k)} * t[before];
        }
        for (std::size_t k = 1; k < kTerms; ++k) {
            for (std::size_t j = k; j < kTerms; ++j) {
                const auto before = j - 1;
                t[j] = WideReal{static_cast<double>(j - k)} * t[before] + WideReal{static_cast<double>(j - k + 2)} * t[j];
            }
        }
        for (std::size_t i = 0; i < kTerms; ++i) {
            const auto n = static_cast<std::int64_t>(i) + 1;
            const WideReal four = WideReal{1.0}.scaled(2 * n);
            const WideReal b = t[i] * WideReal{static_cast<double>(2 * n)} / (four * (four - WideReal{1.0}));
            t[i] = n % 2 == 0 ? -b : b;
        }
        return t;
    }();
    return table;
}

// How many steps up bring Re z >= 1/2 to |z| >= kFar.
auto steps_up(const WideComplex& z) -> int {
    const double x = z.re.exponent() > 20 ? 1e6 : z.re.to_double();
    const double y = z.im.exponent() > 20 ? 1e6 : z.im.to_double();
    return std::abs(y) >= kFar || x >= kFar ? 0 : static_cast<int>(std::ceil(std::sqrt(kFar * kFar - y * y) - x));
}

// ln Gamma(z) by Stirling's series.
auto stirling(const WideComplex& z) -> WideComplex {
    static const WideReal half_log = wide_log(wide_pi().scaled(1)).scaled(-1);
    const WideComplex inverse = WideComplex{1.0} / z;
    const WideComplex square = inverse * inverse;
    WideComplex power = inverse;
    WideComplex sum;
    double n = 1.0;
    for (const WideReal& b : bernoulli_numbers()) {
        const WideComplex term = power * WideComplex{b / WideReal{2.0 * n * (2.0 * n - 1.0)}};
        sum += term;
        if (term.is_zero() || term.exponent() < -WideReal::kBits) {
            break;
        }
        power *= square;
        n += 1.0;
    }
    return (z - WideComplex{0.5}) * wide_log(z) - z + WideComplex{half_log} + sum;
}

}  // namespace

auto wide_reciprocal_gamma(const WideComplex& z) -> WideComplex {
    if (!z.defined()) {
        return z;
    }
    if (z.re < WideReal{0.5}) {
        const WideComplex s = wide_sin_pi(z);
        return s.is_zero() ? WideComplex{} : s * wide_gamma(WideComplex{1.0} - z) / WideComplex{wide_pi()};
    }
    WideComplex product{1.0};
    WideComplex up = z;
    for (int k = steps_up(z); k > 0; --k) {
        product *= up;
        up += WideComplex{1.0};
    }
    return product * wide_exp(-stirling(up));
}

auto wide_gamma(const WideComplex& z) -> WideComplex {
    if (z.re < WideReal{0.5}) {
        return WideComplex{wide_pi()} / (wide_sin_pi(z) * wide_gamma(WideComplex{1.0} - z));
    }
    return WideComplex{1.0} / wide_reciprocal_gamma(z);
}

auto wide_digamma(const WideComplex& z) -> WideComplex {
    if (!z.defined()) {
        return z;
    }
    if (z.re < WideReal{0.5}) {
        const WideSinCos f = wide_sincos_pi(z.re);
        const WideReal y = z.im * wide_pi();
        const WideReal c = wide_cosh(y);
        const WideReal s = wide_sinh(y);
        const WideComplex cotangent = WideComplex{f.cos * c, -(f.sin * s)} / WideComplex{f.sin * c, f.cos * s};
        return wide_digamma(WideComplex{1.0} - z) - WideComplex{wide_pi()} * cotangent;
    }
    WideComplex sum;
    WideComplex up = z;
    for (int k = steps_up(z); k > 0; --k) {
        sum -= WideComplex{1.0} / up;
        up += WideComplex{1.0};
    }
    const WideComplex inverse = WideComplex{1.0} / up;
    const WideComplex square = inverse * inverse;
    sum += wide_log(up) - inverse.scaled(-1);
    WideComplex power = square;
    double n = 1.0;
    for (const WideReal& b : bernoulli_numbers()) {
        const WideComplex term = power * WideComplex{b / WideReal{2.0 * n}};
        sum -= term;
        if (term.is_zero() || term.exponent() < -WideReal::kBits) {
            break;
        }
        power *= square;
        n += 1.0;
    }
    return sum;
}

}  // namespace nimblecas
