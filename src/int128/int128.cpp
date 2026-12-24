// Implementation of nimblecas.int128.
// @author Olumuyiwa Oluwasanmi

module nimblecas.int128;

import std;
import nimblecas.core;

namespace nimblecas {
namespace {

// The signed 128-bit bounds. numeric_limits<__int128> is not portably guaranteed, so
// derive them from the two's-complement layout (C++23 mandates two's complement).
inline constexpr Int128 int128_max =
    static_cast<Int128>((static_cast<unsigned __int128>(1) << 127U) - 1);   //  2^127 - 1
inline constexpr Int128 int128_min = -int128_max - 1;                      // -2^127

// Euclidean gcd on Int128, returning a non-negative result; gcd(0, 0) == 0. The
// callers guarantee neither argument is int128_min, so the -v magnitude flips below are
// always representable.
[[nodiscard]] auto int128_gcd(Int128 a, Int128 b) -> Int128 {
    if (a < 0) {
        a = -a;
    }
    if (b < 0) {
        b = -b;
    }
    while (b != 0) {
        const Int128 t = a % b;
        a = b;
        b = t;
    }
    return a;
}

}  // namespace

// --- Int128 free functions ---------------------------------------------------

auto int128_to_string(Int128 v) -> std::string {
    if (v == 0) {
        return "0";
    }
    const bool neg = v < 0;
    // Accumulate the magnitude in unsigned space: 0u - (unsigned)v yields |v| even for
    // v == int128_min (2^127), which has no positive signed representation.
    unsigned __int128 u = neg ? static_cast<unsigned __int128>(0) - static_cast<unsigned __int128>(v)
                              : static_cast<unsigned __int128>(v);
    std::string s;
    while (u != 0) {
        s.push_back(static_cast<char>('0' + static_cast<int>(u % 10)));
        u /= 10;
    }
    if (neg) {
        s.push_back('-');
    }
    std::ranges::reverse(s);
    return s;
}

auto int128_from_string(std::string_view s) -> Result<Int128> {
    if (s.empty()) {
        return make_error<Int128>(MathError::syntax_error);
    }
    std::size_t i = 0;
    bool neg = false;
    if (s[i] == '+' || s[i] == '-') {
        neg = (s[i] == '-');
        ++i;
    }
    if (i >= s.size()) {  // a lone sign with no digits
        return make_error<Int128>(MathError::syntax_error);
    }
    // Bound the accumulated magnitude: |int128_min| = 2^127 for a negative literal,
    // int128_max = 2^127 - 1 for a non-negative one.
    const unsigned __int128 max_mag =
        neg ? (static_cast<unsigned __int128>(1) << 127U)
            : ((static_cast<unsigned __int128>(1) << 127U) - 1);
    unsigned __int128 acc = 0;
    for (; i < s.size(); ++i) {
        const char c = s[i];
        if (c < '0' || c > '9') {
            return make_error<Int128>(MathError::syntax_error);
        }
        const unsigned d = static_cast<unsigned>(c - '0');
        // acc*10 + d must stay <= max_mag; check before forming it so nothing wraps.
        if (acc > (max_mag - d) / 10) {
            return make_error<Int128>(MathError::overflow);
        }
        acc = acc * 10 + d;
    }
    // Reinterpret the magnitude with sign. For neg, 0u - acc gives the two's-complement
    // bit pattern of -acc, correct even when acc == 2^127 (yielding int128_min).
    return neg ? static_cast<Int128>(static_cast<unsigned __int128>(0) - acc)
               : static_cast<Int128>(acc);
}

auto int128_from_i64(std::int64_t v) noexcept -> Int128 {
    return static_cast<Int128>(v);
}

auto checked_add(Int128 a, Int128 b) -> Result<Int128> {
    Int128 out = 0;
    if (__builtin_add_overflow(a, b, &out)) {
        return make_error<Int128>(MathError::overflow);
    }
    return out;
}

auto checked_sub(Int128 a, Int128 b) -> Result<Int128> {
    Int128 out = 0;
    if (__builtin_sub_overflow(a, b, &out)) {
        return make_error<Int128>(MathError::overflow);
    }
    return out;
}

auto checked_mul(Int128 a, Int128 b) -> Result<Int128> {
    Int128 out = 0;
    if (__builtin_mul_overflow(a, b, &out)) {
        return make_error<Int128>(MathError::overflow);
    }
    return out;
}

// --- Rational128 -------------------------------------------------------------

auto Rational128::make(Int128 num, Int128 den) -> Result<Rational128> {
    if (den == 0) {
        return make_error<Rational128>(MathError::division_by_zero);
    }
    // Normalise the sign onto the numerator so the denominator stays positive. Negating
    // int128_min overflows, so reject either operand at that boundary up front — after
    // this guard every magnitude flip and gcd step is representable.
    if (num == int128_min || den == int128_min) {
        return make_error<Rational128>(MathError::overflow);
    }
    if (den < 0) {
        num = -num;
        den = -den;
    }
    const Int128 g = int128_gcd(num, den);  // g >= 1 here (den > 0)
    return Rational128{num / g, den / g};
}

auto Rational128::from_int(std::int64_t v) -> Rational128 {
    return Rational128{int128_from_i64(v), 1};
}

auto Rational128::add(const Rational128& o) const -> Result<Rational128> {
    // Knuth 4.5.1: the common part g of the denominators is taken out before anything is
    // multiplied, and what remains to cancel divides g.
    const Int128 g = int128_gcd(den_, o.den_);
    auto t1 = checked_mul(num_, o.den_ / g);
    if (!t1) {
        return make_error<Rational128>(t1.error());
    }
    auto t2 = checked_mul(o.num_, den_ / g);
    if (!t2) {
        return make_error<Rational128>(t2.error());
    }
    auto num = checked_add(*t1, *t2);
    if (!num) {
        return make_error<Rational128>(num.error());
    }
    if (*num == int128_min) {
        return make_error<Rational128>(MathError::overflow);
    }
    const Int128 h = int128_gcd(*num, g);  // h >= 1 because g >= 1
    auto den = checked_mul(den_ / g, o.den_ / h);
    if (!den) {
        return make_error<Rational128>(den.error());
    }
    return make(*num / h, *den);
}

auto Rational128::subtract(const Rational128& o) const -> Result<Rational128> {
    auto neg = o.negate();
    if (!neg) {
        return neg;
    }
    return add(*neg);
}

auto Rational128::multiply(const Rational128& o) const -> Result<Rational128> {
    // Cancel across the two fractions first: the product is then already in lowest terms, so
    // an overflow means the result does not fit. Both gcds are >= 1 (denominators are).
    const Int128 g = int128_gcd(num_, o.den_);
    const Int128 h = int128_gcd(o.num_, den_);
    auto num = checked_mul(num_ / g, o.num_ / h);
    if (!num) {
        return make_error<Rational128>(num.error());
    }
    auto den = checked_mul(den_ / h, o.den_ / g);
    if (!den) {
        return make_error<Rational128>(den.error());
    }
    return make(*num, *den);
}

auto Rational128::divide(const Rational128& o) const -> Result<Rational128> {
    auto inverse = o.reciprocal();  // division_by_zero when o == 0
    if (!inverse) {
        return inverse;
    }
    return multiply(*inverse);
}

auto Rational128::negate() const -> Result<Rational128> {
    if (num_ == int128_min) {
        return make_error<Rational128>(MathError::overflow);
    }
    return Rational128{-num_, den_};  // already canonical (den_ > 0, gcd unchanged)
}

auto Rational128::reciprocal() const -> Result<Rational128> {
    if (num_ == 0) {
        return make_error<Rational128>(MathError::division_by_zero);
    }
    // 1 / (num_/den_) = den_/num_. den_ is positive and num_ is never int128_min
    // (make() rejects that operand), so make() cannot hit its overflow guard here.
    return make(den_, num_);
}

auto Rational128::to_string() const -> std::string {
    return den_ == 1 ? int128_to_string(num_)
                     : int128_to_string(num_) + "/" + int128_to_string(den_);
}

}  // namespace nimblecas
