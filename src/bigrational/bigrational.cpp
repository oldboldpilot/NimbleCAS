// NimbleCAS exact unbounded rational -- implementation unit of nimblecas.bigrational.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>  // assert is a macro: import std cannot supply it

module nimblecas.bigrational;

import std;
import nimblecas.core;
import nimblecas.bigint;

namespace nimblecas {
namespace {

// Integer quotient a / b for a divisor known to be non-zero (asserts otherwise). Used
// for the gcd reduction in normalise() (where the division is exact) and for the scaled
// long division inside to_double() (where it truncates). BigInt::divide only fails on a
// zero divisor, which the callers rule out.
[[nodiscard]] auto divide_checked(const BigInt& a, const BigInt& b) -> BigInt {
    auto q = a.divide(b);
    assert(q.has_value() && "divide_checked requires a non-zero divisor");
    return *q;
}

[[nodiscard]] auto is_one(const BigInt& x) -> bool {
    return x.to_u64() == 1;
}

// a / g for a divisor g of a, mostly 1.
[[nodiscard]] auto divided(const BigInt& a, const BigInt& g) -> BigInt { return is_one(g) ? a : divide_checked(a, g); }

// Every integer of at most this magnitude is exactly a double.
constexpr std::uint64_t kExact = std::uint64_t{1} << 53;

[[nodiscard]] auto exact_double(const BigInt& x) -> std::optional<double> {
    const auto magnitude = x.abs().to_u64();
    if (!magnitude || *magnitude > kExact) {
        return std::nullopt;
    }
    return x.is_negative() ? -static_cast<double>(*magnitude) : static_cast<double>(*magnitude);
}

// A number halfway between two doubles has at most 768 significant decimal digits.
constexpr std::int64_t kDigits = 800;

// BigInt::pow(e) on anything but 0, 1 and -1 has at least e bits; past this it cannot be held.
constexpr std::uint64_t kMaxExponent = std::uint64_t{1} << 24;

}  // namespace

// --- Factories --------------------------------------------------------------

auto BigRational::from_bigint(const BigInt& n) -> BigRational {
    // n/1 is already canonical: gcd(|n|, 1) == 1 and the denominator is positive.
    return BigRational{n, BigInt::from_u64(1)};
}

auto BigRational::from_int(std::int64_t v) -> BigRational {
    return from_bigint(BigInt::from_i64(v));
}

auto BigRational::make(BigInt num, BigInt den) -> Result<BigRational> {
    if (den.is_zero()) {
        return make_error<BigRational>(MathError::division_by_zero);
    }
    return normalise(std::move(num), std::move(den));
}

auto BigRational::from_string(std::string_view s) -> Result<BigRational> {
    const auto slash = s.find('/');
    if (slash == std::string_view::npos) {
        auto n = BigInt::from_string(s);  // bare integer
        if (!n) {
            return make_error<BigRational>(n.error());  // syntax_error
        }
        return from_bigint(*n);
    }
    // "num/den": both sides must parse; a trailing/leading empty side or a second '/'
    // (which would land in the denominator substring) fails BigInt::from_string.
    auto n = BigInt::from_string(s.substr(0, slash));
    auto d = BigInt::from_string(s.substr(slash + 1));
    if (!n || !d) {
        return make_error<BigRational>(MathError::syntax_error);
    }
    return make(std::move(*n), std::move(*d));  // a "0" denominator -> division_by_zero
}

auto BigRational::normalise(BigInt num, BigInt den) -> BigRational {
    // Caller guarantees den != 0. Move the sign onto the numerator so den_ > 0.
    if (den.is_negative()) {
        num = num.negate();
        den = den.negate();
    }
    // BigInt::gcd is sign-independent and non-negative; den != 0 makes it >= 1, so both
    // divisions below are exact and cannot divide by zero.
    if (is_one(den)) {
        return BigRational{std::move(num), std::move(den)};
    }
    const BigInt g = BigInt::gcd(num, den);
    if (is_one(g)) {
        return BigRational{std::move(num), std::move(den)};
    }
    return BigRational{divide_checked(num, g), divide_checked(den, g)};
}

// --- Accessors --------------------------------------------------------------

auto BigRational::to_string() const -> std::string {
    if (is_integer()) {
        return num_.to_string();
    }
    return std::format("{}/{}", num_.to_string(), den_.to_string());
}

// --- Arithmetic -------------------------------------------------------------

auto BigRational::add(const BigRational& o) const -> BigRational {
    return sum(o, false);
}

auto BigRational::subtract(const BigRational& o) const -> BigRational {
    return sum(o, true);
}

// The gcds are taken of the parts that can have one (Knuth, The Art of Computer Programming,
// 4.5.1), which are half as long as the unreduced result.
auto BigRational::sum(const BigRational& o, bool negative) const -> BigRational {
    if (o.is_zero()) {
        return *this;
    }
    if (is_zero()) {
        return negative ? o.negate() : o;
    }
    const auto joined = [negative](const BigInt& a, const BigInt& b) { return negative ? a.subtract(b) : a.add(b); };
    if (den_ == o.den_) {
        return normalise(joined(num_, o.num_), den_);
    }
    const BigInt g = BigInt::gcd(den_, o.den_);
    if (is_one(g)) {
        return BigRational{joined(num_.multiply(o.den_), o.num_.multiply(den_)), den_.multiply(o.den_)};
    }
    const BigInt mine = divide_checked(den_, g);
    const BigInt n = joined(num_.multiply(divide_checked(o.den_, g)), o.num_.multiply(mine));
    const BigInt h = BigInt::gcd(n, g);  // not 0: the denominators differ, so the sum is not 0
    return BigRational{divided(n, h), mine.multiply(divided(o.den_, h))};
}

auto BigRational::multiply(const BigRational& o) const -> BigRational {
    if (is_zero() || o.is_zero()) {
        return BigRational{};
    }
    const BigInt g = BigInt::gcd(num_, o.den_);
    const BigInt h = BigInt::gcd(o.num_, den_);
    return BigRational{divided(num_, g).multiply(divided(o.num_, h)), divided(den_, h).multiply(divided(o.den_, g))};
}

auto BigRational::negate() const -> BigRational {
    // Negating the numerator leaves den_ > 0 and the gcd unchanged: already canonical.
    return BigRational{num_.negate(), den_};
}

// --- Division / powers ------------------------------------------------------

auto BigRational::divide(const BigRational& o) const -> Result<BigRational> {
    return o.reciprocal().transform([this](const BigRational& r) { return multiply(r); });
}

auto BigRational::reciprocal() const -> Result<BigRational> {
    if (is_zero()) {
        return make_error<BigRational>(MathError::division_by_zero);
    }
    // Still in lowest terms; the sign moves to the new numerator.
    return num_.is_negative() ? BigRational{den_.negate(), num_.negate()} : BigRational{den_, num_};
}

// --- Conversion to double, and powers ------------------------------------------

// The quotient is written out to kDigits digits, with one further digit that records whether
// anything was left over, so that std::from_chars does the rounding.
auto BigRational::to_double() const -> double {
    if (num_.is_zero()) {
        return 0.0;
    }
    if (const auto n = exact_double(num_), d = exact_double(den_); n && d) {
        return *n / *d;  // one correctly rounded IEEE operation
    }
    const BigInt a = num_.abs();
    const auto magnitude = static_cast<std::int64_t>(a.to_string().size()) -
                           static_cast<std::int64_t>(den_.to_string().size());
    const double sign = num_.is_negative() ? -1.0 : 1.0;
    constexpr double infinity = std::numeric_limits<double>::infinity();
    // The value lies in [10^(magnitude-1), 10^(magnitude+1)).
    if (magnitude > 310) {
        return sign * infinity;
    }
    if (magnitude < -324) {
        return sign * 0.0;
    }
    const std::int64_t shift = kDigits - magnitude;
    const auto scaled = a.multiply(BigInt::from_u64(10).pow(static_cast<std::uint64_t>(shift)));
    const auto divided = scaled.divmod(den_);
    assert(divided.has_value() && "to_double: denominator must be non-zero");
    const std::string text = std::format("{}{}e-{}", divided->first.to_string(),
                                         divided->second.is_zero() ? 0 : 1, shift + 1);
    double out = 0.0;
    const auto read =
        std::from_chars(std::to_address(text.begin()), std::to_address(text.end()), out);
    if (read.ec == std::errc::result_out_of_range) {
        return sign * (magnitude > 0 ? infinity : 0.0);
    }
    return sign * out;
}

auto BigRational::pow(std::int64_t exp) const -> Result<BigRational> {
    if (exp == 0) {
        return from_int(1);  // x^0 == 1 for every x (0^0 == 1, as in BigInt::pow)
    }
    const bool negative_exp = exp < 0;
    // Take |exp| without ever negating in signed space (negating INT64_MIN is UB).
    const std::uint64_t e = negative_exp ? (0ULL - static_cast<std::uint64_t>(exp))
                                         : static_cast<std::uint64_t>(exp);
    if (negative_exp && is_zero()) {
        return make_error<BigRational>(MathError::division_by_zero);
    }
    const bool unit_or_zero = is_one(den_) && num_.abs() <= BigInt::from_u64(1);
    if (e > kMaxExponent && !unit_or_zero) {
        return make_error<BigRational>(MathError::overflow);
    }
    BigInt np = num_.pow(e);  // BigInt::pow carries the numerator's sign for odd e
    BigInt dp = den_.pow(e);  // den_ > 0, so dp > 0
    if (negative_exp) {
        // (num/den)^-e = den^e / num^e; num^e may be negative, so normalise() fixes sign.
        return normalise(std::move(dp), std::move(np));
    }
    // Positive exponent: coprimality of num_/den_ lifts to their powers and dp > 0, so
    // the result is already canonical.
    return BigRational{std::move(np), std::move(dp)};
}

}  // namespace nimblecas
