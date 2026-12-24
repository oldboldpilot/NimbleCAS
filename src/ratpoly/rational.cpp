// Implementation of nimblecas.ratpoly.rational.
// @author Olumuyiwa Oluwasanmi

module nimblecas.ratpoly.rational;

import std;
import nimblecas.core;
import nimblecas.railway;

namespace nimblecas {
namespace {

[[nodiscard]] auto add_ov(std::int64_t a, std::int64_t b, std::int64_t& out) -> bool {
    return __builtin_add_overflow(a, b, &out);
}
[[nodiscard]] auto mul_ov(std::int64_t a, std::int64_t b, std::int64_t& out) -> bool {
    return __builtin_mul_overflow(a, b, &out);
}

constexpr std::int64_t int64_min = std::numeric_limits<std::int64_t>::min();

// std::gcd is UB when an argument is INT64_MIN (its magnitude is unrepresentable).
[[nodiscard]] auto checked_gcd(std::int64_t a, std::int64_t b) -> std::optional<std::int64_t> {
    if (a == int64_min || b == int64_min) {
        return std::nullopt;
    }
    return std::gcd(a, b);
}

}  // namespace


auto Rational::make(std::int64_t num, std::int64_t den) -> Result<Rational> {
    if (den == 0) {
        return make_error<Rational>(MathError::division_by_zero);
    }
    // Normalise the sign onto the numerator so the denominator is positive. Negating
    // INT64_MIN overflows, so reject any INT64_MIN operand up front.
    if (num == int64_min || den == int64_min) {
        return make_error<Rational>(MathError::overflow);
    }
    if (den < 0) {
        num = -num;
        den = -den;
    }
    const auto g = checked_gcd(num, den);  // both magnitudes now representable
    if (!g) {
        return make_error<Rational>(MathError::overflow);
    }
    const std::int64_t d = *g;  // gcd(num, den) >= 1 here (den > 0)
    return Rational{num / d, den / d};
}

auto Rational::from_int(std::int64_t v) -> Rational {
    return Rational{v, 1};
}

// Common factors are cancelled before anything is multiplied. A product overflows only if its reduced
// value does not fit; a sum, if that or the numerator over the least common denominator does not.
auto Rational::add(const Rational& o) const -> Result<Rational> {
    const std::int64_t shared = std::gcd(den_, o.den_);
    std::int64_t t1 = 0;
    std::int64_t t2 = 0;
    std::int64_t num = 0;
    std::int64_t den = 0;
    if (mul_ov(num_, o.den_ / shared, t1) || mul_ov(o.num_, den_ / shared, t2) || add_ov(t1, t2, num)) {
        return make_error<Rational>(MathError::overflow);
    }
    // Only a factor of `shared` can still cancel. The remainder keeps INT64_MIN out of std::gcd.
    const std::int64_t left = std::gcd(num % shared, shared);
    if (mul_ov(den_ / shared, o.den_ / left, den)) {
        return make_error<Rational>(MathError::overflow);
    }
    return make(num / left, den);
}

auto Rational::subtract(const Rational& o) const -> Result<Rational> {
    auto neg = o.negate();
    if (!neg) {
        return neg;
    }
    return add(*neg);
}

auto Rational::multiply(const Rational& o) const -> Result<Rational> {
    const std::int64_t g1 = std::gcd(num_ % o.den_, o.den_);
    const std::int64_t g2 = std::gcd(o.num_ % den_, den_);
    std::int64_t num = 0;
    std::int64_t den = 0;
    if (mul_ov(num_ / g1, o.num_ / g2, num) || mul_ov(den_ / g2, o.den_ / g1, den)) {
        return make_error<Rational>(MathError::overflow);
    }
    return make(num, den);
}

auto Rational::divide(const Rational& o) const -> Result<Rational> {
    return make(o.den_, o.num_).and_then([this](const Rational& inverse) { return multiply(inverse); });
}

auto Rational::negate() const -> Result<Rational> {
    if (num_ == int64_min) {
        return make_error<Rational>(MathError::overflow);
    }
    return Rational{-num_, den_};  // already canonical (den_ > 0, gcd unchanged)
}

auto Rational::to_string() const -> std::string {
    return den_ == 1 ? std::format("{}", num_) : std::format("{}/{}", num_, den_);
}

}  // namespace nimblecas
