// NimbleCAS exact unbounded rational: conversion to double and powers -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>  // assert is a macro: import std cannot supply it

module nimblecas.bigrational;

import std;
import nimblecas.core;
import nimblecas.bigint;

namespace nimblecas {
namespace {

// Every integer of at most this magnitude is exactly a double.
constexpr std::int64_t kExact = std::int64_t{1} << 53;

[[nodiscard]] auto exact_double(const BigInt& x) -> std::optional<double> {
    if (x.abs() > BigInt::from_i64(kExact)) {
        return std::nullopt;
    }
    const std::string text = x.to_string();
    std::int64_t v = 0;
    std::from_chars(std::to_address(text.begin()), std::to_address(text.end()), v);
    return static_cast<double>(v);
}

// A number halfway between two doubles has at most 768 significant decimal digits.
constexpr std::int64_t kDigits = 800;

// BigInt::pow(e) on anything but 0, 1 and -1 has at least e bits; past this it cannot be held.
constexpr std::uint64_t kMaxExponent = std::uint64_t{1} << 24;

}  // namespace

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
    const bool unit_or_zero = den_ == BigInt::from_u64(1) && num_.abs() <= BigInt::from_u64(1);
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
