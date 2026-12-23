// NimbleCAS exact unbounded rational number (BigRational, on arbitrary-precision BigInt).
// @author Olumuyiwa Oluwasanmi
//
// The arithmetic tower climbs from the int64 Rational (nimblecas.ratpoly) through the
// 128-bit Rational128 to this, its unbounded exact tier. The int64/int128 rationals
// report a saturated numerator or denominator as MathError::overflow; BigRational removes
// that ceiling entirely by carrying num_ and den_ as arbitrary-precision BigInt. Because
// a BigInt add/subtract/multiply can always allocate enough limbs to hold the exact
// result, the field operations that only combine magnitudes — add, subtract, multiply,
// negate — CANNOT overflow and are therefore INFALLIBLE (they return a BigRational by
// value, not a Result). Only make/divide/reciprocal/pow (which can divide by zero) and
// from_string (which can be malformed) return Result (Rule 32).
//
// HONESTY: BigRational is exact and unbounded over Q — no rounding, no overflow. The
// cost is heap-allocating BigInt arithmetic on every operation, so it is the slow-but-
// exact tier: values that comfortably fit int64 should use the int64 Rational, and
// to_double() below is an APPROXIMATION (the only lossy operation on this type).
//
// Representation: two BigInt members num_ and den_. INVARIANTS, restored by normalise()
// after every operation, make equality a field-wise compare and comparison a total order:
//   * den_ > 0 — never zero, never negative; the value's entire sign lives in num_;
//   * gcd(|num_|, den_) == 1 — always fully reduced (lowest terms);
//   * the canonical zero is 0/1.

export module nimblecas.bigrational;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// BigRational — an exact fraction num_/den_ in lowest terms with den_ > 0.
// ---------------------------------------------------------------------------
class BigRational {
public:
    BigRational() = default;  // the canonical zero, 0/1

    // --- Factories ---------------------------------------------------------
    // Lift an integer n into Q as n/1 (already reduced, denominator 1).
    [[nodiscard]] static auto from_bigint(const BigInt& n) -> BigRational;
    [[nodiscard]] static auto from_int(std::int64_t v) -> BigRational;
    // Construct num/den in canonical form. A zero denominator yields
    // MathError::division_by_zero; otherwise the fraction is reduced and its sign
    // normalised onto the numerator.
    [[nodiscard]] static auto make(BigInt num, BigInt den) -> Result<BigRational>;
    // Parse "num/den" or a bare integer "num". Each side follows BigInt::from_string
    // (optional leading sign, then decimal digits). A malformed side yields
    // MathError::syntax_error; a denominator of zero yields MathError::division_by_zero.
    [[nodiscard]] static auto from_string(std::string_view s) -> Result<BigRational>;

    // --- Accessors ---------------------------------------------------------
    [[nodiscard]] constexpr auto numerator() const noexcept -> const BigInt& { return num_; }
    [[nodiscard]] constexpr auto denominator() const noexcept -> const BigInt& { return den_; }
    [[nodiscard]] constexpr auto is_zero() const noexcept -> bool { return num_.is_zero(); }
    [[nodiscard]] constexpr auto is_integer() const -> bool { return den_ == BigInt::from_u64(1); }
    // Sign of the value: -1, 0, or +1. Since den_ > 0, it is exactly the sign of num_.
    [[nodiscard]] constexpr auto sign() const noexcept -> int { return num_.sign(); }
    // "num/den", or just "num" when the value is integral (den_ == 1).
    [[nodiscard]] auto to_string() const -> std::string;
    // APPROXIMATE conversion to double (the only lossy operation on this type): the
    // nearest double to num_/den_ for in-range magnitudes, +/-inf when the integer part
    // exceeds the double range. Never use it where exactness matters.
    [[nodiscard]] auto to_double() const -> double;

    // --- Arithmetic (INFALLIBLE — arbitrary precision cannot overflow) ------
    [[nodiscard]] auto add(const BigRational& o) const -> BigRational;
    [[nodiscard]] auto subtract(const BigRational& o) const -> BigRational;
    [[nodiscard]] auto multiply(const BigRational& o) const -> BigRational;
    [[nodiscard]] auto negate() const -> BigRational;

    // --- Division / powers (fallible: only on division by zero) -------------
    [[nodiscard]] auto divide(const BigRational& o) const -> Result<BigRational>;
    [[nodiscard]] auto reciprocal() const -> Result<BigRational>;
    // (num/den)^exp. exp == 0 gives 1 (so 0^0 == 1, matching BigInt::pow). A negative
    // exponent inverts, so a negative power of zero yields MathError::division_by_zero.
    // |exp| above 2^24 yields MathError::overflow unless the value is 0, 1 or -1: the
    // result could not be held in memory.
    [[nodiscard]] auto pow(std::int64_t exp) const -> Result<BigRational>;

    // --- Comparison (total order) ------------------------------------------
    // Compare a/b against c/d by cross-multiplying with the POSITIVE denominators: with
    // b, d > 0 the sign of a*d - c*b is the sign of the true difference, so no direction
    // flip is ever needed and the ordering is total.
    [[nodiscard]] constexpr auto operator<=>(const BigRational& o) const -> std::strong_ordering {
        return den_ == o.den_ ? num_ <=> o.num_ : num_.multiply(o.den_) <=> o.num_.multiply(den_);
    }
    // Canonical form (reduced, den_ > 0) makes equality a plain field-wise compare.
    [[nodiscard]] constexpr auto operator==(const BigRational& o) const -> bool {
        return num_ == o.num_ && den_ == o.den_;
    }

private:
    // Raw constructor: assumes num/den already satisfy the class invariants.
    constexpr BigRational(BigInt num, BigInt den) : num_(std::move(num)), den_(std::move(den)) {}

    // *this + o, or - o if negative.
    [[nodiscard]] auto sum(const BigRational& o, bool negative) const -> BigRational;

    // Reduce num/den to canonical form (den != 0 required): move any sign onto the
    // numerator, then divide both through by their gcd.
    [[nodiscard]] static auto normalise(BigInt num, BigInt den) -> BigRational;

    BigInt num_;                      // 0 by default; carries the value's sign
    BigInt den_ = BigInt::from_u64(1);  // 1 by default; invariant: den_ > 0
};

}  // namespace nimblecas
