// NimbleCAS arbitrary-precision signed integer (BigInt).
// @author Olumuyiwa Oluwasanmi
//
// The int64 rings elsewhere in the engine (Rational, Polynomial) report overflow as a
// MathError. BigInt removes that ceiling entirely: it is the unbounded exact integer
// that unblocks cryptography (modular exponentiation, primality, RSA) and unbounded CAS
// arithmetic. Because an arbitrary-precision add/subtract/multiply can always allocate
// enough limbs to hold the exact result, those operations CANNOT overflow and so are
// INFALLIBLE — they return a BigInt by value, not a Result. Only division/modulo by
// zero and a malformed from_string can fail, and those (alone) return Result (Rule 32).
//
// Representation: sign-magnitude. `negative_` carries the sign; `mag_` is the magnitude
// as little-endian base-2^32 limbs (mag_[0] is least significant). Intermediate limb
// products/sums use std::uint64_t, so no 128-bit integer type is required (portable).
// INVARIANTS:
//   * a magnitude below 2^64 is held in word_, without memory of its own; only a larger one has
//     limbs, and they have no zeros at the top;
//   * zero has negative_ == false — there is never a "-0".
// Canonicalisation makes equality a field-wise compare and the ordering a total order.

export module nimblecas.bigint;

import std;
import nimblecas.core;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// BigInt — an exact signed integer of unbounded magnitude (sign-magnitude).
// ---------------------------------------------------------------------------
class BigInt {
public:
    BigInt() = default;  // the canonical zero

    // --- Factories ---------------------------------------------------------
    [[nodiscard]] static auto from_i64(std::int64_t v) -> BigInt;
    [[nodiscard]] static auto from_u64(std::uint64_t v) -> BigInt;
    // Parse an optionally signed decimal integer. Accepts a leading '+'/'-', then one
    // or more decimal digits ("0" and "-0" both denote zero). Empty input or any
    // non-digit character yields MathError::syntax_error.
    [[nodiscard]] static auto from_string(std::string_view s) -> Result<BigInt>;

    // The magnitude in base 2^32, least significant limb first and without zeros at the top: for
    // algorithms outside this class that work on the words. from_limbs is the inverse; it accepts
    // zeros at the top, and gives 0 for no limbs whatever the sign.
    [[nodiscard]] auto limbs() const -> std::vector<std::uint32_t>;
    [[nodiscard]] static auto from_limbs(std::vector<std::uint32_t> limbs, bool negative = false) -> BigInt;

    // The value as a machine integer, or nothing if it does not fit.
    [[nodiscard]] constexpr auto to_u64() const noexcept -> std::optional<std::uint64_t> {
        return wide_ || negative_ ? std::nullopt : std::optional{word_};
    }
    [[nodiscard]] auto to_i64() const noexcept -> std::optional<std::int64_t>;

    // Canonical decimal rendering: "-" only for negative values, "0" for zero, and no
    // superfluous leading zeros.
    [[nodiscard]] auto to_string() const -> std::string;

    // --- Sign / predicates -------------------------------------------------
    [[nodiscard]] constexpr auto is_zero() const noexcept -> bool { return word_ == 0 && !wide_; }
    [[nodiscard]] constexpr auto is_negative() const noexcept -> bool { return negative_; }
    [[nodiscard]] constexpr auto sign() const noexcept -> int {
        return is_zero() ? 0 : (negative_ ? -1 : 1);
    }
    [[nodiscard]] constexpr auto abs() const -> BigInt { return signed_as(false); }
    [[nodiscard]] constexpr auto negate() const -> BigInt { return signed_as(!negative_); }

    // --- Comparison (total order) ------------------------------------------
    // Order by sign first, then by magnitude (length, then most-significant limb down).
    [[nodiscard]] auto operator<=>(const BigInt& o) const noexcept -> std::strong_ordering;
    [[nodiscard]] constexpr auto operator==(const BigInt& o) const noexcept -> bool {
        return word_ == o.word_ && negative_ == o.negative_ && wide_ == o.wide_;
    }

    // --- Arithmetic (INFALLIBLE — arbitrary precision cannot overflow) ------
    [[nodiscard]] auto add(const BigInt& o) const -> BigInt;
    [[nodiscard]] auto subtract(const BigInt& o) const -> BigInt;
    [[nodiscard]] auto multiply(const BigInt& o) const -> BigInt;

    [[nodiscard]] constexpr auto operator+(const BigInt& o) const -> BigInt { return add(o); }
    [[nodiscard]] constexpr auto operator-(const BigInt& o) const -> BigInt { return subtract(o); }
    [[nodiscard]] constexpr auto operator*(const BigInt& o) const -> BigInt { return multiply(o); }

    // --- Powers of two ------------------------------------------------------
    // The number of significant bits of |x|, 0 for 0; and the number of zeros below the lowest one bit, 0 for 0.
    [[nodiscard]] auto bit_length() const noexcept -> std::int64_t;
    [[nodiscard]] auto trailing_zeros() const noexcept -> std::int64_t;
    // x * 2^n, and x / 2^n truncated toward zero like divide. The caller keeps n moderate: the first has n more bits.
    [[nodiscard]] auto shifted_left(std::uint64_t n) const -> BigInt;
    [[nodiscard]] auto shifted_right(std::uint64_t n) const -> BigInt;

    // --- Division (the correctness-critical operation) ---------------------
    // Truncated division toward zero: quotient truncates and the remainder takes the
    // DIVIDEND's sign, so that a == q*divisor + r with |r| < |divisor| exactly. A zero
    // divisor yields MathError::division_by_zero.
    [[nodiscard]] auto divmod(const BigInt& divisor) const
        -> Result<std::pair<BigInt, BigInt>>;
    [[nodiscard]] auto divide(const BigInt& divisor) const -> Result<BigInt>;
    [[nodiscard]] auto mod(const BigInt& divisor) const -> Result<BigInt>;

    // --- Number-theory primitives (cryptography foundation) ----------------
    // Exponentiation by squaring; pow(0) == 1 (so 0^0 == 1 by convention here).
    [[nodiscard]] auto pow(std::uint64_t exp) const -> BigInt;
    // Non-negative greatest common divisor via the Euclidean algorithm on magnitudes;
    // gcd(0, n) == |n| and gcd(0, 0) == 0.
    [[nodiscard]] static auto gcd(const BigInt& a, const BigInt& b) -> BigInt;
    // Modular exponentiation by squaring: (*this)^exp mod modulus, result in
    // [0, modulus). Requires exp >= 0 and modulus > 0, else MathError::domain_error.
    [[nodiscard]] auto modpow(const BigInt& exp, const BigInt& modulus) const
        -> Result<BigInt>;

private:
    using Limbs = std::vector<std::uint32_t>;
    // From a magnitude without zeros at the top.
    BigInt(Limbs mag, bool negative);
    constexpr BigInt(std::uint64_t word, bool negative) noexcept : word_(word), negative_(negative && word != 0) {}
    // The same magnitude with this sign.
    [[nodiscard]] auto signed_as(bool negative) const -> BigInt;
    // *this + (-1)^negative |o|.
    [[nodiscard]] auto add_signed(const BigInt& o, bool negative) const -> BigInt;

    std::uint64_t word_ = 0;       // the magnitude, unless there are limbs
    std::optional<Limbs> wide_{};  // little-endian base-2^32 limbs, at least three
    bool negative_ = false;        // the sign

    // Reduce a value into [0, modulus) where modulus > 0 (used by modpow).
    [[nodiscard]] static auto reduce_mod(const BigInt& x, const BigInt& modulus) -> BigInt;
};

}  // namespace nimblecas
