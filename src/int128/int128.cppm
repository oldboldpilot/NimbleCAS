// NimbleCAS native 128-bit integer & rational (overflow-checked middle tier).
// @author Olumuyiwa Oluwasanmi
//
// A speed tier that sits between the int64 Rational (nimblecas.ratpoly, ~9.2e18 of
// magnitude) and the incoming unbounded arbitrary-precision path
// (nimblecas.bigint / BigRational). It is built on the compiler-native `__int128`,
// which clang-23 lowers to a pair of 64-bit registers on x86-64 — so scalar 128-bit
// add/sub/mul/div stay in registers and are far cheaper than a heap bignum for values
// that fit. `Rational128` mirrors Rational exactly (make(num,den) -> Result, denominator
// kept positive so the numerator sign carries the value's sign, reduced by gcd,
// overflow-checked field ops) but widens the storage to `__int128`.
//
// HONESTY — this tier is STILL BOUNDED. Native signed 128-bit spans roughly
// [-1.7e38, +1.7e38] (exactly [-2^127, 2^127 - 1]). That is ~18 orders of magnitude
// beyond int64, but it has a ceiling. Following the same discipline as the int64
// Rational (Rule 32), an operation whose exact result would leave the __int128 range
// returns MathError::overflow rather than silently wrapping. When a caller sees
// overflow here, the answer is not wrong — it is out of range — and the caller should
// promote the computation to the unbounded nimblecas.bigint / BigRational tier, which
// grows without limit at the cost of heap allocation and slower per-op arithmetic.
//
// NOT VECTORISED. AVX/SIMD offers no scalar 128-bit integer multiply or divide
// instruction — there is no vector op that accelerates a single wide product or
// quotient. SIMD only helps BATCHES of narrower (8/16/32/64-bit) lanes. This module
// is therefore deliberately scalar-native: it wins on latency for one-at-a-time wide
// values, not on throughput of many narrow ones.

export module nimblecas.int128;

import std;
import nimblecas.core;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Int128 — the compiler-native signed 128-bit integer.
// ---------------------------------------------------------------------------
// `__int128` is a first-class arithmetic type on the build target (clang-23,
// x86-64); it simply lacks the standard-library plumbing that `int64_t` gets
// (no std::to_string, no operator<< in <ostream>, no std::numeric_limits guarantees
// portably). The free functions below supply the pieces we actually need.
using Int128 = __int128;

// Decimal rendering of a signed 128-bit value (there is no std::to_string overload).
// Handles the full range including the asymmetric minimum (-2^127), whose magnitude is
// unrepresentable as a positive Int128, by accumulating through unsigned __int128.
[[nodiscard]] auto int128_to_string(Int128 v) -> std::string;

// Parse a base-10 signed integer. Accepts an optional leading '+' or '-' followed by
// one or more decimal digits and nothing else. A non-digit character, a lone sign, or
// an empty string yields MathError::syntax_error; a value outside [-2^127, 2^127 - 1]
// yields MathError::overflow (never a wrapped result).
[[nodiscard]] auto int128_from_string(std::string_view s) -> Result<Int128>;

// Widen a 64-bit integer. Every std::int64_t fits in Int128, so this cannot fail.
[[nodiscard]] auto int128_from_i64(std::int64_t v) noexcept -> Int128;

// Overflow-checked scalar arithmetic. Each detects a 128-bit overflow via the
// corresponding __builtin_*_overflow (which accept __int128 on clang) and returns
// MathError::overflow instead of wrapping.
[[nodiscard]] auto checked_add(Int128 a, Int128 b) -> Result<Int128>;
[[nodiscard]] auto checked_sub(Int128 a, Int128 b) -> Result<Int128>;
[[nodiscard]] auto checked_mul(Int128 a, Int128 b) -> Result<Int128>;

// ---------------------------------------------------------------------------
// Rational128 — an exact fraction num/den in lowest terms with den > 0, over Int128.
// ---------------------------------------------------------------------------
// Field-for-field the wider twin of nimblecas::Rational. The canonical form (den > 0,
// gcd(|num|, den) == 1, zero represented as 0/1) makes equality a member-wise compare
// and keeps intermediate magnitudes as small as the 128-bit ceiling allows. Every
// arithmetic operation is overflow-checked and returns Result; a genuine 128-bit
// overflow surfaces as MathError::overflow so the caller can promote to BigRational.
class Rational128 {
public:
    Rational128() = default;  // 0/1

    // Construct num/den in canonical form. Fails with division_by_zero (den == 0) or
    // overflow (an Int128 boundary such as -2^127 that cannot be sign-normalised).
    [[nodiscard]] static auto make(Int128 num, Int128 den) -> Result<Rational128>;
    [[nodiscard]] static auto from_int(std::int64_t v) -> Rational128;

    [[nodiscard]] constexpr auto numerator() const noexcept -> Int128 { return num_; }
    [[nodiscard]] constexpr auto denominator() const noexcept -> Int128 { return den_; }
    [[nodiscard]] constexpr auto is_zero() const noexcept -> bool { return num_ == 0; }
    [[nodiscard]] constexpr auto is_integer() const noexcept -> bool { return den_ == 1; }

    // multiply, divide and reciprocal overflow only when the reduced result does not fit.
    // add and subtract can also overflow on their unreduced numerator
    // num * (o.den / g) + o.num * (den / g), where g = gcd(den, o.den).
    [[nodiscard]] auto add(const Rational128& o) const -> Result<Rational128>;
    [[nodiscard]] auto subtract(const Rational128& o) const -> Result<Rational128>;
    [[nodiscard]] auto multiply(const Rational128& o) const -> Result<Rational128>;
    // Fails with division_by_zero when o == 0.
    [[nodiscard]] auto divide(const Rational128& o) const -> Result<Rational128>;
    [[nodiscard]] auto negate() const -> Result<Rational128>;      // fails only on -2^127
    // Multiplicative inverse den/num; fails with division_by_zero when *this == 0.
    [[nodiscard]] auto reciprocal() const -> Result<Rational128>;

    [[nodiscard]] constexpr auto operator==(const Rational128& o) const noexcept -> bool {
        return num_ == o.num_ && den_ == o.den_;
    }
    [[nodiscard]] auto to_string() const -> std::string;

private:
    constexpr Rational128(Int128 num, Int128 den) : num_(num), den_(den) {}
    Int128 num_{0};
    Int128 den_{1};
};

}  // namespace nimblecas
