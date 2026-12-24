// NimbleCAS arbitrary-precision binary floating point (BigFloat; software multi-precision).
// @author Olumuyiwa Oluwasanmi
//
// BigFloat is the software floating-point companion to the arbitrary-precision integer
// BigInt (nimblecas.bigint): the analogue of MPFR's mpf / GMP's mpf_t. A value is a
// sign-magnitude BigInt mantissa m scaled by a binary exponent e,
//
//     value = m * 2^e,
//
// carried to a caller-chosen precision `prec` (significant bits). After every operation
// the mantissa is renormalised: trailing zero bits are absorbed into the exponent (so the
// stored mantissa is the unique minimal odd integer, or exactly 0), and if the raw result
// carries more than `prec` significant bits it is rounded to `prec` bits round-to-nearest,
// ties-to-even, using an exact guard/round/sticky discipline. Because the canonical form
// is unique per value, dyadic numbers (0.5, 0.75, 3.25, ...) are represented EXACTLY and
// equality is a structural compare.
//
// HONESTY — read this before trusting a result:
//   * This is SOFTWARE arbitrary precision. No hardware 128/256-bit binary float exists;
//     every bit beyond a machine double is produced by BigInt limb arithmetic in software.
//   * It is still FLOATING POINT, hence INEXACT: results are rounded to `prec` bits. For
//     EXACT arithmetic use nimblecas.bigint (integers) or Rational (nimblecas.ratpoly).
//   * Rounding is round-to-nearest, ties-to-even throughout. add / subtract / multiply are
//     CORRECTLY ROUNDED (the exact result is computed, then rounded once). divide and sqrt
//     are ALSO correctly rounded: the quotient / integer square root is computed to more
//     than `prec` bits with an exact remainder feeding the sticky bit, so the single final
//     rounding is to-nearest-even with no double rounding.
//   * AVX / AVX2 / AVX-512 do NOT change any single-operation result or its latency; they
//     only raise THROUGHPUT of the limb-level mantissa multiply and of the batched
//     reductions (bigfloat_sum / bigfloat_dot). AVX-512 IFMA's 52-bit multiply-add is the
//     natural primitive for the schoolbook limb multiply inside BigInt. The reductions here
//     are exposed with a correct SCALAR reference path (below); any SIMD acceleration must
//     live inside BigInt's limb kernels (nimblecas.simd waterfall: AVX-512 -> AVX2 ->
//     scalar) and produce bit-identical mantissas, so the BigFloat results are unchanged.
//
// Railway-oriented (Rule 32): fallible entry points return Result<BigFloat>. Division by
// zero -> division_by_zero; sqrt of a negative value -> domain_error; a malformed string
// -> syntax_error; a non-positive precision -> domain_error; an exponent that would
// overflow std::int64_t -> overflow.
//
// SIZE BOUNDS, also MathError::overflow: divide and sqrt to more than 2^20 bits, add and
// subtract of values whose exponents differ by more than 2^20, and from_string with a decimal
// exponent (after the fraction digits) beyond 2^18 in magnitude. to_string returns no error:
// its cost grows with the exponent, which the caller must keep moderate.

export module nimblecas.bigfloat;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// BigFloat — value = mantissa * 2^exponent, rounded to `precision` bits.
// ---------------------------------------------------------------------------
// Canonical form: either mantissa == 0 (with exponent 0, the unique zero), or the mantissa
// is odd (no trailing zero bits) and has at most `precision` significant bits. Equality and
// ordering therefore compare values, not representations.
class BigFloat {
public:
    // --- construction (all fallible on a non-positive precision) ---------------------

    // The integer v at `prec` bits (exact whenever v fits in `prec` significant bits).
    [[nodiscard]] static auto from_i64(std::int64_t v, std::int64_t prec) -> Result<BigFloat>;
    // The arbitrary-precision integer b at `prec` bits.
    [[nodiscard]] static auto from_bigint(const BigInt& b, std::int64_t prec) -> Result<BigFloat>;
    // The IEEE double d converted EXACTLY (a double is itself a dyadic rational) then
    // rounded to `prec` bits. NaN / infinity have no representation -> domain_error.
    [[nodiscard]] static auto from_double(double d, std::int64_t prec) -> Result<BigFloat>;
    // Parse a decimal literal: optional sign, integer and/or fraction digits, optional
    // e/E exponent (e.g. "-3.14", "1.25e2", ".5", "6E-3"). The decimal value is formed
    // exactly and then rounded to `prec` bits. A malformed literal -> syntax_error.
    [[nodiscard]] static auto from_string(std::string_view text, std::int64_t prec)
        -> Result<BigFloat>;

    // m * 2^e rounded to `prec` bits.
    [[nodiscard]] static auto from_parts(const BigInt& m, std::int64_t e, std::int64_t prec) -> Result<BigFloat>;

    // Re-round this value to a new precision (widen: exact; narrow: round-to-nearest-even).
    [[nodiscard]] auto with_precision(std::int64_t prec) const -> Result<BigFloat>;

    // --- accessors -------------------------------------------------------------------

    [[nodiscard]] constexpr auto is_zero() const noexcept -> bool { return mant_.is_zero(); }
    [[nodiscard]] constexpr auto precision() const noexcept -> std::int64_t { return prec_; }
    // -1, 0, or +1.
    [[nodiscard]] constexpr auto sign() const -> int {
        if (mant_.is_zero()) {
            return 0;
        }
        return mant_.is_negative() ? -1 : 1;
    }

    // The odd mantissa m and the exponent e with *this == m * 2^e; 0 and 0 for zero.
    [[nodiscard]] constexpr auto mantissa() const noexcept -> const BigInt& { return mant_; }
    [[nodiscard]] constexpr auto exponent() const noexcept -> std::int64_t { return exp_; }

    // Nearest double (may overflow to +-inf / underflow to 0 for out-of-range exponents).
    [[nodiscard]] auto to_double() const -> double;
    // Fixed-point decimal with exactly `decimal_digits` fractional digits, rounded to
    // nearest (ties to even). Shows the full carried precision, e.g. 1/3 -> "0.3333...".
    [[nodiscard]] auto to_string(std::size_t decimal_digits) const -> std::string;

    // --- arithmetic at an explicit result precision (round-to-nearest-even) -----------

    [[nodiscard]] auto add(const BigFloat& o, std::int64_t prec) const -> Result<BigFloat>;
    [[nodiscard]] auto subtract(const BigFloat& o, std::int64_t prec) const -> Result<BigFloat>;
    [[nodiscard]] auto multiply(const BigFloat& o, std::int64_t prec) const -> Result<BigFloat>;
    // Long division of the mantissas to prec + guard bits, then rounded. Divisor 0 -> error.
    [[nodiscard]] auto divide(const BigFloat& o, std::int64_t prec) const -> Result<BigFloat>;
    // Square root via integer-sqrt (Newton) on the scaled mantissa. Negative -> domain_error.
    [[nodiscard]] auto sqrt(std::int64_t prec) const -> Result<BigFloat>;

    // The additive inverse (a pure sign flip; the precision is unchanged).
    [[nodiscard]] constexpr auto negate() const -> BigFloat { return BigFloat{mant_.negate(), exp_, prec_}; }

    // --- comparison (by value; precision is irrelevant) -------------------------------

    [[nodiscard]] auto operator<=>(const BigFloat& o) const -> std::strong_ordering;
    [[nodiscard]] constexpr auto operator==(const BigFloat& o) const -> bool {
        return (*this <=> o) == std::strong_ordering::equal;
    }

private:
    constexpr BigFloat(BigInt mant, std::int64_t exp, std::int64_t prec)
        : mant_(std::move(mant)), exp_(exp), prec_(prec) {}

    // Round m * 2^e to `prec` significant bits (round-to-nearest, ties-to-even) and reduce
    // to canonical form. `sticky` records nonzero content below the mantissa's LSB (from a
    // division / sqrt remainder), breaking exact ties upward. prec must be > 0.
    [[nodiscard]] static auto normalize(const BigInt& m, std::int64_t e, std::int64_t prec,
                                        bool sticky) -> Result<BigFloat>;

    // Round (num / den) * 2^e_bias to `prec` bits. den must be non-zero, prec > 0.
    [[nodiscard]] static auto ratio(const BigInt& num, const BigInt& den, std::int64_t e_bias,
                                    std::int64_t prec) -> Result<BigFloat>;

    BigInt mant_;         // sign-magnitude mantissa; canonical == odd or exactly 0
    std::int64_t exp_{};  // binary exponent: value = mant_ * 2^exp_
    std::int64_t prec_{}; // significant-bit budget (> 0 for every constructed value)
};

// ---------------------------------------------------------------------------
// Batched reductions (documented SIMD payoff; correct scalar reference here).
// ---------------------------------------------------------------------------
// A left-fold accumulation carried at prec + guard bits then rounded once to prec. The
// throughput win from AVX/AVX2/AVX-512 lives inside BigInt's limb add/multiply kernels
// (dispatched through the nimblecas.simd waterfall); it does not alter these results.
[[nodiscard]] auto bigfloat_sum(std::span<const BigFloat> xs, std::int64_t prec)
    -> Result<BigFloat>;
[[nodiscard]] auto bigfloat_dot(std::span<const BigFloat> a, std::span<const BigFloat> b,
                                std::int64_t prec) -> Result<BigFloat>;

}  // namespace nimblecas
