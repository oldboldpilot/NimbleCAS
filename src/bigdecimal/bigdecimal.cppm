// NimbleCAS exact base-10 decimal number (BigDecimal, on arbitrary-precision BigInt).
// @author Olumuyiwa Oluwasanmi
//
// WHY THIS TYPE EXISTS (and why BigRational is not enough).
// BigRational already supplies every decimal *value* exactly. What it cannot carry is a
// decimal *quantity*: the pair (value, scale) together with an explicit rounding policy.
// BigRational::normalise() reduces to lowest terms on every operation, so 2.50 becomes
// 5/2 — indistinguishable from 2.5. For money and for spreadsheet semantics that is a
// loss of information, not a simplification: scale ("this amount is stated to the cent")
// and rounding mode are the *contract*, not a rendering detail. Excel's DB rounds a rate
// to three decimals mid-algorithm; CUMIPMT sums per-period roundings — perform the round
// at a different point or in a different mode and the answer is WRONG, not less precise.
// Base-2 types are disqualified outright: BigFloat cannot represent 0.1 at any precision,
// so a decimal literal would enter already wrong, violating the honesty invariant at the
// door. BigDecimal is therefore the money type and the boundary quantizer that turns an
// exact/numerical result into a stated decimal amount.
//
// REPRESENTATION: BigInt unscaled_ and std::int32_t scale_, with
//     value == unscaled_ * 10^(-scale_).
// A POSITIVE scale means fractional digits (150 at scale 2 is 1.50); a NEGATIVE scale
// means trailing implied zeros (15 at scale -2 is 1500). Trailing zeros in unscaled_ are
// PRESERVED — scale is semantic, so 1.50 (150, 2) and 1.5 (15, 1) are different
// representations of the same numeric value. Equality/ordering are NUMERIC (2.50 == 2.5),
// matching the BigFloat precedent and side-stepping the Java equals-vs-compareTo trap;
// same_representation() is provided for the rare scale-sensitive test.
//
// HONESTY: every finite decimal is exact here — add/subtract/multiply and widening are
// exact and total (fallible only past the scale bound).
//
// SCALE BOUND: a scale of magnitude S costs a 10^S integer. from_string, multiply, pow and
// divide refuse |S| > 10^6 with MathError::overflow. The total operations (from_bigint,
// from_i64, quantize, from_bigrational, add, comparison, to_string) return no error, so
// keeping their scales within that bound is the caller's precondition. Division is the
// honesty-critical operation: divide(scale, Rounding) rounds under an EXPLICIT policy the
// caller supplies, while divide_exact() refuses with MathError::inexact when the quotient
// does not terminate in base 10 — it never silently rounds. There is NO ambient/thread-
// local rounding context (Java MathContext / Python decimal context): every fallible
// rounding takes its (scale, Rounding) by argument, exactly as BigFloat takes prec. That
// keeps the type immutable, thread-safe under TBB, and bit-identical across hosts by
// construction (integer-backed — stronger than the -ffast-math parity Rule 55 requires).

export module nimblecas.bigdecimal;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Rounding modes — the seven IEEE 754 / Java BigDecimal directed and half-way
// rules. Each fallible-rounding operation takes one explicitly; there is no
// default and no stored mode, so a rounding decision is never made behind the
// caller's back.
// ---------------------------------------------------------------------------
enum class Rounding : std::uint8_t {
    half_even,  // banker's rounding: to nearest, ties to even (the money default)
    half_up,    // to nearest, ties away from zero (Excel's DB uses this at 3 decimals)
    half_down,  // to nearest, ties toward zero
    down,       // toward zero (truncate)
    up,         // away from zero
    ceiling,    // toward +infinity
    floor,      // toward -infinity
};

// ---------------------------------------------------------------------------
// BigDecimal — a scaled arbitrary-precision base-10 number, unscaled_ * 10^(-scale_).
// ---------------------------------------------------------------------------
class BigDecimal {
public:
    BigDecimal() = default;  // the canonical zero, 0 at scale 0

    // --- Factories (total) -------------------------------------------------
    // unscaled * 10^(-scale). No normalisation of trailing zeros: scale is kept as given.
    [[nodiscard]] static auto from_bigint(BigInt unscaled, std::int32_t scale = 0) -> BigDecimal;
    [[nodiscard]] static auto from_i64(std::int64_t v, std::int32_t scale = 0) -> BigDecimal;
    [[nodiscard]] static constexpr auto zero() -> BigDecimal { return BigDecimal{}; }
    [[nodiscard]] static constexpr auto one() -> BigDecimal { return from_i64(1); }

    // --- Factories (fallible) ----------------------------------------------
    // Parse an exact decimal literal: optional sign, digits, optional '.', optional
    // 'e'/'E' signed exponent. The scale is (fraction digits) - (exponent), so "1.50"
    // -> (150, 2) and "1.5e3" -> (15, -2). Malformed input -> syntax_error; a scale that
    // will not fit int32 -> overflow (guards a hostile "1e-9999999999").
    [[nodiscard]] static auto from_string(std::string_view text) -> Result<BigDecimal>;
    // Quantize a double onto the given scale under an explicit mode. There is deliberately
    // NO scale-free overload, so the Java `new BigDecimal(0.1)` binary-artifact trap is
    // unrepresentable: the double's exact dyadic value is taken and then rounded to scale.
    // NaN/inf -> domain_error.
    [[nodiscard]] static auto from_double(double d, std::int32_t scale, Rounding mode)
        -> Result<BigDecimal>;
    // Quantize an exact rational onto scale under an explicit mode (total but for scale
    // overflow) — the reverse of to_bigrational().
    [[nodiscard]] static auto from_bigrational(const BigRational& r, std::int32_t scale,
                                               Rounding mode) -> BigDecimal;
    // Exact rational -> decimal WITHOUT rounding: succeeds iff the reduced denominator is
    // of the form 2^a * 5^b (the quotient terminates in base 10); otherwise inexact.
    [[nodiscard]] static auto from_bigrational_exact(const BigRational& r)
        -> Result<BigDecimal>;

    // --- Accessors ---------------------------------------------------------
    [[nodiscard]] constexpr auto unscaled() const noexcept -> const BigInt& { return unscaled_; }
    [[nodiscard]] constexpr auto scale() const noexcept -> std::int32_t { return scale_; }
    [[nodiscard]] constexpr auto is_zero() const noexcept -> bool { return unscaled_.is_zero(); }
    [[nodiscard]] constexpr auto sign() const noexcept -> int { return unscaled_.sign(); }
    [[nodiscard]] constexpr auto negate() const -> BigDecimal { return BigDecimal{unscaled_.negate(), scale_}; }
    [[nodiscard]] constexpr auto abs() const -> BigDecimal { return BigDecimal{unscaled_.abs(), scale_}; }
    // Plain decimal notation, trailing zeros preserved, never scientific (a deliberate
    // divergence from Java's toString): "1.50", "1500", "0.007", "-0.00".
    [[nodiscard]] auto to_string() const -> std::string;
    // Exact, total: unscaled_ / 10^scale_ as a reduced rational.
    [[nodiscard]] auto to_bigrational() const -> BigRational;

    // --- Arithmetic (exact) ------------------------------------------------
    // Align to max(scale, o.scale) by a power-of-ten limb shift (NO gcd — money amounts
    // share power-of-ten denominators), then add/subtract. Infallible: the aligned scale
    // is a max of two int32 scales, and BigInt cannot overflow.
    [[nodiscard]] auto add(const BigDecimal& o) const -> BigDecimal;
    [[nodiscard]] auto subtract(const BigDecimal& o) const -> BigDecimal;
    // unscaled_ * o.unscaled_ at scale_ + o.scale_. Mathematically exact; fallible only
    // because the summed scale can leave the scale bound -> overflow.
    [[nodiscard]] auto multiply(const BigDecimal& o) const -> Result<BigDecimal>;
    // Non-negative integer power (exp >= 0), exact; exp < 0 -> domain_error (an exact
    // reciprocal power belongs in BigRational, which finance uses for (1+r)^n). Scale
    // overflow -> overflow.
    [[nodiscard]] auto pow(std::int64_t exp) const -> Result<BigDecimal>;

    // --- Division / rounding ----------------------------------------------
    // this / o rounded to result_scale under an explicit mode. Zero divisor ->
    // division_by_zero.
    [[nodiscard]] auto divide(const BigDecimal& o, std::int32_t result_scale, Rounding mode) const
        -> Result<BigDecimal>;
    // this / o WITHOUT rounding: succeeds iff the quotient terminates in base 10, else
    // inexact (the honesty invariant applied to division). Zero divisor ->
    // division_by_zero.
    [[nodiscard]] auto divide_exact(const BigDecimal& o) const -> Result<BigDecimal>;
    // Re-express at new_scale. Widening (new_scale >= scale_) is exact and appends zeros;
    // narrowing rounds under the explicit mode. Total: every value is representable at
    // every scale once a mode is supplied.
    [[nodiscard]] auto quantize(std::int32_t new_scale, Rounding mode) const -> BigDecimal;
    // Alias reading better at call sites that "round to N places".
    [[nodiscard]] constexpr auto round(std::int32_t new_scale, Rounding mode) const -> BigDecimal {
        return quantize(new_scale, mode);
    }

    // --- Comparison --------------------------------------------------------
    // NUMERIC three-way compare: 2.50 <=> 2.5 is equal. Aligns to the common scale by a
    // non-negative power-of-ten shift, so the sign of the shifted-integer compare is the
    // sign of the true difference (a total order).
    [[nodiscard]] auto operator<=>(const BigDecimal& o) const -> std::strong_ordering;
    [[nodiscard]] constexpr auto operator==(const BigDecimal& o) const -> bool {
        return (*this <=> o) == std::strong_ordering::equal;
    }
    // Representation identity (scale-sensitive): 2.50 and 2.5 are NOT same_representation.
    [[nodiscard]] constexpr auto same_representation(const BigDecimal& o) const -> bool {
        return scale_ == o.scale_ && unscaled_ == o.unscaled_;
    }

private:
    // Raw constructor: value == unscaled * 10^(-scale), no processing.
    constexpr BigDecimal(BigInt unscaled, std::int32_t scale)
        : unscaled_(std::move(unscaled)), scale_(scale) {}

    BigInt unscaled_;        // 0 by default; carries the value's sign
    std::int32_t scale_{0};    // value == unscaled_ * 10^(-scale_)
};

}  // namespace nimblecas
