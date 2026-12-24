// Implementation of nimblecas.bigfloat.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>  // assert is a macro, which import std does not have

module nimblecas.bigfloat;

import std;
import nimblecas.core;
import nimblecas.bigint;

namespace nimblecas {
namespace {

// --- small BigInt constants (built from the documented from_i64 factory) --------------

[[nodiscard]] auto bi_zero() -> BigInt { return BigInt::from_i64(0); }
[[nodiscard]] auto bi_one() -> BigInt { return BigInt::from_i64(1); }
[[nodiscard]] auto bi_five() -> BigInt { return BigInt::from_i64(5); }
[[nodiscard]] auto bi_ten() -> BigInt { return BigInt::from_i64(10); }

// --- overflow-checked int64 exponent arithmetic --------------------------------------

[[nodiscard]] auto add_ov(std::int64_t a, std::int64_t b, std::int64_t& out) -> bool {
    return __builtin_add_overflow(a, b, &out);
}
[[nodiscard]] auto sub_ov(std::int64_t a, std::int64_t b, std::int64_t& out) -> bool {
    return __builtin_sub_overflow(a, b, &out);
}
[[nodiscard]] auto mul_ov(std::int64_t a, std::int64_t b, std::int64_t& out) -> bool {
    return __builtin_mul_overflow(a, b, &out);
}

// --- comparison / parity helpers (only the documented BigInt surface is used) ---------

// Three-way compare collapsed to strong_ordering irrespective of BigInt's category.
[[nodiscard]] auto bi_cmp(const BigInt& a, const BigInt& b) -> std::strong_ordering {
    const auto c = a <=> b;
    if (c < 0) {
        return std::strong_ordering::less;
    }
    if (c > 0) {
        return std::strong_ordering::greater;
    }
    return std::strong_ordering::equal;
}

// floor(x / 2) for x >= 0.
[[nodiscard]] auto bi_half(const BigInt& x) -> BigInt { return x.shifted_right(1); }

// Least-significant bit of |x|.
[[nodiscard]] auto bi_is_odd(const BigInt& x) -> bool { return !x.is_zero() && x.trailing_zeros() == 0; }

[[nodiscard]] auto bit_length(const BigInt& x) -> std::int64_t { return x.bit_length(); }

// base^exp by exponentiation-by-squaring, using only BigInt::multiply.
[[nodiscard]] auto bi_pow(BigInt base, std::uint64_t exp) -> BigInt {
    BigInt result = bi_one();
    while (exp > 0) {
        if ((exp & 1U) != 0U) {
            result = result.multiply(base);
        }
        exp >>= 1U;
        if (exp > 0) {
            base = base.multiply(base);
        }
    }
    return result;
}

[[nodiscard]] auto pow2(std::uint64_t k) -> BigInt { return bi_one().shifted_left(k); }
[[nodiscard]] auto pow5(std::uint64_t k) -> BigInt { return bi_pow(bi_five(), k); }
[[nodiscard]] auto pow10(std::uint64_t k) -> BigInt { return bi_pow(bi_ten(), k); }

// x * 2^k for k >= 0.
[[nodiscard]] auto shift_left(const BigInt& x, std::int64_t k) -> BigInt {
    assert(k >= 0 && "shift_left with negative amount");
    return x.shifted_left(static_cast<std::uint64_t>(k));
}
// x / 2^k and the rest for x >= 0.
[[nodiscard]] auto split(const BigInt& x, std::uint64_t k) -> std::pair<BigInt, BigInt> {
    BigInt above = x.shifted_right(k);
    BigInt below = x.subtract(above.shifted_left(k));
    return {std::move(above), std::move(below)};
}

// --- integer square root -----------------------------------------

// floor(sqrt(n)) for n >= 0 via integer Newton iteration (all BigInt arithmetic).
[[nodiscard]] auto isqrt(const BigInt& n) -> BigInt {
    if (n.is_zero()) {
        return bi_zero();
    }
    const std::int64_t b = bit_length(n);
    // x0 = 2^ceil(b/2) >= sqrt(n): the classic overshoot guaranteeing monotone descent.
    BigInt x = pow2(static_cast<std::uint64_t>((b + 1) / 2));
    for (;;) {
        auto dm = n.divmod(x);  // x > 0
        const BigInt q = dm ? dm->first : bi_zero();
        BigInt y = bi_half(x.add(q));  // floor((x + n/x) / 2)
        if (bi_cmp(y, x) != std::strong_ordering::less) {
            break;  // converged: y >= x  =>  x == floor(sqrt(n))
        }
        x = std::move(y);
    }
    return x;
}

// Guard bits kept beyond `prec` when a quotient / sqrt is computed before rounding. The
// remainder feeds the sticky bit, so a single guard bit suffices for correct rounding;
// two are kept for headroom.
constexpr std::int64_t guard_bits = 2;

// The largest precision divide and sqrt work to, and the widest gap between exponents add
// aligns: past these the shifted mantissa would take minutes or all of memory.
constexpr std::int64_t kMaxBits = std::int64_t{1} << 20;
// The largest decimal exponent from_string forms a power of five for.
constexpr std::int64_t kMaxDecimalExponent = std::int64_t{1} << 18;

}  // namespace

// --- normalisation / rounding ---------------------------------------------------------

auto BigFloat::normalize(const BigInt& m, std::int64_t e, std::int64_t prec, bool sticky)
    -> Result<BigFloat> {
    assert(prec > 0 && "normalize requires a positive precision");
    if (m.is_zero()) {
        return BigFloat{bi_zero(), 0, prec};  // the canonical zero (sticky below LSB is < ulp)
    }
    const bool neg = m.is_negative();
    BigInt mag = m.abs();
    const std::int64_t b = bit_length(mag);
    if (b > prec) {
        // Discard the low s bits with round-to-nearest, ties-to-even. rem holds every
        // discarded bit exactly; `sticky` adds sub-LSB content strictly below the round bit.
        const std::int64_t s = b - prec;
        auto [q, r] = split(mag, static_cast<std::uint64_t>(s));
        const BigInt half = pow2(static_cast<std::uint64_t>(s - 1));
        const auto c = bi_cmp(r, half);
        bool round_up = false;
        if (c == std::strong_ordering::greater) {
            round_up = true;
        } else if (c == std::strong_ordering::equal) {
            round_up = sticky ? true : bi_is_odd(q);  // exact tie -> to even (or up if sticky)
        }
        if (round_up) {
            q = q.add(bi_one());  // may carry to 2^prec; the trailing-zero pass below fixes it
        }
        mag = std::move(q);
        if (add_ov(e, s, e)) {
            return make_error<BigFloat>(MathError::overflow);
        }
    }
    // Absorb trailing zero bits into the exponent so the mantissa is the minimal odd form
    // (a rounding carry to a power of two collapses here to mantissa 1 with a raised exp).
    // Not beyond the largest exponent: leaving a trailing zero is still correct.
    const std::int64_t zeros = mag.trailing_zeros();
    if (std::int64_t raised = 0; !add_ov(e, zeros, raised)) {
        mag = mag.shifted_right(static_cast<std::uint64_t>(zeros));
        e = raised;
    }
    return BigFloat{neg ? mag.negate() : mag, e, prec};
}

auto BigFloat::ratio(const BigInt& num, const BigInt& den, std::int64_t e_bias,
                     std::int64_t prec) -> Result<BigFloat> {
    if (den.is_zero()) {
        return make_error<BigFloat>(MathError::division_by_zero);
    }
    if (num.is_zero()) {
        return BigFloat{bi_zero(), 0, prec};
    }
    const bool neg = num.is_negative() != den.is_negative();
    const BigInt a = num.abs();
    const BigInt d = den.abs();
    // Shift the numerator so the quotient carries > prec significant bits; the exact
    // remainder then supplies the sticky bit, giving a correctly-rounded single rounding.
    const std::int64_t shift = bit_length(d) + prec + guard_bits;
    auto dm = shift_left(a, shift).divmod(d);
    const BigInt q = dm ? dm->first : bi_zero();
    const bool sticky = dm && !dm->second.is_zero();
    std::int64_t e = 0;
    if (sub_ov(e_bias, shift, e)) {  // value = (a/d) * 2^e_bias = q * 2^(e_bias - shift) + ...
        return make_error<BigFloat>(MathError::overflow);
    }
    return normalize(neg ? q.negate() : q, e, prec, sticky);
}

// --- construction ---------------------------------------------------------------------

auto BigFloat::from_i64(std::int64_t v, std::int64_t prec) -> Result<BigFloat> {
    if (prec <= 0) {
        return make_error<BigFloat>(MathError::domain_error);
    }
    return normalize(BigInt::from_i64(v), 0, prec, false);
}

auto BigFloat::from_bigint(const BigInt& b, std::int64_t prec) -> Result<BigFloat> {
    if (prec <= 0) {
        return make_error<BigFloat>(MathError::domain_error);
    }
    return normalize(b, 0, prec, false);
}

auto BigFloat::from_double(double d, std::int64_t prec) -> Result<BigFloat> {
    if (prec <= 0) {
        return make_error<BigFloat>(MathError::domain_error);
    }
    if (std::isnan(d) || std::isinf(d)) {
        return make_error<BigFloat>(MathError::domain_error);
    }
    if (d == 0.0) {
        return BigFloat{bi_zero(), 0, prec};
    }
    // A finite double is exactly frac * 2^exp with frac in [0.5, 1); scaling frac by 2^53
    // yields an exact 53-bit integer mantissa. So d == mantissa * 2^(exp - 53), exactly.
    int exp = 0;
    const double frac = std::frexp(d, &exp);
    const double scaled = std::ldexp(frac, 53);           // integer-valued, |.| in [2^52, 2^53)
    const auto mantissa = static_cast<std::int64_t>(scaled);  // exact: |mantissa| < 2^53
    return normalize(BigInt::from_i64(mantissa), static_cast<std::int64_t>(exp) - 53, prec, false);
}

auto BigFloat::from_string(std::string_view text, std::int64_t prec) -> Result<BigFloat> {
    if (prec <= 0) {
        return make_error<BigFloat>(MathError::domain_error);
    }
    const auto is_digit = [](char c) { return c >= '0' && c <= '9'; };
    std::size_t i = 0;
    const std::size_t n = text.size();
    if (n == 0) {
        return make_error<BigFloat>(MathError::syntax_error);
    }

    bool neg = false;
    if (text[i] == '+' || text[i] == '-') {
        neg = text[i] == '-';
        ++i;
    }

    // Integer and fraction digits fold into one big integer of digits; fraction length
    // records the implied division by 10^frac_len.
    std::string digits;
    std::int64_t frac_len = 0;
    bool any_digit = false;
    while (i < n && is_digit(text[i])) {
        digits.push_back(text[i]);
        ++i;
        any_digit = true;
    }
    if (i < n && text[i] == '.') {
        ++i;
        while (i < n && is_digit(text[i])) {
            digits.push_back(text[i]);
            ++frac_len;
            ++i;
            any_digit = true;
        }
    }
    if (!any_digit) {
        return make_error<BigFloat>(MathError::syntax_error);
    }

    std::int64_t decimal_exp = 0;
    if (i < n && (text[i] == 'e' || text[i] == 'E')) {
        ++i;
        bool exp_neg = false;
        if (i < n && (text[i] == '+' || text[i] == '-')) {
            exp_neg = text[i] == '-';
            ++i;
        }
        bool any_exp_digit = false;
        std::int64_t value = 0;
        while (i < n && is_digit(text[i])) {
            const std::int64_t dv = text[i] - '0';
            if (mul_ov(value, 10, value) || add_ov(value, dv, value)) {
                return make_error<BigFloat>(MathError::overflow);
            }
            ++i;
            any_exp_digit = true;
        }
        if (!any_exp_digit) {
            return make_error<BigFloat>(MathError::syntax_error);
        }
        decimal_exp = exp_neg ? -value : value;
    }
    if (i != n) {
        return make_error<BigFloat>(MathError::syntax_error);  // trailing garbage
    }

    // value = sign * digits * 10^(decimal_exp - frac_len).
    std::string int_text;
    if (neg) {
        int_text.push_back('-');
    }
    int_text += digits;
    auto parsed = BigInt::from_string(int_text);
    if (!parsed) {
        return make_error<BigFloat>(MathError::syntax_error);
    }
    const BigInt& n_int = *parsed;
    if (n_int.is_zero()) {
        return BigFloat{bi_zero(), 0, prec};
    }
    std::int64_t p = 0;
    if (sub_ov(decimal_exp, frac_len, p) || p > kMaxDecimalExponent || p < -kMaxDecimalExponent) {
        return make_error<BigFloat>(MathError::overflow);
    }
    if (p >= 0) {
        // 10^p = 2^p * 5^p, so value = (digits * 5^p) * 2^p — an exact dyadic, then rounded.
        const BigInt scaled = n_int.multiply(pow5(static_cast<std::uint64_t>(p)));
        return normalize(scaled, p, prec, false);
    }
    // p < 0: value = n_int / 5^-p * 2^p; a rounded binary division.
    if (prec > kMaxBits) {
        return make_error<BigFloat>(MathError::overflow);
    }
    return ratio(n_int, pow5(static_cast<std::uint64_t>(-p)), p, prec);
}

auto BigFloat::from_parts(const BigInt& m, std::int64_t e, std::int64_t prec) -> Result<BigFloat> {
    return prec > 0 ? normalize(m, e, prec, false) : make_error<BigFloat>(MathError::domain_error);
}

auto BigFloat::with_precision(std::int64_t prec) const -> Result<BigFloat> {
    if (prec <= 0) {
        return make_error<BigFloat>(MathError::domain_error);
    }
    return normalize(mant_, exp_, prec, false);
}

// --- accessors ------------------------------------------------------------------------

auto BigFloat::to_double() const -> double {
    if (mant_.is_zero()) {
        return 0.0;
    }
    const bool neg = mant_.is_negative();
    const BigInt mag = mant_.abs();
    const std::int64_t b = bit_length(mag);
    const double infinity = std::numeric_limits<double>::infinity();
    // 2^(top_bit - 1) <= |value| < 2^top_bit. Formed in 128 bits: exp_ can be any int64.
    const __int128 top_bit = static_cast<__int128>(exp_) + b;
    if (top_bit > 1100) {
        return neg ? -infinity : infinity;
    }
    if (top_bit < -1100) {
        return neg ? -0.0 : 0.0;
    }
    // Drop down to 53 bits, or further where the double is subnormal (its unit is 2^-1074),
    // rounding once: to nearest, ties to even.
    const std::int64_t s = std::max({b - 53, -1074 - exp_, std::int64_t{0}});
    BigInt top = mag;
    if (s > 0) {
        auto [above, rem] = split(mag, static_cast<std::uint64_t>(s));
        top = std::move(above);
        const auto cmp = bi_cmp(rem, pow2(static_cast<std::uint64_t>(s - 1)));
        if (cmp == std::strong_ordering::greater ||
            (cmp == std::strong_ordering::equal && bi_is_odd(top))) {
            top = top.add(bi_one());  // may carry to 2^53, still an exact double
        }
    }
    const auto ti = top.to_i64();  // <= 2^53
    const double value = std::ldexp(ti ? static_cast<double>(*ti) : 0.0,
                                    static_cast<int>(exp_ + s));
    return neg ? -value : value;
}

auto BigFloat::to_string(std::size_t decimal_digits) const -> std::string {
    const auto dd = static_cast<std::uint64_t>(decimal_digits);
    const bool neg = mant_.is_negative() && !mant_.is_zero();
    const BigInt mag = mant_.abs();

    // scaled = round(|value| * 10^dd) as a non-negative integer.
    BigInt scaled = bi_zero();
    const BigInt num = mag.multiply(pow10(dd));  // |mantissa| * 10^dd
    if (exp_ >= 0) {
        scaled = num.multiply(pow2(static_cast<std::uint64_t>(exp_)));  // exact
    } else {
        const auto k = static_cast<std::uint64_t>(-(exp_ + 1)) + 1U;  // = -exp_, overflow-safe
        auto [q, r] = split(num, k);
        const BigInt half = pow2(k - 1);
        const auto c = bi_cmp(r, half);
        if (c == std::strong_ordering::greater ||
            (c == std::strong_ordering::equal && bi_is_odd(q))) {
            q = q.add(bi_one());  // round-to-nearest, ties-to-even
        }
        scaled = std::move(q);
    }

    std::string ds = scaled.to_string();  // magnitude only, no sign
    const bool is_zero_value = scaled.is_zero();
    std::string out;
    if (neg && !is_zero_value) {
        out.push_back('-');
    }
    if (dd == 0) {
        out += ds;
        return out;
    }
    if (ds.size() <= decimal_digits) {
        ds.insert(0, decimal_digits - ds.size() + 1, '0');  // ensure an integer digit exists
    }
    const std::size_t point = ds.size() - decimal_digits;
    out += ds.substr(0, point);
    out.push_back('.');
    out += ds.substr(point);
    return out;
}

// --- arithmetic -----------------------------------------------------------------------

auto BigFloat::add(const BigFloat& o, std::int64_t prec) const -> Result<BigFloat> {
    if (prec <= 0) {
        return make_error<BigFloat>(MathError::domain_error);
    }
    if (is_zero()) {
        return o.with_precision(prec);
    }
    if (o.is_zero()) {
        return with_precision(prec);
    }
    // Align to the smaller exponent (an exact shift), add, then round once.
    const std::int64_t low = std::min(exp_, o.exp_);
    const std::int64_t high = std::max(exp_, o.exp_);
    // Unsigned, so that the true gap is formed however far apart the two lie.
    if (static_cast<std::uint64_t>(high) - static_cast<std::uint64_t>(low) >
        static_cast<std::uint64_t>(kMaxBits)) {
        return make_error<BigFloat>(MathError::overflow);
    }
    const BigInt a = shift_left(mant_, exp_ - low);
    const BigInt b = shift_left(o.mant_, o.exp_ - low);
    return normalize(a.add(b), low, prec, false);
}

auto BigFloat::subtract(const BigFloat& o, std::int64_t prec) const -> Result<BigFloat> {
    return add(o.negate(), prec);
}

auto BigFloat::multiply(const BigFloat& o, std::int64_t prec) const -> Result<BigFloat> {
    if (prec <= 0) {
        return make_error<BigFloat>(MathError::domain_error);
    }
    if (is_zero() || o.is_zero()) {
        return BigFloat{bi_zero(), 0, prec};
    }
    std::int64_t e = 0;
    if (add_ov(exp_, o.exp_, e)) {
        return make_error<BigFloat>(MathError::overflow);
    }
    return normalize(mant_.multiply(o.mant_), e, prec, false);
}

auto BigFloat::divide(const BigFloat& o, std::int64_t prec) const -> Result<BigFloat> {
    if (prec <= 0) {
        return make_error<BigFloat>(MathError::domain_error);
    }
    if (o.is_zero()) {
        return make_error<BigFloat>(MathError::division_by_zero);
    }
    if (is_zero()) {
        return BigFloat{bi_zero(), 0, prec};
    }
    if (prec > kMaxBits) {
        return make_error<BigFloat>(MathError::overflow);
    }
    std::int64_t bias = 0;
    if (sub_ov(exp_, o.exp_, bias)) {  // (m/o.m) * 2^(exp_ - o.exp_)
        return make_error<BigFloat>(MathError::overflow);
    }
    return ratio(mant_, o.mant_, bias, prec);
}

auto BigFloat::sqrt(std::int64_t prec) const -> Result<BigFloat> {
    if (prec <= 0) {
        return make_error<BigFloat>(MathError::domain_error);
    }
    if (!mant_.is_zero() && mant_.is_negative()) {
        return make_error<BigFloat>(MathError::domain_error);
    }
    if (is_zero()) {
        return BigFloat{bi_zero(), 0, prec};
    }
    // sqrt(mag * 2^exp_) = sqrt(mag * 2^shift) * 2^((exp_ - shift)/2). Choose an even
    // (exp_ - shift) and enough shift that the radicand has ~2*(prec+guard) bits, so its
    // integer square root carries > prec bits; the isqrt remainder is the sticky bit.
    if (prec > kMaxBits) {
        return make_error<BigFloat>(MathError::overflow);
    }
    const BigInt mag = mant_.abs();
    const std::int64_t bm = bit_length(mag);
    const std::int64_t want = 2 * (prec + guard_bits);
    std::int64_t shift = want > bm ? want - bm : 0;
    std::int64_t half_exp = 0;
    if (sub_ov(exp_, shift, half_exp)) {
        return make_error<BigFloat>(MathError::overflow);
    }
    if (half_exp % 2 != 0) {  // make (exp_ - shift) even so the halving is exact
        ++shift;
        if (sub_ov(exp_, shift, half_exp)) {
            return make_error<BigFloat>(MathError::overflow);
        }
    }
    const BigInt radicand = shift_left(mag, shift);
    const BigInt root = isqrt(radicand);
    const bool sticky = bi_cmp(root.multiply(root), radicand) != std::strong_ordering::equal;
    return normalize(root, half_exp / 2, prec, sticky);
}

// --- comparison -----------------------------------------------------------------------

auto BigFloat::operator<=>(const BigFloat& o) const -> std::strong_ordering {
    // The signs, then the positions of the leading bits, decide without shifting anything by
    // the gap between the exponents. Only values with equal positions are aligned, and then
    // the gap is no wider than a mantissa.
    if (sign() != o.sign() || sign() == 0) {
        return sign() <=> o.sign();
    }
    const __int128 mine = static_cast<__int128>(exp_) + bit_length(mant_);
    const __int128 theirs = static_cast<__int128>(o.exp_) + bit_length(o.mant_);
    if (mine != theirs) {
        return (mine > theirs) == (sign() > 0) ? std::strong_ordering::greater
                                               : std::strong_ordering::less;
    }
    const std::int64_t low = std::min(exp_, o.exp_);
    const BigInt a = shift_left(mant_, exp_ - low);
    const BigInt b = shift_left(o.mant_, o.exp_ - low);
    return bi_cmp(a, b);
}

// --- batched reductions ---------------------------------------------------------------

auto bigfloat_sum(std::span<const BigFloat> xs, std::int64_t prec) -> Result<BigFloat> {
    if (prec <= 0) {
        return make_error<BigFloat>(MathError::domain_error);
    }
    if (xs.empty()) {
        return BigFloat::from_i64(0, prec);
    }
    // Accumulate at extra precision so the intermediate roundings do not accrete error,
    // then round once to the requested precision.
    std::int64_t work = 0;
    if (add_ov(prec, 8, work)) {
        return make_error<BigFloat>(MathError::overflow);
    }
    auto acc = xs[0].with_precision(work);
    if (!acc) {
        return acc;
    }
    for (std::size_t i = 1; i < xs.size(); ++i) {
        acc = acc->add(xs[i], work);
        if (!acc) {
            return acc;
        }
    }
    return acc->with_precision(prec);
}

auto bigfloat_dot(std::span<const BigFloat> a, std::span<const BigFloat> b, std::int64_t prec)
    -> Result<BigFloat> {
    if (prec <= 0) {
        return make_error<BigFloat>(MathError::domain_error);
    }
    if (a.size() != b.size()) {
        return make_error<BigFloat>(MathError::domain_error);
    }
    std::int64_t work = 0;
    if (add_ov(prec, 8, work)) {
        return make_error<BigFloat>(MathError::overflow);
    }
    auto acc = BigFloat::from_i64(0, work);
    if (!acc) {
        return acc;
    }
    for (std::size_t i = 0; i < a.size(); ++i) {
        auto term = a[i].multiply(b[i], work);
        if (!term) {
            return term;
        }
        acc = acc->add(*term, work);
        if (!acc) {
            return acc;
        }
    }
    return acc->with_precision(prec);
}

}  // namespace nimblecas
