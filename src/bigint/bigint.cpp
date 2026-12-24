// NimbleCAS arbitrary-precision signed integer -- implementation unit of nimblecas.bigint.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>  // assert is a macro: import std cannot supply it

module nimblecas.bigint;

import std;
import nimblecas.core;
import nimblecas.fixed_integer;

namespace nimblecas {
namespace {

// Base of the limb representation: each limb is a digit in radix 2^32.
constexpr std::uint64_t limb_base = 1ULL << 32U;
constexpr std::uint64_t limb_mask = 0xFFFFFFFFULL;

// Drop trailing zero limbs so a magnitude is in canonical (unnormalised-free) form.
auto trim(std::vector<std::uint32_t>& v) -> void {
    while (!v.empty() && v.back() == 0) {
        v.pop_back();
    }
}

// Unsigned magnitude comparison of two trimmed limb vectors.
[[nodiscard]] auto mag_cmp(const std::vector<std::uint32_t>& a,
                           const std::vector<std::uint32_t>& b) noexcept -> std::strong_ordering {
    if (a.size() != b.size()) {
        return a.size() <=> b.size();
    }
    for (std::size_t i = a.size(); i-- > 0;) {
        if (a[i] != b[i]) {
            return a[i] <=> b[i];
        }
    }
    return std::strong_ordering::equal;
}

// Magnitude sum a + b (little-endian). Result is trimmed by construction.
[[nodiscard]] auto mag_add(const std::vector<std::uint32_t>& a,
                           const std::vector<std::uint32_t>& b) -> std::vector<std::uint32_t> {
    const std::size_t n = std::max(a.size(), b.size());
    std::vector<std::uint32_t> r;
    r.reserve(n + 1);
    std::uint64_t carry = 0;
    for (std::size_t i = 0; i < n; ++i) {
        std::uint64_t sum = carry;
        if (i < a.size()) {
            sum += a[i];
        }
        if (i < b.size()) {
            sum += b[i];
        }
        r.push_back(static_cast<std::uint32_t>(sum & limb_mask));
        carry = sum >> 32U;
    }
    if (carry != 0) {
        r.push_back(static_cast<std::uint32_t>(carry));
    }
    return r;
}

// Magnitude difference a - b (little-endian). PRECONDITION: a >= b (unsigned).
[[nodiscard]] auto mag_sub(const std::vector<std::uint32_t>& a,
                           const std::vector<std::uint32_t>& b) -> std::vector<std::uint32_t> {
    assert(mag_cmp(a, b) != std::strong_ordering::less && "mag_sub requires a >= b");
    std::vector<std::uint32_t> r;
    r.reserve(a.size());
    std::int64_t borrow = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        std::int64_t diff = static_cast<std::int64_t>(a[i]) - borrow -
                            (i < b.size() ? static_cast<std::int64_t>(b[i]) : 0);
        if (diff < 0) {
            diff += static_cast<std::int64_t>(limb_base);
            borrow = 1;
        } else {
            borrow = 0;
        }
        r.push_back(static_cast<std::uint32_t>(diff));
    }
    assert(borrow == 0 && "mag_sub underflow (precondition a >= b violated)");
    trim(r);
    return r;
}

// Schoolbook magnitude product a * b with uint64 intermediates. Result is trimmed.
[[nodiscard]] auto mag_mul(const std::vector<std::uint32_t>& a,
                           const std::vector<std::uint32_t>& b) -> std::vector<std::uint32_t> {
    if (a.empty() || b.empty()) {
        return {};
    }
    std::vector<std::uint32_t> r(a.size() + b.size(), 0);
    const std::span<const std::uint32_t> multiplicand{b};
    std::span<std::uint32_t> window{r};  // the result from the limb that a[i] b[0] adds to
    for (const std::uint64_t ai : a) {
        std::uint64_t carry = 0;
        for (std::size_t j = 0; j < multiplicand.size(); ++j) {
            const std::uint64_t cur = static_cast<std::uint64_t>(window[j]) + ai * multiplicand[j] + carry;
            window[j] = static_cast<std::uint32_t>(cur & limb_mask);
            carry = cur >> 32U;
        }
        // This limb is untouched until now, so a plain store of the final carry is correct (later
        // passes accumulate onto it).
        window[multiplicand.size()] = static_cast<std::uint32_t>(carry);
        window = window.subspan(1);
    }
    trim(r);
    return r;
}

// Multiply a magnitude by a small (< 2^32) factor in place-and-return form.
[[nodiscard]] auto mul_small(std::vector<std::uint32_t> v, std::uint32_t m)
    -> std::vector<std::uint32_t> {
    if (m == 0 || v.empty()) {
        return {};
    }
    std::uint64_t carry = 0;
    for (auto& limb : v) {
        const std::uint64_t cur = static_cast<std::uint64_t>(limb) * m + carry;
        limb = static_cast<std::uint32_t>(cur & limb_mask);
        carry = cur >> 32U;
    }
    if (carry != 0) {
        v.push_back(static_cast<std::uint32_t>(carry));
    }
    return v;
}

// Add a small (< 2^32) addend to a magnitude in place-and-return form.
[[nodiscard]] auto add_small(std::vector<std::uint32_t> v, std::uint32_t a)
    -> std::vector<std::uint32_t> {
    std::uint64_t carry = a;
    for (std::size_t i = 0; i < v.size() && carry != 0; ++i) {
        const std::uint64_t cur = static_cast<std::uint64_t>(v[i]) + carry;
        v[i] = static_cast<std::uint32_t>(cur & limb_mask);
        carry = cur >> 32U;
    }
    if (carry != 0) {
        v.push_back(static_cast<std::uint32_t>(carry));
    }
    return v;
}

// Single-limb long division: divide magnitude u by the scalar d (d != 0), returning
// (quotient, remainder). The remainder is a single limb (< d).
[[nodiscard]] auto divmod_small(const std::vector<std::uint32_t>& u, std::uint32_t d)
    -> std::pair<std::vector<std::uint32_t>, std::uint32_t> {
    std::vector<std::uint32_t> q(u.size(), 0);
    std::uint64_t rem = 0;
    for (std::size_t i = u.size(); i-- > 0;) {
        const std::uint64_t cur = (rem << 32U) | u[i];
        q[i] = static_cast<std::uint32_t>(cur / d);
        rem = cur % d;
    }
    trim(q);
    return {std::move(q), static_cast<std::uint32_t>(rem)};
}

// Knuth TAOCP Vol.2 Algorithm D (normalised long division) for a multi-limb divisor,
// following Warren's "Hacker's Delight" divmnu formulation with 32-bit limbs and 64-bit
// temporaries. PRECONDITIONS: v is trimmed with v.size() >= 2, and u >= v (so the
// quotient has u.size() - v.size() + 1 limbs). Returns (quotient, remainder), trimmed.
[[nodiscard]] auto divmod_knuth(const std::vector<std::uint32_t>& u,
                                const std::vector<std::uint32_t>& v)
    -> std::pair<std::vector<std::uint32_t>, std::vector<std::uint32_t>> {
    const std::size_t n = v.size();          // divisor length (>= 2)
    const std::size_t m = u.size() - n;      // quotient has m + 1 limbs

    // D1. Normalise: left-shift so the divisor's top limb has its high bit set. This
    // shrinks the quotient-digit estimate error to at most 2 (Knuth's Theorem B).
    const auto shift = static_cast<unsigned>(std::countl_zero(v.back()));

    std::vector<std::uint32_t> vn(n);
    if (shift == 0) {
        vn = v;
    } else {
        std::uint32_t carry = 0;
        for (std::size_t i = 0; i < n; ++i) {
            vn[i] = (v[i] << shift) | carry;
            carry = v[i] >> (32U - shift);
        }
        // carry is 0: shift == countl_zero(v.back()) shifts out only zero bits at the top.
    }

    std::vector<std::uint32_t> un(u.size() + 1);
    if (shift == 0) {
        for (std::size_t i = 0; i < u.size(); ++i) {
            un[i] = u[i];
        }
        un[u.size()] = 0;
    } else {
        std::uint32_t carry = 0;
        for (std::size_t i = 0; i < u.size(); ++i) {
            un[i] = (u[i] << shift) | carry;
            carry = u[i] >> (32U - shift);
        }
        un[u.size()] = carry;
    }

    std::vector<std::uint32_t> q(m + 1, 0);
    const std::span<const std::uint32_t> divisor{vn};
    const std::uint64_t top = divisor.back();
    const std::uint64_t below_top = divisor.last(2).front();
    for (std::size_t j = m + 1; j-- > 0;) {
        // The limbs of the running remainder that this quotient digit reduces.
        const std::span<std::uint32_t> window = std::span{un}.subspan(j, n + 1);
        const auto head = window.last(3);
        // D3. Estimate the quotient digit qhat (and running remainder rhat).
        const std::uint64_t num = (static_cast<std::uint64_t>(head[2]) << 32U) | head[1];
        std::uint64_t qhat = num / top;
        std::uint64_t rhat = num % top;
        while (qhat >= limb_base || qhat * below_top > ((rhat << 32U) | head[0])) {
            --qhat;
            rhat += top;
            if (rhat >= limb_base) {
                break;  // rhat no longer fits a limb: further correction impossible
            }
        }

        // D4. Multiply and subtract qhat * vn from the window. The signed
        // 64-bit borrow k carries the exact deficit: the identity
        // S = (uint32)S + 2^32 * (S >> 32) holds for any S (arithmetic shift = floor),
        // so k stays correct even across multi-unit borrows.
        std::int64_t k = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const std::uint64_t p = qhat * divisor[i];
            const std::int64_t sub = static_cast<std::int64_t>(window[i]) - k -
                                     static_cast<std::int64_t>(static_cast<std::uint32_t>(p));
            window[i] = static_cast<std::uint32_t>(sub);
            // `sub` is negative exactly when qhat was one too large, and the arithmetic
            // shift is what carries that borrow into the next limb (see the identity noted
            // above). An unsigned shift would zero-extend and lose it.
            // NOLINTNEXTLINE(bugprone-signed-bitwise)
            k = static_cast<std::int64_t>(p >> 32U) - (sub >> 32U);
        }
        const std::int64_t sub_top = static_cast<std::int64_t>(window[n]) - k;
        window[n] = static_cast<std::uint32_t>(sub_top);
        q[j] = static_cast<std::uint32_t>(qhat);

        // D5/D6. If qhat was one too large (the subtraction went negative), decrement
        // the quotient digit and add one divisor back to restore a non-negative window.
        if (sub_top < 0) {
            --q[j];
            std::uint64_t carry = 0;
            for (std::size_t i = 0; i < n; ++i) {
                const std::uint64_t sum = static_cast<std::uint64_t>(window[i]) + divisor[i] + carry;
                window[i] = static_cast<std::uint32_t>(sum & limb_mask);
                carry = sum >> 32U;
            }
            window[n] = static_cast<std::uint32_t>(static_cast<std::uint64_t>(window[n]) + carry);
        }
    }
    trim(q);

    // D8. Denormalise: the remainder occupies the low n limbs of un; shift it back right.
    std::vector<std::uint32_t> r(n);
    if (shift == 0) {
        for (std::size_t i = 0; i < n; ++i) {
            r[i] = un[i];
        }
    } else {
        const auto above = std::span<const std::uint32_t>{un}.subspan(1);
        for (std::size_t i = 0; i < n; ++i) {
            r[i] = (un[i] >> shift) | (above[i] << (32U - shift));
        }
    }
    trim(r);
    return {std::move(q), std::move(r)};
}

// Unsigned magnitude division dispatching to the single-limb fast path, the trivial
// "dividend smaller than divisor" case, or Knuth Algorithm D. PRECONDITION: v != 0.
[[nodiscard]] auto mag_divmod(const std::vector<std::uint32_t>& u,
                              const std::vector<std::uint32_t>& v)
    -> std::pair<std::vector<std::uint32_t>, std::vector<std::uint32_t>> {
    assert(!v.empty() && "mag_divmod requires a non-zero divisor");
    if (mag_cmp(u, v) == std::strong_ordering::less) {
        return {std::vector<std::uint32_t>{}, u};  // quotient 0, remainder = dividend
    }
    if (v.size() == 1) {
        auto [q, rem] = divmod_small(u, v[0]);
        std::vector<std::uint32_t> r;
        if (rem != 0) {
            r.push_back(rem);
        }
        return {std::move(q), std::move(r)};
    }
    return divmod_knuth(u, v);
}

// --- Powers modulo an odd number (Montgomery, 1985) ---

// The value of the limbs, of which there are at most 2 Words.
template <std::size_t Words>
[[nodiscard]] auto to_fixed(const std::vector<std::uint32_t>& m) -> FixedInteger<Words> {
    std::array<std::uint64_t, Words> out{};
    for (std::size_t i = 0; i < m.size(); ++i) {
        const std::size_t word = i / 2;
        out[word] |= static_cast<std::uint64_t>(m[i]) << (i % 2 * 32);
    }
    return FixedInteger<Words>{out};
}
template <std::size_t Words>
[[nodiscard]] auto to_limbs(const FixedInteger<Words>& v) -> std::vector<std::uint32_t> {
    std::vector<std::uint32_t> out;
    for (const std::uint64_t word : v.words()) {
        out.push_back(static_cast<std::uint32_t>(word));
        out.push_back(static_cast<std::uint32_t>(word >> 32U));
    }
    while (!out.empty() && out.back() == 0) {
        out.pop_back();
    }
    return out;
}

// base^exp mod n for an odd n < R = 2^(64 Words) and exp > 0. A residue x stands as x R mod n, so that no
// product needs a division by n.
template <std::size_t Words>
[[nodiscard]] auto montgomery_power(const std::vector<std::uint32_t>& base, const std::vector<std::uint32_t>& exp,
                                    const std::vector<std::uint32_t>& modulus) -> std::vector<std::uint32_t> {
    using Residue = FixedInteger<Words>;
    const Residue n = to_fixed<Words>(modulus);
    const std::uint64_t inverse = Residue::montgomery_inverse(n);
    const auto times = [&](const Residue& x, const Residue& y) { return Residue::montgomery_product(x, y, n, inverse); };
    std::vector<std::uint32_t> shifted(2 * Words, 0);
    shifted.append_range(base);
    const Residue factor = to_fixed<Words>(mag_divmod(shifted, modulus).second);
    Residue power = factor;
    // The highest bit of all is the factor that power begins with.
    int highest = 30 - std::countl_zero(exp.back());
    for (const std::uint32_t limb : exp | std::views::reverse) {
        for (int bit = std::exchange(highest, 31); bit >= 0; --bit) {
            power = times(power, power);
            if (((limb >> static_cast<unsigned>(bit)) & 1U) != 0) {
                power = times(power, factor);
            }
        }
    }
    return to_limbs(times(power, Residue{1}));
}

// Build the little-endian limb magnitude of an unsigned 64-bit value (trimmed).
[[nodiscard]] auto limbs_from_u64(std::uint64_t v) -> std::vector<std::uint32_t> {
    const auto lo = static_cast<std::uint32_t>(v & limb_mask);
    const auto hi = static_cast<std::uint32_t>(v >> 32U);
    if (hi != 0) {
        return {lo, hi};
    }
    return lo != 0 ? std::vector<std::uint32_t>{lo} : std::vector<std::uint32_t>{};
}

// Whether a magnitude fits a machine word.
[[nodiscard]] auto is_word(const std::vector<std::uint32_t>& m) -> bool { return m.size() <= 2; }

// The value of a magnitude for which is_word holds.
[[nodiscard]] auto word_of(const std::vector<std::uint32_t>& m) -> std::uint64_t {
    if (m.empty()) {
        return 0;
    }
    return m.size() == 1 ? m.front() : (static_cast<std::uint64_t>(m.back()) << 32U) | m.front();
}

// --- Lehmer's greatest common divisor (Knuth, The Art of Computer Programming, 4.5.2, L) ---

// The 62 bits of m, of at least three limbs, that stand where the leading ones of a number of as
// many limbs with the last limb `last` do.
[[nodiscard]] auto leading_bits(std::span<const std::uint32_t> m, std::uint32_t last) -> std::int64_t {
    const auto top = m.last(3);
    const int shift = std::countl_zero(last);
    const std::uint64_t high = (static_cast<std::uint64_t>(top[2]) << 32U) | top[1];
    const std::uint64_t bits = shift == 0 ? high : (high << shift) | (top[0] >> (32 - shift));
    return static_cast<std::int64_t>(bits >> 2U);
}

// Several steps of Euclid's algorithm at once: x, y become a x + b y, c x + d y.
struct Steps {
    std::int64_t a = 1;
    std::int64_t b = 0;  // 0: no step was certain
    std::int64_t c = 0;
    std::int64_t d = 1;

    // In place, for x and y of one length. The results are not negative and no longer.
    auto apply(std::span<std::uint32_t> x, std::span<std::uint32_t> y) const -> void {
        std::int64_t first = 0;
        std::int64_t second = 0;
        const std::size_t n = x.size();
        // The factors are below 2^30 and those of one sum differ in sign, so no sum overflows.
        for (std::size_t i = 0; i < n; ++i) {
            const auto xi = static_cast<std::int64_t>(x[i]);
            const auto yi = static_cast<std::int64_t>(y[i]);
            first += a * xi + b * yi;
            second += c * xi + d * yi;
            x[i] = static_cast<std::uint32_t>(first);
            y[i] = static_cast<std::uint32_t>(second);
            first >>= 32;   // NOLINT(bugprone-signed-bitwise): the sign goes on to the next limb
            second >>= 32;  // NOLINT(bugprone-signed-bitwise)
        }
    }
};

// The steps whose quotients are certain from the leading bits of x and y.
[[nodiscard]] auto steps_of_euclid(std::int64_t x, std::int64_t y) -> Steps {
    constexpr std::int64_t kLargest = std::int64_t{1} << 30;
    Steps s;
    while (y + s.c != 0 && y + s.d != 0) {
        const std::int64_t q = (x + s.a) / (y + s.c);
        if (q != (x + s.b) / (y + s.d) || q >= kLargest) {
            break;
        }
        const std::int64_t c = s.a - q * s.c;
        const std::int64_t d = s.b - q * s.d;
        if (std::abs(c) >= kLargest || std::abs(d) >= kLargest) {
            break;
        }
        s = {.a = s.c, .b = s.d, .c = c, .d = d};
        const std::int64_t rest = x - q * y;
        x = y;
        y = rest;
    }
    return s;
}

}  // namespace

// --- Factories --------------------------------------------------------------

BigInt::BigInt(Limbs mag, bool negative) : negative_(negative && !mag.empty()) {
    if (is_word(mag)) {
        word_ = word_of(mag);
    } else {
        wide_ = std::move(mag);
    }
}

auto BigInt::signed_as(bool negative) const -> BigInt {
    BigInt out = *this;
    out.negative_ = negative && !is_zero();
    return out;
}

auto BigInt::limbs() const -> std::vector<std::uint32_t> { return wide_ ? *wide_ : limbs_from_u64(word_); }

auto BigInt::bit_length() const noexcept -> std::int64_t {
    if (!wide_) {
        return std::bit_width(word_);
    }
    return 32 * (std::ssize(*wide_) - 1) + std::bit_width(wide_->back());
}

auto BigInt::trailing_zeros() const noexcept -> std::int64_t {
    if (!wide_) {
        return word_ == 0 ? 0 : std::countr_zero(word_);
    }
    const auto first = std::ranges::find_if(*wide_, [](std::uint32_t limb) { return limb != 0; });
    return 32 * (first - wide_->begin()) + std::countr_zero(*first);
}

auto BigInt::shifted_left(std::uint64_t n) const -> BigInt {
    if (is_zero() || n == 0) {
        return *this;
    }
    if (!wide_ && n < 64 && std::cmp_less_equal(std::bit_width(word_), 64 - n)) {
        return BigInt{word_ << n, negative_};
    }
    std::vector<std::uint32_t> out(static_cast<std::size_t>(n / 32), 0);
    const auto by = static_cast<int>(n % 32);
    std::uint64_t carry = 0;
    for (const std::uint64_t limb : limbs()) {
        const std::uint64_t moved = limb << by | carry;
        out.push_back(static_cast<std::uint32_t>(moved & limb_mask));
        carry = moved >> 32U;
    }
    out.push_back(static_cast<std::uint32_t>(carry));
    return from_limbs(std::move(out), negative_);
}

auto BigInt::shifted_right(std::uint64_t n) const -> BigInt {
    if (std::cmp_greater_equal(n, bit_length())) {
        return {};
    }
    if (!wide_) {
        return BigInt{word_ >> n, negative_};
    }
    const auto by = static_cast<int>(n % 32);
    std::vector<std::uint32_t> out;
    const auto kept = std::span{*wide_}.subspan(static_cast<std::size_t>(n / 32));
    out.reserve(kept.size());
    std::uint64_t low = kept.front();
    for (const std::uint64_t above : kept.subspan(1)) {
        out.push_back(static_cast<std::uint32_t>((above << 32U | low) >> by & limb_mask));
        low = above;
    }
    out.push_back(static_cast<std::uint32_t>(low >> by));
    return from_limbs(std::move(out), negative_);
}

auto BigInt::from_limbs(std::vector<std::uint32_t> limbs, bool negative) -> BigInt {
    trim(limbs);
    return BigInt{std::move(limbs), negative};
}

auto BigInt::to_i64() const noexcept -> std::optional<std::int64_t> {
    constexpr std::uint64_t kLimit = std::uint64_t{1} << 63U;
    if (wide_ || word_ > kLimit || (word_ == kLimit && !negative_)) {
        return std::nullopt;
    }
    return static_cast<std::int64_t>(negative_ ? 0 - word_ : word_);
}

auto BigInt::from_u64(std::uint64_t v) -> BigInt { return BigInt{v, false}; }

auto BigInt::from_i64(std::int64_t v) -> BigInt {
    // Compute the magnitude without ever negating in signed space: negating INT64_MIN
    // is UB, but the unsigned two's-complement round-trip 0 - (uint64)v is well defined.
    const bool neg = v < 0;
    const std::uint64_t mag = neg ? (0ULL - static_cast<std::uint64_t>(v))
                                  : static_cast<std::uint64_t>(v);
    return BigInt{mag, neg};
}

auto BigInt::from_string(std::string_view s) -> Result<BigInt> {
    if (s.empty()) {
        return make_error<BigInt>(MathError::syntax_error);
    }
    std::size_t idx = 0;
    bool neg = false;
    if (s[0] == '+') {
        idx = 1;
    } else if (s[0] == '-') {
        neg = true;
        idx = 1;
    }
    if (idx == s.size()) {
        return make_error<BigInt>(MathError::syntax_error);  // a bare sign is malformed
    }

    // Accumulate the decimal digits into base-2^32 limbs in groups of nine (10^9 < 2^32
    // fits a single limb multiplier), validating each character as we go.
    constexpr std::uint32_t chunk_pow10 = 1000000000u;  // 10^9
    std::vector<std::uint32_t> mag;
    std::uint32_t chunk = 0;
    std::uint32_t chunk_mult = 1;
    int count = 0;
    for (std::size_t p = idx; p < s.size(); ++p) {
        const char c = s[p];
        if (c < '0' || c > '9') {
            return make_error<BigInt>(MathError::syntax_error);
        }
        chunk = chunk * 10 + static_cast<std::uint32_t>(c - '0');
        chunk_mult *= 10;
        if (++count == 9) {
            mag = add_small(mul_small(std::move(mag), chunk_pow10), chunk);
            chunk = 0;
            chunk_mult = 1;
            count = 0;
        }
    }
    if (count > 0) {  // flush the trailing partial group
        mag = add_small(mul_small(std::move(mag), chunk_mult), chunk);
    }
    return from_limbs(std::move(mag), neg);
}

auto BigInt::to_string() const -> std::string {
    if (!wide_) {
        return std::format("{}{}", negative_ ? "-" : "", word_);
    }
    // Repeatedly divide the magnitude by 10^9, collecting nine-decimal-digit chunks.
    constexpr std::uint32_t chunk_pow10 = 1000000000u;  // 10^9
    std::vector<std::uint32_t> tmp = *wide_;
    std::vector<std::uint32_t> chunks;
    while (!tmp.empty()) {
        auto [q, rem] = divmod_small(tmp, chunk_pow10);
        tmp = std::move(q);
        chunks.push_back(rem);
    }
    std::string out;
    if (negative_) {
        out += '-';
    }
    out += std::to_string(chunks.back());  // most-significant chunk: no zero padding
    for (std::size_t i = chunks.size() - 1; i-- > 0;) {
        out += std::format("{:09}", chunks[i]);
    }
    return out;
}

// --- Comparison -------------------------------------------------------------

auto BigInt::operator<=>(const BigInt& o) const noexcept -> std::strong_ordering {
    if (negative_ != o.negative_) {
        return negative_ ? std::strong_ordering::less : std::strong_ordering::greater;
    }
    // Limbs mean 2^64 or more, so a number with them is the larger in magnitude.
    const std::strong_ordering magnitudes = wide_ && o.wide_ ? mag_cmp(*wide_, *o.wide_)
                                            : wide_ || o.wide_ ? wide_.has_value() <=> o.wide_.has_value()
                                                               : word_ <=> o.word_;
    // Of two negative numbers the larger magnitude is the smaller value.
    if (!negative_ || magnitudes == 0) {
        return magnitudes;
    }
    return magnitudes > 0 ? std::strong_ordering::less : std::strong_ordering::greater;
}

// --- Arithmetic -------------------------------------------------------------

auto BigInt::add_signed(const BigInt& o, bool negative) const -> BigInt {
    const bool words = !wide_ && !o.wide_;
    if (negative_ == negative) {
        // Like signs: the magnitudes add and the shared sign is preserved.
        if (words) {
            const std::uint64_t sum = word_ + o.word_;
            if (sum >= word_) {  // no carry out of the word
                return BigInt{sum, negative};
            }
        }
        return BigInt{mag_add(limbs(), o.limbs()), negative};
    }
    // Unlike signs: subtract the smaller magnitude from the larger; the larger keeps
    // its sign, and equal magnitudes cancel to the canonical zero.
    if (words) {
        return word_ >= o.word_ ? BigInt{word_ - o.word_, negative_} : BigInt{o.word_ - word_, negative};
    }
    const Limbs a = limbs();
    const Limbs b = o.limbs();
    return mag_cmp(a, b) == std::strong_ordering::less ? BigInt{mag_sub(b, a), negative} : BigInt{mag_sub(a, b), negative_};
}

auto BigInt::add(const BigInt& o) const -> BigInt { return add_signed(o, o.negative_); }

auto BigInt::subtract(const BigInt& o) const -> BigInt { return add_signed(o, !o.negative_); }

auto BigInt::multiply(const BigInt& o) const -> BigInt {
    const bool negative = negative_ != o.negative_;
    if (!wide_ && !o.wide_) {
        std::uint64_t product = 0;
        if (!__builtin_mul_overflow(word_, o.word_, &product)) {
            return BigInt{product, negative};
        }
    }
    return BigInt{mag_mul(limbs(), o.limbs()), negative};
}

// --- Division ---------------------------------------------------------------

auto BigInt::divmod(const BigInt& divisor) const -> Result<std::pair<BigInt, BigInt>> {
    if (divisor.is_zero()) {
        return make_error<std::pair<BigInt, BigInt>>(MathError::division_by_zero);
    }
    // Truncated toward zero: the quotient's sign is the XOR of the operand signs; the
    // remainder inherits the DIVIDEND's sign. The constructor drops the sign of zero.
    const bool negative = negative_ != divisor.negative_;
    if (!wide_ && !divisor.wide_) {
        const std::uint64_t a = word_;
        const std::uint64_t b = divisor.word_;
        return std::pair<BigInt, BigInt>{BigInt{a / b, negative}, BigInt{a % b, negative_}};
    }
    auto [qmag, rmag] = mag_divmod(limbs(), divisor.limbs());
    return std::pair<BigInt, BigInt>{BigInt{std::move(qmag), negative}, BigInt{std::move(rmag), negative_}};
}

auto BigInt::divide(const BigInt& divisor) const -> Result<BigInt> {
    auto dm = divmod(divisor);
    if (!dm) {
        return make_error<BigInt>(dm.error());
    }
    return std::move(dm->first);
}

auto BigInt::mod(const BigInt& divisor) const -> Result<BigInt> {
    auto dm = divmod(divisor);
    if (!dm) {
        return make_error<BigInt>(dm.error());
    }
    return std::move(dm->second);
}

// --- Number theory ----------------------------------------------------------

auto BigInt::pow(std::uint64_t exp) const -> BigInt {
    BigInt result = from_u64(1);
    BigInt base = *this;
    while (exp > 0) {
        if ((exp & 1U) != 0) {
            result = result.multiply(base);
        }
        exp >>= 1U;
        if (exp > 0) {
            base = base.multiply(base);
        }
    }
    return result;
}

auto BigInt::gcd(const BigInt& a, const BigInt& b) -> BigInt {
    if (!a.wide_ && !b.wide_) {
        return BigInt{std::gcd(a.word_, b.word_), false};
    }
    Limbs x = a.limbs();
    Limbs y = b.limbs();
    if (mag_cmp(x, y) == std::strong_ordering::less) {
        std::swap(x, y);
    }
    // Always x >= y here.
    while (!y.empty() && !(is_word(x) && is_word(y))) {
        const std::size_t limbs = x.size();
        y.resize(limbs, 0);
        const Steps steps = steps_of_euclid(leading_bits(x, x.back()), leading_bits(y, x.back()));
        if (steps.b == 0) {
            trim(y);
            auto remainder = mag_divmod(x, y).second;
            x = std::move(y);
            y = std::move(remainder);
        } else {
            steps.apply(x, y);
            trim(x);
            trim(y);
        }
    }
    return y.empty() ? BigInt{std::move(x), false} : BigInt{std::gcd(word_of(x), word_of(y)), false};
}

auto BigInt::reduce_mod(const BigInt& x, const BigInt& modulus) -> BigInt {
    // modulus is > 0 (guaranteed by the caller). Reduce x into [0, modulus): a negative dividend
    // gives a negative truncated remainder, which is folded back by adding the modulus.
    const BigInt r = x.mod(modulus).value_or(BigInt{});
    return r.is_negative() ? r.add(modulus) : r;
}

auto BigInt::modpow(const BigInt& exp, const BigInt& modulus) const -> Result<BigInt> {
    if (exp.negative_) {
        return make_error<BigInt>(MathError::domain_error);  // negative exponents undefined
    }
    if (modulus.sign() <= 0) {
        return make_error<BigInt>(MathError::domain_error);  // modulus must be > 0
    }
    // Left-to-right binary exponentiation, scanning the exponent bits from the most
    // significant down. Every intermediate is kept reduced into [0, modulus).
    const BigInt base = reduce_mod(*this, modulus);
    BigInt result = reduce_mod(from_u64(1), modulus);  // 1 mod modulus (0 when modulus == 1)
    if (exp.is_zero()) {
        return result;  // exponent 0: result is 1 mod modulus
    }
    const Limbs em = exp.limbs();
    if (const Limbs n = modulus.limbs(); (n.front() & 1U) != 0 && n.size() <= 32 && !base.is_zero()) {
        const auto power = n.size() <= 2    ? montgomery_power<1>
                           : n.size() <= 4  ? montgomery_power<2>
                           : n.size() <= 8  ? montgomery_power<4>
                           : n.size() <= 16 ? montgomery_power<8>
                                            : montgomery_power<16>;
        return BigInt{power(base.limbs(), em, n), false};
    }
    const int top_bits = 32 - std::countl_zero(em.back());
    for (std::size_t li = em.size(); li-- > 0;) {
        const int start = (li == em.size() - 1) ? top_bits - 1 : 31;
        for (int bit = start; bit >= 0; --bit) {
            result = reduce_mod(result.multiply(result), modulus);
            if (((em[li] >> static_cast<unsigned>(bit)) & 1U) != 0) {
                result = reduce_mod(result.multiply(base), modulus);
            }
        }
    }
    return result;
}

}  // namespace nimblecas
