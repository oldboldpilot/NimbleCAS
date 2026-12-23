// Fast multiplication, division and radix conversion.
// @author Olumuyiwa Oluwasanmi

module nimblecas.arithmetic_algorithms;

import std;
import nimblecas.core;
import nimblecas.bigint;

namespace nimblecas::arithmetic {

namespace {

using Limbs = std::vector<std::uint32_t>;  // in base 2^32, the least significant one first
using View = std::span<const std::uint32_t>;

// Where one method overtakes the other, in words of the shorter factor, from measurements.
constexpr std::size_t kKaratsuba = 48;
constexpr std::size_t kTransform = 4000;
constexpr std::size_t kNewton = 5000;
// Newton's iteration needs a start with a few digits.
constexpr std::size_t kReciprocal = 100;
constexpr std::size_t kMostTransform = std::size_t{1} << 22;

// ---- Limbs -----------------------------------------------------------------------------------------

// to += from * 2^(32 at); the sum must fit.
auto add_at(std::span<std::uint32_t> to, View from, std::size_t at) -> void {
    std::uint64_t carry = 0;
    auto place = to.begin() + static_cast<std::ptrdiff_t>(at);
    for (const std::uint32_t x : from) {
        carry += std::uint64_t{*place} + x;
        *place++ = static_cast<std::uint32_t>(carry);
        carry >>= 32;
    }
    for (; carry != 0; ++place) {
        carry += *place;
        *place = static_cast<std::uint32_t>(carry);
        carry >>= 32;
    }
}
// to -= from; the difference must not be negative.
auto take_from(std::span<std::uint32_t> to, View from) -> void {
    std::uint64_t borrow = 0;
    auto place = to.begin();
    for (const std::uint32_t x : from) {
        const std::uint64_t difference = std::uint64_t{*place} - x - borrow;
        *place++ = static_cast<std::uint32_t>(difference);
        borrow = difference >> 63;
    }
    for (; borrow != 0; ++place) {
        borrow = *place == 0 ? 1 : 0;
        --*place;
    }
}
auto trimmed(View a) -> View {
    while (!a.empty() && a.back() == 0) {
        a = a.first(a.size() - 1);
    }
    return a;
}

auto schoolbook(View a, View b) -> Limbs {
    Limbs out(a.size() + b.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        std::uint64_t carry = 0;
        auto place = out.begin() + static_cast<std::ptrdiff_t>(i);
        for (const std::uint32_t y : b) {
            carry += std::uint64_t{a[i]} * y + *place;
            *place++ = static_cast<std::uint32_t>(carry);
            carry >>= 32;
        }
        *place = static_cast<std::uint32_t>(carry);
    }
    return out;
}

// The product in a.size() + b.size() words.
auto karatsuba(View a, View b) -> Limbs {
    if (a.size() < b.size()) {
        std::swap(a, b);
    }
    if (b.size() < kKaratsuba) {
        return schoolbook(a, b);
    }
    Limbs out(a.size() + b.size());
    if (2 * b.size() <= a.size()) {  // piece by piece
        for (std::size_t at = 0; at < a.size(); at += b.size()) {
            add_at(out, trimmed(karatsuba(a.subspan(at, std::min(b.size(), a.size() - at)), b)), at);
        }
        return out;
    }
    // (a1 B + a0)(b1 B + b0), where the middle term is (a0 + a1)(b0 + b1) less the other two.
    const std::size_t half = (a.size() + 1) / 2;
    const auto sum = [&](View x) {
        Limbs s(half + 1);
        add_at(s, x.first(half), 0);
        add_at(s, x.subspan(half), 0);
        return s;
    };
    const Limbs low = karatsuba(a.first(half), b.first(half));
    const Limbs high = karatsuba(a.subspan(half), b.subspan(half));
    Limbs middle = karatsuba(sum(a), sum(b));
    take_from(middle, low);
    take_from(middle, high);
    add_at(out, trimmed(low), 0);
    add_at(out, trimmed(high), 2 * half);
    add_at(out, trimmed(middle), half);
    return out;
}

// ---- Toom and Cook ----

constexpr std::size_t kToom = 180;

// The words of a from place `at` on, `count` of them or as many as there are.
auto part(View a, std::size_t at, std::size_t count) -> BigInt {
    a = a.subspan(std::min(at, a.size()));
    a = a.first(std::min(count, a.size()));
    return BigInt::from_limbs(Limbs(a.begin(), a.end()));
}
// n / d, where the quotient is exact and d has one word.
auto exact(const BigInt& n, std::int64_t d) -> BigInt { return n.divide(BigInt::from_i64(d)).value_or(BigInt{}); }

auto toom(const BigInt& x, const BigInt& y) -> BigInt {
    const Limbs first = x.limbs();
    const Limbs second = y.limbs();
    View a = first;
    View b = second;
    if (a.size() < b.size()) {
        std::swap(a, b);
    }
    const bool negative = x.is_negative() != y.is_negative();
    if (b.size() < kToom) {
        return BigInt::from_limbs(karatsuba(a, b), negative);
    }
    Limbs out(a.size() + b.size());
    if (3 * b.size() <= 2 * a.size()) {  // piece by piece
        for (std::size_t at = 0; at < a.size(); at += b.size()) {
            add_at(out, toom(part(a, at, b.size()), part(b, 0, b.size())).limbs(), at);
        }
        return BigInt::from_limbs(std::move(out), negative);
    }
    // Both are polynomials of degree 2 in B^third.
    const std::size_t third = (a.size() + 2) / 3;
    const auto values = [&](View p) {
        const BigInt p0 = part(p, 0, third);
        const BigInt p1 = part(p, third, third);
        const BigInt p2 = part(p, 2 * third, third);
        const BigInt even = p0.add(p2);
        const BigInt twice = p2.add(p2).add(p1);
        return std::array{p0, even.add(p1), even.subtract(p1), twice.add(twice).add(p0), p2};
    };
    const std::array u = values(a);
    const std::array v = values(b);
    std::array<BigInt, 5> w;  // the values of the product, then its coefficients
    std::ranges::transform(u, v, w.begin(), toom);
    auto& [w0, w1, w2, w3, w4] = w;
    const BigInt odd = exact(w1.subtract(w2), 2);                        // c1 + c3
    w2 = exact(w1.add(w2), 2).subtract(w0).subtract(w4);                 // c2
    const BigInt four = w2.add(w4.add(w4).add(w4).add(w4));              // c2 + 4 c4
    const BigInt rest = exact(w3.subtract(w0), 2).subtract(four).subtract(four);  // c1 + 4 c3
    w3 = exact(rest.subtract(odd), 3);
    w1 = odd.subtract(w3);
    for (std::size_t i = 0; i < w.size(); ++i) {
        add_at(out, w[i].limbs(), i * third);
    }
    return BigInt::from_limbs(std::move(out), negative);
}

// ---- Transforms --------------------------------------------------------------------------------

auto power_mod(std::uint64_t base, std::uint64_t exponent, std::uint64_t p) -> std::uint64_t {
    std::uint64_t out = 1;
    for (; exponent != 0; exponent >>= 1) {
        out = (exponent & 1) != 0 ? out * base % p : out;
        base = base * base % p;
    }
    return out;
}

// In place, for a size that is a power of two; root has that order modulo p.
auto transform(std::vector<std::uint64_t>& x, std::uint64_t root, std::uint64_t p) -> void {
    const std::size_t n = x.size();
    for (std::size_t i = 1, j = 0; i < n; ++i) {  // j is i with its bits reversed
        std::size_t bit = n / 2;
        for (; (j & bit) != 0; bit /= 2) {
            j ^= bit;
        }
        j ^= bit;
        if (i < j) {
            std::swap(x[i], x[j]);
        }
    }
    std::vector<std::uint64_t> twiddle(n / 2);
    for (std::size_t half = 1; half < n; half *= 2) {
        const std::uint64_t step = power_mod(root, n / (2 * half), p);
        std::uint64_t w = 1;
        for (std::size_t i = 0; i < half; ++i) {
            twiddle[i] = w;
            w = w * step % p;
        }
        for (std::size_t start = 0; start < n; start += 2 * half) {
            const auto low = std::span(x).subspan(start, half);
            const auto high = std::span(x).subspan(start + half, half);
            for (std::size_t i = 0; i < half; ++i) {
                const std::uint64_t t = high[i] * twiddle[i] % p;
                high[i] = low[i] >= t ? low[i] - t : low[i] + p - t;
                low[i] = low[i] + t < p ? low[i] + t : low[i] + t - p;
            }
        }
    }
}

// Primes k 2^e + 1 with the primitive root 3.
constexpr std::array<std::uint64_t, 3> kPrimes{998244353, 167772161, 469762049};

auto convolution(View a, View b, std::size_t size, std::uint64_t p) -> std::vector<std::uint64_t> {
    const std::uint64_t root = power_mod(3, (p - 1) / size, p);
    const auto load = [&](View v) {
        std::vector<std::uint64_t> x(size);
        std::ranges::transform(v, x.begin(), [&](std::uint32_t limb) { return limb % p; });
        transform(x, root, p);
        return x;
    };
    auto x = load(a);
    const auto y = load(b);
    const std::uint64_t scale = power_mod(size, p - 2, p);
    for (std::size_t i = 0; i < size; ++i) {
        x[i] = x[i] * y[i] % p * scale % p;
    }
    transform(x, power_mod(root, p - 2, p), p);
    return x;
}

auto by_transforms(View a, View b) -> Limbs {
    const std::size_t length = a.size() + b.size();
    const std::size_t size = std::bit_ceil(length);
    const auto [p, q, r] = kPrimes;
    const auto x = convolution(a, b, size, p);
    const auto y = convolution(a, b, size, q);
    const auto z = convolution(a, b, size, r);
    const std::uint64_t p_in_q = power_mod(p % q, q - 2, q);
    const std::uint64_t pq_in_r = power_mod(p % r * (q % r) % r, r - 2, r);
    Limbs out(length);
    // Each sum is u + p (v + q w), less than 2^22 (2^32 - 1)^2 and so less than the product of the
    // primes. It is added in two parts, times 1 and times 2^32.
    std::uint64_t carry = 0;
    for (std::size_t i = 0; i < length; ++i) {
        const std::uint64_t u = x[i];
        const std::uint64_t v = (y[i] + q - u % q) % q * p_in_q % q;
        const std::uint64_t w = (z[i] + r - (u + p * v) % r) % r * pq_in_r % r;
        const std::uint64_t inner = v + q * w;  // below q r < 2^57
        const std::uint64_t low = p * (inner & 0xFFFFFFFF) + u;
        const std::uint64_t high = p * (inner >> 32);
        const std::uint64_t bottom = (low & 0xFFFFFFFF) + (carry & 0xFFFFFFFF);
        out[i] = static_cast<std::uint32_t>(bottom);
        carry = (low >> 32) + high + (carry >> 32) + (bottom >> 32);
    }
    return out;
}

auto product(View a, View b) -> Limbs {
    const std::size_t shorter = std::min(a.size(), b.size());
    // A transform has the length of both factors, so it does not suit very different ones.
    return shorter < kTransform || a.size() + b.size() > kMostTransform || std::max(a.size(), b.size()) > 8 * shorter
               ? karatsuba(a, b)
               : by_transforms(a, b);
}

// ---- Powers of the word ------------------------------------------------------------------------------

// floor(|n| / 2^(32 k)) and |n| 2^(32 k), with the sign of n.
auto shifted_down(const BigInt& n, std::size_t k) -> BigInt {
    return BigInt::from_limbs(n.limbs() | std::views::drop(k) | std::ranges::to<Limbs>(), n.is_negative());
}
auto shifted_up(const BigInt& n, std::size_t k) -> BigInt {
    Limbs out(k);
    out.append_range(n.limbs());
    return BigInt::from_limbs(std::move(out), n.is_negative());
}

// The quotient rounded down, and the remainder, for a positive divisor and a short quotient.
auto floor_divmod(const BigInt& a, const BigInt& b) -> std::pair<BigInt, BigInt> {
    auto [q, r] = a.divmod(b).value_or(std::pair<BigInt, BigInt>{});
    return r.is_negative() ? std::pair{q.subtract(BigInt::from_i64(1)), r.add(b)} : std::pair{std::move(q), std::move(r)};
}

// 2^(64 n) / v but for a few units, for a positive v of n words.
auto reciprocal(const BigInt& v) -> BigInt {
    const std::size_t n = v.limbs().size();
    const BigInt one = BigInt::from_i64(1);
    const BigInt goal = shifted_up(one, 2 * n);
    if (n < kReciprocal) {
        return floor_divmod(goal, v).first;
    }
    // From the upper half of the words comes a start with half of the digits; one step of Newton's
    // iteration doubles them.
    const std::size_t half = n / 2 + 2;
    const BigInt start = shifted_up(reciprocal(shifted_down(v, n - half)), n - half);
    const BigInt error = goal.subtract(fast_multiply(v, start));
    return start.add(shifted_down(fast_multiply(start, error), 2 * n));
}

// |a| < 2^(64 n), b positive with n words and that reciprocal, a not negative.
auto divide_by_reciprocal(const BigInt& a, const BigInt& b, const BigInt& inverse) -> std::pair<BigInt, BigInt> {
    const std::size_t n = b.limbs().size();
    // The upper words of a give the quotient but for a few units, which one long division adds.
    const BigInt guess = shifted_down(fast_multiply(shifted_down(a, n - 1), inverse), n + 1);
    auto [more, rest] = floor_divmod(a.subtract(fast_multiply(guess, b)), b);
    return {guess.add(more), std::move(rest)};
}

}  // namespace

auto karatsuba_multiply(const BigInt& a, const BigInt& b) -> BigInt {
    return BigInt::from_limbs(karatsuba(a.limbs(), b.limbs()), a.is_negative() != b.is_negative());
}
auto toom_multiply(const BigInt& a, const BigInt& b) -> BigInt { return toom(a, b); }
auto transform_multiply(const BigInt& a, const BigInt& b) -> BigInt {
    if (a.is_zero() || b.is_zero()) {
        return {};
    }
    const bool fits = a.limbs().size() + b.limbs().size() <= kMostTransform;
    return fits ? BigInt::from_limbs(by_transforms(a.limbs(), b.limbs()), a.is_negative() != b.is_negative())
                : karatsuba_multiply(a, b);
}
auto fast_multiply(const BigInt& a, const BigInt& b) -> BigInt {
    return BigInt::from_limbs(product(a.limbs(), b.limbs()), a.is_negative() != b.is_negative());
}

auto newton_divmod(const BigInt& a, const BigInt& b) -> Result<std::pair<BigInt, BigInt>> {
    const std::size_t n = b.limbs().size();
    if (n < kReciprocal || a.limbs().size() < n) {
        return a.divmod(b);
    }
    const BigInt divisor = b.abs();
    const BigInt inverse = reciprocal(divisor);
    // Long division with n words as one digit.
    const Limbs all = a.limbs();
    const View words = all;
    BigInt rest;
    Limbs quotient;
    for (std::size_t block = (words.size() + n - 1) / n; block-- > 0;) {
        const View piece = words.subspan(block * n, std::min(n, words.size() - block * n));
        const BigInt part = shifted_up(rest, n).add(BigInt::from_limbs(Limbs(piece.begin(), piece.end())));
        auto [q, r] = divide_by_reciprocal(part, divisor, inverse);
        Limbs digit = q.limbs();
        digit.resize(n);
        quotient.insert(quotient.begin(), digit.begin(), digit.end());
        rest = std::move(r);
    }
    return std::pair{BigInt::from_limbs(std::move(quotient), a.is_negative() != b.is_negative()),
                     a.is_negative() ? rest.negate() : rest};
}

auto fast_divmod(const BigInt& a, const BigInt& b) -> Result<std::pair<BigInt, BigInt>> {
    const std::size_t n = b.limbs().size();
    return n < kNewton || a.limbs().size() < n + kNewton ? a.divmod(b) : newton_divmod(a, b);
}

// ---- Radix conversion --------------------------------------------------------------------------------

namespace {

// Numbers below this many words are converted digit by digit.
constexpr std::size_t kSmall = 32;

// The powers b^k, b^2k, b^4k, ... with k digits in the first one, up to about the root of n words.
struct Powers {
    std::vector<BigInt> value;
    std::vector<std::size_t> digits;
};
auto powers_of(std::uint32_t base, std::size_t words) -> Powers {
    Powers p;
    const auto k = static_cast<std::size_t>(32.0 * static_cast<double>(kSmall) / std::log2(static_cast<double>(base)));
    for (p.value.push_back(BigInt::from_u64(base).pow(k)), p.digits.push_back(k); 2 * p.value.back().limbs().size() <= words + 1;) {
        p.value.push_back(fast_multiply(p.value.back(), p.value.back()));
        p.digits.push_back(2 * p.digits.back());
    }
    return p;
}

// Writes the digits of n into `out`, which has room for them and is filled with zeros.
auto split(const BigInt& n, std::uint32_t base, const Powers& powers, std::size_t level, std::span<std::uint32_t> out) -> void {
    if (level == 0) {
        Limbs words = n.limbs();
        for (auto digit = out.begin(); !words.empty(); ++digit) {
            std::uint64_t rest = 0;
            for (std::uint32_t& w : words | std::views::reverse) {
                rest = rest << 32 | w;
                w = static_cast<std::uint32_t>(rest / base);
                rest %= base;
            }
            *digit = static_cast<std::uint32_t>(rest);
            while (!words.empty() && words.back() == 0) {
                words.pop_back();
            }
        }
        return;
    }
    const std::size_t digits = powers.digits.at(level - 1);
    const auto [high, low] = fast_divmod(n, powers.value.at(level - 1)).value_or(std::pair<BigInt, BigInt>{});
    split(low, base, powers, level - 1, out.first(std::min(digits, out.size())));
    if (!high.is_zero()) {
        split(high, base, powers, level - 1, out.subspan(digits));
    }
}

auto join(std::span<const std::uint32_t> digits, std::uint32_t base, const Powers& powers, std::size_t level) -> BigInt {
    if (level == 0) {
        Limbs words;
        for (const std::uint32_t d : digits | std::views::reverse) {
            std::uint64_t carry = d;
            for (std::uint32_t& w : words) {
                carry += std::uint64_t{w} * base;
                w = static_cast<std::uint32_t>(carry);
                carry >>= 32;
            }
            if (carry != 0) {
                words.push_back(static_cast<std::uint32_t>(carry));
            }
        }
        return BigInt::from_limbs(std::move(words));
    }
    const std::size_t low = powers.digits.at(level - 1);
    if (digits.size() <= low) {
        return join(digits, base, powers, level - 1);
    }
    return fast_multiply(join(digits.subspan(low), base, powers, level - 1), powers.value.at(level - 1))
        .add(join(digits.first(low), base, powers, level - 1));
}

}  // namespace

auto to_base(const BigInt& n, std::uint32_t base) -> Result<Digits> {
    if (n.is_negative() || base < 2) {
        return make_error<Digits>(MathError::domain_error);
    }
    const std::size_t words = n.limbs().size();
    // A little more than the number of digits, against rounding.
    Digits out(static_cast<std::size_t>(32.0 * static_cast<double>(words) / std::log2(static_cast<double>(base)) * (1 + 1e-9)) + 2);
    const Powers powers = powers_of(base, words);
    split(n, base, powers, powers.value.size(), out);
    while (!out.empty() && out.back() == 0) {
        out.pop_back();
    }
    return out;
}

auto from_base(std::span<const std::uint32_t> digits, std::uint32_t base) -> Result<BigInt> {
    if (base < 2 || std::ranges::any_of(digits, [&](std::uint32_t d) { return d >= base; })) {
        return make_error<BigInt>(MathError::domain_error);
    }
    const auto words = static_cast<std::size_t>(static_cast<double>(digits.size()) * std::log2(static_cast<double>(base)) / 32) + 1;
    const Powers powers = powers_of(base, words);
    return join(digits, base, powers, powers.value.size());
}

auto to_decimal(const BigInt& n) -> std::string {
    constexpr std::uint32_t kBillion = 1000000000;
    const Digits digits = to_base(n.abs(), kBillion).value_or(Digits{});
    if (digits.empty()) {
        return "0";
    }
    std::string out = std::format("{}{}", n.is_negative() ? "-" : "", digits.back());
    for (const std::uint32_t d : digits | std::views::reverse | std::views::drop(1)) {
        out += std::format("{:09}", d);
    }
    return out;
}

auto from_decimal(std::string_view text) -> Result<BigInt> {
    const bool negative = text.starts_with('-');
    if (negative || text.starts_with('+')) {
        text.remove_prefix(1);
    }
    if (text.empty() || text.find_first_not_of("0123456789") != std::string_view::npos) {
        return make_error<BigInt>(MathError::syntax_error);
    }
    Digits digits;
    for (std::size_t end = text.size(); end > 0;) {
        const std::size_t length = std::min<std::size_t>(end, 9);
        std::uint32_t digit = 0;
        for (const char c : text.substr(end - length, length)) {
            digit = digit * 10 + static_cast<std::uint32_t>(c - '0');
        }
        digits.push_back(digit);
        end -= length;
    }
    return from_base(digits, 1000000000).transform([&](const BigInt& n) { return negative ? n.negate() : n; });
}

}  // namespace nimblecas::arithmetic
