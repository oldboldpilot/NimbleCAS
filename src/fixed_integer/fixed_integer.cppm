// Unsigned integers of a fixed number of 64-bit words.
// @author Olumuyiwa Oluwasanmi
//
// For modules that compute with a known number of bits and must not allocate: the fraction of
// nimblecas.widefloat, and powers modulo a number in nimblecas.bigint. nimblecas.bigint itself has no
// limit on the size. The code is the same on every platform: clang has _BitInt beyond 128 bits on
// x86-64, but not on arm64.

export module nimblecas.fixed_integer;

import std;

export namespace nimblecas {

// 0 <= value < 2^(64 Words). Sums and differences are modulo that power of 2.
template <std::size_t Words>
class FixedInteger {
    static_assert(Words > 0);

public:
    using Word = std::uint64_t;
    static constexpr int kBits = 64 * static_cast<int>(Words);

    constexpr FixedInteger() = default;
    constexpr explicit FixedInteger(Word v) { words_.front() = v; }
    // The lowest word first.
    constexpr explicit FixedInteger(const std::array<Word, Words>& words) : words_(words) {}

    [[nodiscard]] constexpr auto words() const noexcept -> const std::array<Word, Words>& { return words_; }
    [[nodiscard]] constexpr auto highest() const noexcept -> Word { return words_.back(); }
    [[nodiscard]] constexpr auto is_zero() const noexcept -> bool { return *this == FixedInteger{}; }
    // kBits for 0.
    [[nodiscard]] constexpr auto leading_zeros() const noexcept -> int {
        int out = 0;
        for (std::size_t i = Words; i-- > 0; out += 64) {
            if (words_[i] != 0) {
                return out + std::countl_zero(words_[i]);
            }
        }
        return out;
    }

    // The words from number First on, as an integer of Count words; 0 for words that are not there.
    template <std::size_t Count, std::size_t First = 0>
    [[nodiscard]] constexpr auto part() const noexcept -> FixedInteger<Count> {
        std::array<Word, Count> out{};
        for (std::size_t i = 0; i < Count; ++i) {
            const std::size_t from = i + First;
            if (from < Words) {
                out[i] = words_[from];
            }
        }
        return FixedInteger<Count>{out};
    }

    // 0 for n >= kBits; n must not be negative. The parts of two words are taken with shifts that are below 64 for
    // every n, so that the loops have no branch and become vector instructions.
    [[nodiscard]] constexpr auto operator<<(int n) const noexcept -> FixedInteger {
        const auto skipped = static_cast<std::size_t>(n / 64);
        const int bits = n % 64;
        FixedInteger out;
        if (skipped >= Words) {
            return out;
        }
        out.words_[skipped] = words_.front() << bits;
        for (std::size_t i = skipped + 1; i < Words; ++i) {
            const std::size_t from = i - skipped;
            const std::size_t below = from - 1;
            out.words_[i] = words_[from] << bits | words_[below] >> 1 >> (63 - bits);
        }
        return out;
    }
    [[nodiscard]] constexpr auto operator>>(int n) const noexcept -> FixedInteger {
        const auto skipped = static_cast<std::size_t>(n / 64);
        const int bits = n % 64;
        FixedInteger out;
        if (skipped >= Words) {
            return out;
        }
        const std::size_t last = Words - 1 - skipped;
        for (std::size_t i = 0; i < last; ++i) {
            const std::size_t from = i + skipped;
            const std::size_t above = from + 1;
            out.words_[i] = words_[from] >> bits | words_[above] << 1 << (63 - bits);
        }
        out.words_[last] = words_.back() >> bits;
        return out;
    }

    // *this += o and *this -= o; the result is the carry, 0 or 1.
    constexpr auto add(const FixedInteger& o) noexcept -> Word {
        Word carry = 0;
        for (std::size_t i = 0; i < Words; ++i) {
            const Double s = Double{words_[i]} + o.words_[i] + carry;
            words_[i] = static_cast<Word>(s);
            carry = high(s);
        }
        return carry;
    }
    constexpr auto subtract(const FixedInteger& o) noexcept -> Word {
        Word borrow = 0;
        for (std::size_t i = 0; i < Words; ++i) {
            const Double d = Double{words_[i]} - o.words_[i] - borrow;
            words_[i] = static_cast<Word>(d);
            borrow = high(d) & 1U;
        }
        return borrow;
    }
    // *this += o >> n and *this -= o >> n in one pass, for 0 <= n; the result is the carry, 0 or 1.
    constexpr auto add_shifted(const FixedInteger& o, int n) noexcept -> Word {
        Word carry = 0;
        for_shifted(o, n, [&carry](Word& w, Word v) {
            const Double s = Double{w} + v + carry;
            w = static_cast<Word>(s);
            carry = high(s);
        });
        return carry;
    }
    constexpr auto subtract_shifted(const FixedInteger& o, int n) noexcept -> Word {
        Word borrow = 0;
        for_shifted(o, n, [&borrow](Word& w, Word v) {
            const Double d = Double{w} - v - borrow;
            w = static_cast<Word>(d);
            borrow = high(d) & 1U;
        });
        return borrow;
    }
    // The Count highest words of *this << n, for 0 <= n < kBits.
    template <std::size_t Count>
        requires(Count < Words)
    [[nodiscard]] constexpr auto upper_part(int n) const noexcept -> FixedInteger<Count> {
        const auto skipped = static_cast<std::size_t>(n / 64);
        const int bits = n % 64;
        std::array<Word, Count> out{};
        std::size_t from = Words - skipped;
        for (std::size_t i = Count; i-- > 0 && from-- > 0;) {
            const std::size_t below = from - 1;
            out[i] = words_[from] << bits | (from == 0 ? 0 : words_[below] >> 1 >> (63 - bits));
        }
        return FixedInteger<Count>{out};
    }
    // *this 2^64, with one more word.
    [[nodiscard]] constexpr auto with_word_below() const noexcept -> FixedInteger<Words + 1> {
        std::array<Word, Words + 1> out{};
        for (std::size_t i = 0; i < Words; ++i) {
            const std::size_t to = i + 1;
            out[to] = words_[i];
        }
        return FixedInteger<Words + 1>{out};
    }
    // *this -= o * factor; the result is what is missing above the highest word.
    constexpr auto subtract_product(const FixedInteger& o, Word factor) noexcept -> Word {
        Word borrow = 0;
        for (std::size_t i = 0; i < Words; ++i) {
            const Double p = Double{o.words_[i]} * factor + borrow;
            borrow = high(p) + (words_[i] < static_cast<Word>(p) ? 1 : 0);
            words_[i] -= static_cast<Word>(p);
        }
        return borrow;
    }

    friend constexpr auto operator+(FixedInteger a, const FixedInteger& b) noexcept -> FixedInteger {
        a.add(b);
        return a;
    }
    friend constexpr auto operator-(FixedInteger a, const FixedInteger& b) noexcept -> FixedInteger {
        a.subtract(b);
        return a;
    }
    // Exact, with twice the words.
    friend constexpr auto operator*(const FixedInteger& a, const FixedInteger& b) noexcept -> FixedInteger<2 * Words> {
        return product_from<0>(a, b);
    }
    // a b without the products of words that belong to a word of the result below number First: too small, by less than
    // 2^(64 First + 64) First.
    template <std::size_t First>
    [[nodiscard]] static constexpr auto product_from(const FixedInteger& a, const FixedInteger& b) noexcept -> FixedInteger<2 * Words> {
        std::array<Word, 2 * Words> out{};
        const auto row = [&](std::size_t i, std::size_t j) {
            const Word factor = a.words_[i];
            Word carry = 0;
            for (; j < Words; ++j) {
                const std::size_t k = i + j;
                const Double s = Double{factor} * b.words_[j] + out[k] + carry;
                out[k] = static_cast<Word>(s);
                carry = high(s);
            }
            const std::size_t top = i + Words;
            out[top] = carry;
        };
        if (a.words_.front() != 0 && b.words_.front() != 0) {
            for (std::size_t i = 0; i < Words; ++i) {
                row(i, First > i ? First - i : 0);
            }
        } else {
            // Words of 0 at the low end cost nothing: a product with a small number takes one pass.
            const std::size_t b_first = b.first_word();
            for (std::size_t i = a.first_word(); i < Words; ++i) {
                row(i, std::max(b_first, First > i ? First - i : 0));
            }
        }
        return FixedInteger<2 * Words>{out};
    }
    // The number of words of 0 at the low end; Words for 0.
    [[nodiscard]] constexpr auto first_word() const noexcept -> std::size_t {
        std::size_t i = 0;
        while (i < Words && words_[i] == 0) {
            ++i;
        }
        return i;
    }
    // The quotient by a d with the highest bit set, rounded down.
    [[nodiscard]] constexpr auto divided_by(Word d) const noexcept -> FixedInteger {
        const Word reciprocal = reciprocal_of(d);
        FixedInteger out;
        Word rest = 0;
        for (std::size_t i = Words; i-- > 0;) {
            out.words_[i] = two_by_one(rest, words_[i], d, reciprocal);
        }
        return out;
    }
    // One word of a long division: for *this < d and a d whose highest bit is in word Words - 2, the quotient of
    // *this 2^64 by d. *this becomes the rest. `reciprocal` is reciprocal_of that word of d.
    constexpr auto divide_step(const FixedInteger& d, Word reciprocal) noexcept -> Word
        requires(Words >= 3)
    {
        constexpr std::size_t kTop = Words - 2;
        constexpr std::size_t kNext = Words - 3;
        const Word top = d.words_[kTop];
        Word digit = std::numeric_limits<Word>::max();
        if (Word upper = words_[kTop]; upper < top) {
            digit = two_by_one(upper, words_[kNext], top, reciprocal);
        }
        // The shift by a word and the subtraction of digit d in one pass.
        Word borrow = 0;
        Word shifted = 0;
        for (std::size_t i = 0; i < Words; ++i) {
            const Double p = Double{d.words_[i]} * digit + borrow;
            borrow = high(p) + (shifted < static_cast<Word>(p) ? 1 : 0);
            shifted = std::exchange(words_[i], shifted - static_cast<Word>(p));
        }
        // The digit is at most 2 too large (Knuth 4.3.1 B).
        for (; borrow != 0; --digit) {
            borrow -= add(d);
        }
        return digit;
    }
    // *this with 0 for the words below number `first`.
    [[nodiscard]] constexpr auto from_word(std::size_t first) const noexcept -> FixedInteger {
        FixedInteger out;
        for (std::size_t i = first; i < Words; ++i) {
            out.words_[i] = words_[i];
        }
        return out;
    }
    // floor((2^128 - 1) / d) - 2^64 for a d with the highest bit set.
    [[nodiscard]] static constexpr auto reciprocal_of(Word d) noexcept -> Word {
        // The quotient of (2^64 - 1 - d, 2^64 - 1) by d in two digits of 32 bits.
        const Word d_upper = d >> 32;
        const Word d_lower = d & 0xFFFF'FFFF;
        Word rest = ~d;
        Word out = 0;
        for (int half = 0; half < 2; ++half) {
            Word digit = rest / d_upper;
            Word left = rest % d_upper;
            while (digit >> 32 != 0 || digit * d_lower > (left << 32 | 0xFFFF'FFFF)) {
                --digit;
                left += d_upper;
                if (left >> 32 != 0) {
                    break;
                }
            }
            rest = (rest << 32 | 0xFFFF'FFFF) - digit * d;
            out = out << 32 | digit;
        }
        return out;
    }
    friend constexpr auto operator<=>(const FixedInteger& a, const FixedInteger& b) noexcept -> std::strong_ordering {
        for (std::size_t i = Words; i-- > 0;) {
            if (a.words_[i] != b.words_[i]) {
                return a.words_[i] <=> b.words_[i];
            }
        }
        return std::strong_ordering::equal;
    }
    friend constexpr auto operator==(const FixedInteger& a, const FixedInteger& b) noexcept -> bool { return (a <=> b) == 0; }

    // -1 / n modulo 2^64 for an odd n, which montgomery_product needs.
    [[nodiscard]] static constexpr auto montgomery_inverse(const FixedInteger& n) noexcept -> Word {
        // Newton: an odd n is its own inverse to 3 bits, and every step doubles that.
        const Word low = n.words_.front();
        Word inverse = low;
        for (int right = 3; right < 64; right *= 2) {
            inverse *= 2 - low * inverse;
        }
        return 0 - inverse;
    }
    // a b / 2^kBits modulo the odd number n (Montgomery, 1985), for a and b below n.
    [[nodiscard]] static constexpr auto montgomery_product(const FixedInteger& a, const FixedInteger& b, const FixedInteger& n,
                                                           Word negative_inverse) noexcept -> FixedInteger {
        FixedInteger out;  // with `top` above it: below 2 n after each word of a
        Word top = 0;
        for (std::size_t i = 0; i < Words; ++i) {
            // out = (out + a_i b + m n) / 2^64, with the m for which the division is exact.
            const Double first = Double{a.words_[i]} * b.words_.front() + out.words_.front();
            const Word m = static_cast<Word>(first) * negative_inverse;
            Word carry = high(first);
            Word reduction = high(Double{m} * n.words_.front() + static_cast<Word>(first));
            for (std::size_t j = 1; j < Words; ++j) {
                const std::size_t below = j - 1;
                const Double s = Double{a.words_[i]} * b.words_[j] + out.words_[j] + carry;
                carry = high(s);
                const Double t = Double{m} * n.words_[j] + static_cast<Word>(s) + reduction;
                reduction = high(t);
                out.words_[below] = static_cast<Word>(t);
            }
            const Double last = Double{top} + carry + reduction;
            out.words_.back() = static_cast<Word>(last);
            top = high(last);
        }
        if (top != 0 || out >= n) {
            out.subtract(n);
        }
        return out;
    }

private:
    using Double = unsigned __int128;
    // The quotient of (rest, low) by d, for rest < d and the reciprocal_of d; `rest` becomes the new rest (Moller and
    // Granlund, 2011).
    static constexpr auto two_by_one(Word& rest, Word low, Word d, Word reciprocal) noexcept -> Word {
        const Double q = Double{reciprocal} * rest + joined(rest, low);
        Word digit = high(q) + 1;
        rest = low - digit * d;
        if (rest > static_cast<Word>(q)) {
            --digit;
            rest += d;
        }
        if (rest >= d) {
            ++digit;
            rest -= d;
        }
        return digit;
    }
    // f(word of *this, the same word of o >> n), from the lowest word on.
    template <class F>
    constexpr auto for_shifted(const FixedInteger& o, int n, F f) noexcept -> void {
        const auto skipped = static_cast<std::size_t>(n / 64);
        const int bits = n % 64;
        std::size_t from = skipped;
        for (std::size_t i = 0; i < Words; ++i, ++from) {
            const std::size_t above = from + 1;
            const Word lower = from < Words ? o.words_[from] >> bits : 0;
            const Word upper = above < Words ? o.words_[above] << 1 << (63 - bits) : 0;
            f(words_[i], lower | upper);
        }
    }
    static constexpr auto high(Double v) noexcept -> Word { return static_cast<Word>(v >> 64); }
    static constexpr auto joined(Word above, Word below) noexcept -> Double { return Double{above} << 64 | below; }

    std::array<Word, Words> words_{};
};

}  // namespace nimblecas
