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

    // 0 for n >= kBits; n must not be negative.
    [[nodiscard]] constexpr auto operator<<(int n) const noexcept -> FixedInteger {
        const auto skipped = static_cast<std::size_t>(n / 64);
        const int bits = n % 64;
        FixedInteger out;
        for (std::size_t i = skipped; i < Words; ++i) {
            const std::size_t from = i - skipped;
            const std::size_t below = from - 1;
            out.words_[i] = high(joined(words_[from], from == 0 ? 0 : words_[below]) << bits);
        }
        return out;
    }
    [[nodiscard]] constexpr auto operator>>(int n) const noexcept -> FixedInteger {
        const auto skipped = static_cast<std::size_t>(n / 64);
        const int bits = n % 64;
        FixedInteger out;
        for (std::size_t from = skipped; from < Words; ++from) {
            const std::size_t i = from - skipped;
            const std::size_t above = from + 1;
            out.words_[i] = static_cast<Word>(joined(above == Words ? 0 : words_[above], words_[from]) >> bits);
        }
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
        std::array<Word, 2 * Words> out{};
        for (std::size_t i = 0; i < Words; ++i) {
            Word carry = 0;
            for (std::size_t j = 0; j < Words; ++j) {
                const std::size_t k = i + j;
                const Double s = Double{a.words_[i]} * b.words_[j] + out[k] + carry;
                out[k] = static_cast<Word>(s);
                carry = high(s);
            }
            const std::size_t top = i + Words;
            out[top] = carry;
        }
        return FixedInteger<2 * Words>{out};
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
    static constexpr auto high(Double v) noexcept -> Word { return static_cast<Word>(v >> 64); }
    static constexpr auto joined(Word above, Word below) noexcept -> Double { return Double{above} << 64 | below; }

    std::array<Word, Words> words_{};
};

}  // namespace nimblecas
