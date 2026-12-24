// Fuzz tests for nimblecas.fixed_integer (Code Policy Rule 76): every operation against nimblecas.bigint.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.fixed_integer;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Words = std::vector<std::uint64_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto two_to(std::int64_t n) -> BigInt { return BigInt::from_i64(2).pow(static_cast<std::uint64_t>(n)); }
template <std::size_t N>
auto fixed(const Words& v) -> FixedInteger<N> {
    std::array<std::uint64_t, N> out{};
    std::ranges::copy(v | std::views::take(N), out.begin());
    return FixedInteger<N>{out};
}
template <std::size_t N>
auto big(const FixedInteger<N>& v) -> BigInt {
    BigInt out;
    for (const std::uint64_t w : v.words() | std::views::reverse) {
        out = out.multiply(two_to(64)).add(BigInt::from_u64(w));
    }
    return out;
}
auto below(const BigInt& a, const BigInt& modulus) -> BigInt {
    const BigInt r = a.mod(modulus).value_or(BigInt{});
    return r.sign() < 0 ? r.add(modulus) : r;
}

template <std::size_t N>
auto arithmetic(const Words& a, const Words& b, std::uint64_t factor) -> fuzz::Verdict {
    const auto x = fixed<N>(a);
    const auto y = fixed<N>(b);
    const BigInt p = big(x);
    const BigInt q = big(y);
    const BigInt all = two_to(x.kBits);
    auto sum = x;
    const BigInt carry = BigInt::from_u64(sum.add(y));
    auto difference = x;
    const BigInt borrow = BigInt::from_u64(difference.subtract(y));
    auto rest = x;
    const BigInt missing = BigInt::from_u64(rest.subtract_product(y, factor));
    if (big(sum).add(carry.multiply(all)) != p.add(q) || x + y != sum) {
        return "a sum";
    }
    if (big(difference).subtract(borrow.multiply(all)) != p.subtract(q) || x - y != difference) {
        return "a difference";
    }
    if (big(rest).subtract(missing.multiply(all)) != p.subtract(q.multiply(BigInt::from_u64(factor)))) {
        return "a difference with a product";
    }
    return holds(big(x * y) == p.multiply(q) && (x < y) == (p.subtract(q).sign() < 0) && (x == y) == (p == q),
                 "a product or an order");
}
template <std::size_t N>
auto bits(const Words& a, int n) -> fuzz::Verdict {
    const auto x = fixed<N>(a);
    const BigInt p = big(x);
    const BigInt power = two_to(n);
    if (big(x << n) != below(p.multiply(power), two_to(x.kBits)) || big(x >> n) != p.divide(power).value_or(BigInt{})) {
        return "a shift";
    }
    const int zeros = x.leading_zeros();
    if (x.is_zero() != (p.sign() == 0) || (x.is_zero() && zeros != x.kBits)) {
        return "zero";
    }
    if (!x.is_zero() && ((x << zeros).highest() >> 63 != 1 || (x << zeros) >> zeros != x)) {
        return "the leading zeros";
    }
    return holds(x.template part<N, 1>() == x >> 64 && big(x.template part<N + 2>()) == p &&
                     x.template part<1>().highest() == x.words().front(),
                 "a part");
}
// Operations that do two steps in one pass.
template <std::size_t N>
auto passes(const Words& a, const Words& b, int n) -> fuzz::Verdict {
    const auto x = fixed<N>(a);
    const auto y = fixed<N>(b);
    const BigInt p = big(x);
    const BigInt q = big(y >> n);
    const BigInt all = two_to(x.kBits);
    auto sum = x;
    const BigInt carry = BigInt::from_u64(sum.add_shifted(y, n));
    auto difference = x;
    const BigInt borrow = BigInt::from_u64(difference.subtract_shifted(y, n));
    if (big(sum).add(carry.multiply(all)) != p.add(q) || big(difference).subtract(borrow.multiply(all)) != p.subtract(q)) {
        return "a sum with a shift";
    }
    if constexpr (N > 1) {
        const int shift = n % x.kBits;
        if (x.template upper_part<N - 1>(shift) != (x << shift).template part<N - 1, 1>() || x.template upper_part<1>(shift).highest() != (x << shift).highest()) {
            return "the upper part of a shift";
        }
    }
    const auto first = static_cast<std::size_t>(n) % (N + 1);
    const int low = 64 * static_cast<int>(first);
    const std::size_t zeros = x.first_word();
    const bool counted = zeros == N ? x.is_zero() : x == x.from_word(zeros) && x != x.from_word(zeros + 1);
    if (big(x.with_word_below()) != p.multiply(two_to(64)) || x.from_word(first) != (x >> low) << low || !counted) {
        return "words";
    }
    // A product without its low part is too small, by less than First 2^(64 First + 64).
    const auto partial = [&]<std::size_t First>() {
        const BigInt missing = big(x * y).subtract(big(FixedInteger<N>::template product_from<First>(x, y)));
        return missing.sign() == 0 || (missing.sign() > 0 && missing.subtract(BigInt::from_u64(First).multiply(two_to(64 * First + 64))).sign() < 0);
    };
    return holds(partial.template operator()<0>() && partial.template operator()<N / 2>() && partial.template operator()<N - 1>() && partial.template operator()<N>(), "a product without its low part");
}
template <std::size_t N>
auto division(const Words& a, const Words& b, std::uint64_t d) -> fuzz::Verdict {
    constexpr std::uint64_t kHigh = std::uint64_t{1} << 63;
    d |= kHigh;
    const auto x = fixed<N>(a);
    const BigInt rest = big(x).subtract(big(x.divided_by(d)).multiply(BigInt::from_u64(d)));
    if (rest.sign() < 0 || rest.subtract(BigInt::from_u64(d)).sign() >= 0) {
        return "a quotient by a word";
    }
    const BigInt reciprocal = two_to(128).subtract(BigInt::from_u64(1)).divide(BigInt::from_u64(d)).value_or(BigInt{}).subtract(two_to(64));
    if (BigInt::from_u64(FixedInteger<N>::reciprocal_of(d)) != reciprocal) {
        return "a reciprocal";
    }
    if constexpr (N >= 3) {
        // The highest bit of the divisor is in the second word from above, and the number is smaller.
        constexpr std::size_t kTop = N - 2;
        auto words = fixed<N>(b).words();
        words.back() = 0;
        words[kTop] |= kHigh;
        const FixedInteger<N> divisor{words};
        words = x.words();
        words.back() = 0;
        FixedInteger<N> left{words};
        if (left >= divisor) {
            left.subtract(divisor);
        }
        const BigInt before = big(left);
        const std::uint64_t digit = left.divide_step(divisor, FixedInteger<N>::reciprocal_of(divisor.words()[kTop]));
        return holds(left < divisor && big(left).add(big(divisor).multiply(BigInt::from_u64(digit))) == before.multiply(two_to(64)), "a step of a division");
    }
    return fuzz::pass();
}
template <std::size_t N>
auto montgomery(const Words& a, const Words& b, const Words& c) -> fuzz::Verdict {
    using F = FixedInteger<N>;
    Words odd = c;
    odd.front() |= 1;
    const F n = fixed<N>(odd);
    const auto reduced = [&](const Words& v) {
        F r = fixed<N>(v);
        for (int i = n.leading_zeros(); i >= 0; --i) {
            if (const F m = n << i; r >= m) {
                r.subtract(m);
            }
        }
        return r;
    };
    const F x = reduced(a);
    const F y = reduced(b);
    const F r = F::montgomery_product(x, y, n, F::montgomery_inverse(n));
    const BigInt modulus = big(n);
    return holds(r < n && below(big(r).multiply(two_to(F::kBits)), modulus) == below(big(x).multiply(big(y)), modulus),
                 "a Montgomery product");
}
// The widths that the library uses, and some with odd numbers of words.
auto each(std::int64_t width, const auto& law) -> fuzz::Verdict {
    switch (width) {
        case 0: return law.template operator()<1>();
        case 1: return law.template operator()<2>();
        case 2: return law.template operator()<3>();
        case 3: return law.template operator()<8>();
        case 4: return law.template operator()<9>();
        default: return law.template operator()<16>();
    }
}

}  // namespace

auto main() -> int {
    const auto arithmetic_law = [](std::int64_t width, const Words& a, const Words& b, std::uint64_t f) {
        return each(width, [&]<std::size_t N>() { return arithmetic<N>(a, b, f); });
    };
    const auto bits_law = [](std::int64_t width, const Words& a, std::int64_t n) {
        return each(width, [&]<std::size_t N>() { return bits<N>(a, static_cast<int>(n)); });
    };
    const auto passes_law = [](std::int64_t width, const Words& a, const Words& b, std::int64_t n) {
        return each(width, [&]<std::size_t N>() { return passes<N>(a, b, static_cast<int>(n)); });
    };
    const auto division_law = [](std::int64_t width, const Words& a, const Words& b, std::uint64_t d) {
        return each(width, [&]<std::size_t N>() { return division<N>(a, b, d); });
    };
    const auto montgomery_law = [](std::int64_t width, const Words& a, const Words& b, const Words& c) {
        return each(width, [&]<std::size_t N>() { return montgomery<N>(a, b, c); });
    };
    // Words of ones and zeros make the long carries.
    constexpr auto kAll = std::numeric_limits<std::uint64_t>::max();
    const auto edge = fuzz::one_of(std::vector<std::uint64_t>{0, 1, 2, std::uint64_t{1} << 63, kAll - 1, kAll});
    const auto word = fuzz::mixed(fuzz::Arbitrary<std::uint64_t>::make(), edge, 0.6);
    const auto words = fuzz::vectors_of(word, 1, 16);
    const auto widths = fuzz::integers(0, 5);
    const auto shifts = fuzz::integers(0, 1100);

    return fuzz::Suite("fuzz: nimblecas.fixed_integer", 1000)
        .function("FixedInteger::add", arithmetic_law, widths, words, words, word)
        .function("FixedInteger::subtract", arithmetic_law, widths, words, words, word)
        .function("FixedInteger::subtract_product", arithmetic_law, widths, words, words, word)
        .function("FixedInteger::is_zero", bits_law, widths, words, shifts)
        .function("FixedInteger::leading_zeros", bits_law, widths, words, shifts)
        .function("FixedInteger::highest", bits_law, widths, words, shifts)
        .function("FixedInteger::part", bits_law, widths, words, shifts)
        .function("FixedInteger::words", bits_law, widths, words, shifts)
        .function("FixedInteger::add_shifted", passes_law, widths, words, words, shifts)
        .function("FixedInteger::subtract_shifted", passes_law, widths, words, words, shifts)
        .function("FixedInteger::upper_part", passes_law, widths, words, words, shifts)
        .function("FixedInteger::with_word_below", passes_law, widths, words, words, shifts)
        .function("FixedInteger::from_word", passes_law, widths, words, words, shifts)
        .function("FixedInteger::first_word", passes_law, widths, words, words, shifts)
        .function("FixedInteger::product_from", passes_law, widths, words, words, shifts)
        .function("FixedInteger::divided_by", division_law, widths, words, words, word)
        .function("FixedInteger::reciprocal_of", division_law, widths, words, words, word)
        .function("FixedInteger::divide_step", division_law, widths, words, words, word)
        .function("FixedInteger::montgomery_product", montgomery_law, widths, words, words, words)
        .function("FixedInteger::montgomery_inverse", montgomery_law, widths, words, words, words)
        .run();
}
