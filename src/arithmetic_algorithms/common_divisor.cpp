// Greatest common divisors of long numbers.
// @author Olumuyiwa Oluwasanmi

module nimblecas.arithmetic_algorithms;

import std;
import nimblecas.core;
import nimblecas.bigint;

namespace nimblecas::arithmetic {

namespace {

using Limbs = std::vector<std::uint32_t>;  // without zeros at the top

auto trim(Limbs& a) -> void {
    while (!a.empty() && a.back() == 0) {
        a.pop_back();
    }
}
auto less(const Limbs& a, const Limbs& b) -> bool {
    return a.size() != b.size() ? a.size() < b.size() : std::ranges::lexicographical_compare(a | std::views::reverse, b | std::views::reverse);
}
// The number of zeros at the lower end of a number that is not 0.
auto low_zeros(const Limbs& a) -> std::size_t {
    const auto word = std::ranges::find_if(a, [](std::uint32_t w) { return w != 0; });
    return 32 * static_cast<std::size_t>(word - a.begin()) + static_cast<std::size_t>(std::countr_zero(*word));
}
auto shift_down(Limbs& a, std::size_t bits) -> void {
    a.erase(a.begin(), a.begin() + static_cast<std::ptrdiff_t>(bits / 32));
    std::uint64_t carry = 0;
    for (std::uint32_t& w : a | std::views::reverse) {
        carry = carry << 32 | w;
        w = static_cast<std::uint32_t>(carry >> bits % 32);
    }
    trim(a);
}
auto shift_up(Limbs& a, std::size_t bits) -> void {
    std::uint64_t carry = 0;
    for (std::uint32_t& w : a) {
        carry |= std::uint64_t{w} << bits % 32;
        w = static_cast<std::uint32_t>(carry);
        carry >>= 32;
    }
    a.push_back(static_cast<std::uint32_t>(carry));
    a.insert(a.begin(), bits / 32, 0);
    trim(a);
}
// a -= b, for b <= a.
auto take(Limbs& a, const Limbs& b) -> void {
    std::uint64_t borrow = 0;
    for (std::size_t i = 0; i < a.size() && (i < b.size() || borrow != 0); ++i) {
        const std::uint64_t difference = std::uint64_t{a[i]} - (i < b.size() ? b[i] : 0) - borrow;
        a[i] = static_cast<std::uint32_t>(difference);
        borrow = difference >> 63;
    }
    trim(a);
}

auto size_in_bits(const Limbs& a) -> std::size_t {
    return a.empty() ? 0 : 32 * a.size() - static_cast<std::size_t>(std::countl_zero(a.back()));
}
// The bits of a from place `from` on; fewer than 63 are there.
auto bits_from(const Limbs& a, std::size_t from) -> std::int64_t {
    std::uint64_t out = 0;
    for (std::size_t i = from / 32; i < a.size(); ++i) {
        const auto place = static_cast<int>(32 * i) - static_cast<int>(from);
        out |= place < 0 ? std::uint64_t{a[i]} >> -place : std::uint64_t{a[i]} << place;
    }
    return static_cast<std::int64_t>(out);
}
// p a + q b, which is not negative; |p| and |q| are below 2^30.
auto combined(const Limbs& a, std::int64_t p, const Limbs& b, std::int64_t q) -> Limbs {
    Limbs out;
    std::int64_t carry = 0;
    for (std::size_t i = 0; i < std::max(a.size(), b.size()); ++i) {
        carry += p * (i < a.size() ? a[i] : 0) + q * (i < b.size() ? b[i] : 0);
        out.push_back(static_cast<std::uint32_t>(carry));
        carry >>= 32;
    }
    out.push_back(static_cast<std::uint32_t>(carry));
    trim(out);
    return out;
}

}  // namespace

auto binary_gcd(const BigInt& a, const BigInt& b) -> BigInt {
    if (a.is_zero() || b.is_zero()) {
        return a.is_zero() ? b.abs() : a.abs();
    }
    Limbs x = a.limbs();
    Limbs y = b.limbs();
    const std::size_t twos = std::min(low_zeros(x), low_zeros(y));
    shift_down(x, low_zeros(x));
    shift_down(y, low_zeros(y));
    while (x != y) {  // both are odd
        if (less(x, y)) {
            std::swap(x, y);
        }
        take(x, y);
        shift_down(x, low_zeros(x));
    }
    shift_up(x, twos);
    return BigInt::from_limbs(std::move(x));
}

auto lehmer_gcd(const BigInt& a, const BigInt& b) -> BigInt {
    Limbs x = a.limbs();
    Limbs y = b.limbs();
    if (less(x, y)) {
        std::swap(x, y);
    }
    constexpr std::int64_t kMost = std::int64_t{1} << 30;
    while (!y.empty()) {
        // x and y are between u and u + 1, v and v + 1 in units of 2^from. A quotient is right if the
        // extreme values agree on it. The rows are (x, y) in terms of the numbers at the start.
        const std::size_t bits = size_in_bits(x);
        const std::size_t from = bits < 62 ? 0 : bits - 62;
        std::int64_t u = bits_from(x, from);
        std::int64_t v = bits_from(y, from);
        std::array<std::int64_t, 2> first{1, 0};
        std::array<std::int64_t, 2> second{0, 1};
        while (v + second[0] > 0 && v + second[1] > 0) {
            const std::int64_t quotient = (u + first[0]) / (v + second[0]);
            if (quotient != (u + first[1]) / (v + second[1]) || quotient >= kMost) {
                break;
            }
            const std::array next{first[0] - quotient * second[0], first[1] - quotient * second[1]};
            if (std::max(std::abs(next[0]), std::abs(next[1])) >= kMost) {
                break;
            }
            first = std::exchange(second, next);
            u = std::exchange(v, u - quotient * v);
        }
        if (second[0] == 0) {  // not even one step is certain: a long division
            const BigInt rest = BigInt::from_limbs(x).mod(BigInt::from_limbs(y)).value_or(BigInt{});
            x = std::exchange(y, rest.limbs());
        } else {
            Limbs next = combined(x, first[0], y, first[1]);
            y = combined(x, second[0], y, second[1]);
            x = std::move(next);
        }
    }
    return BigInt::from_limbs(std::move(x));
}

}  // namespace nimblecas::arithmetic
