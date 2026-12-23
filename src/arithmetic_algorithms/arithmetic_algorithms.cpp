// Number systems, residues and addition chains.
// @author Olumuyiwa Oluwasanmi

module nimblecas.arithmetic_algorithms;

import std;
import nimblecas.core;
import nimblecas.bigint;

namespace nimblecas::arithmetic {

namespace {

using Bigs = std::vector<BigInt>;

auto small(const BigInt& n) -> std::int64_t {  // for |n| < 2^32
    const std::int64_t size = n.is_zero() ? 0 : std::int64_t{n.limbs().front()};
    return n.is_negative() ? -size : size;
}
// Quotient and remainder with 0 <= remainder < b, for b > 0.
auto floor_divide(const BigInt& a, const BigInt& b) -> std::pair<BigInt, BigInt> {
    auto [q, r] = a.divmod(b).value_or(std::pair<BigInt, BigInt>{});
    return r.is_negative() ? std::pair{q.subtract(BigInt::from_i64(1)), r.add(b)} : std::pair{std::move(q), std::move(r)};
}

}  // namespace

// ---- Number systems ------------------------------------------------------------------------------

auto to_balanced(const BigInt& n, std::int64_t base) -> Result<SignedDigits> {
    if (base < 3 || base % 2 == 0 || base > std::int64_t{1} << 31) {
        return make_error<SignedDigits>(MathError::domain_error);
    }
    const BigInt b = BigInt::from_i64(base);
    const BigInt half = BigInt::from_i64(base / 2);
    SignedDigits digits;
    for (BigInt rest = n; !rest.is_zero();) {
        // The digit d has rest + half = q b + (d + half).
        auto [q, r] = floor_divide(rest.add(half), b);
        digits.push_back(small(r) - base / 2);
        rest = std::move(q);
    }
    return digits;
}

auto to_negative_base(const BigInt& n, std::int64_t b) -> Result<SignedDigits> {
    if (b < 2 || b > std::int64_t{1} << 31) {
        return make_error<SignedDigits>(MathError::domain_error);
    }
    const BigInt base = BigInt::from_i64(b);
    SignedDigits digits;
    for (BigInt rest = n; !rest.is_zero();) {
        auto [q, r] = floor_divide(rest, base);
        digits.push_back(small(r));
        rest = q.negate();
    }
    return digits;
}

auto nonadjacent_form(const BigInt& n) -> SignedDigits {
    const BigInt two = BigInt::from_i64(2);
    const BigInt four = BigInt::from_i64(4);
    SignedDigits digits;
    for (BigInt rest = n; !rest.is_zero();) {
        // An odd number takes the digit that leaves a multiple of 4.
        const std::int64_t r = small(floor_divide(rest, four).second);
        const std::int64_t digit = r % 2 == 0 ? 0 : 2 - r;
        digits.push_back(digit);
        rest = floor_divide(rest.subtract(BigInt::from_i64(digit)), two).first;
    }
    return digits;
}

auto evaluate_digits(std::span<const std::int64_t> digits, const BigInt& base) -> BigInt {
    return std::ranges::fold_left(digits | std::views::reverse, BigInt{}, [&](const BigInt& sum, std::int64_t d) {
        return sum.multiply(base).add(BigInt::from_i64(d));
    });
}

auto to_mixed_radix(const BigInt& n, std::span<const BigInt> radices) -> Result<Bigs> {
    if (n.is_negative() || std::ranges::any_of(radices, [](const BigInt& r) { return r.sign() <= 0; })) {
        return make_error<Bigs>(MathError::domain_error);
    }
    Bigs digits;
    BigInt rest = n;
    for (const BigInt& radix : radices) {
        auto [q, r] = floor_divide(rest, radix);
        digits.push_back(std::move(r));
        rest = std::move(q);
    }
    return rest.is_zero() ? Result<Bigs>{std::move(digits)} : make_error<Bigs>(MathError::domain_error);
}

auto from_mixed_radix(std::span<const BigInt> digits, std::span<const BigInt> radices) -> Result<BigInt> {
    const auto fits = [](const BigInt& d, const BigInt& r) { return !d.is_negative() && d < r; };
    if (!std::ranges::equal(digits, radices, fits)) {
        return make_error<BigInt>(MathError::domain_error);
    }
    BigInt value;
    for (const auto& [d, r] : std::views::zip(digits, radices) | std::views::reverse) {
        value = value.multiply(r).add(d);
    }
    return value;
}

auto to_factorial_base(const BigInt& n) -> Result<std::vector<std::uint64_t>> {
    if (n.is_negative()) {
        return make_error<std::vector<std::uint64_t>>(MathError::domain_error);
    }
    std::vector<std::uint64_t> digits;
    BigInt rest = n;
    for (std::uint64_t radix = 2; !rest.is_zero(); ++radix) {
        auto [q, r] = floor_divide(rest, BigInt::from_u64(radix));
        digits.push_back(static_cast<std::uint64_t>(small(r)));
        rest = std::move(q);
    }
    return digits;
}
auto from_factorial_base(std::span<const std::uint64_t> digits) -> Result<BigInt> {
    BigInt value;
    for (std::size_t i = digits.size(); i-- > 0;) {
        if (digits[i] > i + 1) {
            return make_error<BigInt>(MathError::domain_error);
        }
        value = value.multiply(BigInt::from_u64(i + 2)).add(BigInt::from_u64(digits[i]));
    }
    return value;
}

auto to_fibonacci_base(const BigInt& n) -> Result<std::vector<std::size_t>> {
    if (n.is_negative()) {
        return make_error<std::vector<std::size_t>>(MathError::domain_error);
    }
    Bigs fibonacci{BigInt{}, BigInt::from_i64(1), BigInt::from_i64(1)};
    while (fibonacci.back() <= n) {
        fibonacci.push_back(fibonacci.back().add(fibonacci.at(fibonacci.size() - 2)));
    }
    std::vector<std::size_t> indices;
    BigInt rest = n;
    for (std::size_t k = fibonacci.size() - 1; k >= 2; --k) {
        if (fibonacci[k] <= rest) {
            rest = rest.subtract(fibonacci[k]);
            indices.push_back(k);
        }
    }
    return indices;
}

// ---- Residues ------------------------------------------------------------------------------------

auto residues_of(const BigInt& n, std::span<const BigInt> moduli) -> Result<Bigs> {
    if (std::ranges::any_of(moduli, [](const BigInt& m) { return m.sign() <= 0; })) {
        return make_error<Bigs>(MathError::domain_error);
    }
    return moduli | std::views::transform([&](const BigInt& m) { return floor_divide(n, m).second; }) | std::ranges::to<Bigs>();
}

namespace {

// The inverse of a modulo m > 0 by Euclid's algorithm; empty if they have a common factor.
auto inverse_modulo(const BigInt& a, const BigInt& m) -> std::optional<BigInt> {
    BigInt r = m;
    BigInt s = floor_divide(a, m).second;
    BigInt u;
    BigInt v = BigInt::from_i64(1);
    while (!s.is_zero()) {
        auto [q, rest] = floor_divide(r, s);
        r = std::exchange(s, std::move(rest));
        u = std::exchange(v, u.subtract(q.multiply(v)));
    }
    return r == BigInt::from_i64(1) ? std::optional{floor_divide(u, m).second} : std::nullopt;
}

}  // namespace

auto garner_digits(std::span<const BigInt> residues, std::span<const BigInt> moduli) -> Result<Bigs> {
    if (residues.size() != moduli.size() || std::ranges::any_of(moduli, [](const BigInt& m) { return m.sign() <= 0; })) {
        return make_error<Bigs>(MathError::domain_error);
    }
    Bigs digits;
    for (std::size_t j = 0; j < moduli.size(); ++j) {
        // Take the known digits away and divide by their radices, all modulo the new one.
        BigInt digit = residues[j];
        for (std::size_t i = 0; i < j; ++i) {
            const auto inverse = inverse_modulo(moduli[i], moduli[j]);
            if (!inverse) {
                return make_error<Bigs>(MathError::domain_error);
            }
            digit = floor_divide(digit.subtract(digits[i]).multiply(*inverse), moduli[j]).second;
        }
        digits.push_back(floor_divide(digit, moduli[j]).second);
    }
    return digits;
}

namespace {

// The upper and lower halves of a product of 64-bit numbers.
auto wide_product(std::uint64_t x, std::uint64_t y) -> std::pair<std::uint64_t, std::uint64_t> {
    constexpr std::uint64_t kLow = 0xFFFFFFFF;
    const std::uint64_t low = (x & kLow) * (y & kLow);
    const std::uint64_t one = (x >> 32) * (y & kLow) + (low >> 32);
    const std::uint64_t other = (x & kLow) * (y >> 32) + (one & kLow);
    return {(x >> 32) * (y >> 32) + (one >> 32) + (other >> 32), x * y};
}

}  // namespace

Montgomery::Montgomery(std::uint64_t m) : m_(m) {
    // Each step of Newton's iteration doubles the number of right bits of 1/m modulo 2^64.
    std::uint64_t inverse = m;
    for (int i = 0; i < 5; ++i) {
        inverse *= 2 - m * inverse;
    }
    inverse_ = ~inverse + 1;
    square_ = 1 % m;
    for (int i = 0; i < 128; ++i) {
        square_ = 2 * square_ % m;
    }
}
auto Montgomery::make(std::uint64_t m) -> Result<Montgomery> {
    return m % 2 == 0 || m > std::uint64_t{1} << 63 ? make_error<Montgomery>(MathError::domain_error)
                                                    : Result<Montgomery>{Montgomery{m}};
}
auto Montgomery::multiply(std::uint64_t x, std::uint64_t y) const -> std::uint64_t {
    const auto [high, low] = wide_product(x, y);
    // A multiple of m makes the lower half zero; it carries unless it was zero before.
    const std::uint64_t sum = high + wide_product(low * inverse_, m_).first + (low != 0 ? 1 : 0);
    return sum >= m_ ? sum - m_ : sum;
}
auto Montgomery::power(std::uint64_t base, std::uint64_t exponent) const -> std::uint64_t {
    std::uint64_t square = encode(base);
    std::uint64_t out = encode(1);
    for (; exponent != 0; exponent >>= 1) {
        out = (exponent & 1) != 0 ? multiply(out, square) : out;
        square = multiply(square, square);
    }
    return decode(out);
}

// ---- Addition chains ------------------------------------------------------------------------------

auto is_addition_chain(std::span<const std::uint64_t> chain) -> bool {
    if (chain.empty() || chain.front() != 1) {
        return false;
    }
    std::set<std::uint64_t> seen{1};
    std::uint64_t last = 1;
    for (const std::uint64_t n : chain | std::views::drop(1)) {
        if (n <= last || std::ranges::none_of(seen, [&](std::uint64_t a) { return a < n && seen.contains(n - a); })) {
            return false;
        }
        seen.insert(n);
        last = n;
    }
    return true;
}

auto binary_chain(std::uint64_t n) -> Result<AdditionChain> { return windowed_chain(n, 1); }

auto windowed_chain(std::uint64_t n, unsigned bits) -> Result<AdditionChain> {
    if (n == 0 || bits < 1 || bits > 8) {
        return make_error<AdditionChain>(MathError::domain_error);
    }
    // From the top: double for each bit, and add an odd number at the last one of a group of bits
    // that begins and ends with a one. The sums and doubles are collected in a set, since the first
    // of them may be among the small numbers already.
    struct Group {
        std::uint64_t value;
        int end;  // the place of its last bit
    };
    std::vector<Group> groups;
    for (int top = std::bit_width(n) - 1; top >= 0;) {
        if ((n >> top & 1) == 0) {
            --top;
            continue;
        }
        const int width = std::min(top + 1, static_cast<int>(bits));
        const std::uint64_t window = n >> (top + 1 - width) & ((std::uint64_t{1} << width) - 1);
        const int zeros = std::countr_zero(window);
        groups.push_back({.value = window >> zeros, .end = top + 1 - width + zeros});
        top -= width;
    }
    std::set<std::uint64_t> chain{1};
    const std::uint64_t greatest = std::ranges::max(groups, {}, &Group::value).value;
    if (greatest > 1) {
        chain.insert(2);
        for (std::uint64_t odd = 3; odd <= greatest; odd += 2) {
            chain.insert(odd);
        }
    }
    std::uint64_t power = groups.front().value;
    int place = groups.front().end;
    for (const Group& g : groups | std::views::drop(1)) {
        for (; place > g.end; --place) {
            chain.insert(power *= 2);
        }
        chain.insert(power += g.value);
    }
    for (; place > 0; --place) {
        chain.insert(power *= 2);
    }
    return chain | std::ranges::to<AdditionChain>();
}

auto power_tree_chain(std::uint64_t n) -> Result<AdditionChain> {
    if (n == 0 || n > std::uint64_t{1} << 22) {
        return make_error<AdditionChain>(n == 0 ? MathError::domain_error : MathError::overflow);
    }
    // Numbers above n have only greater ones below them and are left out.
    std::vector<std::uint64_t> above(n + 1);
    above[1] = 1;
    const auto path = [&](std::uint64_t at) {
        AdditionChain chain{at};
        for (; at != 1; chain.push_back(at)) {
            at = above[at];
        }
        std::ranges::reverse(chain);
        return chain;
    };
    for (AdditionChain level{1}; above[n] == 0;) {
        AdditionChain next;
        for (const std::uint64_t node : level) {
            for (const std::uint64_t step : path(node)) {
                if (const std::uint64_t sum = node + step; sum <= n && above[sum] == 0) {
                    above[sum] = node;
                    next.push_back(sum);
                }
            }
        }
        level = std::move(next);
    }
    return path(n);
}

namespace {

class ChainSearch {
public:
    ChainSearch(std::uint64_t n, std::size_t budget) : goal_(n), budget_(budget) {}
    auto run(AdditionChain best) -> Result<AdditionChain> {
        // Each step at most doubles.
        for (auto steps = static_cast<std::size_t>(std::bit_width(goal_ - 1)); steps + 1 < best.size(); ++steps) {
            if (extend(steps)) {
                return chain_;
            }
            if (budget_ == 0) {
                return make_error<AdditionChain>(MathError::not_converged);
            }
        }
        return best;
    }

private:
    auto extend(std::size_t steps) -> bool {
        const std::uint64_t last = chain_.back();
        if (last == goal_) {
            return true;
        }
        if (steps == 0 || last < ((goal_ - 1) >> steps) + 1) {
            return false;
        }
        std::set<std::uint64_t, std::greater<>> sums;
        for (std::size_t i = chain_.size(); i-- > 0 && 2 * chain_[i] > last;) {
            for (std::size_t j = 0; j <= i; ++j) {
                if (const std::uint64_t sum = chain_[i] + chain_[j]; sum > last && sum <= goal_) {
                    sums.insert(sum);
                }
            }
        }
        for (const std::uint64_t sum : sums) {
            if (budget_ == 0 || --budget_ == 0) {
                return false;
            }
            chain_.push_back(sum);
            if (extend(steps - 1)) {
                return true;
            }
            chain_.pop_back();
        }
        return false;
    }

    std::uint64_t goal_;
    std::size_t budget_;
    AdditionChain chain_{1};
};

}  // namespace

auto optimal_chain(std::uint64_t n, std::size_t budget) -> Result<AdditionChain> {
    if (n > std::uint64_t{1} << 62) {
        return make_error<AdditionChain>(MathError::overflow);
    }
    return binary_chain(n).and_then([&](AdditionChain chain) { return ChainSearch(n, budget).run(std::move(chain)); });
}

}  // namespace nimblecas::arithmetic
