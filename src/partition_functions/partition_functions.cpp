// Implementation of nimblecas.partition_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.partition_functions;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigcombinatorics;

namespace nimblecas {
namespace {

constexpr std::int64_t kMostParts = 10'000;
constexpr std::int64_t kMostPaths = 2000;
constexpr std::int64_t kMostSide = 200;

auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto refusal(std::int64_t n, std::int64_t most) -> std::optional<MathError> {
    return n < 0 ? std::optional{MathError::domain_error} : n > most ? std::optional{MathError::not_implemented} : std::nullopt;
}
auto refused(MathError e) -> Result<BigInt> { return make_error<BigInt>(e); }
auto last(const std::vector<BigInt>& v) -> BigInt { return v.back(); }

auto unit(std::int64_t n) -> std::vector<BigInt> {
    std::vector<BigInt> out(static_cast<std::size_t>(n) + 1);
    out.front() = big(1);
    return out;
}
// The product with 1 / (1 - x^part), and with 1 + sign x^part.
auto any_number_of(std::vector<BigInt>& series, std::int64_t part) -> void {
    for (auto&& [low, high] : std::views::zip(series, series | std::views::drop(part))) {
        high = high + low;
    }
}
auto at_most_one(std::vector<BigInt>& series, std::int64_t part, bool minus = false) -> void {
    // From the end, so that the lower coefficient is the old one.
    const auto count = std::ssize(series) - part;
    if (count <= 0) {
        return;
    }
    for (auto&& [high, low] : std::views::zip(series | std::views::reverse, series | std::views::take(count) | std::views::reverse)) {
        high = minus ? high - low : high + low;
    }
}

auto allowed(PartitionRule rule, std::int64_t part) -> bool {
    switch (rule) {
        case PartitionRule::odd:
        case PartitionRule::distinct_odd: return part % 2 == 1;
        case PartitionRule::one_or_four_mod_5: return part % 5 == 1 || part % 5 == 4;
        case PartitionRule::one_or_five_mod_6: return part % 6 == 1 || part % 6 == 5;
        default: return true;
    }
}
// Partitions whose parts differ by at least 2: x^(k^2) over (1 - x) .. (1 - x^k) for k parts.
auto differ_by_two(std::int64_t n) -> BigInt {
    std::vector<BigInt> series = unit(n);
    BigInt sum = n == 0 ? big(1) : BigInt{};
    for (std::int64_t k = 1; k * k <= n; ++k) {
        any_number_of(series, k);
        sum = sum + *std::ranges::next(series.begin(), n - k * k);
    }
    return sum;
}
// f(part) counts by the largest part: f(m, total) for the largest part m needs the next one at most m - 3, or m - 4
// when both would be multiples of 3 with the difference 3.
auto differ_by_three(std::int64_t n) -> BigInt {
    // below[m] = partitions with all parts <= m, as series in the total.
    std::vector<std::vector<BigInt>> below(6, unit(n));  // of m - 6, .., m - 1, for m = 1
    for (std::int64_t m = 1; m <= n; ++m) {
        const std::vector<BigInt>& rest = m % 3 == 0 ? *std::ranges::next(below.begin(), 2) : *std::ranges::next(below.begin(), 3);
        std::vector<BigInt> now = below.back();
        for (auto&& [high, low] : std::views::zip(now | std::views::drop(m), rest)) {
            high = high + low;
        }
        below.erase(below.begin());
        below.push_back(std::move(now));
    }
    return last(below.back());
}

auto quotient(const BigInt& top, const BigInt& bottom) -> Result<BigInt> {
    return top.divmod(bottom).and_then([](const auto& p) { return p.second.is_zero() ? Result<BigInt>{p.first} : make_error<BigInt>(MathError::inexact); });
}
// A product of small fractions, which is a whole number.
class Fraction {
public:
    auto times(std::int64_t top, std::int64_t bottom) -> void {
        const std::int64_t shared = std::gcd(top, bottom);
        top_ = top_ * big(top / shared);
        bottom_ = bottom_ * big(bottom / shared);
    }
    [[nodiscard]] auto whole() const -> Result<BigInt> { return quotient(top_, bottom_); }

private:
    BigInt top_ = BigInt::from_i64(1);
    BigInt bottom_ = BigInt::from_i64(1);
};

}  // namespace

auto restricted_partitions(PartitionRule rule, std::int64_t n) -> Result<BigInt> {
    if (const auto e = refusal(n, kMostParts)) {
        return refused(*e);
    }
    switch (rule) {
        case PartitionRule::any: return partition_count(n);
        case PartitionRule::differ_by_two: return differ_by_two(n);
        case PartitionRule::differ_by_three: return n > kMostPaths ? refused(MathError::not_implemented) : Result<BigInt>{differ_by_three(n)};
        case PartitionRule::distinct:
        case PartitionRule::odd:
        case PartitionRule::distinct_odd:
        case PartitionRule::one_or_four_mod_5:
        case PartitionRule::one_or_five_mod_6: break;
        default: return refused(MathError::domain_error);
    }
    std::vector<BigInt> series = unit(n);
    for (std::int64_t part = 1; part <= n; ++part) {
        if (!allowed(rule, part)) {
            continue;
        }
        if (rule == PartitionRule::distinct || rule == PartitionRule::distinct_odd) {
            at_most_one(series, part);
        } else {
            any_number_of(series, part);
        }
    }
    return last(series);
}
auto partitions_at_most(std::int64_t k, std::int64_t n) -> Result<BigInt> {
    if (k < 0) {
        return refused(MathError::domain_error);
    }
    if (const auto e = refusal(n, kMostParts)) {
        return refused(*e);
    }
    std::vector<BigInt> series = unit(n);
    for (std::int64_t part = 1; part <= std::min(k, n); ++part) {
        any_number_of(series, part);
    }
    return last(series);
}
auto partitions_in_box(std::int64_t k, std::int64_t m, std::int64_t n) -> Result<BigInt> {
    if (k < 0 || m < 0) {
        return refused(MathError::domain_error);
    }
    if (const auto e = refusal(n, kMostParts)) {
        return refused(*e);
    }
    // The coefficient of x^n in prod (1 - x^(m + j)) / (1 - x^j), j <= k.
    std::vector<BigInt> series = unit(n);
    for (std::int64_t j = 1; j <= std::min(k, n); ++j) {
        any_number_of(series, j);
        if (m <= n - j) {
            at_most_one(series, m + j, true);
        }
    }
    return last(series);
}
auto composition_count(std::int64_t n) -> Result<BigInt> {
    if (const auto e = refusal(n, kMostParts)) {
        return refused(*e);
    }
    return n == 0 ? big(1) : big(2).pow(static_cast<std::uint64_t>(n - 1));
}
auto composition_count(std::int64_t n, std::int64_t k) -> Result<BigInt> {
    if (k < 0) {
        return refused(MathError::domain_error);
    }
    if (const auto e = refusal(n, kMostParts)) {
        return refused(*e);
    }
    return n == 0 || k == 0 ? big(n == k ? 1 : 0) : k > n ? BigInt{} : binomial(n - 1, k - 1);
}

auto plane_partitions(std::int64_t n) -> Result<BigInt> {
    if (const auto e = refusal(n, kMostPaths)) {
        return refused(*e);
    }
    // n pp(n) = sum over j of pp(n - j) sigma_2(j).
    std::vector<std::int64_t> sigma(static_cast<std::size_t>(n) + 1);
    for (std::int64_t d = 1; d <= n; ++d) {
        for (std::int64_t& v : sigma | std::views::drop(d) | std::views::stride(d)) {
            v += d * d;
        }
    }
    std::vector<BigInt> out{big(1)};
    for (std::int64_t k = 1; k <= n; ++k) {
        BigInt sum;
        for (const auto& [s, p] : std::views::zip(sigma | std::views::drop(1), out | std::views::reverse)) {
            sum = sum + p * big(s);
        }
        const auto value = quotient(sum, big(k));
        if (!value) {
            return value;
        }
        out.push_back(*value);
    }
    return last(out);
}
auto boxed_plane_partitions(std::int64_t r, std::int64_t s, std::int64_t t) -> Result<BigInt> {
    if (const auto e = refusal(std::min({r, s, t}), kMostSide)) {
        return refused(*e);
    }
    if (std::max({r, s, t}) > kMostSide) {
        return refused(MathError::not_implemented);
    }
    // prod over h = 1 .. r and j = 1 .. s of (h + j + t - 1) / (h + j - 1), the smallest two sides first.
    std::array sides{r, s, t};
    std::ranges::sort(sides);
    const auto [a, b, c] = sides;
    Fraction f;
    for (std::int64_t h = 1; h <= a; ++h) {
        for (std::int64_t j = 1; j <= b; ++j) {
            f.times(h + j + c - 1, h + j - 1);
        }
    }
    return f.whole();
}
auto symmetric_plane_partitions(std::int64_t r, std::int64_t t) -> Result<BigInt> {
    if (const auto e = refusal(std::min(r, t), kMostSide)) {
        return refused(*e);
    }
    if (std::max(r, t) > kMostSide) {
        return refused(MathError::not_implemented);
    }
    Fraction f;
    for (std::int64_t h = 1; h <= r; ++h) {
        f.times(2 * h + t - 1, 2 * h - 1);
        for (std::int64_t j = h + 1; j <= r; ++j) {
            f.times(h + j + t - 1, h + j - 1);
        }
    }
    return f.whole();
}
auto cyclic_plane_partitions(std::int64_t r) -> Result<BigInt> {
    if (const auto e = refusal(r, kMostSide)) {
        return refused(*e);
    }
    // The product formula with the products over j collected.
    Fraction f;
    for (std::int64_t h = 1; h <= r; ++h) {
        f.times(3 * h - 1, 3 * h - 2);
        for (std::int64_t j = h; j <= r; ++j) {
            f.times(h + j + r - 1, 2 * h + j - 1);
        }
    }
    return f.whole();
}
auto totally_symmetric_plane_partitions(std::int64_t r) -> Result<BigInt> {
    if (const auto e = refusal(r, kMostSide)) {
        return refused(*e);
    }
    Fraction f;
    for (std::int64_t i = 1; i <= r; ++i) {
        for (std::int64_t j = i; j <= r; ++j) {
            f.times(i + j + r - 1, i + 2 * j - 2);
        }
    }
    return f.whole();
}
auto descending_plane_partitions(std::int64_t r) -> Result<BigInt> {
    if (const auto e = refusal(r, kMostSide)) {
        return refused(*e);
    }
    // prod over j = 0 .. r - 1 of (3 j + 1)! / (r + j)!.
    BigInt top = big(1);
    BigInt bottom = big(1);
    for (std::int64_t j = 0; j < r; ++j) {
        const auto a = factorial(3 * j + 1);
        const auto b = factorial(r + j);
        if (!a || !b) {
            return refused(MathError::not_implemented);
        }
        top = top * *a;
        bottom = bottom * *b;
    }
    return quotient(top, bottom);
}

auto delannoy_number(std::int64_t m, std::int64_t n) -> Result<BigInt> {
    if (const auto e = refusal(std::min(m, n), kMostPaths)) {
        return refused(*e);
    }
    if (std::max(m, n) > kMostPaths) {
        return refused(MathError::not_implemented);
    }
    // sum over k of C(m, k) C(n, k) 2^k.
    BigInt term = big(1);
    BigInt sum;
    for (std::int64_t k = 0; k <= std::min(m, n); ++k) {
        sum = sum + term;
        const auto next = quotient(term * big(2 * (m - k) * (n - k)), big((k + 1) * (k + 1)));
        if (!next) {
            // C(m, k) C(n, k) 2^k is whole.
            return next;
        }
        term = *next;
    }
    return sum;
}
auto motzkin_number(std::int64_t n) -> Result<BigInt> {
    if (const auto e = refusal(n, kMostPaths)) {
        return refused(*e);
    }
    // (k + 2) M_k = (2 k + 1) M_(k-1) + 3 (k - 1) M_(k-2).
    BigInt before = big(1);
    BigInt now = big(1);
    for (std::int64_t k = 2; k <= n; ++k) {
        const auto next = quotient(now * big(2 * k + 1) + before * big(3 * (k - 1)), big(k + 2));
        if (!next) {
            return next;
        }
        before = std::exchange(now, *next);
    }
    return now;
}
auto narayana_number(std::int64_t n, std::int64_t k) -> Result<BigInt> {
    if (const auto e = refusal(std::min(n, k), kMostPaths)) {
        return refused(*e);
    }
    if (n > kMostPaths) {
        return refused(MathError::not_implemented);
    }
    if (n == 0 || k == 0 || k > n) {
        return big(n == 0 && k == 0 ? 1 : 0);
    }
    return binomial(n, k).and_then([&](const BigInt& a) { return binomial(n, k - 1).and_then([&](const BigInt& b) { return quotient(a * b, big(n)); }); });
}
auto schroeder_number(std::int64_t n) -> Result<BigInt> {
    if (const auto e = refusal(n, kMostPaths)) {
        return refused(*e);
    }
    // (k + 1) r_k = 3 (2 k - 1) r_(k-1) - (k - 2) r_(k-2).
    BigInt before = big(1);
    BigInt now = big(n == 0 ? 1 : 2);
    for (std::int64_t k = 2; k <= n; ++k) {
        const auto next = quotient(now * big(3 * (2 * k - 1)) - before * big(k - 2), big(k + 1));
        if (!next) {
            return next;
        }
        before = std::exchange(now, *next);
    }
    return now;
}

}  // namespace nimblecas
