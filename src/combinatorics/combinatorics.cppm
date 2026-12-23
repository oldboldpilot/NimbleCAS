// NimbleCAS combinatorics and integer sequences (ROADMAP 7.18).
// @author Olumuyiwa Oluwasanmi
//
// Exact, overflow-checked counting functions over int64, plus Bernoulli numbers as
// exact reduced Rationals. Following the rest of the engine, arithmetic is exact and
// overflow-checked (Rule 32): when an int64 result would exceed the representable range
// the operation returns MathError::overflow rather than silently wrapping, and a
// mathematically undefined argument (e.g. a negative factorial) returns
// MathError::domain_error. No exceptions are thrown; every fallible entry point returns
// Result.
//
// The integer routines are written to keep intermediate magnitudes as small as the exact
// answer allows: binomial and catalan interleave a division after every multiplication
// so the running value is always an exact integer, which both avoids spurious overflow
// and keeps every step within int64 whenever the final answer is.
//
// Bernoulli numbers are computed with the Akiyama-Tanigawa algorithm over exact
// Rational. That recurrence natively yields the "second" Bernoulli numbers with
// B_1 = +1/2; every other B_n is convention-independent. We adopt the more common
// "first" convention B_1 = -1/2 by flipping the sign of that single value (see
// bernoulli_int64()).

export module nimblecas.combinatorics;

import std;
import nimblecas.core;
import nimblecas.ratpoly;

export namespace nimblecas {

// --- Integer sequences (all overflow-checked, exact int64) ------------------

// n! for n >= 0. Fails with domain_error for n < 0 and overflow for n > 20
// (21! exceeds INT64_MAX).
[[nodiscard]] auto factorial_int64(std::int64_t n) -> Result<std::int64_t>;

// The binomial coefficient C(n, k) = n! / (k! (n-k)!). Returns 0 when k < 0 or k > n
// (the conventional empty count); fails with domain_error for n < 0 and overflow if the
// exact value exceeds INT64_MAX. Uses the multiplicative formula with a division after
// every multiplication, so the running value never exceeds the final answer.
[[nodiscard]] auto binomial_int64(std::int64_t n, std::int64_t k) -> Result<std::int64_t>;

// The number of ordered k-arrangements of n items, P(n, k) = n! / (n-k)! (the falling
// factorial n (n-1) ... (n-k+1)). Returns 0 when k < 0 or k > n; domain_error for
// n < 0; overflow if the exact value exceeds INT64_MAX.
[[nodiscard]] auto permutations(std::int64_t n, std::int64_t k) -> Result<std::int64_t>;

// The n-th Catalan number C_n = C(2n, n) / (n + 1). domain_error for n < 0; overflow
// once the value exceeds INT64_MAX (n >= 36).
[[nodiscard]] auto catalan_int64(std::int64_t n) -> Result<std::int64_t>;

// The n-th Fibonacci number (F_0 = 0, F_1 = 1), computed iteratively. domain_error for
// n < 0; overflow once the value exceeds INT64_MAX (n >= 93).
[[nodiscard]] auto fibonacci_int64(std::int64_t n) -> Result<std::int64_t>;

// Stirling number of the second kind S(n, k): the number of ways to partition a set of
// n labelled elements into k non-empty unlabelled subsets. Returns 0 when k > n;
// domain_error for n < 0 or k < 0; overflow if the value exceeds INT64_MAX.
[[nodiscard]] auto stirling_second_int64(std::int64_t n, std::int64_t k) -> Result<std::int64_t>;

// Unsigned Stirling number of the first kind c(n, k): the number of permutations of n
// elements having exactly k disjoint cycles. Returns 0 when k > n; domain_error for
// n < 0 or k < 0; overflow if the value exceeds INT64_MAX.
[[nodiscard]] auto stirling_first_int64(std::int64_t n, std::int64_t k) -> Result<std::int64_t>;

// The n-th Bernoulli number as an exact reduced fraction, using the convention
// B_1 = -1/2 (so B_0 = 1, B_1 = -1/2, B_2 = 1/6, and B_{2k+1} = 0 for k >= 1).
// domain_error for n < 0; overflow if any intermediate Rational exceeds int64.
[[nodiscard]] auto bernoulli_int64(std::int64_t n) -> Result<Rational>;

// The n-th harmonic number H_n = sum_{k=1}^n 1/k as an exact reduced Rational (H_0 = 0).
// domain_error for n < 0; overflow if the exact reduced fraction leaves int64 — the
// denominator grows like lcm(1..n), so this happens well before n = 50.
[[nodiscard]] auto harmonic(std::int64_t n) -> Result<Rational>;

// The generalized harmonic number H_{n,r} = sum_{k=1}^n 1/k^r as an exact reduced Rational
// (H_{0,r} = 0). Requires n >= 0 and r >= 1, else domain_error; overflow if any k^r or the
// running reduced fraction leaves int64.
[[nodiscard]] auto generalized_harmonic(std::int64_t n, std::int64_t r) -> Result<Rational>;

}  // namespace nimblecas

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas {
namespace {

[[nodiscard]] auto add_ov(std::int64_t a, std::int64_t b, std::int64_t& out) -> bool {
    return __builtin_add_overflow(a, b, &out);
}
[[nodiscard]] auto mul_ov(std::int64_t a, std::int64_t b, std::int64_t& out) -> bool {
    return __builtin_mul_overflow(a, b, &out);
}

// From this n on, S(n, k) and c(n, k) with 1 < k < n - 1 are past int64: both are log-concave
// in k, so they are at least the smaller of their values at k = 2 (2^(n-1) - 1) and at
// k = n - 2 (about n^4 / 8). The threshold also bounds the work of the recurrence.
constexpr std::int64_t kStirlingLimit = std::int64_t{1} << 17;

// The recurrence T(i, j) = T(i-1, j-1) + weight(i, j) T(i-1, j), for 0 <= k <= n. Only the
// entries T(n, k) is built from are formed: j >= k - (n - i). None of them exceeds T(n, k),
// so an overflow here means the answer itself does not fit.
template <class Weight>
[[nodiscard]] auto banded(std::int64_t n, std::int64_t k, Weight weight) -> Result<std::int64_t> {
    std::vector<std::int64_t> row(static_cast<std::size_t>(k) + 1, 0);
    row.front() = 1;  // T(0, 0)
    for (std::int64_t i = 1; i <= n; ++i) {
        const std::int64_t bottom = std::max<std::int64_t>(1, k - (n - i));
        for (std::int64_t j = std::min(i, k); j >= bottom; --j) {
            const auto here = row.begin() + static_cast<std::ptrdiff_t>(j);
            const std::int64_t left = *std::prev(here);
            std::int64_t term = 0;
            if (mul_ov(weight(i, j), *here, term) || add_ov(term, left, *here)) {
                return make_error<std::int64_t>(MathError::overflow);
            }
        }
        row.front() = 0;  // T(i, 0) = 0 for i >= 1
    }
    return row.back();
}

// The cases of either kind that need no recurrence, or none that could be run.
[[nodiscard]] auto stirling_shortcut(std::int64_t n, std::int64_t k)
    -> std::optional<Result<std::int64_t>> {
    if (n < 0 || k < 0) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    if (k > n) {
        return Result<std::int64_t>{0};
    }
    if (k == n) {
        return Result<std::int64_t>{1};
    }
    if (k == 0) {
        return Result<std::int64_t>{0};
    }
    if (k == n - 1) {
        return binomial_int64(n, 2);
    }
    return std::nullopt;
}

}  // namespace

auto factorial_int64(std::int64_t n) -> Result<std::int64_t> {
    if (n < 0) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    std::int64_t result = 1;
    for (std::int64_t i = 2; i <= n; ++i) {
        if (mul_ov(result, i, result)) {
            return make_error<std::int64_t>(MathError::overflow);
        }
    }
    return result;
}

auto binomial_int64(std::int64_t n, std::int64_t k) -> Result<std::int64_t> {
    if (n < 0) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    if (k < 0 || k > n) {
        return std::int64_t{0};
    }
    // C(n, k) == C(n, n-k); pick the smaller upper index to minimise the loop count.
    if (k > n - k) {
        k = n - k;
    }
    // Running value P_i = C(n-k+i, i) is an exact integer at every step, so the divide
    // is exact and the value never exceeds the final C(n, k).
    std::int64_t result = 1;
    for (std::int64_t i = 1; i <= k; ++i) {
        // The running value C(n-k+i, i) fits int64 whenever the final answer does, but the
        // pre-division product result*(n-k+i) can exceed int64 first (e.g. C(62,31)), so
        // form it in __int128 and divide exactly (divisible by i) before the range check.
        const __int128 wide = static_cast<__int128>(result) * (n - k + i) / i;
        if (wide > static_cast<__int128>(std::numeric_limits<std::int64_t>::max())) {
            return make_error<std::int64_t>(MathError::overflow);
        }
        result = static_cast<std::int64_t>(wide);
    }
    return result;
}

auto permutations(std::int64_t n, std::int64_t k) -> Result<std::int64_t> {
    if (n < 0) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    if (k < 0 || k > n) {
        return std::int64_t{0};
    }
    // Falling factorial n (n-1) ... (n-k+1): exactly k descending factors.
    std::int64_t result = 1;
    for (std::int64_t i = 0; i < k; ++i) {
        if (mul_ov(result, n - i, result)) {
            return make_error<std::int64_t>(MathError::overflow);
        }
    }
    return result;
}

auto catalan_int64(std::int64_t n) -> Result<std::int64_t> {
    if (n < 0) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    // C_i = C_{i-1} * 2 * (2i - 1) / (i + 1); each C_i is an exact integer, so the
    // division is exact and the running value tracks the Catalan numbers themselves
    // rather than the much larger central binomial coefficient C(2n, n).
    std::int64_t result = 1;  // C_0
    for (std::int64_t i = 1; i <= n; ++i) {
        // C_{i-1} * 2 * (2i-1) can exceed int64 before the exact division by (i+1) even
        // when C_i fits, so form the product in __int128 and range-check the quotient.
        const __int128 wide = static_cast<__int128>(result) * 2 * (2 * i - 1) / (i + 1);
        if (wide > static_cast<__int128>(std::numeric_limits<std::int64_t>::max())) {
            return make_error<std::int64_t>(MathError::overflow);
        }
        result = static_cast<std::int64_t>(wide);
    }
    return result;
}

auto fibonacci_int64(std::int64_t n) -> Result<std::int64_t> {
    if (n < 0) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    if (n == 0) {
        return std::int64_t{0};
    }
    std::int64_t prev = 0;  // F_0
    std::int64_t curr = 1;  // F_1
    for (std::int64_t i = 2; i <= n; ++i) {
        std::int64_t next = 0;
        if (add_ov(prev, curr, next)) {
            return make_error<std::int64_t>(MathError::overflow);
        }
        prev = curr;
        curr = next;
    }
    return curr;
}

auto stirling_second_int64(std::int64_t n, std::int64_t k) -> Result<std::int64_t> {
    if (const auto known = stirling_shortcut(n, k)) {
        return *known;
    }
    if (k == 1) {
        return std::int64_t{1};
    }
    if (n >= kStirlingLimit) {
        return make_error<std::int64_t>(MathError::overflow);
    }
    return banded(n, k, [](std::int64_t, std::int64_t j) { return j; });
}

auto stirling_first_int64(std::int64_t n, std::int64_t k) -> Result<std::int64_t> {
    if (const auto known = stirling_shortcut(n, k)) {
        return *known;
    }
    if (n >= kStirlingLimit) {
        return make_error<std::int64_t>(MathError::overflow);  // c(n, 1) = (n-1)!
    }
    return banded(n, k, [](std::int64_t i, std::int64_t) { return i - 1; });
}

auto bernoulli_int64(std::int64_t n) -> Result<Rational> {
    if (n < 0) {
        return make_error<Rational>(MathError::domain_error);
    }
    // Past 100 the odd ones are 0 and |B_2m| is far beyond int64; the table below would only
    // be allocated to say so.
    if (n > 100) {
        if (n % 2 != 0) {
            return Rational{};
        }
        return make_error<Rational>(MathError::overflow);
    }
    // Akiyama-Tanigawa: seed row a[m] = 1/(m+1), then repeatedly apply
    // a[m] <- (m+1) * (a[m] - a[m+1]); the final a[0] is B_n. The row is shrunk one
    // element per pass, and each pass reads a[m], a[m+1] before overwriting a[m], so an
    // ascending in-place update is safe.
    const auto size = static_cast<std::size_t>(n) + 1;
    std::vector<Rational> a(size);
    for (std::size_t m = 0; m < size; ++m) {
        auto seed = Rational::make(1, static_cast<std::int64_t>(m) + 1);
        if (!seed) {
            return make_error<Rational>(seed.error());
        }
        a[m] = *seed;
    }
    for (std::int64_t j = 1; j <= n; ++j) {
        for (std::int64_t m = 0; m <= n - j; ++m) {
            const auto u = static_cast<std::size_t>(m);
            auto diff = a[u].subtract(a[u + 1]);
            if (!diff) {
                return make_error<Rational>(diff.error());
            }
            auto scaled = Rational::from_int(m + 1).multiply(*diff);
            if (!scaled) {
                return make_error<Rational>(scaled.error());
            }
            a[u] = *scaled;
        }
    }
    // The recurrence yields B_1 = +1/2; flip it to adopt the B_1 = -1/2 convention.
    // Every other Bernoulli number is identical under both conventions.
    if (n == 1) {
        return a[0].negate();
    }
    return a[0];
}

auto harmonic(std::int64_t n) -> Result<Rational> {
    if (n < 0) {
        return make_error<Rational>(MathError::domain_error);
    }
    // H_n = sum_{k=1}^n 1/k, accumulated as an exact reduced Rational; H_0 = 0.
    Rational sum{};  // 0/1
    for (std::int64_t k = 1; k <= n; ++k) {
        auto term = Rational::make(1, k);
        if (!term) {
            return make_error<Rational>(term.error());
        }
        auto next = sum.add(*term);
        if (!next) {
            return make_error<Rational>(next.error());  // reduced fraction left int64
        }
        sum = *next;
    }
    return sum;
}

auto generalized_harmonic(std::int64_t n, std::int64_t r) -> Result<Rational> {
    if (n < 0 || r < 1) {
        return make_error<Rational>(MathError::domain_error);
    }
    // H_{n,r} = sum_{k=1}^n 1/k^r. Form k^r in int64 with an overflow check, then add its
    // reciprocal as an exact reduced Rational; H_{0,r} = 0.
    Rational sum{};  // 0/1
    for (std::int64_t k = 1; k <= n; ++k) {
        std::int64_t denom = 1;
        // 1^r is 1 whatever r is; any other k overflows within 63 steps.
        for (std::int64_t j = 0; k > 1 && j < r; ++j) {
            if (mul_ov(denom, k, denom)) {
                return make_error<Rational>(MathError::overflow);
            }
        }
        auto term = Rational::make(1, denom);
        if (!term) {
            return make_error<Rational>(term.error());
        }
        auto next = sum.add(*term);
        if (!next) {
            return make_error<Rational>(next.error());  // reduced fraction left int64
        }
        sum = *next;
    }
    return sum;
}

}  // namespace nimblecas
