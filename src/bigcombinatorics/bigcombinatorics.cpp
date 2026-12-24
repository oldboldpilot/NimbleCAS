// Implementation of nimblecas.bigcombinatorics.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bigcombinatorics;

import std;
import nimblecas.core;
import nimblecas.bigint;

namespace nimblecas {
namespace {

// Divide a by b when the quotient is known a priori to be exact (zero remainder). Division
// by zero is propagated. Exactness holds by construction at every call site here, but the
// remainder is checked on the RAILWAY (not merely asserted) so that a would-be inexact
// division surfaces as undefined_value instead of silently truncating under -DNDEBUG.
[[nodiscard]] auto exact_div(const BigInt& a, const BigInt& b) -> Result<BigInt> {
    auto dm = a.divmod(b);
    if (!dm) {
        return make_error<BigInt>(dm.error());
    }
    if (!dm->second.is_zero()) {
        return make_error<BigInt>(MathError::undefined_value);  // exactness invariant violated
    }
    return std::move(dm->first);
}

// Past these a result cannot be computed in any reasonable memory, and the vector or the loop
// that would try is refused as an overflow. kMaxSteps bounds one pass over the factors;
// kMaxTable bounds the recurrences that keep a whole row of large integers.
constexpr std::int64_t kMaxSteps = std::int64_t{1} << 20;
constexpr std::int64_t kMaxTable = std::int64_t{1} << 13;
constexpr std::int64_t kMaxFibonacci = std::int64_t{1} << 26;

}  // namespace

auto factorial(std::int64_t n) -> Result<BigInt> {
    if (n < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (n > kMaxSteps) {
        return make_error<BigInt>(MathError::overflow);
    }
    BigInt result = BigInt::from_u64(1);
    for (std::int64_t i = 2; i <= n; ++i) {
        result = result.multiply(BigInt::from_i64(i));
    }
    return result;
}

auto binomial(std::int64_t n, std::int64_t k) -> Result<BigInt> {
    if (n < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (k < 0 || k > n) {
        return BigInt{};  // the conventional empty count (matches the int64 module)
    }
    // C(n, k) == C(n, n-k); pick the smaller upper index to minimise the loop count.
    if (k > n - k) {
        k = n - k;
    }
    if (k > kMaxSteps) {
        return make_error<BigInt>(MathError::overflow);
    }
    // Running value C(n-k+i, i) is an exact integer at every step, so each divide is exact
    // and the magnitude never exceeds the final answer.
    BigInt result = BigInt::from_u64(1);
    for (std::int64_t i = 1; i <= k; ++i) {
        result = result.multiply(BigInt::from_i64(n - k + i));
        auto q = exact_div(result, BigInt::from_i64(i));
        if (!q) {
            return q;
        }
        result = std::move(*q);
    }
    return result;
}

auto multinomial(std::span<const std::int64_t> ks) -> Result<BigInt> {
    std::int64_t total = 0;
    for (const std::int64_t k : ks) {
        if (k < 0) {
            return make_error<BigInt>(MathError::domain_error);
        }
        if (total > std::numeric_limits<std::int64_t>::max() - k) {
            return make_error<BigInt>(MathError::overflow);  // sum of k_i overflows int64
        }
        total += k;
    }
    // (sum k_i)! / prod(k_i!). Every partial quotient S!/(k_1! ... k_j!) is an integer, so
    // dividing by one factorial at a time keeps the running value exact throughout.
    auto num = factorial(total);
    if (!num) {
        return num;
    }
    BigInt result = std::move(*num);
    for (const std::int64_t k : ks) {
        auto denom = factorial(k);
        if (!denom) {
            return denom;
        }
        auto q = exact_div(result, *denom);
        if (!q) {
            return q;
        }
        result = std::move(*q);
    }
    return result;
}

auto catalan(std::int64_t n) -> Result<BigInt> {
    if (n < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (n > kMaxSteps) {
        return make_error<BigInt>(MathError::overflow);
    }
    // C_n = C(2n, n) / (n + 1), exact.
    auto central = binomial(2 * n, n);
    if (!central) {
        return central;
    }
    return exact_div(*central, BigInt::from_i64(n + 1));
}

auto falling_factorial(std::int64_t n, std::int64_t k) -> Result<BigInt> {
    if (k < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    // n (n-1) ... (n-k+1): exactly k descending factors (empty product 1 when k == 0).
    if (n >= 0 && n < k) {
        return BigInt{};  // one of the factors is 0
    }
    if (k > kMaxSteps) {
        return make_error<BigInt>(MathError::overflow);
    }
    BigInt result = BigInt::from_u64(1);
    for (std::int64_t i = 0; i < k; ++i) {
        // The factor itself can lie outside int64.
        result = result.multiply(BigInt::from_i64(n).subtract(BigInt::from_i64(i)));
    }
    return result;
}

auto rising_factorial(std::int64_t n, std::int64_t k) -> Result<BigInt> {
    if (k < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    // n (n+1) ... (n+k-1): exactly k ascending factors (empty product 1 when k == 0).
    if (n <= 0 && n > -k) {
        return BigInt{};  // one of the factors is 0
    }
    if (k > kMaxSteps) {
        return make_error<BigInt>(MathError::overflow);
    }
    BigInt result = BigInt::from_u64(1);
    for (std::int64_t i = 0; i < k; ++i) {
        // The factor itself can lie outside int64.
        result = result.multiply(BigInt::from_i64(n).add(BigInt::from_i64(i)));
    }
    return result;
}

auto double_factorial(std::int64_t n) -> Result<BigInt> {
    if (n < -1) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (n > kMaxSteps) {
        return make_error<BigInt>(MathError::overflow);
    }
    // (-1)!! = 0!! = 1 (empty product); otherwise step down by two to 1 (odd) or 2 (even).
    BigInt result = BigInt::from_u64(1);
    for (std::int64_t i = n; i >= 2; i -= 2) {
        result = result.multiply(BigInt::from_i64(i));
    }
    return result;
}

auto fibonacci(std::int64_t n) -> Result<BigInt> {
    if (n < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (n > kMaxFibonacci) {
        return make_error<BigInt>(MathError::overflow);
    }
    // Fast doubling, scanning the bits of n from most significant to least. The pair
    // (a, b) tracks (F(k), F(k+1)); each processed bit doubles k (and adds the bit).
    const auto un = static_cast<std::uint64_t>(n);
    BigInt a = BigInt{};             // F(0) = 0
    BigInt b = BigInt::from_u64(1);  // F(1) = 1
    for (int i = 63 - std::countl_zero(un); i >= 0; --i) {
        // F(2k)   = F(k) * (2 F(k+1) - F(k))
        const BigInt two_b_minus_a = b.add(b).subtract(a);
        const BigInt c = a.multiply(two_b_minus_a);
        // F(2k+1) = F(k+1)^2 + F(k)^2
        const BigInt d = a.multiply(a).add(b.multiply(b));
        if (((un >> static_cast<unsigned>(i)) & 1U) != 0) {
            a = d;             // F(2k+1)
            b = c.add(d);      // F(2k+2) = F(2k) + F(2k+1)
        } else {
            a = c;             // F(2k)
            b = d;             // F(2k+1)
        }
    }
    return a;
}

auto lucas(std::int64_t n) -> Result<BigInt> {
    if (n < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (n > kMaxSteps) {
        return make_error<BigInt>(MathError::overflow);
    }
    if (n == 0) {
        return BigInt::from_u64(2);  // L_0 = 2
    }
    BigInt prev = BigInt::from_u64(2);  // L_0
    BigInt curr = BigInt::from_u64(1);  // L_1
    for (std::int64_t i = 2; i <= n; ++i) {
        BigInt next = prev.add(curr);
        prev = std::move(curr);
        curr = std::move(next);
    }
    return curr;
}

auto stirling_second(std::int64_t n, std::int64_t k) -> Result<BigInt> {
    if (n < 0 || k < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (k > n) {
        return BigInt{};
    }
    if (k == n) {
        return BigInt::from_u64(1);
    }
    if (k == 0) {
        return BigInt{};
    }
    if (n > kMaxTable) {
        return make_error<BigInt>(MathError::overflow);
    }
    // S(i, j) = j S(i-1, j) + S(i-1, j-1), one row updated in descending j so each read
    // sees the previous row's value.
    std::vector<BigInt> dp(static_cast<std::size_t>(k) + 1);
    dp[0] = BigInt::from_u64(1);  // S(0, 0) = 1
    for (std::int64_t i = 1; i <= n; ++i) {
        const std::int64_t top = std::min(i, k);
        for (std::int64_t j = top; j >= 1; --j) {
            const auto u = static_cast<std::size_t>(j);
            dp[u] = BigInt::from_i64(j).multiply(dp[u]).add(dp[u - 1]);
        }
        dp[0] = BigInt{};  // S(i, 0) = 0 for i >= 1
    }
    return dp[static_cast<std::size_t>(k)];
}

auto stirling_first_unsigned(std::int64_t n, std::int64_t k) -> Result<BigInt> {
    if (n < 0 || k < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (k > n) {
        return BigInt{};
    }
    if (k == n) {
        return BigInt::from_u64(1);
    }
    if (k == 0) {
        return BigInt{};
    }
    if (n > kMaxTable) {
        return make_error<BigInt>(MathError::overflow);
    }
    // c(i, j) = c(i-1, j-1) + (i-1) c(i-1, j), same descending-j single-row update.
    std::vector<BigInt> dp(static_cast<std::size_t>(k) + 1);
    dp[0] = BigInt::from_u64(1);  // c(0, 0) = 1
    for (std::int64_t i = 1; i <= n; ++i) {
        const std::int64_t top = std::min(i, k);
        for (std::int64_t j = top; j >= 1; --j) {
            const auto u = static_cast<std::size_t>(j);
            dp[u] = BigInt::from_i64(i - 1).multiply(dp[u]).add(dp[u - 1]);
        }
        dp[0] = BigInt{};  // c(i, 0) = 0 for i >= 1
    }
    return dp[static_cast<std::size_t>(k)];
}

auto bell(std::int64_t n) -> Result<BigInt> {
    if (n < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (n > kMaxTable) {
        return make_error<BigInt>(MathError::overflow);
    }
    // Bell triangle: row 0 is [1]; each new row starts with the previous row's last entry,
    // and every subsequent entry is the sum of the entry to its left and the entry above
    // it. B_n is the first (leftmost) entry of row n.
    std::vector<BigInt> row;
    row.push_back(BigInt::from_u64(1));  // row 0 = [1], B_0 = 1
    for (std::int64_t i = 1; i <= n; ++i) {
        std::vector<BigInt> next(static_cast<std::size_t>(i) + 1);
        next[0] = row.back();  // start with the previous row's last entry
        for (std::int64_t j = 1; j <= i; ++j) {
            const auto u = static_cast<std::size_t>(j);
            next[u] = next[u - 1].add(row[u - 1]);
        }
        row = std::move(next);
    }
    return row[0];
}

auto partition_count(std::int64_t n) -> Result<BigInt> {
    if (n < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (n > kMaxSteps) {
        return make_error<BigInt>(MathError::overflow);
    }
    // Euler's pentagonal-number recurrence:
    //   p(m) = sum_{j>=1} (-1)^{j-1} [ p(m - g_j) + p(m - g'_j) ],
    // where g_j = j(3j-1)/2 and g'_j = j(3j+1)/2 are the generalized pentagonal numbers.
    // Build p[0..n] bottom-up; every p[m] is an exact BigInt. Each generalized pentagonal
    // number g <= m fits int64 for any n whose p-table fits in memory.
    std::vector<BigInt> p(static_cast<std::size_t>(n) + 1);
    p[0] = BigInt::from_u64(1);  // p(0) = 1 (the empty partition)
    for (std::int64_t m = 1; m <= n; ++m) {
        BigInt sum{};
        for (std::int64_t j = 1;; ++j) {
            const std::int64_t g1 = j * (3 * j - 1) / 2;
            if (g1 > m) {
                break;
            }
            const std::int64_t g2 = j * (3 * j + 1) / 2;
            // (-1)^{j-1}: add the pair for odd j, subtract it for even j.
            if (j % 2 != 0) {
                sum = sum.add(p[static_cast<std::size_t>(m - g1)]);
                if (g2 <= m) {
                    sum = sum.add(p[static_cast<std::size_t>(m - g2)]);
                }
            } else {
                sum = sum.subtract(p[static_cast<std::size_t>(m - g1)]);
                if (g2 <= m) {
                    sum = sum.subtract(p[static_cast<std::size_t>(m - g2)]);
                }
            }
        }
        p[static_cast<std::size_t>(m)] = std::move(sum);
    }
    return std::move(p[static_cast<std::size_t>(n)]);
}

auto euler_number(std::int64_t n) -> Result<BigInt> {
    if (n < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (n % 2 == 0 && n > kMaxTable) {
        return make_error<BigInt>(MathError::overflow);
    }
    if (n % 2 != 0) {
        return BigInt{};  // every odd-index Euler (secant) number is 0
    }
    // Boustrophedon (Seidel/Entringer) triangle: E(0,0) = 1, E(i,0) = 0 for i >= 1, and
    // E(i,k) = E(i,k-1) + E(i-1,i-k). The zigzag number A_i is the diagonal entry E(i,i)
    // (1, 1, 1, 2, 5, 16, 61, 272, 1385, ...); the signed Euler number is (-1)^{i/2} A_i.
    std::vector<BigInt> prev;
    prev.push_back(BigInt::from_u64(1));  // row 0: [E(0,0)] = [1]
    for (std::int64_t i = 1; i <= n; ++i) {
        std::vector<BigInt> cur(static_cast<std::size_t>(i) + 1);
        cur[0] = BigInt{};  // E(i,0) = 0
        for (std::int64_t k = 1; k <= i; ++k) {
            const auto u = static_cast<std::size_t>(k);
            cur[u] = cur[u - 1].add(prev[static_cast<std::size_t>(i - k)]);
        }
        prev = std::move(cur);
    }
    BigInt zig = std::move(prev[static_cast<std::size_t>(n)]);  // A_n = E(n,n)
    if ((n / 2) % 2 != 0) {
        return zig.negate();  // (-1)^{n/2} == -1
    }
    return zig;
}

auto subfactorial(std::int64_t n) -> Result<BigInt> {
    if (n < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (n > kMaxSteps) {
        return make_error<BigInt>(MathError::overflow);
    }
    // !n = n * !(n-1) + (-1)^n, seeded at !0 = 1; iterate up carrying the exact BigInt.
    BigInt prev = BigInt::from_u64(1);  // !0 = 1
    const BigInt one = BigInt::from_u64(1);
    for (std::int64_t i = 1; i <= n; ++i) {
        const BigInt term = BigInt::from_i64(i).multiply(prev);
        // + (-1)^i: subtract one for odd i, add one for even i.
        prev = (i % 2 != 0) ? term.subtract(one) : term.add(one);
    }
    return prev;
}

auto eulerian_number(std::int64_t n, std::int64_t k) -> Result<BigInt> {
    if (n < 0 || k < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (n == 0) {
        return k == 0 ? BigInt::from_u64(1) : BigInt{};  // <0,0> = 1, else 0
    }
    if (k >= n) {
        return BigInt{};  // a permutation of n >= 1 elements has at most n-1 ascents
    }
    if (k == 0) {
        return BigInt::from_u64(1);
    }
    if (n > kMaxTable) {
        return make_error<BigInt>(MathError::overflow);
    }
    // <i,j> = (j+1) <i-1,j> + (i-j) <i-1,j-1>. One row of length k+1 updated in descending
    // j so each read sees the previous row's value; <i,0> = 1 is left untouched throughout.
    std::vector<BigInt> dp(static_cast<std::size_t>(k) + 1);
    dp[0] = BigInt::from_u64(1);  // <0,0> = 1, and <i,0> = 1 for all i
    for (std::int64_t i = 1; i <= n; ++i) {
        const std::int64_t top = std::min(i - 1, k);
        for (std::int64_t j = top; j >= 1; --j) {
            const auto u = static_cast<std::size_t>(j);
            dp[u] = BigInt::from_i64(j + 1).multiply(dp[u]).add(
                BigInt::from_i64(i - j).multiply(dp[u - 1]));
        }
    }
    return dp[static_cast<std::size_t>(k)];
}

}  // namespace nimblecas
