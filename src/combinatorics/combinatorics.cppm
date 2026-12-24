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
import nimblecas.ratpoly.rational;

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
