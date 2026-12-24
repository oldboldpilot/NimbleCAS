// NimbleCAS unbounded exact integer combinatorics (BigInt-backed).
// @author Olumuyiwa Oluwasanmi
//
// This is the overflow-free counterpart of nimblecas.combinatorics. That module keeps
// every result in an int64 and reports MathError::overflow the instant an exact answer
// would exceed the representable range (factorial past 20, fibonacci past 92, catalan
// from n = 36, and so on). Here every count is carried in a BigInt (see nimblecas.bigint),
// which allocates as many limbs as the exact answer needs, so NONE of these routines can
// overflow. The trade-off is honest: the int64 module is faster (native machine words),
// this one is unbounded (arbitrary precision). A negative argument or an out-of-range k
// is still a MathError::domain_error, matching the semantics of the int64 module
// function-for-function; there is simply no overflow error to return.
//
// Exactness is preserved the same way as in the int64 module: the multiplicative
// binomial/catalan/multinomial formulas interleave an EXACT division after each
// multiplication, so the running value is always an integer. Because BigInt::divmod is
// the only division available, each such divide is performed as a divmod and the
// remainder is asserted to be zero (the quotient is provably exact at that step).
//
// Scope: this module covers the INTEGER-valued sequences. Rational-valued sequences such
// as the Bernoulli numbers are deliberately absent — they need a BigRational-backed
// module, not this one; the int64 nimblecas.combinatorics still offers bernoulli() over
// exact (bounded) Rational.

export module nimblecas.bigcombinatorics;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas {

// --- Unbounded exact integer sequences (BigInt, never wrapped) --------------
// An argument whose value could not be computed in memory is an overflow: a factor loop of more
// than 2^20 steps (2^26 for fibonacci), or a table of more than 2^13 rows (bell, euler_number,
// both Stirling kinds and eulerian_number, outside their trivial entries).

// n! for n >= 0, as the iterative product 1 * 2 * ... * n (0! = 1). Fails with
// domain_error for n < 0. Unlike the int64 factorial there is no overflow ceiling: the
// magnitude simply grows (25! and 50! are exact here, whereas 21! already overflows int64).
[[nodiscard]] auto factorial(std::int64_t n) -> Result<BigInt>;

// The binomial coefficient C(n, k) = n! / (k! (n-k)!). Returns 0 when k < 0 or k > n
// (the conventional empty count, matching the int64 module); fails with domain_error for
// n < 0. Uses the multiplicative formula prod_{i=1..k} (n-k+i) / i with an EXACT divide
// after each multiply, so the running value is an exact integer that never exceeds the
// final answer — never the wasteful factorial/factorial/factorial.
[[nodiscard]] auto binomial(std::int64_t n, std::int64_t k) -> Result<BigInt>;

// The multinomial coefficient (sum k_i)! / prod(k_i!) — the number of distinct orderings
// of a multiset with the given multiplicities. All k_i must be >= 0, else domain_error.
// An empty span yields 1 (the empty product). Each factorial division is exact.
[[nodiscard]] auto multinomial(std::span<const std::int64_t> ks) -> Result<BigInt>;

// The n-th Catalan number C_n = C(2n, n) / (n + 1), exact. domain_error for n < 0. Where
// the int64 catalan overflows at n = 36, this one keeps counting.
[[nodiscard]] auto catalan(std::int64_t n) -> Result<BigInt>;

// The falling factorial n^(k) = n (n-1) ... (n-k+1), a product of exactly k descending
// factors (the empty product 1 when k = 0). Requires k >= 0 (else domain_error); n is
// unrestricted, so a negative n simply yields a signed result.
[[nodiscard]] auto falling_factorial(std::int64_t n, std::int64_t k) -> Result<BigInt>;

// The rising factorial n^(k)- = n (n+1) ... (n+k-1), a product of exactly k ascending
// factors (the empty product 1 when k = 0). Requires k >= 0 (else domain_error); n is
// unrestricted.
[[nodiscard]] auto rising_factorial(std::int64_t n, std::int64_t k) -> Result<BigInt>;

// The double factorial n!! = n (n-2) (n-4) ... down to 1 or 2, with the empty-product
// convention (-1)!! = 0!! = 1. Requires n >= -1 (else domain_error).
[[nodiscard]] auto double_factorial(std::int64_t n) -> Result<BigInt>;

// The n-th Fibonacci number (F_0 = 0, F_1 = 1), via the FAST-DOUBLING identities
// F(2k) = F(k) (2 F(k+1) - F(k)) and F(2k+1) = F(k+1)^2 + F(k)^2 — O(log n) BigInt
// multiplies rather than O(n) additions. domain_error for n < 0. F(93) and beyond
// (which overflow int64) are exact here.
[[nodiscard]] auto fibonacci(std::int64_t n) -> Result<BigInt>;

// The n-th Lucas number (L_0 = 2, L_1 = 1, L_n = L_{n-1} + L_{n-2}). domain_error for
// n < 0. Unbounded.
[[nodiscard]] auto lucas(std::int64_t n) -> Result<BigInt>;

// Stirling number of the second kind S(n, k): the number of ways to partition a set of n
// labelled elements into k non-empty unlabelled subsets, via the recurrence
// S(n, k) = k S(n-1, k) + S(n-1, k-1). Returns 0 when k > n; domain_error for n < 0 or
// k < 0. Exact and unbounded.
[[nodiscard]] auto stirling_second(std::int64_t n, std::int64_t k) -> Result<BigInt>;

// Unsigned Stirling number of the first kind c(n, k): the number of permutations of n
// elements with exactly k disjoint cycles, via c(n, k) = (n-1) c(n-1, k) + c(n-1, k-1).
// Returns 0 when k > n; domain_error for n < 0 or k < 0. Exact and unbounded.
[[nodiscard]] auto stirling_first_unsigned(std::int64_t n, std::int64_t k) -> Result<BigInt>;

// The n-th Bell number B_n: the number of partitions of a set of n elements, computed via
// the Bell triangle. domain_error for n < 0. Exact and unbounded.
[[nodiscard]] auto bell(std::int64_t n) -> Result<BigInt>;

// The number of integer partitions p(n): the count of ways to write n as an unordered sum
// of positive integers (p(0) = 1, p(5) = 7, p(10) = 42), via Euler's pentagonal-number
// recurrence p(m) = sum_{j>=1} (-1)^{j-1} [p(m - j(3j-1)/2) + p(m - j(3j+1)/2)].
// domain_error for n < 0. Exact and unbounded — p(n) grows super-polynomially.
[[nodiscard]] auto partition_count(std::int64_t n) -> Result<BigInt>;

// The n-th Euler number E_n — the SECANT numbers, sec x = sum_n E_{2n} x^{2n}/(2n)!, a
// SIGNED integer. Convention: E_0 = 1, E_2 = -1, E_4 = 5, E_6 = -61, ..., with every
// odd-index E_{2k+1} = 0. Computed from the boustrophedon (Seidel/Entringer) triangle of
// zigzag numbers A_n, then E_n = (-1)^{n/2} A_n for even n. domain_error for n < 0.
[[nodiscard]] auto euler_number(std::int64_t n) -> Result<BigInt>;

// The subfactorial !n — the number of derangements of n elements (permutations with no
// fixed point) — via the recurrence !n = n * !(n-1) + (-1)^n seeded at !0 = 1 (so !1 = 0,
// !2 = 1, !3 = 2, !4 = 9). domain_error for n < 0. Exact and unbounded (!n ~ n!/e).
[[nodiscard]] auto subfactorial(std::int64_t n) -> Result<BigInt>;

// The Eulerian number <n, k>: the number of permutations of {1..n} with exactly k ascents,
// via <n, k> = (k+1) <n-1, k> + (n-k) <n-1, k-1> with <0, 0> = 1. Returns 0 when k >= n
// (a permutation of n >= 1 elements has at most n-1 ascents); domain_error for n < 0 or
// k < 0. Exact and unbounded (the row sum sum_k <n, k> is n!, which overflows int64 fast).
[[nodiscard]] auto eulerian_number(std::int64_t n, std::int64_t k) -> Result<BigInt>;

}  // namespace nimblecas
