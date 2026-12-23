// NimbleCAS elementary and computational number theory on BigInt.
// @author Olumuyiwa Oluwasanmi
//
// Conventions shared by every function here:
//   * A Result<std::optional<T>> answers std::nullopt only when it is proved that no such object
//     exists. A search that runs out of budget answers MathError::not_converged: undecided.
//   * Arguments above 2^2048 in absolute value are refused with MathError::overflow, as are
//     answers too large to list.
//   * Moduli are positive; MathError::domain_error otherwise. Residues are returned in [0, m).

export module nimblecas.integers;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas::integers {

// ---- Primality --------------------------------------------------------------------------------

enum class Primality : std::uint8_t {
    not_prime,       // proved: composite, or smaller than 2
    prime,           // proved
    probable_prime,  // passes Baillie-PSW; no composite doing so is known, and none is excluded
};

struct Budget {
    std::uint64_t trial_limit{100000};     // trial divisors up to here (at most 10^7)
    std::uint64_t rho_iterations{200000};  // Pollard rho steps for each composite
    std::uint64_t p1_bound{100000};        // p-1 smoothness bound (stage 2 goes to 20 times it)
    std::uint64_t ecm_bound{2000};         // elliptic curve stage 1 bound
    std::uint64_t ecm_curves{60};          // curves for each composite
    auto operator==(const Budget&) const -> bool = default;
};

// Deterministic Miller-Rabin with the first 13 primes below 3317044064679887385961981
// (Sorenson and Webster, Math. Comp. 86 (2017)), Baillie-PSW above, followed by an attempt at a
// Pocklington proof within the budget.
[[nodiscard]] auto primality(const BigInt& n, const Budget& budget = {}) -> Result<Primality>;

// The Baillie-PSW test alone: a base 2 strong test and a strong Lucas test (Selfridge).
[[nodiscard]] auto passes_baillie_psw(const BigInt& n) -> Result<bool>;

struct PocklingtonWitness {
    BigInt prime;  // q, a prime divisor of n - 1
    BigInt base;   // a with a^(n-1) = 1 and gcd(a^((n-1)/q) - 1, n) = 1
    auto operator==(const PocklingtonWitness&) const -> bool = default;
};
struct PocklingtonStep {
    BigInt n;
    std::vector<PocklingtonWitness> witnesses;
    auto operator==(const PocklingtonStep&) const -> bool = default;
};
// One step for each number above the Miller-Rabin bound, the certified number first.
struct PrimalityCertificate {
    std::vector<PocklingtonStep> steps;
    auto operator==(const PrimalityCertificate&) const -> bool = default;
};

// nullopt: n is not prime. An empty certificate: n is below the Miller-Rabin bound.
// not_converged: n is probably prime but n - 1 did not factor far enough.
[[nodiscard]] auto certify_prime(const BigInt& n, const Budget& budget = {})
    -> Result<std::optional<PrimalityCertificate>>;
// Checks a certificate from scratch: true only if it proves that n is prime.
[[nodiscard]] auto verify_certificate(const BigInt& n, const PrimalityCertificate& certificate)
    -> Result<bool>;

// ---- Factoring --------------------------------------------------------------------------------

struct PrimePower {
    BigInt prime;
    std::uint32_t exponent{};
    bool proved{};  // false: a Baillie-PSW probable prime
    auto operator==(const PrimePower&) const -> bool = default;
};
// |n| is the product of the prime powers and the unfactored composites.
struct Factorization {
    std::vector<PrimePower> primes;      // ascending
    std::vector<BigInt> unfactored;      // composites left when the budget ran out
    [[nodiscard]] auto complete() const -> bool { return unfactored.empty(); }
    auto operator==(const Factorization&) const -> bool = default;
};
// domain_error for 0.
[[nodiscard]] auto factor(const BigInt& n, const Budget& budget = {}) -> Result<Factorization>;

// A proper factor of n, or nullopt when the method found none within its limit (undecided, never a
// claim that n is prime). n >= 4.
[[nodiscard]] auto pollard_rho(const BigInt& n, std::uint64_t iterations)
    -> Result<std::optional<BigInt>>;
[[nodiscard]] auto pollard_p_minus_1(const BigInt& n, std::uint64_t bound)
    -> Result<std::optional<BigInt>>;
[[nodiscard]] auto elliptic_curve_factor(const BigInt& n, std::uint64_t bound,
                                         std::uint64_t curves, std::uint64_t seed)
    -> Result<std::optional<BigInt>>;

// floor(n^(1/k)), rounding toward zero for negative n and odd k. exact: the root is exact.
struct IntegerRoot {
    BigInt root;
    bool exact{};
    auto operator==(const IntegerRoot&) const -> bool = default;
};
[[nodiscard]] auto integer_root(const BigInt& n, std::uint32_t k) -> Result<IntegerRoot>;

// ---- Multiplicative functions -----------------------------------------------------------------
// All need the factorization of n >= 1: not_converged when it is incomplete. Where a factor is
// only a probable prime the value is conditional on its primality; factor() reports which.

[[nodiscard]] auto moebius(const BigInt& n, const Budget& budget = {}) -> Result<int>;
[[nodiscard]] auto totient(const BigInt& n, const Budget& budget = {}) -> Result<BigInt>;
[[nodiscard]] auto carmichael_lambda(const BigInt& n, const Budget& budget = {}) -> Result<BigInt>;
[[nodiscard]] auto liouville(const BigInt& n, const Budget& budget = {}) -> Result<int>;
[[nodiscard]] auto radical(const BigInt& n, const Budget& budget = {}) -> Result<BigInt>;
// sigma_k(n), the sum of d^k over the divisors d of n; k <= 64.
[[nodiscard]] auto divisor_sigma(const BigInt& n, std::uint32_t k, const Budget& budget = {})
    -> Result<BigInt>;
// The positive divisors in ascending order; overflow above 100000 of them.
[[nodiscard]] auto all_divisors(const BigInt& n, const Budget& budget = {})
    -> Result<std::vector<BigInt>>;
// c_q(n), the sum of the n-th powers of the primitive q-th roots of unity.
[[nodiscard]] auto ramanujan_sum(const BigInt& q, const BigInt& n, const Budget& budget = {})
    -> Result<BigInt>;

// Sequences hold f(1), f(2), ...; the result has the length of the shorter argument. At most
// 100000 terms.
[[nodiscard]] auto dirichlet_convolution(const std::vector<BigInt>& f, const std::vector<BigInt>& g)
    -> Result<std::vector<BigInt>>;
// The g with f * g = (1, 0, 0, ...). domain_error when f(1) = 0 or f is empty, inexact when the
// inverse is not integral (f(1) other than 1 or -1).
[[nodiscard]] auto dirichlet_inverse(const std::vector<BigInt>& f) -> Result<std::vector<BigInt>>;

// ---- Primes -----------------------------------------------------------------------------------

// The primes up to limit <= 10^7.
[[nodiscard]] auto primes_up_to(std::uint64_t limit) -> Result<std::vector<std::uint64_t>>;
// pi(x) by the Lucy_Hedgehog method, x <= 10^11.
[[nodiscard]] auto prime_count(std::uint64_t x) -> Result<std::uint64_t>;
// p_1 = 2; n from 1 to 10^9.
[[nodiscard]] auto nth_prime(std::uint64_t n) -> Result<std::uint64_t>;

// ---- Residues ---------------------------------------------------------------------------------

// The Kronecker symbol (a/n) for every integer n.
[[nodiscard]] auto kronecker_symbol(const BigInt& a, const BigInt& n) -> Result<int>;

// The least k >= 1 with a^k = 1 (mod m). domain_error when gcd(a, m) != 1.
[[nodiscard]] auto multiplicative_order(const BigInt& a, const BigInt& m, const Budget& budget = {})
    -> Result<BigInt>;
// g generates the units modulo m.
[[nodiscard]] auto is_primitive_root(const BigInt& g, const BigInt& m, const Budget& budget = {})
    -> Result<bool>;
// The least primitive root in [0, m); nullopt unless m is 1, 2, 4, p^k or 2 p^k for odd p.
[[nodiscard]] auto primitive_root(const BigInt& m, const Budget& budget = {})
    -> Result<std::optional<BigInt>>;
// The least x >= 0 with g^x = h (mod m), 0^0 = 1. Pohlig-Hellman with baby-step giant-step;
// not_converged when a prime divisor of the order of g exceeds 10^12.
[[nodiscard]] auto discrete_log(const BigInt& g, const BigInt& h, const BigInt& m,
                                const Budget& budget = {}) -> Result<std::optional<BigInt>>;
// Every x in [0, m) with x^k = a (mod m), ascending; empty when there is none. 1 <= k <= 10^12.
// overflow above 100000 roots, not_converged when m does not factor or a prime divisor of k and
// of the group order is too large.
[[nodiscard]] auto roots_mod(const BigInt& a, std::uint64_t k, const BigInt& m,
                             const Budget& budget = {}) -> Result<std::vector<BigInt>>;
// roots_mod with k = 2.
[[nodiscard]] auto square_roots_mod(const BigInt& a, const BigInt& m, const Budget& budget = {})
    -> Result<std::vector<BigInt>>;

}  // namespace nimblecas::integers
