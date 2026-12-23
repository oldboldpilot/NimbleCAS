// The functions of number theory of DLMF 27 that are not in nimblecas.integers (which has phi, mu, lambda, sigma_k,
// Ramanujan's sum, prime counts and residues) and nimblecas.diophantine (characters and Gauss sums): all exact.
// @author Olumuyiwa Oluwasanmi
//
// n >= 1, or domain_error. The functions that factor n, those with a BigInt n below, return not_converged when the factorization is not complete
// within the budget of nimblecas.integers.

export module nimblecas.arithmetic_functions;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

export namespace nimblecas {

// J_k(n), the k-tuples of numbers up to n whose common divisor with n is 1 (27.2(i)); 0 <= k <= 1000, and overflow
// when n^k has more than about 300000 decimal digits.
[[nodiscard]] auto jordan_totient(std::int64_t k, const BigInt& n) -> Result<BigInt>;
// phi_k(n), the sum of the k-th powers of the numbers up to n that are prime to n (27.2(i)); 0 <= k <= 100.
[[nodiscard]] auto coprime_power_sum(std::int64_t k, const BigInt& n) -> Result<BigInt>;
// d_k(n), the ways to write n as a product of k factors in order (27.2(i)); 0 <= k <= 10^6.
[[nodiscard]] auto ordered_factor_count(std::int64_t k, const BigInt& n) -> Result<BigInt>;
// p when n is a power of the prime p, otherwise 1: the exponential of Mangoldt's Lambda(n) (27.2(i)).
[[nodiscard]] auto mangoldt_base(const BigInt& n) -> Result<BigInt>;
struct PrimeFactorCount {
    std::int64_t distinct = 0;           // nu(n) of 27.2(i)
    std::int64_t with_multiplicity = 0;  // the exponent of -1 in Liouville's function
    auto operator==(const PrimeFactorCount&) const -> bool = default;
};
[[nodiscard]] auto prime_factor_count(const BigInt& n) -> Result<PrimeFactorCount>;

// r_k(n), the k-tuples of integers of either sign with the sum of squares n (27.13(iv)); 0 <= k <= 1000 and
// 0 <= n <= 10000, not_implemented above.
[[nodiscard]] auto squares_representation_count(std::int64_t k, std::int64_t n) -> Result<BigInt>;
// tau(n) (27.14(vi)); not_implemented above 10^6.
[[nodiscard]] auto ramanujan_tau(std::int64_t n) -> Result<BigInt>;
// s(h, k) (27.14(iii)), k >= 1; h and k need not be prime to each other.
[[nodiscard]] auto dedekind_sum(const BigInt& h, const BigInt& k) -> Result<BigRational>;

}  // namespace nimblecas
