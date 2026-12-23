# `nimblecas.arithmetic_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/arithmetic_functions/arithmetic_functions.cppm`

The functions of number theory of DLMF chapter 27 that are not in `nimblecas.integers` or `nimblecas.diophantine`. The module has the Jordan and related totients, the ordered factorizations, the Mangoldt function base, the counts of prime factors, the representations as sums of squares, the Ramanujan tau function and the Dedekind sums. All results are exact. The argument n is at least 1. Otherwise the module returns a `domain_error`. Every function returns a `Result`.

| Function | Signature | Definition |
|---|---|---|
| `jordan_totient` | `auto jordan_totient(std::int64_t k, const BigInt& n) -> Result<BigInt>` | J_k(n), the k-tuples of numbers up to n whose common divisor with n is 1, DLMF 27.2(i) |
| `coprime_power_sum` | `auto coprime_power_sum(std::int64_t k, const BigInt& n) -> Result<BigInt>` | phi_k(n), the sum of the k-th powers of the numbers up to n that are prime to n, DLMF 27.2(i) |
| `ordered_factor_count` | `auto ordered_factor_count(std::int64_t k, const BigInt& n) -> Result<BigInt>` | d_k(n), the number of ways to write n as a product of k factors in order, DLMF 27.2(i) |
| `mangoldt_base` | `auto mangoldt_base(const BigInt& n) -> Result<BigInt>` | p when n is a power of the prime p, and 1 otherwise. It is the exponential of Mangoldt's Lambda(n), DLMF 27.2(i). |
| `PrimeFactorCount` | `struct PrimeFactorCount { std::int64_t distinct = 0; std::int64_t with_multiplicity = 0; auto operator==(const PrimeFactorCount&) const -> bool = default; }` | the two counts of prime factors of n, with defaulted equality |
| `prime_factor_count` | `auto prime_factor_count(const BigInt& n) -> Result<PrimeFactorCount>` | `distinct` is nu(n), the number of distinct prime factors, DLMF 27.2(i). `with_multiplicity` is the exponent of -1 in Liouville's function. |
| `squares_representation_count` | `auto squares_representation_count(std::int64_t k, std::int64_t n) -> Result<BigInt>` | r_k(n), the k-tuples of integers of either sign whose squares sum to n, DLMF 27.13(iv) |
| `ramanujan_tau` | `auto ramanujan_tau(std::int64_t n) -> Result<BigInt>` | tau(n), DLMF 27.14(vi) |
| `dedekind_sum` | `auto dedekind_sum(const BigInt& h, const BigInt& k) -> Result<BigRational>` | s(h, k), DLMF 27.14(iii), for k >= 1. h and k need not be prime to each other. |

## Limits and accuracy

The results are exact.

- `jordan_totient`: 0 <= k <= 1000. The module returns `overflow` when n^k has more than about 300000 decimal digits.
- `coprime_power_sum`: 0 <= k <= 100.
- `ordered_factor_count`: 0 <= k <= 10^6.
- `squares_representation_count`: 0 <= k <= 1000 and 0 <= n <= 10000. The module returns `not_implemented` above these.
- `ramanujan_tau`: the module returns `not_implemented` above 10^6.

The functions that factor n, those with a `BigInt` n, return `not_converged` when the factorization is not complete. The budget for the factoring is that of `nimblecas.integers`.

## Errors

| Error | When |
|---|---|
| `domain_error` | n < 1 for the functions of n; a negative k in `jordan_totient`, `ordered_factor_count` and `squares_representation_count`; a negative k in `coprime_power_sum`; k < 1 in `dedekind_sum` |
| `not_implemented` | an argument above the limits listed above |
| `not_converged` | the factorization of n is not complete within the budget of `nimblecas.integers` |
| `overflow` | n^k has more than about 300000 decimal digits in `jordan_totient` |

## Example

From `tests/arithmetic_functions_tests.cpp`: `jordan_totient(2, 360)` is 82944.

```cpp
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.arithmetic_functions;

auto j = nimblecas::jordan_totient(2, nimblecas::BigInt::from_i64(360));  // Result<BigInt>, equal to 82944
```

## Tests

`tests/arithmetic_functions_tests.cpp` checks the values of J_k, phi_k, d_k, Lambda and nu for several arguments. The reference values were counted from the definitions by a separate program. The file checks r_k(n) for several k and n. It checks the Ramanujan tau function at 1, 2, 3, 4, 7, 30, 97 and 1000, and the Dedekind sums for several pairs (h, k). The refusals check arguments below the lower limits and above the upper limits.

`tests/fuzz/arithmetic_functions_fuzz.cpp` checks identities and sums from the definitions. For J_k it checks the sum over the divisors of n. It checks the divisor sum of d_k and the relation to d_(k+1). It checks the product of the Mangoldt bases over the divisors, and the counts of prime factors against the Mobius and Liouville functions from `nimblecas.integers`. For phi_k it checks the sum from the definition. For r_k it checks a recurrence in the number of squares, and it compares r_2 and r_4 with the counts of `nimblecas.diophantine`. For tau it checks Ramanujan's congruence modulo 691 and the Hecke relation. For the Dedekind sums it checks the value against its definition as a sum of sawtooth products. It checks that the value does not change when h and k are both multiplied by the same integer. The harness also calls each function on arbitrary arguments.
