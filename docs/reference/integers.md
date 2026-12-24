# nimblecas.integers

Number theory on `BigInt`, exact: primality with a proof, factoring, the multiplicative
functions, prime counting, and orders, logarithms and roots modulo m. Everything is in the
namespace `nimblecas::integers`.

## Answers

- `Result<std::optional<T>>` is `nullopt` only when it is proved that nothing exists.
- `not_converged` means a search ran out of its budget: undecided, not "no".
- `primality` answers `not_prime`, `prime` (proved) or `probable_prime`.

Primality is proved by Miller-Rabin with the first 13 primes below
`3317044064679887385961981` (J. Sorenson and J. Webster, Math. Comp. 86 (2017), 985-1003), and
above it by a Pocklington certificate when enough of n - 1 factors. Otherwise the Baillie-PSW
answer is reported as probable.

## Limits

| What | Limit |
| :--- | :--- |
| Absolute value of an argument | 2^2048 |
| `primes_up_to` | 10^7 |
| `prime_count` | 10^11 |
| `nth_prime` | 10^9 |
| Prime divisor of a group order in `discrete_log` | 10^12 |
| `k` in `roots_mod` | 10^12 |
| Listed roots or divisors | 100000 |
| Sequence length for Dirichlet products | 100000 |

The multiplicative functions need a complete factorization. When a prime factor is only
probable, their values are conditional on its primality; `factor` reports which factors are
proved. `Budget` sets the effort: trial division, Pollard rho (Brent), p - 1 (two stages) and
elliptic curves (stage 1 only), in that order.

## API

| Name | Purpose |
| :--- | :--- |
| `primality`, `passes_baillie_psw` | Primality with or without a proof |
| `certify_prime`, `verify_certificate` | Pocklington certificates |
| `factor` | Factorization into primes and unfactored composites |
| `pollard_rho`, `pollard_p_minus_1`, `elliptic_curve_factor` | One method, one factor |
| `integer_root` | Integer k-th root and whether it is exact |
| `moebius`, `totient`, `carmichael_lambda`, `liouville`, `radical` | Arithmetic functions |
| `divisor_sigma`, `all_divisors`, `ramanujan_sum` | Divisor sums |
| `dirichlet_convolution`, `dirichlet_inverse` | Dirichlet products of sequences |
| `primes_up_to`, `prime_count`, `nth_prime` | Sieve, Lucy_Hedgehog counting, n-th prime |
| `kronecker_symbol` | Kronecker symbol |
| `multiplicative_order`, `is_primitive_root`, `primitive_root` | Units modulo m |
| `discrete_log` | Least exponent, Pohlig-Hellman and baby-step giant-step; any base and modulus |
| `roots_mod`, `square_roots_mod` | Every k-th root modulo any m |

The Jacobi symbol, the Chinese remainder theorem and modular inverses are in
[`nimblecas.numbertheory`](numbertheory.md).

## Types

| Name | Meaning |
| :--- | :--- |
| `PocklingtonWitness` | `prime` (q, a prime divisor of n - 1) and `base` (a, with a^(n-1) = 1 and gcd(a^((n-1)/q) - 1, n) = 1). |
| `PocklingtonStep` | `n` and its `witnesses`. One step is recorded for each number above the Miller-Rabin bound, the certified number first. |
| `PrimalityCertificate` | `steps`. Returned by `certify_prime`; checked by `verify_certificate`. |
| `PrimePower` | `prime`, `exponent`, and `proved` (false when the prime is only a Baillie-PSW probable prime). |
| `Factorization` | `primes` (the prime powers, ascending), `unfactored` (composites left when the budget ran out) and `complete()`, which is true when `unfactored` is empty. |
| `IntegerRoot` | `root` (the integer k-th root) and `exact` (whether root^k equals the argument). Returned by `integer_root`. |

`certify_prime(n)` gives an empty certificate when n is below the Miller-Rabin bound, `nullopt` when n is not prime, and `not_converged` when n is probably prime but n - 1 did not factor far enough.

## Errors

| Error | Meaning |
| :--- | :--- |
| `domain_error` | An argument outside the function's domain, such as a modulus below 1 |
| `overflow` | An argument or an answer above the limits |
| `inexact` | A Dirichlet inverse that is not integral |
| `not_converged` | Undecided within the budget |

## Example

```cpp
import nimblecas.bigint;

const auto p = BigInt::from_u64(2).pow(127) - BigInt::from_u64(1);
integers::primality(p);                                        // Primality::prime
const auto c = integers::certify_prime(p);
integers::verify_certificate(p, **c);                          // true
integers::square_roots_mod(BigInt::from_u64(9), BigInt::from_u64(27));  // 3 6 12 15 21 24
integers::prime_count(10000000000ULL);                         // 455052511
```

## See also

- [Documentation hub](../Index.md)
