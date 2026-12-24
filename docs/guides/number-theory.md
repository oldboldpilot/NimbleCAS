# Number theory

**Author:** Olumuyiwa Oluwasanmi

Integers are `BigInt` values. Every function here is exact. A search that runs out of its budget
says so with `not_converged`; it never guesses.

## Which module

| Problem | Module | Function |
| :--- | :--- | :--- |
| Primality, with a certificate where one exists | `integers` | `primality` |
| Factor an integer | `integers` | `factor` |
| Modular inverse | `numbertheory` | `mod_inverse` |
| Chinese remainder theorem | `numbertheory` | `crt` |
| Pell equation x^2 - D y^2 = 1 | `diophantine` | `pell_fundamental`, `pell_general` |
| Number of representations as a sum of four squares | `diophantine` | `four_squares_count` |
| Hermite normal form over Z | `diophantine` | `hermite_normal_form` |
| Lattice reduction (LLL) | `diophantine` | `lll_reduce` |
| Counting: factorial, binomial, Catalan, Fibonacci, Stirling numbers | `bigcombinatorics` | `factorial`, `binomial`, `catalan`, `fibonacci`, `stirling_second`; with results in 64 bits: `combinatorics` |
| Bernoulli numbers | `bernoulli_polynomials` | `bernoulli_number` |
| p-adic numbers, Hensel lifting of roots | `padic` | `hensel_lift`, `padic_roots` |

## Examples

Modular inverse. From `tests/numbertheory_tests.cpp`, test `mod_inverse`. The helper `bi` in that
file builds a `BigInt` from decimal text.

```cpp
import nimblecas.bigint;
import nimblecas.numbertheory;

auto i1 = mod_inverse(BigInt::from_string("3").value(), BigInt::from_string("11").value());
// *i1 is 4, because 3 * 4 = 12 = 1 (mod 11).
```

Factorization. From `tests/integers_tests.cpp`, test `factoring`, the first check. This is the
Fermat number F5 = 2^32 + 1.

```cpp
import nimblecas.factor;

auto f = factor(BigInt::from_string("4294967297").value());
// The factors are 641 and 6700417, each with exponent 1.
```

## Limits

- The absolute value of an argument is at most 2^2048. Larger arguments return `overflow`.
- `primes_up_to` is limited to 10^7, `prime_count` to 10^11 and `nth_prime` to 10^9.
- In `discrete_log`, a prime divisor of the group order is limited to 10^12.
- `primality` and `factor` use a budget. When it runs out, the answer is `not_converged`.
- A probable prime is not a proof. `factor` reports when a prime it returns is only probable.
- `mod_inverse` needs the arguments to be coprime. Otherwise it returns `domain_error`.
- The `diophantine` functions refuse sizes above their stated limits with `overflow`.
