# `nimblecas.euler_products` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/euler_products/euler_products.cppm`, `tests/euler_products_tests.cpp`

Sums over the primes through the Moebius inversion of the Riemann zeta function, converging to roughly 1e-11 to 1e-13 in double precision. Includes the Mertens, twin prime, Artin, and Landau-Ramanujan constants, the prime zeta function P(s), and variants with Dirichlet characters.

```cpp
import nimblecas.euler_products;
```

## What is exact

Nothing: all values are double-precision approximations accurate to roughly 1e-11 to 1e-13 (see Finch, _Mathematical Constants_, and the OEIS entries). They are not exact rationals.

## Conventions

The prime zeta function P(s) = sum over primes p of p^(−s) requires s > 1 for convergence. All constants are dimensionless real numbers from number-theoretic products over the primes.

## API

| Name | Type and meaning |
| :--- | :--- |
| `prime_zeta(s)` | Result\<double\>; P(s) = sum over primes of p^(−s), for real s > 1 |
| `prime_zeta_mod4(s)` | Result\<double\>; sum over odd primes of χ(p) p^(−s), where χ(p) = +1 for p ≡ 1 mod 4 and −1 for p ≡ 3 mod 4 |
| `prime_zeta_residue(s, residue)` | Result\<double\>; sum over primes p ≡ residue mod 4 of p^(−s); residue must be 1 or 3 |
| `mertens_constant()` | double; γ + sum over primes of (log(1 − 1/p) + 1/p) ≈ 0.2614972128 |
| `twin_prime_constant()` | double; product over primes p ≥ 3 of (1 − 1/(p−1)^2) ≈ 0.6601618158 |
| `artin_constant()` | double; product over all primes of (1 − 1/(p(p−1))) ≈ 0.3739558136 |
| `landau_ramanujan_constant()` | double; (1/√2) times product over primes p ≡ 3 mod 4 of (1 − p^(−2))^(−1/2) ≈ 0.7642236535 |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | s is not finite or s ≤ 1 in `prime_zeta`, `prime_zeta_mod4`, or `prime_zeta_residue`; residue is not 1 or 3 in `prime_zeta_residue` |

## Example

```cpp
const auto ratio = prime_zeta(2.0).and_then([](double zeta2) {
    return prime_zeta(3.0).transform([zeta2](double zeta3) {
        return zeta2 / zeta3;
    });
});
// ratio is a Result<double> holding P(2) / P(3).
```
