# nimblecas.portable_math

**Author:** Olumuyiwa Oluwasanmi

Logarithm, exponential and random variates that give the same bits on every platform. `std::log`
and `std::exp` differ in the last bit between C libraries, which is enough to send a randomized
search down another path; [`nimblecas.game_search`](game_search.md) uses these functions so that a
seed means the same run everywhere. Library: `nimblecas_portable_math`.

They use only operations that IEEE 754 defines exactly (`+ - * /`, square root, scaling and
`floor`), and are compiled with contraction to fused operations off. For speed alone, prefer the
standard library.

## API

| Name | Result |
| :--- | :--- |
| `portable_log(x)` | The natural logarithm; relative error below 1e-15. |
| `portable_exp(x)` | The exponential; relative error below 1e-15 for a normal result. |
| `portable_pow(base, exponent)` | A power of a non-negative base; relative error below 1e-12. `0^0` is 1. |
| `portable_normal(rng)` | A standard normal variate (Marsaglia's polar method). |
| `portable_gamma(shape, rng)` | A gamma variate of unit scale (Marsaglia and Tsang), shape at least 1. |

## Limits

The error bounds are measured against mpmath and the C library, not proved. The
continuous methods of `nimblecas.metaheuristics`, which rest on these functions, gave the same bits
on Windows and on Linux, both x86-64; identity elsewhere rests on the construction.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | The logarithm of a number that is not positive; an argument that is not finite; a negative base; a negative power of zero; a gamma shape outside `[1, 1e15]`. |
| `overflow` | The result exceeds the largest `double`. |

## Example

From `tests/portable_math_tests.cpp`:

```cpp
portable_exp(1.0);                 // 0x1.5bf0a8b145769p+1
portable_pow(2.0, 0.5);            // 0x1.6a09e667f3bcdp+0
Rng rng = Rng::seeded(7);
portable_normal(rng);              // the same number on every platform
```

## See also

- [`nimblecas.rng`](rng.md)
- [Documentation hub](../Index.md)
