# `nimblecas.portable_math` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/portable_math/portable_math.cppm`, `portable_math.cpp`

Logarithm, exponential, power and random variates that give the same bits on every platform.
The C library functions `std::log` and `std::exp` can differ in the last bit between libraries.
One such bit can send a randomized search down another path. These versions use only operations
that IEEE 754 defines exactly (`+`, `-`, `*`, `/`, square root, scaling and `floor`), with
contraction to fused operations switched off. So a seed gives the same run everywhere.
[`game_search`](game_search.md) and other randomized modules use them for this reason. For speed
alone, prefer the standard library.

```cpp
import nimblecas.portable_math;
```

Depends on [`rng`](rng.md) (for the variates).

## Limits

- `portable_log` has a relative error below 1e-15 for positive finite `x`.
- `portable_exp` has a relative error below 1e-15 where the result is a normal number. Below the smallest subnormal the result is 0.
- `portable_pow` has a relative error below 1e-12 for every result in range. The error grows with |exponent log base|.
- `portable_gamma` takes a shape from 1 to 1e15.
- `portable_normal` takes as many draws from the generator as it needs.

## API

| Name | Parameters and result |
| :--- | :--- |
| `portable_log(x)` | The natural logarithm of `x`. `x` must be positive and finite. |
| `portable_exp(x)` | e to the power `x`. `x` must be finite. Overflow above the largest double. |
| `portable_pow(base, exponent)` | `base` to the power `exponent`, for a base that is not negative. Computed as exp(exponent log base). `0^0` is 1. |
| `portable_normal(rng)` | A standard normal variate, drawn from `rng` by Marsaglia's polar method. Returns a `double` directly. |
| `portable_gamma(shape, rng)` | A gamma variate of unit scale, by Marsaglia and Tsang's method. `shape` is from 1 to 1e15. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | The logarithm of a number that is not positive; a NaN or infinite argument to `portable_exp`; a negative base; a negative power of zero; a gamma shape outside [1, 1e15]. |
| `overflow` | The result exceeds the largest `double`. |

## Example

These values are from the tests in `tests/portable_math_tests.cpp`. The tests compare them with a
tolerance, so the values are the correct results to double precision.

```cpp
import nimblecas.rng;

const double e = portable_exp(1.0).value();    // 0x1.5bf0a8b145769p+1
const double r = portable_pow(2.0, 0.5).value();  // 0x1.6a09e667f3bcdp+0, the square root of 2
Rng rng = Rng::seeded(7);
const double z = portable_normal(rng);         // the same number on every platform
```

## See also

- [`rng`](rng.md)
- [`game_search`](game_search.md)
- [Documentation hub](../Index.md)
