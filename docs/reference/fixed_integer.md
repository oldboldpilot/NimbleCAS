# `nimblecas.fixed_integer` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/fixed_integer/fixed_integer.cppm` · Tests: `tests/fixed_integer_tests.cpp`, `tests/fuzz/fixed_integer_fuzz.cpp`

Unsigned integers of a fixed number of 64-bit words, without memory from the heap. The fraction of
[`widefloat`](widefloat.md) and the powers modulo a number in [`bigint`](bigint.md) use it. For integers
of any size use `bigint`.

```cpp
import nimblecas.fixed_integer;
```

`FixedInteger<Words>` holds 0 to 2^(64 Words) − 1. The code is the same on every platform. It uses
products of 128 bits, which clang has everywhere; wider `_BitInt` exist on x86-64, but not on arm64.

| Member | Meaning |
| :--- | :--- |
| `FixedInteger(word)`, `FixedInteger(words)` | From one word, or from an array with the lowest word first. |
| `words()`, `highest()` | All words, or the highest one. |
| `is_zero()`, `leading_zeros()` | `leading_zeros` of 0 is the number of bits, `kBits`. |
| `part<Count, First>()` | `Count` words from number `First` on, with 0 for words that are not there. |
| `<<`, `>>` | Shifts by `n >= 0`; 0 when `n >= kBits`. |
| `+`, `-` | Modulo 2^(64 Words). |
| `add(o)`, `subtract(o)` | In place. They return the carry or borrow. |
| `subtract_product(o, factor)` | Subtracts `o * factor`, for one word `factor`. Returns what is missing above the highest word. |
| `*` | The exact product, with twice the words. |
| `<=>`, `==` | By value. |
| `montgomery_inverse(n)` | −1/n modulo 2^64, for an odd `n`. |
| `montgomery_product(a, b, n, inverse)` | a b / 2^kBits modulo the odd `n`, for `a, b < n`. |

```cpp
using nimblecas::FixedInteger;
const FixedInteger<2> x = FixedInteger<2>{1} << 100;       // 2^100
const FixedInteger<4> square = x * x;                      // 2^200, exact
square.leading_zeros();                                    // 55
```

The time of an operation depends on the values. Do not use it for secret keys.

## See also

- [Documentation hub](../Index.md) · [`bigint`](bigint.md) · [`widefloat`](widefloat.md)
