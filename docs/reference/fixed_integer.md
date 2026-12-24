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
| `add_shifted(o, n)`, `subtract_shifted(o, n)` | Adds or subtracts `o >> n` in one pass. They return the carry or borrow. |
| `upper_part<Count>(n)` | The `Count` highest words of `*this << n`, for `Count < Words` and `0 <= n < kBits`. |
| `with_word_below()` | The number times 2^64, with one more word. |
| `first_word()` | The number of words of 0 at the low end; `Words` for 0. |
| `from_word(first)` | The number with 0 for the words below number `first`. |
| `*` | The exact product, with twice the words. |
| `product_from<First>(a, b)` | The product without the word products that belong below word `First`. It is too small, by less than First 2^(64 First + 64). |
| `reciprocal_of(d)` | floor((2^128 − 1) / d) − 2^64, for a word `d` with the highest bit set. |
| `divided_by(d)` | The quotient by a word `d` with the highest bit set, rounded down. |
| `divide_step(d, reciprocal)` | One word of a long division: the quotient of 2^64 `*this` by `d`; `*this` becomes the rest. Needs `*this < d`, at least 3 words, and the highest bit of `d` in word `Words - 2`; `reciprocal` is `reciprocal_of` that word. |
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
