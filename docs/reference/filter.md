# `nimblecas.filter` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/filter/filter.cppm` · Tests: `tests/filter_tests.cpp`

Binary Fuse Filters (`BinaryFuse8`, `BinaryFuse16`) implementing Graf & Lemire's 3-wise
XOR filter for $O(1)$ negative-rejection membership queries with zero false negatives.
Provides `predefined_function_filter()` for fast built-in function rejection during
parsing and `hash_string_64` / `filter_mix64` for structural-fingerprint identity recall.

```cpp
import nimblecas.filter;
```

Depends on [`core`](core.md).

## Honesty boundary

A Binary Fuse filter guarantees **zero false negatives** for all inserted keys and a
bounded false-positive rate ($\approx 2^{-8}$ for `BinaryFuse8`, $\approx 2^{-16}$ for
`BinaryFuse16`). Positive hits must always be confirmed against the exact backing table.

## API

| Symbol | Role |
| :--- | :--- |
| `BinaryFuse8` / `BinaryFuse16` | 8-bit and 16-bit Binary Fuse filters (`build`, `build_strings`, `contains`, `contains_string`, `size`, `table_size`). |
| `filter_mix64` / `hash_string_64` | Deterministic 64-bit SplitMix64 and FNV-1a+SplitMix64 hashing. |
| `predefined_function_filter()` | Prebuilt `BinaryFuse16` over NimbleCAS's 52 built-in mathematical functions. |

## Filter members

| Name | Meaning |
| :--- | :--- |
| `BinaryFuseFilter<FingerprintT>` | The template behind `BinaryFuse8` and `BinaryFuse16`. |
| `BinaryFuseFilter::bit_width()` | The bits per fingerprint: 8 for `BinaryFuse8`, 16 for `BinaryFuse16`. |
| `BinaryFuseFilter::build_strings(names)` | Builds the filter from strings, hashed by `hash_string_64`. |

## See also

- [Documentation hub](../Index.md)
