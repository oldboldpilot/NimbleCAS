# `nimblecas.filter` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/filter/filter.cppm`, `src/filter/filter.cpp` · Tests: `tests/filter_tests.cpp`, `tests/fuzz/filter_fuzz.cpp`

Membership filters: small tables that say "certainly not in the set" or "probably in the set". A key of the set is
always found. A foreign key is found with a small probability, so the caller asks the exact table when the filter says yes.

```cpp
import nimblecas.filter;
```

Depends on [`core`](core.md) and [`rng`](rng.md).

## Which one

| The set | Type | Memory per key | Share of foreign keys that are found |
| :--- | :--- | :--- | :--- |
| Fixed | `BinaryFuse8` | 1.13 bytes for a large set | 2^-8 |
| Fixed | `BinaryFuse16` | 2.26 bytes for a large set | 2^-16 |
| Fixed, fewer than about 20000 keys | `XorFilter8`, `XorFilter16` | 1.23 and 2.46 bytes, and 32 or 64 bytes more | 2^-8, 2^-16 |
| Keys are added and erased | `CuckooFilter` | 2.1 bytes in a full filter, up to twice that in general | at most 2^-13 |

The xor filter is that of Graf and Lemire (ACM JEA 25, 2020), the binary fuse filter that of Graf and Lemire (ACM JEA 27,
2022), and the cuckoo filter that of Fan, Andersen, Kaminsky and Mitzenmacher (CoNEXT 2014).

## Limits

- Every key of the set is found. Confirm a positive answer with the exact table.
- Probability that a foreign key is found: 2^-8 for 8-bit filters, 2^-16 for 16-bit filters, at most 2^-13 for `CuckooFilter`.
- `kMaxFilterKeys` = 2^28 elements. `not_implemented` is returned above this limit.
- Hash functions are fixed and deterministic (FNV-1a then SplitMix64), so somebody who chooses the keys can force false positives. A key of the set is still always found.
- A cuckoo filter refuses a key when it has no room for it, which happens near `slot_count()` keys. A refused key changes nothing.
- A key that is inserted twice is there twice. After eight times there is no room for it.
- Erase only a key that was inserted. For another key with the same fingerprint, a key of the set would be erased.
- An empty filter rejects every query.

## API

Everything is in the namespace `nimblecas`. `build`, `build_strings` and `make` return a `Result`.

| Symbol | Meaning |
| :--- | :--- |
| `hash_string_64` | Stable 64-bit hash of a string view: FNV-1a then SplitMix64. Same on all platforms. Constexpr. |
| `kMaxFilterKeys` | Maximum keys of any filter: 2^28. |
| `XorSlots` | Class computing three slot indices for a hash in three equal table thirds. |
| `FuseSlots` | Class computing three slot indices for a hash in three segments of power-of-two length. |
| `ThreeWiseFilter` | Template class for a fixed set: `ThreeWiseFilter<Fingerprint, Slots>`. |
| `XorFilter` | Type alias for `ThreeWiseFilter<Fingerprint, XorSlots>`. |
| `XorFilter8` | Type alias for `XorFilter<std::uint8_t>`. |
| `XorFilter16` | Type alias for `XorFilter<std::uint16_t>`. |
| `BinaryFuseFilter` | Type alias for `ThreeWiseFilter<Fingerprint, FuseSlots>`. |
| `BinaryFuse8` | Type alias for `BinaryFuseFilter<std::uint8_t>`. |
| `BinaryFuse16` | Type alias for `BinaryFuseFilter<std::uint16_t>`. |
| `CuckooFilter` | Class for dynamic membership: insert, erase, and contains. |
| `predefined_function_filter` | Function returning a prebuilt `BinaryFuse16` over 52 built-in mathematical functions. |

### ThreeWiseFilter members

| Member | Signature | Meaning |
| :--- | :--- | :--- |
| `build` | `static auto build(std::span<const std::uint64_t>) -> Result<ThreeWiseFilter>` | Build filter from 64-bit keys, deduplicating. Empty input gives empty filter. |
| `build_strings` | `static auto build_strings(std::span<const std::string_view>) -> Result<ThreeWiseFilter>` | Build filter from strings, hashed by `hash_string_64`. |
| `contains` | `[[nodiscard]] auto contains(std::uint64_t key) const noexcept -> bool` | True if key is in the filter (or false positive). |
| `contains_string` | `[[nodiscard]] auto contains_string(std::string_view name) const noexcept -> bool` | True if hashed string is in filter. Equivalent to `contains(hash_string_64(name))`. |
| `size` | `[[nodiscard]] auto size() const noexcept -> std::size_t` | Number of unique keys inserted. Zero for empty filter. |
| `table_size` | `[[nodiscard]] auto table_size() const noexcept -> std::size_t` | Fingerprint table size in elements. |
| `bit_width` | `[[nodiscard]] auto bit_width() const noexcept -> std::size_t` | Bits per fingerprint: 8 for 8-bit filters, 16 for 16-bit filters. |

### XorSlots members

| Member | Signature | Meaning |
| :--- | :--- | :--- |
| `XorSlots(keys)` | `explicit XorSlots(std::size_t keys)` | The places for that many keys: 1.23 times as many, and 32. |
| `table_size()` | `[[nodiscard]] auto table_size() const noexcept -> std::size_t` | The number of fingerprints in the table. |
| `places(hash)` | `[[nodiscard]] auto places(std::uint64_t hash) const noexcept -> std::array<std::uint32_t, 3>` | The three places of a hash value, one in each third. |

### FuseSlots members

| Member | Signature | Meaning |
| :--- | :--- | :--- |
| `FuseSlots(keys)` | `explicit FuseSlots(std::size_t keys)` | The places for that many keys, by table 1 of the article. |
| `table_size()` | `[[nodiscard]] auto table_size() const noexcept -> std::size_t` | The number of fingerprints in the table. |
| `places(hash)` | `[[nodiscard]] auto places(std::uint64_t hash) const noexcept -> std::array<std::uint32_t, 3>` | The three places of a hash value, in three segments that follow each other. |

### CuckooFilter members

| Member | Signature | Meaning |
| :--- | :--- | :--- |
| `make` | `static auto make(std::size_t capacity) -> Result<CuckooFilter>` | Create filter with room for capacity keys at 95% fill. Buckets are a power of two. |
| `insert` | `[[nodiscard]] auto insert(std::uint64_t key) -> bool` | Add a key. True if added; false if no room (up to 500 cuckoo moves attempted). |
| `erase` | `auto erase(std::uint64_t key) -> bool` | Remove a key once; false if not found. Only call with keys that were inserted. |
| `contains` | `[[nodiscard]] auto contains(std::uint64_t key) const noexcept -> bool` | True if key is in the filter (or false positive). |
| `size` | `[[nodiscard]] auto size() const noexcept -> std::size_t` | Number of keys currently in the filter. |
| `slot_count` | `[[nodiscard]] auto slot_count() const noexcept -> std::size_t` | Total fingerprint slots (4 per bucket). Keys fill 95 of 100 at capacity. |

## Errors

| Error | When |
| :--- | :--- |
| `not_implemented` | Requested keys above `kMaxFilterKeys` (2^28). |
| `not_converged` | Building a `ThreeWiseFilter` failed after 100 attempts. One attempt fails with a probability below 0.2, so this is not expected to happen. |

## When a filter pays

One thread on an x86-64 server, Release build, nanoseconds for one look-up.

**Names.** The set is the 9250 names of the catalogue. The columns say how many of 100 names that are asked for exist.

| Method | 0 | 10 | 50 | 100 | Build | Memory |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| only `hash_string_64` | 14.2 | 14.3 | 14.6 | 14.3 | | |
| `std::unordered_set` | 20.6 | 22.8 | 27.1 | 16.7 | 374 µs | |
| hash table, open addressing | 22.7 | 26.6 | 33.8 | 23.3 | 179 µs | 262144 bytes |
| `BinaryFuse8` alone | 17.6 | 17.9 | 18.1 | 18.2 | 448 µs | 11776 bytes |
| `BinaryFuse8`, then the table | 17.6 | 22.3 | 32.8 | 25.3 | 627 µs | 273920 bytes |
| `CuckooFilter` alone | 18.7 | 21.1 | 29.4 | 18.5 | 314 µs | 32768 bytes |

For ten thousand names in memory most of the time is the hash of the text. The filter saves 3 to 5 ns when no name
exists, at most as much when a tenth of them exist, and nothing or less when half of them do. So the catalogue has no filter.

**Numbers.** The keys are 64-bit numbers, and none of those that are asked for exists.

| Keys | `BinaryFuse8` | `XorFilter8` | `std::unordered_set` | Build `BinaryFuse8` | Build `XorFilter8` |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10^4 | 1.6 | 1.1 | 11.6 | 36 ns a key | 38 ns a key |
| 10^6 | 1.6 | 1.1 | 27.3 | 74 ns a key | 89 ns a key |
| 10^7 | 1.6 | 1.1 | 47.3 | 114 ns a key | 208 ns a key |

The table has 1.28 fingerprints a key for 10^4 keys and 1.13 from 10^6 keys on (binary fuse), and 1.23 (xor).
Measured share of foreign keys that are found: 3.90e-3 to 3.94e-3 with 8 bits (expected: 2^-8 = 3.91e-3), 1.4e-5 to
1.7e-5 with 16 bits (expected: 2^-16 = 1.53e-5).

A filter pays in front of a large or remote table when most keys are absent.

## Example

From `tests/filter_tests.cpp` and `tests/fuzz/filter_fuzz.cpp`.

```cpp
const std::vector<std::string_view> names{"sin", "cos", "tan", "sqrt"};
const bool perhaps = BinaryFuse8::build_strings(names)
                         .transform([](const BinaryFuse8& f) { return f.contains_string("sin"); })
                         .value_or(true);  // true: ask the exact table. false would be certain.

const bool left = CuckooFilter::make(1000)
                      .transform([](CuckooFilter f) { return f.insert(1) && f.insert(2) && f.erase(2) && f.contains(1); })
                      .value_or(false);  // true
```

## See also

- [`rng`](rng.md) — SplitMix64 and other hash functions
- [Documentation hub](../Index.md)
