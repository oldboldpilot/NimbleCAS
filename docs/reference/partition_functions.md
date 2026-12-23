# `nimblecas.partition_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/partition_functions/partition_functions.cppm`

Counts of combinatorial analysis, computed exactly, DLMF chapter 26. The module has the partitions of an integer with restrictions, the plane partitions, and the lattice paths. Other numbers are in other modules. The binomial, multinomial, Catalan, Bell, Euler, Eulerian and Stirling numbers, p(n) and the derangements are in `nimblecas.bigcombinatorics`. The Gaussian polynomials are in `nimblecas.q_polynomials`. The partitions themselves are in `nimblecas.combinatorial_generation`. All results are exact, and every function returns a `Result`.

| Function | Signature | Definition |
|---|---|---|
| `PartitionRule` | `enum class PartitionRule { any, distinct, odd, distinct_odd, differ_by_two, differ_by_three, one_or_four_mod_5, one_or_five_mod_6 }` | the condition on the parts of a partition, DLMF 26.10(i). See the table below. |
| `restricted_partitions` | `auto restricted_partitions(PartitionRule rule, std::int64_t n) -> Result<BigInt>` | the number of partitions of n that satisfy the rule |
| `partitions_at_most` | `auto partitions_at_most(std::int64_t k, std::int64_t n) -> Result<BigInt>` | p_k(n), the partitions into at most k parts, or into parts not above k, DLMF 26.9(i) |
| `partitions_in_box` | `auto partitions_in_box(std::int64_t k, std::int64_t m, std::int64_t n) -> Result<BigInt>` | p_k(<= m, n), the partitions with at most k parts, each not above m, DLMF 26.9(i) |
| `composition_count` | `auto composition_count(std::int64_t n) -> Result<BigInt>` | c(n), the number of all compositions of n |
| `composition_count` | `auto composition_count(std::int64_t n, std::int64_t k) -> Result<BigInt>` | c_k(n), the compositions of n into exactly k parts, DLMF 26.11 |
| `plane_partitions` | `auto plane_partitions(std::int64_t n) -> Result<BigInt>` | pp(n), DLMF 26.12(ii) |
| `boxed_plane_partitions` | `auto boxed_plane_partitions(std::int64_t r, std::int64_t s, std::int64_t t) -> Result<BigInt>` | the plane partitions inside a box r x s x t, DLMF 26.12(i). r, s and t are at most 200. |
| `symmetric_plane_partitions` | `auto symmetric_plane_partitions(std::int64_t r, std::int64_t t) -> Result<BigInt>` | the symmetric plane partitions in the box r x r x t, DLMF 26.12(i) |
| `cyclic_plane_partitions` | `auto cyclic_plane_partitions(std::int64_t r) -> Result<BigInt>` | the cyclically symmetric plane partitions in the box r x r x r, DLMF 26.12(i) |
| `totally_symmetric_plane_partitions` | `auto totally_symmetric_plane_partitions(std::int64_t r) -> Result<BigInt>` | the totally symmetric plane partitions in the box r x r x r, DLMF 26.12(i) |
| `descending_plane_partitions` | `auto descending_plane_partitions(std::int64_t r) -> Result<BigInt>` | the descending plane partitions with no part above r, DLMF 26.12(i) |
| `delannoy_number` | `auto delannoy_number(std::int64_t m, std::int64_t n) -> Result<BigInt>` | D(m, n) of Delannoy, DLMF 26.6(i) |
| `motzkin_number` | `auto motzkin_number(std::int64_t n) -> Result<BigInt>` | M(n) of Motzkin, DLMF 26.6(i) |
| `narayana_number` | `auto narayana_number(std::int64_t n, std::int64_t k) -> Result<BigInt>` | N(n, k) of Narayana, DLMF 26.6(i) |
| `schroeder_number` | `auto schroeder_number(std::int64_t n) -> Result<BigInt>` | r(n) of Schroeder, DLMF 26.6(i) |

The enumerators of `PartitionRule`:

| Enumerator | Meaning |
|---|---|
| `any` | no condition. The count is p(n). |
| `distinct` | all parts are different. The count is p(D, n). |
| `odd` | all parts are odd. The count is p(O, n). |
| `distinct_odd` | the parts are different and odd. The count is p(DO, n). |
| `differ_by_two` | the parts differ by at least 2. The count is p(D2, n). |
| `differ_by_three` | the parts differ by at least 3, and the multiples of 3 differ by at least 6. The count is p(D'3, n). |
| `one_or_four_mod_5` | the parts are 1 or 4 mod 5. This is the Rogers and Ramanujan case. |
| `one_or_five_mod_6` | the parts are 1 or 5 mod 6. This is Schur's case. |

## Limits and accuracy

The results are exact.

- `restricted_partitions`, `partitions_at_most`, `partitions_in_box` and the compositions: n above 10000 returns `not_implemented`.
- The plane partitions and the lattice paths: n above 2000 returns `not_implemented`.
- The plane partitions in a box, with a symmetry, and descending: r, s and t are at most 200.

## Errors

| Error | When |
|---|---|
| `domain_error` | a negative argument. The module also returns `domain_error` for a `PartitionRule` value that is not one of the eight enumerators. |
| `not_implemented` | n above 10000 (2000 for plane partitions and lattice paths); a box dimension above 200 |

## Example

From `tests/partition_functions_tests.cpp`: `restricted_partitions(PartitionRule::any, 24)` is 1575.

```cpp
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.partition_functions;

auto p24 = nimblecas::restricted_partitions(nimblecas::PartitionRule::any, 24);  // Result<BigInt>, equal to 1575
```

## Tests

`tests/partition_functions_tests.cpp` checks the restricted partitions of 24 for all eight rules. The counts are 1575, 122, 122, 11, 54, 30, 54 and 30 in the order of the enumerators. The reference counts come from a list of all the partitions of 24. The file also checks p_k(n), the partitions in a box, and the compositions, for example c(5) = 16 and c_3(5) = 6. It checks the plane partitions and the boxed, symmetric, cyclic, totally symmetric and descending plane partitions against the named OEIS sequences. For the lattice paths it checks the Delannoy numbers on the diagonal, the Motzkin numbers, the Narayana numbers for n = 5, and the Schroeder numbers. The refusals check negative arguments and the upper limits.

`tests/fuzz/partition_functions_fuzz.cpp` checks laws that the module does not use to compute its values. For the partition theorems of DLMF 26.10(iv) it checks Euler's theorem, the Rogers and Ramanujan identity, Schur's theorem, and the fact that p(n) minus p(DO, n) is even. It checks the recurrences for p_k(n) and for the boxed partitions, and the symmetry in the box dimensions. It checks the partitions in a box against the coefficients of the Gaussian polynomials. For compositions it checks the sums over the first part. For the boxed plane partitions it checks the cases with one and two layers, and the cyclic symmetry in the dimensions. For the symmetric classes it checks that their sizes agree modulo the order of the group. It checks the ratio of consecutive descending plane partitions. It checks the series of plane partitions by MacMahon's product. For the lattice paths it checks the Delannoy recurrence and the Narayana, Schroeder and Motzkin sums. The harness also calls each function on arbitrary arguments.
