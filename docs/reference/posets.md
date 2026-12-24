# nimblecas.posets

Finite partially ordered sets and lattices. Namespace `nimblecas::posets`.
Elements are `0, ..., n-1`. An order is built once with `Poset::from_relations` and never changes.

## API

### The order

| Name | Purpose |
| :--- | :--- |
| `Poset`, `from_relations` | A finite order: the least one with the given pairs `a <= b`. |
| `size`, `at_most`, `comparable` | Number of elements; `a <= b`; whether `a` and `b` compare. |
| `covers`, `minimal`, `maximal` | Pairs `a < b` with nothing between (Hasse diagram); the ends. |
| `up_set`, `down_set`, `interval` | Elements above `a`, below `a`, and between `a` and `b`. |
| `linear_extension`, `dual`, `restricted_to` | Least-first list; upside-down order; sub-order. |

### Constructions

| Name | Purpose |
| :--- | :--- |
| `chain`, `antichain` | `0 < 1 < ... < n-1`; or `n` elements with nothing comparable. |
| `subset_lattice`, `partition_lattice` | Subsets by inclusion; partitions, finer below coarser. |
| `divisor_lattice` | Divisors of `n` by divisibility. |
| `disjoint_sum`, `ordinal_sum`, `product` | One order beside, or above, another; pairs. |
| `ideal_lattice` | All down-sets by inclusion, as an `IdealLattice`. |

### Chains and antichains

| Name | Purpose |
| :--- | :--- |
| `longest_chain` | One longest chain, least first. |
| `chain_decomposition` | A largest antichain, and fewest chains covering all elements (Dilworth). |
| `levels`, `rank_function` | Antichains by level; the level of each element, or nullopt. |
| `chain_counts` | `f_k`: the number of chains of `k` elements. |
| `count_linear_extensions` | The number of linear extensions. |

### Moebius functions

| Name | Purpose |
| :--- | :--- |
| `moebius`, `moebius_from` | `mu(a, b)`; `mu(a, x)` for all `x`. |
| `zeta_transform`, `moebius_transform` | Sum over the elements below; and its inverse. |
| `zeta_polynomial` | `Z(m)`, the number of multichains, as a polynomial in `m`. |
| `characteristic_polynomial` | Of a graded order with a least element. |

### Lattices and dimension

| Name | Purpose |
| :--- | :--- |
| `join`, `meet` | Least upper bound and greatest lower bound, or nullopt. |
| `examine_lattice` | A `LatticeReport`: lattice, distributive, modular, complemented flags. |
| `join_irreducible` | Elements that cover exactly one other. |
| `realizer` | Fewest linear orders whose common relation is the order. |

### Types

| Name | Purpose |
| :--- | :--- |
| `Elements`, `Pair` | `std::vector<std::size_t>`; a pair of elements. |
| `IdealLattice`, `ChainDecomposition` | `order` and `ideals`; `antichain` and `chains`. |

## Limits

- `examine_lattice` gives all flags false for an empty order or one that is not a lattice.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `from_relations`: an element is `n` or more, or the pairs go round in a circle. |
| `domain_error` | `at_most`, `comparable`, `interval`, `moebius`: an element is not in the order. |
| `domain_error` | `up_set`, `down_set`, `moebius_from`, `join`, `meet`: not in the order. |
| `domain_error` | `restricted_to`: too many elements, a repeat, or one not in the order. |
| `domain_error` | `zeta_transform`, `moebius_transform`: the list is not one value per element. |
| `domain_error` | `divisor_lattice`: `n` is 0. |
| `overflow` | `from_relations` and any order above 4096 elements, including `product` and sums. |
| `overflow` | `subset_lattice` above 12 things; `partition_lattice` above 7 things. |
| `overflow` | `divisor_lattice` or `ideal_lattice`: more than 4096 divisors or ideals. |
| `overflow` | `chain_counts`: pairs `a < b` times the longest chain is above 2^26. |
| `overflow` | `count_linear_extensions`: more than 2^18 down-sets. |
| `overflow` | `zeta_polynomial`: a longest chain of more than 64 elements. |
| `overflow` | `examine_lattice` above 512 elements; `realizer` above 128, or `budget` spent. |
| `not_converged` | `divisor_lattice`: `n` does not factor into proved primes. |
| `undefined_value` | `zeta_polynomial`: empty. `characteristic_polynomial`: not graded. |
| `undefined_value` | `characteristic_polynomial`: not one least element. |

## Example

From `tests/posets_tests.cpp`, in the `subsets` test:

```cpp
import nimblecas.bigint;

auto big(std::int64_t x) -> BigInt { return BigInt::from_i64(x); }

const auto cube = subset_lattice(4).value();
t.expect(count_linear_extensions(subset_lattice(3).value()) == big(48) && count_linear_extensions(cube) == big(1680384), "linear extensions");
```

The lattice of the subsets of 4 things has 1680384 linear extensions.

## See also

- [discrete-coverage.md](discrete-coverage.md)
- [combinatorial_generation.md](combinatorial_generation.md)
- [boolean_functions.md](boolean_functions.md)
- [Documentation hub](../Index.md)
