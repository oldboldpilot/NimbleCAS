# nimblecas.combinatorial_generation

**Author:** Olumuyiwa Oluwasanmi

Source: `src/combinatorial_generation/combinatorial_generation.cppm` and its `.cpp` file

Every object of a kind, one after the other: tuples, permutations, combinations, compositions,
partitions, set partitions, trees, necklaces and Langford pairings. Namespace
`nimblecas::generation`. The orders follow Knuth, *The Art of Computer Programming*, volume 4A,
section 7.2.1.

```cpp
import nimblecas.combinatorial_generation;
```

## Conventions

- Objects are `Tuple`s: vectors of `std::size_t`. Elements are numbered from 0.
- A kind with no objects gives an empty sequence. The empty object counts: there is one permutation of nothing.
- An object of more than `kMostEntries` (2^20) entries is an overflow.

## Sequences

A generator gives a `Sequence<C>`, a lazy input range that holds only the object it stands at. It is
a value: it can be copied and read again with another `begin()`. It works with range-for and
`std::views`. The reference an iterator gives is good until the iterator moves, so copy what must be
kept.

- `tuples`, `gray_tuples` and `multiset_permutations` return a `Sequence` directly. Their size is set by their argument.
- The other generators return `Result<Sequence<...>>`. A size above a limit is an `overflow`.

Each `Sequence` has `begin()`, `end()` (a `std::default_sentinel_t`) and `first()`, which gives the
cursor at the first object if there is one.

## Limits

- Objects of more than 2^20 entries (`kMostEntries`).
- `balanced_gray_code`: 1 to 24 bits.
- `de_bruijn_sequence`: at most 2^26 digits.
- `langford_pairings`: n at most 16. A step is a search that can take exponential time in n.
- `combination_unrank`: n at most 2^20, and k or n - k at most 2^15 when both are above it.
- `parentheses_unrank`: at most 2^15 pairs.

## Types

| Name | Meaning |
| :--- | :--- |
| `Tuple` | A vector of `std::size_t`: the object of most generators. |
| `Sequence<C>` | A lazy range over the objects of cursor type `C`, as described above. |
| `Cursor` | A concept: a copyable type with `current()` giving the object and `advance()` moving to the next, returning false past the last. |
| `CombinationOrder` | `revolving_door` or `chase`: the order of the step-by-step combinations (`revolving_door` and `homogeneous_combinations`). |
| `LinkedTree` | `left` and `right`: for each node, the optional index of its left and right child. Nodes are in preorder, and the root is 0. |
| `BigInt` | An exact integer, from `nimblecas.bigint`. Ranks use it. |

Each cursor type is the element type of the `Sequence` returned by the generator or generators named in its row. Its `current()` gives the object, and `advance()` moves on and returns false past the last one.

| Cursor type | Generator or generators |
| :--- | :--- |
| `TupleCursor` | `tuples` |
| `GrayTupleCursor` | `gray_tuples` |
| `ArrangementCursor` | `permutations_of`, `multiset_permutations` |
| `PlainChangesCursor` | `plain_changes` |
| `HeapCursor` | `heap_permutations` |
| `CombinationCursor` | `combinations_of` |
| `GrayCombinationCursor` | `revolving_door`, `homogeneous_combinations` |
| `CompositionCursor` | `compositions` |
| `FixedCompositionCursor` | `compositions_into` |
| `PartitionCursor` | `partitions` |
| `FixedPartitionCursor` | `partitions_into` |
| `SetPartitionCursor` | `set_partitions` |
| `ParenthesesCursor` | `nested_parentheses` |
| `BinaryTreeCursor` | `binary_trees` |
| `RootedTreeCursor` | `rooted_trees` |
| `FreeTreeCursor` | `free_trees` |
| `LyndonCursor` | `lyndon_words` |
| `NecklaceCursor` | `necklaces` |
| `LangfordCursor` | `langford_pairings` |
| `TopologicalOrderCursor` | `topological_orders` |

## API

### Tuples and Gray codes

| Function | Takes and returns |
| :--- | :--- |
| `tuples(radices)` | Every tuple t with 0 <= t[i] < `radices[i]`, in lexicographic order. A radix of 0 gives none. |
| `gray_tuples(radices)` | The same tuples from 0 ... 0 in reflected Gray order: each step changes one entry, by one. Loopless: constant time per step (Algorithm H, 7.2.1.1). |
| `gray_code(k)` | The k-th number in the binary reflected Gray order: k XOR (k shifted right by one). |
| `gray_rank(code)` | The position of a Gray code word in that order: the inverse of `gray_code`. |
| `balanced_gray_code(bits)` | A cyclic Gray code of `bits` bits, as the coordinates to flip at each of the 2^bits steps. The numbers of flips of any two coordinates differ by at most two (Robinson and Cohn). Domain error outside 1 to 24 bits. |
| `de_bruijn_sequence(m, n)` | The lexicographically first cycle of m^n digits below m in which every word of length n occurs once, from Lyndon words. Domain error for m = 0 or n = 0. |

### Permutations

| Function | Takes and returns |
| :--- | :--- |
| `permutations_of(n)` | The permutations of 0 ... n-1 in lexicographic order. |
| `multiset_permutations(items)` | The different arrangements of the items, which may repeat, in lexicographic order. |
| `plain_changes(n)` | The permutations by plain changes (Algorithm P): each step exchanges two neighbours, and so does the step from the last permutation back to the first. |
| `heap_permutations(n)` | The permutations by Heap's method: each step exchanges two items. |
| `permutation_rank(arrangement)` | The number of arrangements before this one in lexicographic order, as `BigInt`. Repeated items are allowed. |
| `permutation_unrank(items, rank)` | The arrangement of the items with that rank. Domain error if there is none. |

### Combinations

| Function | Takes and returns |
| :--- | :--- |
| `combinations_of(n, k)` | The k-element subsets of 0 ... n-1, each as an ascending list, in lexicographic order of the lists. |
| `revolving_door(n, k)` | The k-subsets such that each step puts one element in and takes one out, and so does the step from the last to the first (7.2.1.3). |
| `homogeneous_combinations(n, k)` | The k-subsets such that in each step one element moves by one or two places, over no other element (Chase's order). |
| `combination_rank(n, chosen)` | The rank of an ascending list among the k-subsets of n, in the order of `combinations_of`, as `BigInt`. Domain error unless the list ascends and is below n. Overflow for n of 2^63 or more. |
| `combination_unrank(n, k, rank)` | The subset of that rank. Domain error if there is no such rank. |

### Compositions and partitions

| Function | Takes and returns |
| :--- | :--- |
| `compositions(n)` | The ordered sums of positive parts that add to n, in lexicographic order. There are 2^(n-1) for n > 0. |
| `compositions_into(n, k)` | The compositions of n with exactly k parts, in lexicographic order. |
| `partitions(n)` | The partitions of n with descending parts, from {n} down to {1, ..., 1}, in lexicographic order. |
| `partitions_into(n, k)` | The partitions of n with exactly k parts, in colexicographic order (Algorithm H, 7.2.1.4). |
| `set_partitions(n)` | The partitions of the set 0 ... n-1, as restricted growth strings: entry i is the block of i, and the blocks are numbered by their least elements (7.2.1.5). |
| `blocks_of(growth)` | The blocks of a restricted growth string, each a list of elements. Domain error if an entry is above the number of blocks before it. |

### Trees and parentheses

| Function | Takes and returns |
| :--- | :--- |
| `nested_parentheses(n)` | The balanced strings of n pairs, in lexicographic order with `(` before `)` (7.2.1.6). |
| `parentheses_rank(text)` | The place of a balanced string in that order, as `BigInt`. Domain error if the string is not balanced. |
| `parentheses_unrank(n, rank)` | The balanced string of n pairs with that rank. Domain error if the rank is too large. |
| `binary_trees(n)` | All binary trees with n nodes, in the order of their parenthesis strings. |
| `tree_of_parentheses(text)` | The `LinkedTree` of a string of the form `(` left `)` right. Domain error for a string that is not balanced. |
| `parentheses_of_tree(tree)` | The string of a tree. Domain error unless the nodes are numbered in preorder. |
| `rooted_trees(n)` | The rooted trees with n nodes up to isomorphism, for n > 0, each as the levels of its nodes in preorder (the root has level 0). Of the orders of the subtrees, the lexicographically greatest is given (Beyer and Hedetniemi). |
| `free_trees(n)` | The unrooted trees with n nodes up to isomorphism, each with its root at its centre (Wright, Richmond, Odlyzko and McKay). |
| `parents_of(levels)` | For each node but the root, the index of its parent, or nothing for the root. Domain error unless the first level is 0, every other level is positive, and no level exceeds the one before it by more than 1. |

### Necklaces, Lyndon words and Langford pairings

| Function | Takes and returns |
| :--- | :--- |
| `lyndon_words(m, n)` | The words of length 1 to n over the letters 0 ... m-1 that are less than all their proper suffixes, in lexicographic order (Duval). |
| `topological_orders(n, relations)` | Every order of 0 ... n-1 in which `a` comes before `b` for each relation (a, b), in lexicographic order; none when the relations have a cycle. Overflow for more than 2^20 items or relations. |
| `necklaces(m, n)` | The words of length n over m letters that are least among their rotations, in lexicographic order. |
| `langford_pairings(n)` | The rows of 1, 1, ..., n, n with k numbers between the two copies of k, in lexicographic order. A row and its reversal both count. The answer is empty at once unless n is 0 or 3 modulo 4. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A rank out of range; a relation of an item that is not below n; a list that does not ascend or is not below n; a string that is not balanced; links, levels or a growth string that describe no tree or partition; `balanced_gray_code` outside 1 to 24 bits; m or n of zero in `de_bruijn_sequence`. |
| `overflow` | An object of more than 2^20 entries; more than 16 Langford pairs; a de Bruijn sequence of more than 2^26 digits; `combination_unrank` with n above 2^20, or with both k and n - k above 2^15; `parentheses_unrank` above 2^15 pairs; a combination rank for n of 2^63 or more. |

## Example

From the tests in `tests/combinatorial_generation_tests.cpp`.

```cpp
import nimblecas.bigint;

using namespace nimblecas::generation;

// partitions_into(9, 3) begins {7, 1, 1}, {6, 2, 1}, {5, 3, 1}, {4, 4, 1}, {5, 2, 2}, ...
std::ranges::distance(permutations_of(4).value());  // 24

permutation_unrank({0, 1, 2, 3, 4, 5, 6, 7, 8, 9}, BigInt::from_i64(999999)).value();
// {2, 7, 8, 3, 9, 1, 5, 4, 6, 0}

std::ranges::distance(free_trees(10).value());  // 106
```

## See also

- [`bigcombinatorics`](bigcombinatorics.md): counts of these objects, exact for large sizes.
- [`tableaux`](tableaux.md): permutations and tableaux.
- [`sorting`](sorting.md): inversions and the sorts of permutations.
- [Documentation hub](../Index.md)
