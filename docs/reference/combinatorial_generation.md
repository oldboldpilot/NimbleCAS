# nimblecas.combinatorial_generation

Every object of a kind, one after the other: tuples, permutations, combinations, partitions, trees
and words. Namespace `nimblecas::generation`. Source: Knuth, *The Art of Computer Programming*,
volume 4A, section 7.2.1.

## Sequences

A generator gives a `Sequence`, a lazy input range that holds only the object it stands at. It is a
value: it can be copied, and read again with another `begin()`. It works with range-for and
`std::views`. The reference an iterator gives is good until the iterator moves.

The generators return `Result<Sequence>`, with an error for sizes above the limits below; only
`tuples`, `gray_tuples` and `multiset_permutations`, whose size is that of their argument, return the
sequence itself.

A kind without objects is an empty sequence, never an error; the empty object counts as one. Elements
are numbered from 0. The lists are as long as the counting functions of `nimblecas.bigcombinatorics`
say, so read them with a limit: `langford_pairings` can even take exponential time for one step.

## Functions

| Name | Order |
| :--- | :--- |
| `tuples`, `gray_tuples` | Mixed radix: lexicographic; reflected Gray, one entry changes by 1 (loopless). |
| `gray_code`, `gray_rank` | The k-th binary reflected code word, and the inverse. |
| `balanced_gray_code` | A cycle whose coordinates flip equally often, up to 2 (Robinson and Cohn). |
| `de_bruijn_sequence` | The first cycle that has every word once, from Lyndon words. |
| `permutations_of`, `multiset_permutations` | Lexicographic. |
| `plain_changes` | Exchange of neighbours (Johnson, Trotter). |
| `heap_permutations` | Exchange of two items (Heap). |
| `permutation_rank`, `permutation_unrank` | Lexicographic rank, repeated items allowed. |
| `combinations_of` | Lexicographic. |
| `revolving_door` | One element in, one out, cyclically. |
| `homogeneous_combinations` | One element moves by 1 or 2 over no other one (Chase). |
| `combination_rank`, `combination_unrank` | Lexicographic rank. |
| `compositions`, `compositions_into` | Ordered sums; lexicographic. |
| `partitions`, `partitions_into` | Unordered sums: from {n} down; colexicographic for k parts. |
| `set_partitions`, `blocks_of` | Restricted growth strings; the blocks of one. |
| `nested_parentheses`, `parentheses_rank`, `parentheses_unrank` | Lexicographic. |
| `binary_trees`, `tree_of_parentheses`, `parentheses_of_tree` | In the order of the strings. |
| `rooted_trees`, `free_trees`, `parents_of` | Up to isomorphism, as levels in preorder. |
| `lyndon_words`, `necklaces` | Lexicographic. |
| `topological_orders` | Every order that keeps given relations; lexicographic. |
| `langford_pairings` | Lexicographic; a row and its reversal both count. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A rank out of range; a relation of an item that does not exist; a list that does not ascend; a string that is not balanced; links, levels or a growth string of no tree or partition; `balanced_gray_code` outside 1 to 24 bits; no digits in `de_bruijn_sequence`. |
| `overflow` | Objects of more than 2^20 entries (`kMostEntries`); more than 16 Langford pairs; a de Bruijn sequence of more than 2^26 digits; `combination_unrank` with n above 2^20 or both k and n - k above 2^15; `parentheses_unrank` above 2^15 pairs; sizes above the range of `int64`. |

## Example

```cpp
using namespace nimblecas::generation;

for (const Tuple& p : partitions_into(9, 3).value()) { /* 7 1 1, 6 2 1, 5 3 1, ... */ }

permutations_of(4).transform([](auto all) { return std::ranges::distance(all); });  // 24

permutation_unrank({0, 1, 2, 3, 4, 5, 6, 7, 8, 9}, BigInt::from_i64(999999));
                                  // 2 7 8 3 9 1 5 4 6 0
std::ranges::distance(free_trees(10).value());  // 106
```

## See also

- [`nimblecas.bigcombinatorics`](bigcombinatorics.md): how many there are.
- [Documentation hub](../Index.md)
