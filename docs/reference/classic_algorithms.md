# nimblecas.classic_algorithms

Trees on indices, Huffman codes, models of storage allocation, and some famous small algorithms.
Namespace `nimblecas::classic`. Source: Knuth, *The Art of Computer Programming*, chapters 1 and 2,
section 3.1 and the introduction to chapter 7.

## Trees

Nodes are the numbers 0, ..., n-1. Nothing recurses, so deep trees are safe.

| Name | Purpose |
| :--- | :--- |
| `BinaryTree`, `is_tree` | Links to the left and right children, and the root. |
| `preorder`, `inorder`, `postorder`, `level_order` | The four walks; the first and third for a `Forest` too. |
| `tree_from_orders` | The tree with a given preorder and inorder. |
| `same_shape` | Whether two trees differ in the names of the nodes only. |
| `ThreadedTree` | Empty links lead to the neighbours in inorder: `next`, `previous`, `first`, `insert_left`, `insert_right`. |
| `Forest`, `to_binary_tree`, `to_forest` | Ordered forests and the natural correspondence. |
| `forest_isomorphism`, `free_tree_isomorphism` | A map of the nodes, or none; O(n lg n) comparisons of short lists. |

## Codes and storage

| Name | Purpose |
| :--- | :--- |
| `huffman_code` | A canonical prefix code of least cost for any radix. |
| `encode`, `decode` | With any prefix code. |
| `FitPool` | First, next, best and worst fit, with holes joined at release. |
| `BuddyPool` | The binary buddy system. |

The pools hold no storage. They are models for the study of fragmentation.

## Circles, decks, cycles and squares

| Name | Purpose |
| :--- | :--- |
| `josephus_order`, `josephus_survivor` | Each m-th person leaves the circle; the order, or the last one. |
| `perfect_shuffle`, `shuffle_order`, `shuffles_to_place` | Out- and in-shuffles; how many restore the deck; which bring the top card to a place. |
| `floyd_cycle`, `brent_cycle` | Start and length of the cycle of an iterated function, in constant space. |
| `magic_square`, `is_magic_square` | One for each order but 2. |
| `is_latin`, `are_orthogonal` | Checks. |
| `orthogonal_latin_squares` | q - 1 of them for a prime power q. |
| `orthogonal_mate` | A mate of a given square, or the certainty that there is none. |

## Limits

`orthogonal_mate` lists all transversals first. It is quick up to order 7; for order 10 expect
`not_converged` with the usual budget. `magic_square` stops at order 4000 and
`orthogonal_latin_squares` at 128; `josephus_order` takes up to 2^26 people and the shuffles 2^26 cards.
`josephus_survivor` works up to n = 2^62 if m is small.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Links that are no tree or forest; orders of no tree; no weights or a radix below 2; a code with prefixes or an empty word; digits that are no words; a block of size 0 or one that is not in use; every 0-th person; an odd deck; a place outside; no magic square; a square that is not Latin; no prime power. |
| `overflow` | A cost beyond 64 bits; no hole large enough; sizes above the limits. |
| `not_converged` | The budget of a cycle or of `orthogonal_mate` is used up; more than 2^26 steps in `josephus_survivor`. |

## Example

```cpp
const std::vector<std::uint64_t> weights{45, 13, 12, 16, 9, 5};
const auto code = huffman_code(weights).value();   // cost 224; the first word is 0
josephus_survivor(41, 3).value();                  // 30
shuffle_order(52, Shuffle::out).value();           // 8
```

## See also

- [`nimblecas.graph`](graph.md), [`nimblecas.combinatorial_generation`](combinatorial_generation.md), [`nimblecas.search_structures`](search_structures.md)
- [Documentation hub](../Index.md)
