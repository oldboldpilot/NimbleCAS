# nimblecas.search_structures

Search in sorted ranges, trees for known frequencies, balanced trees, digital trees, hash tables,
Bloom filters, disjoint sets, range sums and priority queues. Namespace `nimblecas::structures`.
Source: Knuth, *The Art of Computer Programming*, volume 3, chapter 6 and section 5.2.3.

## Conventions

Every structure is a value: it can be copied and moved, and its nodes are indices into its own
vectors. Trees and hash tables are sets with `insert`, `erase`, `contains`, `size` and `elements`;
`insert` and `erase` return whether something changed. For a map, store pairs and compare or hash the
first member. `valid()` checks every invariant and is meant for tests: it takes linear time or more.

The order must be a strict weak order, and equal keys must have equal hashes. Hash values are
scrambled, so `std::hash` of an integer will do.

## Structures

| Name | Purpose |
| :--- | :--- |
| `AvlTree` | Heights differ by at most one (6.2.3). Also `rank`, `select`, `height`. |
| `RedBlackTree` | Left-leaning red-black tree, a 2-3 tree in binary form. |
| `SplayTree` | Self-adjusting; `access` moves a key to the root, `root` returns it. A single step can take linear time. |
| `Treap`, `SkipList` | Random balance from a seed; O(lg n) expected. |
| `BTree` | Multiway tree (6.2.4); `make(order)` with an order of at least 3. |
| `Trie`, `PatriciaTree`, `TernarySearchTree` | Sets of byte strings (6.3): `with_prefix`, `longest_prefix_of`, `matching` with `?`. |
| `ChainedHashSet`, `LinearProbingSet`, `DoubleHashingSet`, `RobinHoodSet`, `CuckooSet` | Hash tables (6.4); `probes` counts the slots looked at. |
| `DigitalSearchTree` | Numbers of 64 bits, with a key in every node (6.3). |
| `CoalescedHashSet` | Hashing with lists inside the table, which can be full (6.4). |
| `BloomFilter` | A set without false negatives; `may_contain` may be wrong for a key never inserted. |
| `DisjointSets` | `make(n)`, `unite`, `together`, `representative`, `set_size`, `sets`. |
| `FenwickTree` | Prefix sums of `int64` with overflow checks; `make(n)`, `from`, `add`, `prefix_sum`, `range_sum`, `count_reaching`. |
| `SegmentTree` | Products of ranges in any associative operation; `set`, `product`. |
| `LeftistHeap`, `BinomialHeap` | Priority queues with `push`, `top`, `pop`, `merge`. |
| `PairingHeap`, `FibonacciHeap` | The same with `decrease` through a `QueueHandle`. |

`merge` of two queues copies the nodes of the second one, so it takes time in proportion to it. The
second queue is empty afterwards, and its handles are no longer good.

## Functions

| Name | Purpose |
| :--- | :--- |
| `bisection_search`, `uniform_search`, `fibonacci_search`, `galloping_search`, `interpolation_search` | The position of an equal element, and the number of elements looked at (6.2.1). |
| `optimal_search_tree` | The search tree of least cost for given frequencies of hits and misses, O(n^2) (6.2.2). |
| `alphabetic_tree` | The tree of least cost for weighted leaves in a fixed order (Garsia and Wachs). |
| `linear_probing_cost`, `double_hashing_cost` | Expected probes at a load, in the limit of a large table. |
| `bloom_plan`, `bloom_error_rate`, `bloom_error_rate_exact` | Size of a Bloom filter and its false positive rate. |

## Honesty

`bloom_error_rate` treats the bits as independent and is slightly low; `bloom_error_rate_exact` does
not, and is exact up to rounding. Both assume independent hash values. The `*_cost` functions are
asymptotic: a small table deviates from them.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | An index, rank or range out of bounds; an order below 3; an empty queue; a stale handle or a greater key in `decrease`; no weights; a wrong number of misses; a load or rate outside its interval. |
| `overflow` | A sum that does not fit (`FenwickTree`, the planned trees); more than 5000 keys in `optimal_search_tree`; more than 2^27 elements in `DisjointSets` or `FenwickTree`; a filter above 2^33 bits or 2^16 hash functions, a plan above 2^40 bits, or above 10^8 steps for the exact rate. |
| `not_converged` | `CuckooSet::insert` when three keys have the same hash value. The set is unchanged. |

## Example

```cpp
using namespace nimblecas::structures;

AvlTree<int> tree;
for (int i = 0; i < 1000; ++i) { tree.insert(i); }
tree.height();     // 10
tree.select(999);  // 999

FibonacciHeap<int> heap;
const auto nine = heap.push(9);
heap.push(5);
heap.decrease(nine, 1);
heap.pop();        // 1

optimal_search_tree(hits, misses)->cost;
```

## See also

- [`nimblecas.sorting`](sorting.md), [`nimblecas.filter`](filter.md): static filters for a fixed set of keys.
- [Documentation hub](../Index.md)
