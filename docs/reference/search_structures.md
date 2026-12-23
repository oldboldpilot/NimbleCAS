# nimblecas.search_structures

**Author:** Olumuyiwa Oluwasanmi

Source: `src/search_structures/search_structures.cppm`, with the test file `tests/search_structures_tests.cpp`. The algorithms are from Knuth, *The Art of Computer Programming*, volume 3, chapter 6 and section 5.2.3.

Search in sorted ranges, trees for known frequencies, balanced trees, digital trees, hash tables,
Bloom filters, disjoint sets, prefix sums, segment trees and priority queues. Namespace
`nimblecas::structures`.

```cpp
import nimblecas.search_structures;
```

## Conventions

- Every structure is a value. It can be copied and moved, and its nodes are indices into its own vectors.
- Trees and hash tables are sets. They have `insert`, `erase`, `contains`, `size` and `elements`. `insert` and `erase` return whether something changed.
- A map is a set of pairs. Order or hash only the first member.
- `valid()` checks every invariant. It is meant for tests and takes linear time or more.
- The order must be a strict weak order (`less`). Equal keys must give equal hash values.

## Limits

- `optimal_search_tree`: at most 5000 keys. There must be one more miss than hits.
- `BTree::make`: order at least 3.
- `BloomFilter::make`: at most 2^33 bits and 2^16 hash functions.
- `bloom_plan`: the size is at most 2^40 bits. `bloom_error_rate_exact` takes at most 10^8 steps.
- `DisjointSets::make` and `FenwickTree::make` (and `from`): at most 2^27 elements (`kMostElements`).
- `SkipList`: at most 40 levels (`kMaxLevels`).
- `CuckooSet`: at most 24 attempts to place the keys (`kMaxAttempts`). Inserting more than two keys with the same hash value fails.
- `linear_probing_cost` and `double_hashing_cost`: the load must be from 0 up to, not including, 1.
- `bloom_plan`: the false positive rate must be above 0 and below 1.
- The `*_cost` functions are asymptotic. A small table deviates from them.
- `merge` of two queues copies the nodes of the second queue. It takes time in proportion to that queue. The second queue is empty afterwards, and its handles are no longer valid.

## Types

| Name | Meaning |
| :--- | :--- |
| `Search` | The result of a search in a sorted range: `position` (the index of an equal element, or nothing) and `probes` (the number of elements looked at). |
| `PlannedTree` | An optimal binary search tree: `nodes` (the children of each key), `root` and `cost` (the sum of frequency times comparisons). |
| `AlphabeticTree` | A tree with weighted leaves in a fixed order: `levels` (the depth of each leaf, from left to right) and `cost` (the sum of weight times depth). |
| `ProbeCost` | Expected probes: `hit` for a successful search and `miss` for an unsuccessful one. |
| `BloomPlan` | `bits` (the size of the filter) and `hashes` (the number of hash functions). |
| `QueueHandle` | Names one node of a queue that supports `decrease`. Good only while the element is in the queue. |
| `AvlTree<Key>`, `RedBlackTree<Key>`, `SplayTree<Key>`, `Treap<Key>`, `SkipList<Key>`, `BTree<Key>` | Ordered sets. `Less` defaults to `std::less`. |
| `Trie`, `PatriciaTree`, `TernarySearchTree` | Sets of byte strings (`std::string_view` keys). |
| `DigitalSearchTree` | A set of 64-bit numbers with a key in every node (6.3): `insert`, `erase`, `contains`, `probes` (nodes looked at), `size`, `elements` (sorted), `valid`. The path to n random keys is about lg n long, and never above 64. |
| `ChainedHashSet<Key>`, `LinearProbingSet<Key>`, `DoubleHashingSet<Key>`, `RobinHoodSet<Key>`, `CuckooSet<Key>` | Hash sets. `Hash` defaults to `std::hash`. |
| `BloomFilter<Key>` | A set that may report a key that was never inserted. |
| `DisjointSets` | A partition of 0 to n - 1. |
| `FenwickTree` | Prefix sums of `int64` values. |
| `SegmentTree<T, Op>` | Products of ranges under an associative operation with an identity. |
| `LeftistHeap<Key>`, `BinomialHeap<Key>`, `PairingHeap<Key>`, `FibonacciHeap<Key>` | Priority queues; the least key comes out first. The last two also have `decrease`. |

## API

### Searching a sorted range

Each function takes a sorted range, a value, and an optional `less`. It returns a `Search`. On an unsorted range the answer may be a miss, and no access is out of range.

| Function | Parameters and result |
| :--- | :--- |
| `bisection_search(range, value, less)` | Halving. At most floor(lg n) + 1 probes. |
| `uniform_search(range, value, less)` | Halving with step sizes that depend only on n. |
| `fibonacci_search(range, value, less)` | Steps that are Fibonacci numbers, so only additions and subtractions are used. |
| `galloping_search(range, value, less)` | Doubles the step from the front, then halves. About 2 lg p probes for an element at position p. |
| `interpolation_search(sorted, value)` | For `int64` values. Probes where the value would be if the elements were evenly spaced. About lg lg n probes for uniform data. The worst case is 2 lg n. |

### Trees for known frequencies

| Function | Parameters and result |
| :--- | :--- |
| `optimal_search_tree(hits, misses)` | The `PlannedTree` of least cost for keys 0 to n - 1. `hits[i]` is the count of key i. `misses[i]` is the count of values between keys i - 1 and i, so there is one more miss than hit. Knuth's method, in O(n^2) time and space. |
| `alphabetic_tree(weights)` | The `AlphabeticTree` of least cost whose leaves keep the given order. By the method of Garsia and Wachs. |
| `linear_probing_cost(load)`, `double_hashing_cost(load)` | The `ProbeCost` in a large table at a load (Knuth's analysis). |

### Balanced trees, tries and skip lists

| Type | Operations |
| :--- | :--- |
| `AvlTree<Key>` | `insert`, `erase`, `contains`, `size`, `elements` (sorted), `height`, `rank(key)` (the number of smaller keys), `select(k)` (the key at position k, or domain error), `valid`. Heights of the two subtrees of a node differ by at most one. |
| `RedBlackTree<Key>` | The set operations, `height` and `valid`. A left-leaning red-black tree. |
| `SplayTree<Key>` | The set operations; `access(key)` moves a key to the root and returns whether it was there; `root()` gives the key at the root. A single operation can take linear time. |
| `Treap<Key>(seed)` | The set operations, with the balance from random priorities drawn from `seed`. |
| `SkipList<Key>(seed)` | The set operations, with `levels()`. |
| `BTree<Key>::make(order)` | A multiway tree. Returns a domain error for an order below 3. Set operations, `order()` and `height()`. |
| `Trie` | `insert`, `erase`, `contains`, `size`, `elements`, `with_prefix(prefix)`, `longest_prefix_of(text)`, `node_count`, `valid`. |
| `PatriciaTree` | `insert`, `erase`, `contains`, `size`, `elements`, `with_prefix(prefix)`, `valid`. |
| `TernarySearchTree` | `insert`, `erase`, `contains`, `size`, `elements`, `matching(pattern)` where `?` matches any one character, `valid`. |

### Hash sets

| Type | Operations |
| :--- | :--- |
| `ChainedHashSet<Key>` | `insert`, `erase`, `contains`, `size`, `elements`, `longest_chain`, `valid`. |
| `LinearProbingSet<Key>`, `DoubleHashingSet<Key>`, `RobinHoodSet<Key>` | The set operations, `probes(key)` (the number of slots looked at), `capacity`, `valid`. |
| `CoalescedHashSet<Key>` | Hashing with lists inside the table (6.4), which can be full: the set operations and `probes`, `capacity`, `valid`. A key whose place is taken goes to the free place with the greatest number, and no address leads to the upper 14 per cent of the places. |
| `CuckooSet<Key>` | `insert`, `erase`, `contains`, `size`, `elements`, `capacity`, `valid`. `insert` returns a `Result<bool>` and fails with `not_converged`, leaving the set unchanged. |

### Bloom filter

| Function or type | Parameters and result |
| :--- | :--- |
| `bloom_plan(keys, rate)` | The smallest `BloomPlan` for `keys` keys with the false positive rate `rate` (strictly between 0 and 1), by the usual formulas. |
| `bloom_error_rate(plan, keys)` | The false positive rate after `keys` keys. It treats the bits as independent, so it is slightly low. |
| `bloom_error_rate_exact(plan, keys)` | The same rate without that assumption, from the distribution of the number of bits set. |
| `BloomFilter<Key>::make(plan)` | An empty filter for the plan. |
| `insert(key)`, `may_contain(key)` | `may_contain` is never false for an inserted key. It may be true for a key never inserted. |
| `plan()`, `bits_set()` | The plan of the filter, and the number of bits set. |

### Disjoint sets and sums

| Type | Operations |
| :--- | :--- |
| `DisjointSets::make(n)` | Each element alone. |
| `unite(a, b)` | Joins the sets of a and b. Returns `false` if they were together already. |
| `together(a, b)`, `representative(x)`, `set_size(x)` | Whether a and b are in one set; the representative of x; the size of x's set. |
| `set_count()`, `sets()`, `valid()` | The number of sets; the sets, each ascending, ordered by least element; and an invariant check. |
| `FenwickTree::make(n)`, `from(values)` | `n` zeros, or the given `int64` values. |
| `add(at, change)` | Adds `change` to the value at `at`. |
| `prefix_sum(count)`, `range_sum(first, last)` | The sum of the first `count` values, or of the values from `first` up to `last`. |
| `count_reaching(target)` | The least count whose prefix sum is at least `target`, for values that are not negative. `size() + 1` if the whole sum is less. |

### Segment tree

| Type | Operations |
| :--- | :--- |
| `SegmentTree<T, Op>(values, identity, op)` | Builds the tree. `Op` defaults to addition. The operation need not be commutative. |
| `set(at, value)` | Replaces the element at `at`. |
| `product(first, last)` | The product of elements `first` to `last - 1`, and the identity for an empty range. |
| `size()` | The number of elements. |

### Priority queues

| Type | Operations |
| :--- | :--- |
| `LeftistHeap<Key>`, `BinomialHeap<Key>`, `PairingHeap<Key>`, `FibonacciHeap<Key>` | `push(key)`, `top()`, `pop()`, `merge(other)`, `size()`. `top` and `pop` return a domain error on an empty queue. `push` returns nothing in the first two types. In `PairingHeap` and `FibonacciHeap`, `push` returns a `QueueHandle`. |
| `PairingHeap<Key>`, `FibonacciHeap<Key>` | `decrease(handle, key)` replaces a key by one that is not greater. A domain error if the element was popped or the key is greater. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | An index, position or range out of bounds; an order below 3 in `BTree::make`; an empty queue in `top` or `pop`; a stale handle, or a greater key, in `decrease`; no weights in `alphabetic_tree`; a number of misses that is not one more than the hits in `optimal_search_tree`; a rate or load outside its interval; zero bits or hashes in a Bloom filter. |
| `overflow` | A sum that does not fit (`FenwickTree`, `alphabetic_tree`, `optimal_search_tree`); more than 5000 keys in `optimal_search_tree`; more than 2^27 elements in `DisjointSets` or `FenwickTree`; a filter above 2^33 bits or 2^16 hash functions; a plan above 2^40 bits; more than 10^8 steps for `bloom_error_rate_exact`. |
| `not_converged` | `CuckooSet::insert` when no table of a reasonable size separates the keys. The set is unchanged. |

## Example

From the test `heights` and the test `priority queues` in `tests/search_structures_tests.cpp`.

```cpp
using namespace nimblecas::structures;

AvlTree<int> tree;
for (int i = 0; i < 1000; ++i) { tree.insert(i); }
tree.height();                   // 10
tree.select(999).value();        // 999

FibonacciHeap<int> heap;
const auto nine = heap.push(9);          // a QueueHandle
heap.push(5);
heap.decrease(nine, 1);
heap.pop();                      // 1

const std::uint64_t hits[] = {3, 2, 1, 2, 4};
const std::uint64_t misses[] = {1, 2, 1, 1, 1, 2};
optimal_search_tree(hits, misses)->cost;  // 47
```

## See also

- [`sorting`](sorting.md): the sorting algorithms that prepare the data for searching.
- [`filter`](filter.md): static filters for a fixed set of keys.
- [`string_search`](string_search.md): string matching and suffix arrays.
- [Documentation hub](../Index.md)
