# nimblecas.sorting

**Author:** Olumuyiwa Oluwasanmi

Source: `src/sorting/sorting.cppm` and the `.cpp` files in `src/sorting`

Internal and external sorting, selection, merging, sorting networks, inversions and the number of
comparisons a sort needs. Namespace `nimblecas::sorting`. Section numbers refer to Knuth, *The Art of
Computer Programming*, volume 3.

```cpp
import nimblecas.sorting;
```

## Conventions

- A sort takes a random access range, a strict weak order (`less`, by default `std::ranges::less`) and a projection (`proj`, by default the identity). It works in place.
- An order that is not a strict weak order (NaN among doubles, for example) gives a permutation of the input in an unspecified order. It never reads or writes out of range.
- The functions do not count their work. `measure` runs any of them on a copy of the input and returns the comparisons and moves.
- The tapes of `polyphase_merge` and `external_sort` are simulated in memory. The functions show and count the method and do no input or output.

## Limits

| Limit | Value |
| :--- | :--- |
| Keys for `counting_sort` (`kMaxKeys`) | 2^26 |
| Lines of a constructed network (`kMaxLines`) | 4096 |
| Lines for `sorts_everything` (`kMaxZeroOneLines`) | 24 |
| Tapes for polyphase merging (`kMaxTapes`) | 4096, and at least 3 |
| Runs for `polyphase_layout` | 2^24 |
| `optimal_network` | up to 10 lines |
| `minimum_comparisons` | n <= 22 |
| `comparison_lower_bound` | n <= 5000 |
| `merge_insertion_comparisons` | n <= 10^7 |
| `radix_sort` digit size | 1 to 16 bits |

## Types

| Name | Meaning |
| :--- | :--- |
| `Comparator` | `low` and `high`: two different lines. The lesser value goes to `low`. |
| `Network` | `lines` and `comparators` (in order of use). |
| `WorkCount` | `comparisons` and `moves`. An exchange counts as three moves. |
| `Measured<T>` | `values` (as the sorter left them) and `work`. |
| `Tracked<T>` | An element that counts its moves and copies in a `WorkCount`; `value()` is what it holds. `measure` sorts these. |
| `TapeMerge<T>` | `values` (the merged output), `phases` (a phase ends when an input tape empties), `dummy_runs` (empty runs added for a perfect distribution) and `elements_moved`. |
| `PolyphaseLayout` | `runs` (for each tape, the indices of its runs) and `dummies`. |
| `ExternalSortOptions` | `memory` (1024 elements held while the runs are made) and `tapes` (6). |

## API

### Comparison sorts

| Function | Takes and returns | Stable |
| :--- | :--- | :--- |
| `insertion_sort(range, less, proj)` | Straight insertion (5.2.1). Best for short or nearly sorted input. | yes |
| `binary_insertion_sort(range, less, proj)` | Insertion that finds each place by binary search. Fewer comparisons, as many moves. | yes |
| `shell_sort(range, gaps, less, proj)` | A pass of insertion for each gap in `gaps`. `Result<void>`: a domain error unless every gap is positive and the last is 1. See the gap sequences below. | no |
| `selection_sort(range, less, proj)` | Straight selection (5.2.3): n(n-1)/2 comparisons and at most n - 1 exchanges. | no |
| `bubble_sort(range, less, proj)` | Exchange of neighbours (5.2.2), each pass ending where the last exchange was. | yes |
| `quick_sort(range, less, proj)` | Median of three as pivot, insertion for short parts (5.2.2). About 1.2 n lg n comparisons on average, of order n^2 at worst, and recursion depth at most lg n. | no |
| `heap_sort(range, less, proj)` | Heapsort (5.2.3): at most about 2 n lg n comparisons, no extra storage. | no |
| `bottom_up_heap_sort(range, less, proj)` | Heapsort that sends each hole to a leaf before it looks at the element to place. About n lg n comparisons on average. | no |
| `merge_sort(range, less, proj)` | Two-way merging of halves (5.2.4), with room for half the elements. | yes |
| `natural_merge_sort(range, less, proj)` | Merges the ascending runs the input already has (5.2.4). n - 1 comparisons for sorted input. | yes |
| `in_place_merge_sort(range, less, proj)` | Merging by rotations, with no storage beyond a stack of depth O(lg n). O(n lg^2 n) moves. | yes |
| `merge_insertion_sort(range, less, proj)` | Ford and Johnson (5.3.1): never more than `merge_insertion_comparisons(n)` comparisons. The bookkeeping is of order n^2, so it is for short inputs with costly comparisons. | no |

### Gap sequences for `shell_sort`

Each returns a vector, descending, ending in 1, with no gap of n or more except the 1.

| Function | Gaps |
| :--- | :--- |
| `halving_gaps(n)` | n/2, n/4, ... |
| `hibbard_gaps(n)` | 2^k - 1 |
| `pratt_gaps(n)` | 2^p 3^q |
| `ternary_gaps(n)` | (3^k - 1) / 2 |
| `sedgewick_gaps(n)` | 1, 5, 19, 41, 109, ... |
| `ciura_gaps(n)` | Ciura's measured gaps 1, 4, 10, 23, 57, 132, 301, 701, continued by a factor of 9/4. |

### Positions and rearrangement

| Function | Takes and returns | Stable |
| :--- | :--- | :--- |
| `sorted_order(range, less, proj)` | The positions of the elements in sorted order, as a vector. Equal elements keep their original order. The range is not changed. List merging (5.2.4). | yes |
| `rearrange(range, order)` | Moves element `order[i]` to position i for every i, along the cycles of the permutation. `Result<void>`: a domain error, and no change, unless `order` is a permutation of the positions. | |

### Distribution sorts

| Function | Takes and returns | Stable |
| :--- | :--- | :--- |
| `counting_sort(range, keys, key)` | Distribution counting (5.2). `key` gives each element a number below `keys`. Overflow above 2^26 keys. Domain error, and no change, when a key is negative or not below `keys`. | yes |
| `radix_sort(range, digit_bits, key)` | Radix sorting from the least significant digit (5.2.5), `digit_bits` bits at a time (8 by default). The key is an unsigned integer. | yes |
| `radix_exchange_sort(range, key)` | Partition on the bits of an unsigned key, from the most significant bit (5.2.2). In place. | no |
| `bucket_sort(range, key)` | Distribution into n equal parts of [0, 1), then insertion (linear on average for uniform keys). Domain error, and no change, when a key lies outside [0, 1) or is NaN. | yes |

### Selection

| Function | Takes and returns | Notes |
| :--- | :--- | :--- |
| `quick_select(range, k, less, proj)` | The element of rank k, counted from 0, by partition on one side only (5.3.3). Leaves the element at position k. Linear on average. Domain error unless k < n. | |
| `median_of_medians_select(range, k, less, proj)` | The same, with the median of medians of five as pivot: linear for every input, with a larger constant. | |
| `min_and_max(range, less, proj)` | The first least and the last greatest element as a pair, with ceil(3n/2) - 2 comparisons, the fewest possible. Domain error for an empty range. | |
| `least_two(range, less, proj)` | The least element and the least of the others, as a pair, by a knockout tournament: at most n - 2 + ceil(lg n) comparisons (5.3.3). Domain error for fewer than two elements. | |

### Merging and external sorting

| Function | Takes and returns | Stable |
| :--- | :--- | :--- |
| `binary_merge(a, b, less, proj)` | Merges two sorted vectors, lengths m <= n, by the binary merging of Hwang and Lin (5.3.2). Few comparisons when the lengths differ much. A sequence that is not sorted gives some permutation of all the elements. | yes |
| `k_way_merge(runs, less, proj)` | Merges any number of sorted runs with a tournament of losers (5.4.1): at most ceil(lg k) comparisons per element. | yes |
| `replacement_selection(values, memory, less, proj)` | Splits `values` into sorted runs with room for `memory` elements (5.4.1). Runs are about twice `memory` long on random input. Domain error for `memory` = 0. | |
| `polyphase_distribution(level, tapes)` | Runs on each of the `tapes` - 1 input tapes of a perfect polyphase distribution at `level` (5.4.2): 1, 0, ..., 0 at level 0. Domain error for fewer than 3 tapes. | |
| `polyphase_layout(runs, tapes)` | Spreads `runs` runs and the dummies needed over `tapes` - 1 tapes. `Result<PolyphaseLayout>`. Domain error for fewer than 3 tapes. | |
| `polyphase_merge(runs, tapes, less, proj)` | Merges sorted runs on `tapes` simulated tapes (5.4.2): each phase merges from all tapes but one onto that one, until the shortest is empty. Returns `TapeMerge`. | no |
| `external_sort(values, options, less, proj)` | `replacement_selection` with `options.memory`, then `polyphase_merge` with `options.tapes`. Returns `TapeMerge`. | no |
| `cascade_distribution(level, tapes)` | Runs on each input tape of the cascade merge at `level` (5.4.3). Same errors as `polyphase_distribution`. | |
| `cascade_layout(runs, tapes)` | The layout of runs and dummies for the cascade merge over `tapes` - 1 tapes. `Result<PolyphaseLayout>`. Same errors as `polyphase_layout`. | |
| `cascade_merge(runs, tapes, less, proj)` | Merges sorted runs by the cascade merge: one pass merges from all input tapes until the shortest is empty, then from the others onto that one, and so on. Better than the polyphase merge from about six tapes on. Returns `TapeMerge`. | |

### Networks

A network is a list of comparators. A comparator puts the lesser of two lines on the lower line.

| Function | Takes and returns |
| :--- | :--- |
| `merge_exchange_network(lines)` | Batcher's merge exchange, for any number of lines. It uses the fewest comparators possible for up to 8 lines. Overflow above 4096 lines. |
| `bitonic_network(lines)` | Batcher's bitonic sorter with every comparator pointing the same way. For a number of lines that is not a power of two, the next larger power without its last lines. |
| `odd_even_transposition_network(lines)` | Neighbours only, alternately from line 0 and from line 1: n(n-1)/2 comparators in n steps. |
| `optimal_network(lines)` | The fewest comparators possible, for up to 10 lines: 0, 0, 1, 3, 5, 9, 12, 16, 19, 25, 29 from 0 lines to 10. Not implemented for more. |
| `network_depth(network)` | The number of steps needed when comparators on different lines act together. Domain error for a comparator that is not between two different lines. |
| `sorts_everything(network)` | Whether the network sorts every input. The 2^n inputs of zeros and ones decide it (the zero-one principle). Not implemented above 24 lines. |
| `run_network(network, range, less, proj)` | Runs the network on a range of as many elements as it has lines. Domain error for a range of another length, or for a bad comparator. `Result<void>`. |

### Inversions and permutations

| Function | Takes and returns |
| :--- | :--- |
| `count_inversions(range, less, proj)` | The number of pairs of positions i < j whose elements are in the wrong order. |
| `inversion_table(permutation)` | For a permutation of 0 to n - 1, the number of greater elements to the left of each value v (entry v is at most n - 1 - v). Domain error when the input is not a permutation. |
| `from_inversion_table(table)` | The permutation with that table, the inverse of `inversion_table`. Domain error when an entry is too large. |
| `major_index(range, less, proj)` | The sum of the positions j, counted from 1, where element j exceeds element j + 1. |

### Comparison counts

| Function | Takes and returns |
| :--- | :--- |
| `binary_insertion_comparisons(n)` | The comparisons binary insertion needs at worst: the sum of ceil(lg k) for k = 1 to n. Overflow when it does not fit in 64 bits. |
| `merge_insertion_comparisons(n)` | The comparisons merge insertion needs at worst: the sum of ceil(lg(3k/4)). Overflow for n > 10^7. |
| `comparison_lower_bound(n)` | ceil(lg n!): no method can do with fewer in every case. Exact; overflow for n > 5000. |
| `minimum_comparisons(n)` | The least number of comparisons that suffices for every input of n elements. Known for n <= 22 (merge insertion attains it); not implemented above that. |

### Counting work

| Function | Takes and returns |
| :--- | :--- |
| `measure(values, sorter, less)` | Runs `sorter(elements, less)` on a copy of `values` and returns the `Measured` result with its `WorkCount`. The elements count their own moves and copies. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A gap that is zero or does not end in 1; a key outside its range; a digit size outside 1 to 16; a rank not below n; too few elements; no memory; fewer than 3 tapes; a rearrangement order or inversion table that is not valid; a comparator outside the network, or a range of another length. |
| `overflow` | A count that does not fit; more than 2^26 keys in `counting_sort`; more than 4096 lines of a network; more than 4096 tapes or 2^24 runs. |
| `not_implemented` | `optimal_network` above 10 lines; `sorts_everything` above 24 lines; `minimum_comparisons` above 22; `comparison_lower_bound` and the others above their limits (see the table above). |

## Example

From the tests in `tests/sorting_tests.cpp`.

```cpp
struct Person {
    std::string name;
    int age{};
    auto operator==(const Person&) const -> bool = default;
};

using namespace nimblecas::sorting;

merge_sort(people, std::ranges::greater{}, &Person::age);  // oldest first, and stable

const auto run = measure(v, [](auto& r, auto less) { heap_sort(r, less); });
run.work.comparisons;

optimal_network(10)->comparators.size();                    // 29
sorts_everything(optimal_network(10).value());              // true
optimal_network(11) == std::unexpected(MathError::not_implemented);  // true

const std::vector<std::size_t> p{4, 8, 0, 7, 1, 5, 3, 6, 2};
inversion_table(p).value();      // {2, 3, 6, 4, 0, 2, 2, 1, 0}
count_inversions(p);             // 20
major_index(p);                  // 20: descents at positions 2, 4, 6 and 8
```

## See also

- [`nimblecas.tableaux`](tableaux.md): permutations as pairs of tableaux.
- [`nimblecas.combinatorial_generation`](combinatorial_generation.md): generating the permutations these functions count.
- [Documentation hub](../Index.md)
