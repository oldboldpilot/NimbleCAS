# nimblecas.sorting

Internal and external sorting, selection, merging, sorting networks, inversions and the number of
comparisons they need. Namespace `nimblecas::sorting`. Section numbers refer to Knuth, *The Art of
Computer Programming*, volume 3.

## Conventions

A sort takes a random access range, a strict weak order and a projection, and works in place. An
order that is not a strict weak order (NaN among doubles, for example) gives a permutation of the
input in an unspecified order; it never reads or writes out of range. The functions do not count
their work. `measure` runs any of them on a copy of the input and returns the comparisons and moves.

## Limits

| Limit | Value |
| :--- | :--- |
| Lines of a constructed network | 4096 |
| Lines for `sorts_everything` | 24 |
| `optimal_network` | up to 10 lines |
| `minimum_comparisons` | n <= 22 |
| `comparison_lower_bound` | n <= 5000 |
| `merge_insertion_comparisons` | n <= 10^7 |

The tapes of `polyphase_merge` and `external_sort` are simulated in memory: the functions show and
count the method, and do no input or output.

## API

| Name | Stable | Purpose |
| :--- | :--- | :--- |
| `insertion_sort`, `binary_insertion_sort` | yes | Insertion (5.2.1). |
| `shell_sort` with `halving_gaps`, `hibbard_gaps`, `pratt_gaps`, `ternary_gaps`, `sedgewick_gaps`, `ciura_gaps` | no | Diminishing increments; any sequence that ends in 1. |
| `bubble_sort` | yes | Exchange of neighbours (5.2.2). |
| `quick_sort` | no | Median of three, short parts by insertion, depth at most lg n. Quadratic at worst. |
| `selection_sort`, `heap_sort`, `bottom_up_heap_sort` | no | Selection (5.2.3). |
| `merge_sort`, `natural_merge_sort`, `in_place_merge_sort` | yes | Merging (5.2.4): by halves, by existing runs, and by rotation without a buffer. |
| `sorted_order`, `rearrange` | yes | The sorted order as positions (list merging), and moving elements to it. |
| `merge_insertion_sort` | no | Ford and Johnson (5.3.1), the fewest comparisons for n <= 22. |
| `counting_sort`, `radix_sort`, `bucket_sort` | yes | Distribution (5.2, 5.2.5). |
| `radix_exchange_sort` | no | Partition by the bits of an unsigned key (5.2.2). |
| `quick_select`, `median_of_medians_select` | | The element of rank k, linear on average and always (5.3.3). |
| `min_and_max`, `least_two` | | With the fewest comparisons possible. |
| `binary_merge`, `k_way_merge` | yes | Hwang and Lin (5.3.2); a tournament of losers (5.4.1). |
| `replacement_selection` | | Sorted runs, about twice as long as the memory (5.4.1). |
| `polyphase_distribution`, `polyphase_layout`, `polyphase_merge`, `external_sort` | no | Merging on simulated tapes (5.4.2). |
| `cascade_distribution`, `cascade_layout`, `cascade_merge` | no | The cascade merge (5.4.3): passes that merge onto each tape in turn. |
| `merge_exchange_network`, `bitonic_network`, `odd_even_transposition_network`, `optimal_network` | | Networks (5.3.4). |
| `run_network`, `network_depth`, `sorts_everything` | | Use and check a network; the check uses the zero-one principle. |
| `count_inversions`, `inversion_table`, `from_inversion_table`, `major_index` | | Inversions (5.1.1). |
| `binary_insertion_comparisons`, `merge_insertion_comparisons`, `comparison_lower_bound`, `minimum_comparisons` | | Worst-case comparison counts, exact. |
| `measure` | | Comparisons and moves of any sorter. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Gaps that do not end in 1 or contain 0; a key outside its range; a digit size outside 1 to 16; a rank not below n; too few elements; no memory; fewer than 3 tapes; not a permutation or an inversion table; a comparator outside the network, or a range of another length. The range is unchanged. |
| `overflow` | A count that does not fit; more than 2^26 keys in `counting_sort`, 4096 lines of a network, 4096 tapes or 2^24 runs. |
| `not_implemented` | `optimal_network` above 10 lines, `sorts_everything` above 24, `minimum_comparisons` above 22. |

## Example

```cpp
sorting::merge_sort(people, std::ranges::greater{}, &Person::age);  // oldest first, stable

const auto run = sorting::measure(v, [](auto& r, auto less) { sorting::heap_sort(r, less); });
run.work.comparisons;

sorting::optimal_network(10)->comparators.size();                       // 29
sorting::sorts_everything(sorting::optimal_network(10).value());        // true
sorting::inversion_table(std::vector<std::size_t>{4, 8, 0, 7, 1, 5, 3, 6, 2});  // 2 3 6 4 0 2 2 1 0
```

## See also

- [`nimblecas.tableaux`](tableaux.md): permutations as pairs of tableaux.
- [Documentation hub](../Index.md)
