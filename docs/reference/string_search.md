# nimblecas.string_search

Matching of one or many patterns, suffix arrays and automata, palindromes, Lyndon words and
approximate matching. Namespace `nimblecas::strings`.

## Conventions

A text is a sequence of bytes compared as unsigned numbers; zero bytes are ordinary. Every search
reports all occurrences, overlapping ones too, as ascending start positions. An empty pattern occurs
at each of the n + 1 positions. There is no notion of characters of more than one byte.

## Functions

| Name | Purpose |
| :--- | :--- |
| `border_lengths`, `smallest_period`, `z_function` | The self-overlaps of a text, in linear time. |
| `knuth_morris_pratt`, `z_search` | One pattern in linear time. |
| `boyer_moore`, `horspool` | One pattern, skipping bytes; O(n m) at worst. |
| `rabin_karp` | Rolling hash; every candidate is compared, so the answer is exact. |
| `shift_and` | One machine word of state, for up to 64 bytes. |
| `PatternSet` | Aho-Corasick automaton: `find_all`, `state_count`. |
| `suffix_array`, `common_prefixes`, `suffix_array_search` | Sorted suffixes by doubling, O(n lg n); their common prefixes; search by bisection. |
| `longest_repeated` | A longest substring that occurs twice. |
| `burrows_wheeler`, `inverse_burrows_wheeler` | The transform and its inverse. |
| `SuffixAutomaton` | `contains`, `occurrences`, `distinct_substrings`, `longest_common`. |
| `palindromes`, `longest_palindrome` | Manacher's method. |
| `lyndon_factors`, `least_rotation` | Duval's factorization; the least cyclic shift. |
| `common_subsequence` | A longest common subsequence in linear space (Hirschberg). |
| `approximate_search` | End positions within k edits (Myers, bit-parallel up to 64 bytes). |
| `mismatch_search` | Windows with at most k replacements. |

The edit distance of two texts is in `nimblecas.search` (`edit_distance`).

## Errors

| Error | When |
| :--- | :--- |
| `not_implemented` | `shift_and` with a pattern of more than 64 bytes. |
| `domain_error` | `common_prefixes` when the array is not the suffix array of the text; `suffix_array_search` when its length or an entry shows that; `inverse_burrows_wheeler` for a value that is no transform. |

`suffix_array_search` does not check that the array is sorted: that would take longer than the search.

## Example

```cpp
using namespace nimblecas::strings;

suffix_array("banana");                             // 5 3 1 0 4 2
longest_repeated("banana");                         // "ana"
SuffixAutomaton("banana").distinct_substrings();    // 15
approximate_search("surgery", "survey", 2).back();  // end 7, distance 2
lyndon_factors("banana");                           // b, an, an, a
```

## See also

- [`nimblecas.search`](search.md), [`nimblecas.search_structures`](search_structures.md): tries.
- [Documentation hub](../Index.md)
