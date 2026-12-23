# nimblecas.string_search

**Author:** Olumuyiwa Oluwasanmi

Source: `src/string_search/string_search.cppm`

Matching of one or many patterns, suffix arrays and automata, palindromes, Lyndon words and
approximate matching. Namespace `nimblecas::strings`.

```cpp
import nimblecas.string_search;
```

## Conventions

- A text is a sequence of bytes, compared as unsigned numbers. Zero bytes are ordinary bytes. There is no notion of characters of more than one byte.
- Every search reports all occurrences, overlapping ones too, as ascending start positions.
- An empty pattern occurs at each of the n + 1 positions of a text of n bytes.

## Limits

- `shift_and`: a pattern of at most 64 bytes.
- `approximate_search`: bit-parallel for a pattern of at most 64 bytes. Longer patterns take O(n m) time.
- `SuffixAutomaton`: at most 2n states for a text of n bytes.

## Types

| Name | Meaning |
| :--- | :--- |
| `Positions` | A vector of start positions (`std::size_t`). |
| `PatternMatch` | `position` (where it starts) and `pattern` (the index of the pattern in the list given to `PatternSet`). |
| `Transformed` | `last` (the last column of the sorted rotations) and `row` (the place of the text itself among them). |
| `PalindromeCounts` | `odd`: for each byte i, the palindromes centred on it, of lengths 1, 3, ..., 2 odd[i] - 1. `even`: for each gap before byte i, the palindromes of lengths 2, 4, ..., 2 even[i]. |
| `ApproximateMatch` | `end` (the position just behind the last byte of the match) and `distance` (the fewest edits from the pattern to a substring that ends there). |
| `PatternSet` | A class: the Aho-Corasick automaton of a list of patterns. Empty and repeated patterns are allowed. |
| `SuffixAutomaton` | A class: the smallest deterministic automaton that accepts the suffixes of a text. |

## API

### One pattern

| Function | Takes and returns |
| :--- | :--- |
| `border_lengths(text)` | For each prefix of the text, the length of its longest proper border: a prefix that is also a suffix and is not the whole prefix. |
| `smallest_period(text)` | The least p > 0 with text[i] = text[i + p] wherever both exist. 0 for the empty text. |
| `z_function(text)` | For each position, the length of the longest common prefix of the text and its suffix there. The whole length at position 0. |
| `knuth_morris_pratt(text, pattern)` | The occurrences, by the method of Knuth, Morris and Pratt: at most 2n comparisons, and the text is read once. |
| `z_search(text, pattern)` | The occurrences, through the Z function of the pattern followed by the text. Linear. |
| `boyer_moore(text, pattern)` | The occurrences, with both rules of Boyer and Moore. Often far fewer than n comparisons; n m at worst. |
| `horspool(text, pattern)` | The occurrences, with Horspool's version of the rule, using the last byte of the window only. |
| `rabin_karp(text, pattern, seed)` | The occurrences, by a rolling hash that finds the candidates; each candidate is compared, so the answer does not depend on the hash. `seed` (default 1) chooses the hash function. |
| `shift_and(text, pattern)` | The occurrences, with one machine word of state (Baeza-Yates and Gonnet). `Result`: not implemented for a pattern of more than 64 bytes. |

### Many patterns

| Member | Takes and returns |
| :--- | :--- |
| `PatternSet(patterns)` | Builds the automaton: a trie of the patterns, with links to the longest suffix that is also in the trie. Takes a span of strings. |
| `find_all(text)` | Every `PatternMatch` in the text, sorted. Time is linear in the text and the matches. |
| `state_count()` | The number of states of the automaton. |

### Suffix structures

| Function | Takes and returns |
| :--- | :--- |
| `suffix_array(text)` | The start positions of the suffixes in lexicographic order, a prefix before its extensions, by doubling the length compared. O(n lg n). |
| `common_prefixes(text, suffixes)` | For each entry i of the suffix array, the length of the longest common prefix of the suffixes at places i - 1 and i; 0 for i = 0 (Kasai's linear method). Domain error unless the array is the suffix array of the text. |
| `suffix_array_search(text, suffixes, pattern)` | The occurrences of `pattern`, by binary search in the suffix array, then sorted. Domain error when the array's length or an entry shows that it is not the array of the text. The array is not checked to be sorted: that would take longer than the search. |
| `longest_repeated(text)` | The longest substring with at least two occurrences; the lexicographically first one if there are several. Empty if there is none. |
| `burrows_wheeler(text)` | The transform of Burrows and Wheeler: a `Transformed`. |
| `inverse_burrows_wheeler(transformed)` | The text of a transform. Domain error for a value that is not the transform of any text. |

### Suffix automaton

| Member | Takes and returns |
| :--- | :--- |
| `SuffixAutomaton(text)` | Builds the automaton. Every substring is a path from its start. |
| `contains(word)` | Whether `word` is a substring of the text. |
| `occurrences(word)` | The number of occurrences of `word`. `occurrences("")` is n + 1. |
| `distinct_substrings()` | The number of distinct non-empty substrings. |
| `longest_common(other)` | The first longest substring of `other` that the text also contains. |
| `state_count()` | The number of states. |

### Palindromes and Lyndon words

| Function | Takes and returns |
| :--- | :--- |
| `palindromes(text)` | `PalindromeCounts` by Manacher's linear method. |
| `longest_palindrome(text)` | The first longest palindrome, as a string. |
| `lyndon_factors(text)` | The factorization of the text into Lyndon words that never increase (Duval). A Lyndon word is less than all its proper suffixes. |
| `least_rotation(text)` | The first position where the lexicographically least rotation starts. 0 for the empty text. |

### Approximate matching

| Function | Takes and returns |
| :--- | :--- |
| `common_subsequence(a, b)` | A longest sequence of bytes that both texts contain in the same order, not necessarily together, by Hirschberg's method: O(|a| |b|) time and linear space. |
| `approximate_search(text, pattern, most)` | Every end position where some substring is within `most` edits of the pattern, with its distance. Edits are insertions, deletions and replacements of one byte. Bit-parallel (Myers) for a pattern of up to 64 bytes. |
| `mismatch_search(text, pattern, most)` | Every start position where the window differs from the pattern in at most `most` bytes. |

The edit distance of two texts, and the length of a common subsequence of integers, are in
`nimblecas.search`.

## Errors

| Error | When |
| :--- | :--- |
| `not_implemented` | `shift_and` with a pattern of more than 64 bytes. |
| `domain_error` | `common_prefixes` when the array is not the suffix array of the text; `suffix_array_search` when its length or an entry shows that; `inverse_burrows_wheeler` for a value that is not a transform. |

## Example

From the tests in `tests/string_search_tests.cpp`.

```cpp
using namespace nimblecas::strings;

suffix_array("banana");                             // 5 3 1 0 4 2
longest_repeated("banana");                         // "ana"
SuffixAutomaton("banana").distinct_substrings();    // 15
approximate_search("surgery", "survey", 2).back();  // end 7, distance 2
lyndon_factors("banana");                           // b, an, an, a
```

## See also

- [`search`](search.md): the edit distance of two texts and the search of sequences of integers.
- [`search_structures`](search_structures.md): tries and similar structures.
- [Documentation hub](../Index.md)
