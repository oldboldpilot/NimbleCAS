# nimblecas.tableaux

Young tableaux: hook length formulas, Kostka numbers, Schensted insertion, the
Robinson-Schensted-Knuth correspondence, jeu de taquin, evacuation, and longest increasing
subsequences. Namespace `nimblecas::tableaux`. Everything is exact. Source: Knuth, *The Art of
Computer Programming*, section 5.1.4.

## Conventions

A `Shape` is a partition: positive row lengths that never increase. A `Tableau` is its rows from the
top. Semistandard: rows never decrease, columns increase strictly. Standard: 1 to n, each once.
Insertion is row insertion: a value replaces the first *greater* entry. The empty shape and the empty
tableau are allowed.

## Limits

| Limit | Value |
| :--- | :--- |
| Cells of a shape, in the counting functions | 5000 |
| Tableaux in `standard_tableaux` | 200000 |
| Steps for one `kostka_number` | 2000000 |
| `count_involutions` | n <= 5000 |

`kostka_number` peels off horizontal strips, so it suits small shapes; a large shape with many
different entries answers `not_implemented`.

## API

| Name | Purpose |
| :--- | :--- |
| `is_shape`, `conjugate`, `hook_lengths`, `shape_of` | Shapes. |
| `count_standard`, `count_semistandard`, `count_involutions` | The hook length and hook content formulas, and the number of involutions. |
| `kostka_number` | Semistandard tableaux of a shape with a given content. |
| `is_semistandard`, `is_standard`, `is_semistandard_skew`, `reading_word` | Predicates and the reading word (rows from the bottom). |
| `standard_tableaux`, `random_standard` | All standard tableaux of a shape; a uniform random one by the hook walk. |
| `insert`, `extract` | Row insertion and its inverse. |
| `correspondence`, `inverse_correspondence` | Two-line arrays and pairs of semistandard tableaux. |
| `from_sequence`, `to_sequence`, `involution_of` | The same for sequences and permutations. |
| `slide`, `rectify`, `evacuation` | Jeu de taquin on skew tableaux, and Schuetzenberger's involution. |
| `longest_increasing`, `longest_nondecreasing` | Positions of a longest subsequence, in O(n lg n). |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Not a shape or not a tableau of the kind required; a row that does not end in a corner; columns out of order; two different shapes; a content that does not add up to the cells; an entry outside 1 to `largest`. |
| `overflow` | A size above the limits, also of the inner shape in `rectify`. |
| `not_implemented` | A Kostka number that would take too many steps. |

## Example

```cpp
using namespace nimblecas::tableaux;

count_standard({4, 3, 2, 1});                  // 768
kostka_number({4, 2}, {2, 2, 1, 1});           // 4
const auto pair = from_sequence({7, 2, 9, 5, 3});
pair.insertion;                                // {{2, 3}, {5, 9}, {7}}
pair.recording;                                // {{1, 3}, {2, 4}, {5}}
to_sequence(pair);                             // 7 2 9 5 3
evacuation({{1, 3}, {2}}, 3);                  // {{1, 2}, {3}}
```

## See also

- [`nimblecas.sorting`](sorting.md), [`nimblecas.permutation_group`](permutation_group.md)
- [Documentation hub](../Index.md)
