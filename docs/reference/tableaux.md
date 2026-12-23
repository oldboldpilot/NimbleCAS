# nimblecas.tableaux

**Author:** Olumuyiwa Oluwasanmi

Source: `src/tableaux/tableaux.cppm`

Young tableaux: hook lengths, Kostka numbers, Schensted insertion, the Robinson-Schensted-Knuth
correspondence, jeu de taquin, evacuation, and longest increasing subsequences. Namespace
`nimblecas::tableaux`. The counts are exact (`BigInt`). The source is Knuth, *The Art of Computer
Programming*, section 5.1.4.

```cpp
import nimblecas.tableaux;
```

## Conventions

- A `Shape` is a partition: positive row lengths that never increase. Rows are listed from the top (English notation).
- A `Tableau` holds its rows from the top. It is *semistandard* when rows never decrease from left to right and columns increase strictly downwards. It is *standard* when it holds 1 to n, each once.
- Insertion is row insertion: a value replaces the first *greater* entry of the first row, and that entry goes to the next row in the same way.
- The empty shape and the empty tableau are allowed everywhere.

## Limits

| Limit | Value |
| :--- | :--- |
| Cells of a shape (`kMaxCells`) | 5000 |
| Tableaux listed by `standard_tableaux` (`kMaxListed`) | 200000 |
| Steps for one Kostka number (`kMaxKostkaSteps`) | 2000000 |
| `count_involutions` | n <= 5000 |

`kostka_number` peels off horizontal strips (the cells with the greatest entry, no two in one
column), so it suits small shapes. A case that would take more steps than the limit is
`not_implemented`.

## Types

| Name | Meaning |
| :--- | :--- |
| `Entry` | A signed 64-bit integer, the value in a cell. |
| `Shape` | A vector of row lengths. |
| `Tableau` | A vector of rows, each a vector of `Entry`. |
| `Inserted` | `tableau` (the result) and `row` (where the new cell is). |
| `Extracted` | `tableau` (with its last cell taken away) and `value` (the value that had been inserted). |
| `TableauPair` | `insertion` (P) and `recording` (Q), both semistandard of one shape. |
| `Biword` | A two-line array, column by column, as pairs of an upper and a lower entry. |
| `SkewTableau` | `inner`, the row starts (never increasing; one for each row), and `rows`, which may hold empty rows. The cells of an outer shape outside the inner one. |

## API

### Shapes and counts

| Function | Takes and returns |
| :--- | :--- |
| `is_shape(shape)` | Whether the row lengths are positive and never increase. |
| `conjugate(shape)` | The column lengths. Domain error unless the argument is a shape; overflow above 5000 cells. The same checks apply to every function that takes a shape. |
| `hook_lengths(shape)` | For each cell, the number of cells to its right and below it, and itself. |
| `count_standard(shape)` | The number of standard tableaux: n! over the product of the hook lengths. Exact. |
| `count_semistandard(shape, largest)` | The number of semistandard tableaux with entries 1 to `largest`. |
| `kostka_number(shape, content)` | The number of semistandard tableaux of the shape with `content[i]` entries equal to i + 1. Domain error unless the content adds up to the number of cells. |
| `count_involutions(n)` | The number of permutations of n elements that are their own inverse, which is also the number of standard tableaux with n cells. |

### Tableaux

| Function | Takes and returns |
| :--- | :--- |
| `shape_of(tableau)` | The row lengths of a tableau. |
| `is_semistandard(tableau)`, `is_standard(tableau)` | Whether the tableau has the property. |
| `reading_word(tableau)` | The entries read from the bottom row up to the top row. Inserting them into the empty tableau gives a semistandard tableau back. |
| `standard_tableaux(shape)` | Every standard tableau of the shape, in the lexicographic order of the rows that hold 1, 2, .... Overflow above 200000 tableaux. |
| `random_standard(shape, seed)` | A standard tableau of the shape, each with the same probability, by the hook walk of Greene, Nijenhuis and Wilf. The same seed gives the same tableau. |

### Insertion and the correspondence

| Function | Takes and returns |
| :--- | :--- |
| `insert(tableau, value)` | Row insertion of `value` into a semistandard tableau: `Inserted`. Domain error unless the tableau is semistandard. |
| `extract(tableau, row)` | The inverse of insertion: takes the last cell of row `row` away and returns the value that had been inserted, as `Extracted`. Domain error unless that cell is a corner of a semistandard tableau. |
| `correspondence(columns)` | The Robinson-Schensted-Knuth correspondence on a `Biword`: inserts the lower entries and records the upper ones, giving a `TableauPair`. Domain error unless the columns are in lexicographic order. Exchanging the two lines (and sorting again) exchanges the two tableaux. |
| `inverse_correspondence(pair)` | The `Biword` of a pair of semistandard tableaux of one shape. Domain error otherwise. |
| `from_sequence(sequence)` | The pair of a sequence, recorded by its positions 1 to n. A sequence without repeated values is a permutation of its values, and its pair is standard on both sides. |
| `to_sequence(pair)` | The sequence of a pair. Domain error unless the recording tableau is standard. |
| `involution_of(tableau)` | The permutation of 1 to n that is its own inverse and has this standard tableau on both sides. Domain error for a tableau that is not standard. |

### Jeu de taquin and evacuation

| Function | Takes and returns |
| :--- | :--- |
| `is_semistandard_skew(tableau)` | Whether a skew tableau is semistandard. |
| `slide(tableau, row)` | One slide: moves the hole at the last inner cell of row `row` to the outer border, sliding into it the lesser of its right and lower neighbours (the lower one on a tie). Domain error unless that cell is a corner of the inner shape and the tableau is semistandard. |
| `rectify(tableau)` | Slides until no inner cell is left. The result does not depend on the order of the slides. Overflow above 5000 inner cells. |
| `evacuation(tableau, largest)` | Schuetzenberger's involution for entries 1 to `largest`: the insertion tableau of the reversed reading word, with x replaced by `largest` + 1 - x. Domain error for a tableau that is not semistandard or an entry out of range. |

### Increasing subsequences

| Function | Takes and returns |
| :--- | :--- |
| `longest_increasing(sequence)` | The positions of a longest strictly increasing subsequence, in O(n lg n). Its length is the number of columns of the insertion tableau when no value repeats. |
| `longest_nondecreasing(sequence)` | The positions of a longest subsequence that never decreases. Its length is the length of the first row of the insertion tableau. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Not a shape, or not a tableau of the kind required; a row that does not end in a corner; columns out of order; two different shapes; a content that does not add up to the cells; an entry outside 1 to `largest`. |
| `overflow` | A size above the limits, including the inner shape in `rectify`. |
| `not_implemented` | A Kostka number that would take more than 2000000 steps. |

## Example

From the tests in `tests/tableaux_tests.cpp`.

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

- [`sorting`](sorting.md): the sorts and inversions of permutations.
- [`permutation_group`](permutation_group.md): groups of permutations.
- [`combinatorial_generation`](combinatorial_generation.md): listing combinatorial objects.
- [Documentation hub](../Index.md)
