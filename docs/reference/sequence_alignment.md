# nimblecas.sequence_alignment

Alignments of two texts, of parts of them, with affine gap costs, and of many texts.
The functions and types are in `nimblecas::alignment`.
Scores are integers and all results are exact. Texts are bytes: `a` and `A` differ.

## Functions

| Name | Purpose |
| :--- | :--- |
| `Scoring::simple` | One score for equal pairs, another for other pairs, and gap costs. |
| `Scoring::table` | Scores from a table with a row and a column for each letter. |
| `Scoring::pair` | The score of two bytes. |
| `Scoring::gap` | The cost of a gap of a number of places. |
| `Scoring::knows` | Whether every byte of a text has a score. |
| `align` | An alignment with the largest score, with both rows. |
| `alignment_score` | The largest score alone. |
| `score_of_rows` | The score of two rows with gaps, as written. |
| `align_many` | One row for each text, aligned with the centre text. |
| `consensus` | The most frequent byte in each column of rows. |

## Types

| Name | Purpose |
| :--- | :--- |
| `Scoring` | Scores and gap costs. Built only by `simple` or `table`. |
| `Alignment` | The result of `align`. Compares with `==`. |
| `Ends::global` | Both texts from end to end (Needleman and Wunsch). |
| `Ends::overlap` | Gaps at the ends of both texts cost nothing. |
| `Ends::local` | The best parts of both texts (Smith and Waterman). |

## Alignment fields

| Field | Meaning |
| :--- | :--- |
| `score` | The score, as `std::int64_t`. |
| `first_begin`, `first_end` | The part of the first text, from the first to before the second. |
| `second_begin`, `second_end` | The part of the second text, in the same way. |
| `first`, `second` | The two rows with gaps, of the same length. `-` is a gap. |

## Limits

- Scores and gap costs are from -2^20 to 2^20. A gap cost is never negative.
- A table has at most 255 letters. A gap of 2^40 places or more is refused.
- `align`: the product of both lengths, each with one more, is at most 2^25.
- `alignment_score`: the same product is at most 2^32.
- `align_many`: at most 8192 texts. The products of all pairs add up to at most 2^25.
- `align_many` is not always the best for all pairs together.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `simple`, `table`: a negative gap cost. |
| `domain_error` | `table`: a letter twice, `-` as a letter, or more than 255 letters. |
| `domain_error` | `table`: not one row and column per letter, or not symmetric. |
| `overflow` | `simple`, `table`: a score or gap cost above 2^20 or below -2^20. |
| `domain_error` | `pair`: a letter that is not in the table. |
| `overflow` | `gap`: 2^40 places or more. |
| `domain_error` | `align`, `alignment_score`, `align_many`: a byte without a score, such as `-`. |
| `overflow` | `align`: the product is above 2^25, or a text has 2^32 bytes or more. |
| `overflow` | `alignment_score`: the product is above 2^32, or a text has 2^32 bytes or more. |
| `domain_error` | `score_of_rows`: rows of different lengths, two gaps in a column, or a bad byte. |
| `overflow` | `score_of_rows`: the first row has 2^32 bytes or more. |
| `domain_error` | `align_many`: no text. |
| `overflow` | `align_many`: more than 8192 texts, or the pairs add up to above 2^25 cells. |
| `domain_error` | `consensus`: no row, or rows of different lengths. |

## Example

```cpp
import nimblecas.sequence_alignment;
using namespace nimblecas::alignment;

auto unit = Scoring::simple(1, -1, 0, 1).value();
auto part = align("TGTTACGG", "GGTTGACTA", Scoring::simple(3, -3, 0, 2).value(),
                  Ends::local).value();  // score 13, first "GTT-AC", second "GTTGAC"
auto gapped = align("ACGT", "AT", Scoring::simple(4, -9, 5, 1).value()).value();  // "A--T"
auto rows = align_many(std::vector<std::string>{"ACGT", "ACT", "AACGT"}, unit).value();
// rows[2] is "AACGT"
```

## See also

- [string_search.md](string_search.md)
- [search.md](search.md)
- [hmm.md](hmm.md)
- [discrete-coverage.md](discrete-coverage.md)
- [Documentation hub](../Index.md)
