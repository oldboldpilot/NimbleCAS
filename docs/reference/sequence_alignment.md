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
| `first_begin`, `first_end` | The part of the first text that is aligned: from `first_begin` up to, not including, `first_end`. |
| `second_begin`, `second_end` | The part of the second text that is aligned, in the same way. |
| `first`, `second` | The two rows with gaps, of the same length. `-` is a gap. |

## Signatures

The declarations from `src/sequence_alignment/sequence_alignment.cppm`, in the namespace `nimblecas::alignment`. The types are in the tables above.

```cpp declaration
class Scoring {
public:
    [[nodiscard]] static auto simple(std::int64_t match, std::int64_t mismatch, std::int64_t gap_open, std::int64_t gap_extend) -> Result<Scoring>;
    [[nodiscard]] static auto table(std::string_view letters, const std::vector<std::vector<std::int64_t>>& scores, std::int64_t gap_open, std::int64_t gap_extend) -> Result<Scoring>;
    [[nodiscard]] auto pair(char a, char b) const -> Result<std::int64_t>;
    [[nodiscard]] auto gap(std::uint64_t places) const -> Result<std::int64_t>;
    [[nodiscard]] auto knows(std::string_view text) const -> bool;
};
[[nodiscard]] auto align(std::string_view a, std::string_view b, const Scoring& scoring, Ends ends = Ends::global) -> Result<Alignment>;
[[nodiscard]] auto alignment_score(std::string_view a, std::string_view b, const Scoring& scoring, Ends ends = Ends::global) -> Result<std::int64_t>;
[[nodiscard]] auto score_of_rows(std::string_view first, std::string_view second, const Scoring& scoring) -> Result<std::int64_t>;
[[nodiscard]] auto align_many(std::span<const std::string> texts, const Scoring& scoring) -> Result<std::vector<std::string>>;
[[nodiscard]] auto consensus(std::span<const std::string> rows) -> Result<std::string>;
```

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

These lines from `two texts` and `many texts` in `tests/sequence_alignment_tests.cpp` check a local alignment with score 13, rows "GTT-AC" and "GTTGAC", and a gap of two places that gives "A--T".

```cpp
                  const auto part = align("TGTTACGG", "GGTTGACTA", Scoring::simple(3, -3, 0, 2).value(), Ends::local).value();
                  t.expect(part == Alignment{.score = 13, .first_begin = 1, .first_end = 6, .second_begin = 1, .second_end = 7, .first = "GTT-AC", .second = "GTTGAC"}, "Smith and Waterman");
```

```cpp
                  const auto affine = Scoring::simple(4, -9, 5, 1).value();
                  t.expect(align("ACGT", "AT", affine) == Alignment{.score = 1, .first_begin = 0, .first_end = 4, .second_begin = 0, .second_end = 2, .first = "ACGT", .second = "A--T"} && alignment_score("AT", "ACGT", affine) == 1, "one gap");
```

The last lines, from `many texts`, check that `align_many` gives the row "AACGT" for the third text.

```cpp
                  const auto unit = Scoring::simple(1, -1, 0, 1).value();
                  const std::vector<std::string> texts{"ACGT", "ACT", "AACGT"};
                  const auto rows = align_many(texts, unit).value();
                  t.expect(rows.size() == 3 && rows[2] == "AACGT" && std::ranges::all_of(rows, [](const std::string& r) { return r.size() == 5; }) && !align_many({}, unit), "rows");
```

## See also

- [string_search.md](string_search.md)
- [search.md](search.md)
- [hmm.md](hmm.md)
- [discrete-coverage.md](discrete-coverage.md)
- [Documentation hub](../Index.md)
