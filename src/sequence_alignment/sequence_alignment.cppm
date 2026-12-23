// NimbleCAS alignments with scores: of whole sequences, of parts, with affine costs of gaps, of many.
// @author Olumuyiwa Oluwasanmi
//
// An alignment writes two texts below each other, with gaps put in; its score is the sum of the scores
// of the pairs of bytes less the costs of the gaps. The module search has the distance of edits, and
// string_search the longest common subsequence. All scores are integers and all results are exact.

export module nimblecas.sequence_alignment;

import std;
import nimblecas.core;

export namespace nimblecas::alignment {

// The scores. A gap of k places costs gap_open + k * gap_extend. Texts are bytes: capital letters and
// small ones are different. The byte '-' stands for a gap and has never a score.
class Scoring {
public:
    // The same score for all equal pairs, and another for all others. domain_error for a negative cost
    // of gaps; overflow if any number is above 2^20 or below -2^20.
    [[nodiscard]] static auto simple(std::int64_t match, std::int64_t mismatch, std::int64_t gap_open, std::int64_t gap_extend) -> Result<Scoring>;
    // The table of scores of the letters, a row for each. domain_error if a letter is twice in
    // `letters` or is '-', if there are more than 255 letters, if a cost is negative, or if the table has not a row and a column
    // for each letter or is not symmetric.
    [[nodiscard]] static auto table(std::string_view letters, const std::vector<std::vector<std::int64_t>>& scores, std::int64_t gap_open, std::int64_t gap_extend) -> Result<Scoring>;
    // domain_error for a letter that is not in the table.
    [[nodiscard]] auto pair(char a, char b) const -> Result<std::int64_t>;
    // 0 for no places; overflow for 2^40 or more.
    [[nodiscard]] auto gap(std::uint64_t places) const -> Result<std::int64_t>;
    [[nodiscard]] auto knows(std::string_view text) const -> bool;

private:
    Scoring() = default;
    std::vector<std::vector<std::int64_t>> scores_;
    std::array<std::optional<std::uint8_t>, 256> place_{};  // of each byte in the table
    std::int64_t open_ = 0;
    std::int64_t extend_ = 0;
};

enum class Ends : std::uint8_t {
    global,   // both texts from end to end (Needleman and Wunsch)
    overlap,  // gaps at the ends of both texts cost nothing: one inside of the other, or a common end
    local,    // the best parts of both (Smith and Waterman)
};

struct Alignment {
    std::int64_t score = 0;
    std::size_t first_begin = 0;  // the part of the first text that is aligned: from here ...
    std::size_t first_end = 0;    // ... to before here
    std::size_t second_begin = 0;
    std::size_t second_end = 0;
    std::string first;   // both parts with the gaps, of the same length, '-' for a gap
    std::string second;  // never two gaps in one column
    [[nodiscard]] auto operator==(const Alignment&) const -> bool = default;
};
// An alignment with the largest score, in time and space of the product of both lengths (Gotoh). For
// `overlap` and `local` the parts may be empty, with the score 0. Of several with the
// largest score one is taken, always the same. domain_error for a byte without scores; overflow if the product of
// both lengths, each with one more, is above 2^25.
[[nodiscard]] auto align(std::string_view a, std::string_view b, const Scoring& scoring, Ends ends = Ends::global) -> Result<Alignment>;
// The score alone, in the space of one text: for products up to 2^32.
[[nodiscard]] auto alignment_score(std::string_view a, std::string_view b, const Scoring& scoring, Ends ends = Ends::global) -> Result<std::int64_t>;
// The score of two rows with gaps, as written. domain_error if they have not the same length, for two
// gaps in one column, or a byte without scores. overflow for rows of 2^32 bytes or more. A gap in one row right after one in
// the other is new.
[[nodiscard]] auto score_of_rows(std::string_view first, std::string_view second, const Scoring& scoring) -> Result<std::int64_t>;

// Many texts below each other: the first text with the largest sum of scores to all others is the
// centre, each other text is aligned with it, and gaps are put in where one of these alignments has
// them. This is not always the best for all pairs together. One row for each text, in their order. domain_error for no text or bytes without scores, and overflow as for `align`, for the sum over
// all pairs of texts.
[[nodiscard]] auto align_many(std::span<const std::string> texts, const Scoring& scoring) -> Result<std::vector<std::string>>;
// In each column of rows the most frequent byte, a gap only if it is more frequent than each letter, and
// the least byte of several. domain_error for rows of different lengths or no row.
[[nodiscard]] auto consensus(std::span<const std::string> rows) -> Result<std::string>;

}  // namespace nimblecas::alignment
