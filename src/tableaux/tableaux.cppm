// NimbleCAS Young tableaux: hook lengths, insertion, the Robinson-Schensted-Knuth correspondence.
// @author Olumuyiwa Oluwasanmi
//
// A shape is a partition: positive row lengths that never increase. A tableau is its rows from the
// top (English notation). Semistandard means that rows never decrease from left to right and
// columns increase strictly downwards; a standard tableau holds 1 .. n, each once. The empty
// shape and the empty tableau are allowed everywhere.
//
// Knuth, The Art of Computer Programming, section 5.1.4.

export module nimblecas.tableaux;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas::tableaux {

using Entry = std::int64_t;
using Shape = std::vector<std::size_t>;
using Tableau = std::vector<std::vector<Entry>>;

inline constexpr std::size_t kMaxCells = 5000;               // cells of a shape
inline constexpr std::size_t kMaxListed = 200000;            // tableaux listed
inline constexpr std::size_t kMaxKostkaSteps = 2'000'000;    // steps for one Kostka number

// ---- Shapes ----------------------------------------------------------------------------------

[[nodiscard]] auto is_shape(const Shape& shape) -> bool;
// The column lengths. domain_error unless the argument is a shape, overflow above kMaxCells cells;
// so in every function below that takes a shape.
[[nodiscard]] auto conjugate(const Shape& shape) -> Result<Shape>;
// For each cell the cells to its right and below it, and itself.
[[nodiscard]] auto hook_lengths(const Shape& shape)
    -> Result<std::vector<std::vector<std::size_t>>>;
// Standard tableaux of the shape: n! over the product of the hook lengths. Exact.
[[nodiscard]] auto count_standard(const Shape& shape) -> Result<BigInt>;
// Semistandard tableaux with entries 1 .. largest: the product of (largest + column - row) / hook.
[[nodiscard]] auto count_semistandard(const Shape& shape, std::size_t largest) -> Result<BigInt>;
// The Kostka number: semistandard tableaux of the shape with content[i] entries equal to i + 1.
// domain_error unless the content adds up to the number of cells; not_implemented when it
// would take more than kMaxKostkaSteps steps.
[[nodiscard]] auto kostka_number(const Shape& shape, const std::vector<std::size_t>& content)
    -> Result<BigInt>;
// Permutations of n elements that are their own inverse, which is also the number of standard
// tableaux with n cells. overflow for n > 5000.
[[nodiscard]] auto count_involutions(std::size_t n) -> Result<BigInt>;

// ---- Tableaux --------------------------------------------------------------------------------

[[nodiscard]] auto shape_of(const Tableau& tableau) -> Shape;
[[nodiscard]] auto is_semistandard(const Tableau& tableau) -> bool;
[[nodiscard]] auto is_standard(const Tableau& tableau) -> bool;
// The rows from the bottom one to the top one. Inserting it into the empty tableau gives a
// semistandard tableau back.
[[nodiscard]] auto reading_word(const Tableau& tableau) -> std::vector<Entry>;
// Every standard tableau of the shape, in the lexicographic order of the rows that hold 1, 2, ...
// overflow when there are more than kMaxListed.
[[nodiscard]] auto standard_tableaux(const Shape& shape) -> Result<std::vector<Tableau>>;
// A standard tableau, each with the same probability, by the hook walk of Greene, Nijenhuis and
// Wilf. The same seed gives the same tableau.
[[nodiscard]] auto random_standard(const Shape& shape, std::uint64_t seed) -> Result<Tableau>;

// ---- Insertion and the correspondence --------------------------------------------------------

struct Inserted {
    Tableau tableau;
    std::size_t row{};  // where the new cell is
    auto operator==(const Inserted&) const -> bool = default;
};
struct Extracted {
    Tableau tableau;
    Entry value{};
    auto operator==(const Extracted&) const -> bool = default;
};
// Schensted's row insertion: the value replaces the first greater entry of the first row, which
// goes to the next row in the same way. domain_error unless the tableau is semistandard.
[[nodiscard]] auto insert(Tableau tableau, Entry value) -> Result<Inserted>;
// The inverse: takes the last cell of the row away and returns the value that had been inserted.
// domain_error unless that cell is a corner of a semistandard tableau.
[[nodiscard]] auto extract(Tableau tableau, std::size_t row) -> Result<Extracted>;

// A pair of semistandard tableaux of the same shape.
struct TableauPair {
    Tableau insertion;
    Tableau recording;
    auto operator==(const TableauPair&) const -> bool = default;
};
// A two-line array, column by column: {upper, lower}.
using Biword = std::vector<std::pair<Entry, Entry>>;

// The Robinson-Schensted-Knuth correspondence: inserts the lower entries and records the upper
// ones. domain_error unless the columns are in lexicographic order. Exchanging the two lines (and
// sorting again) exchanges the two tableaux.
[[nodiscard]] auto correspondence(const Biword& columns) -> Result<TableauPair>;
// The two-line array of a pair. domain_error unless both are semistandard with one shape.
[[nodiscard]] auto inverse_correspondence(TableauPair pair) -> Result<Biword>;
// The same for a sequence, recorded by its positions 1 .. n: a sequence without repeated values
// is a permutation of its values, and its pair is standard on both sides.
[[nodiscard]] auto from_sequence(const std::vector<Entry>& sequence) -> TableauPair;
// domain_error unless the recording tableau is standard.
[[nodiscard]] auto to_sequence(TableauPair pair) -> Result<std::vector<Entry>>;
// The permutation of 1 .. n that is its own inverse and has this standard tableau on both sides.
// domain_error for a tableau that is not standard.
[[nodiscard]] auto involution_of(const Tableau& tableau) -> Result<std::vector<Entry>>;

// ---- Jeu de taquin ---------------------------------------------------------------------------

// The cells of an outer shape outside an inner one. Row i starts at column inner[i].
struct SkewTableau {
    std::vector<std::size_t> inner;  // never increasing; zeros allowed; one for each row
    Tableau rows;                    // may hold empty rows
    auto operator==(const SkewTableau&) const -> bool = default;
};
[[nodiscard]] auto is_semistandard_skew(const SkewTableau& tableau) -> bool;
// Moves the hole at the last inner cell of the row to the outer border, by sliding the lesser of
// its right and lower neighbours into it, the lower one if they are equal. domain_error unless
// that cell is a corner of the inner shape and the tableau is semistandard.
[[nodiscard]] auto slide(SkewTableau tableau, std::size_t row) -> Result<SkewTableau>;
// Slides until no inner cell is left. The result does not depend on the order of the slides, and is
// the insertion tableau of the rows read from the bottom to the top. overflow for more than
// kMaxCells inner cells.
[[nodiscard]] auto rectify(SkewTableau tableau) -> Result<Tableau>;
// Schuetzenberger's involution for entries 1 .. largest: the insertion tableau of the reading word
// reversed, with x replaced by largest + 1 - x. domain_error for a tableau that is not
// semistandard or an entry out of range.
[[nodiscard]] auto evacuation(const Tableau& tableau, Entry largest) -> Result<Tableau>;

// ---- Increasing subsequences -----------------------------------------------------------------

// The positions of a longest strictly increasing subsequence, in O(n lg n). Its length is the
// number of columns of the insertion tableau when no value repeats.
[[nodiscard]] auto longest_increasing(const std::vector<Entry>& sequence)
    -> std::vector<std::size_t>;
// The same for a subsequence that never decreases; its length is always the length of the first row.
[[nodiscard]] auto longest_nondecreasing(const std::vector<Entry>& sequence)
    -> std::vector<std::size_t>;

}  // namespace nimblecas::tableaux
