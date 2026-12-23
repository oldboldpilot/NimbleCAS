// NimbleCAS string algorithms: exact and approximate matching, suffix structures, palindromes.
// @author Olumuyiwa Oluwasanmi
//
// Texts are sequences of bytes, compared as unsigned numbers; zero bytes are ordinary bytes. Every
// search reports all occurrences, overlapping ones too, as ascending start positions. An empty
// pattern occurs at each of the n + 1 positions of a text of n bytes.

export module nimblecas.string_search;

import std;
import nimblecas.core;

export namespace nimblecas::strings {

using Positions = std::vector<std::size_t>;

// ---- One pattern -----------------------------------------------------------------------------

// For each prefix of the text the length of its longest proper border: a prefix that is also a
// suffix and is not all of it.
[[nodiscard]] auto border_lengths(std::string_view text) -> std::vector<std::size_t>;
// The least p > 0 with text[i] = text[i + p] wherever both exist; 0 for the empty text.
[[nodiscard]] auto smallest_period(std::string_view text) -> std::size_t;
// For each position the length of the longest common prefix of the text and its suffix there; the
// whole length at 0.
[[nodiscard]] auto z_function(std::string_view text) -> std::vector<std::size_t>;

// Knuth, Morris and Pratt: at most 2n comparisons, and the text is read once.
[[nodiscard]] auto knuth_morris_pratt(std::string_view text, std::string_view pattern) -> Positions;
// Through the Z function of the pattern followed by the text. Linear.
[[nodiscard]] auto z_search(std::string_view text, std::string_view pattern) -> Positions;
// Boyer and Moore, with both of their rules: often far fewer than n comparisons, n m at worst.
[[nodiscard]] auto boyer_moore(std::string_view text, std::string_view pattern) -> Positions;
// Horspool's version, with the rule on the last byte of the window only.
[[nodiscard]] auto horspool(std::string_view text, std::string_view pattern) -> Positions;
// Karp and Rabin: a rolling hash finds the candidates, which are then compared, so the answer does
// not depend on the hash. The seed chooses the hash function.
[[nodiscard]] auto rabin_karp(std::string_view text, std::string_view pattern,
                              std::uint64_t seed = 1) -> Positions;
// One machine word holds the state (Baeza-Yates and Gonnet). not_implemented for a pattern of more
// than 64 bytes.
[[nodiscard]] auto shift_and(std::string_view text, std::string_view pattern) -> Result<Positions>;

// ---- Many patterns ---------------------------------------------------------------------------

struct PatternMatch {
    std::size_t position{};  // where it starts
    std::size_t pattern{};   // its index
    auto operator<=>(const PatternMatch&) const = default;
};
// The automaton of Aho and Corasick: a trie of the patterns with links to the longest suffix that
// is also in the trie. A search takes time linear in the text and the matches.
class PatternSet {
public:
    // Empty and repeated patterns are allowed.
    explicit PatternSet(std::span<const std::string> patterns);
    [[nodiscard]] auto find_all(std::string_view text) const -> std::vector<PatternMatch>;  // sorted
    [[nodiscard]] auto state_count() const -> std::size_t { return states_.size(); }

private:
    struct State {
        std::map<unsigned char, std::size_t> next;
        std::size_t suffix = 0;       // the longest proper suffix that is a state
        std::size_t next_match = 0;   // the nearest one among those with patterns, or 0
        std::vector<std::size_t> patterns;
    };
    [[nodiscard]] auto step(std::size_t state, unsigned char byte) const -> std::size_t;
    std::vector<State> states_;
    std::vector<std::size_t> lengths_;
};

// ---- Suffix array ----------------------------------------------------------------------------

// The start positions of the suffixes in lexicographic order, a prefix before its extensions, by
// doubling the length compared. O(n lg n).
[[nodiscard]] auto suffix_array(std::string_view text) -> Positions;
// Entry i is the length of the longest common prefix of the suffixes in places i-1 and i, and 0 for
// i = 0 (Kasai's linear method). domain_error unless the array is the suffix array of the text.
[[nodiscard]] auto common_prefixes(std::string_view text, std::span<const std::size_t> suffixes)
    -> Result<std::vector<std::size_t>>;
// The occurrences of a pattern by binary search in the suffix array: O(m lg n), plus sorting them.
// The array must be that of the text; domain_error when its length or an entry shows it is not.
[[nodiscard]] auto suffix_array_search(std::string_view text, std::span<const std::size_t> suffixes,
                                       std::string_view pattern) -> Result<Positions>;
// A longest substring with at least two occurrences, the lexicographically first one; empty if none.
[[nodiscard]] auto longest_repeated(std::string_view text) -> std::string;

struct Transformed {
    std::string last;   // the last column of the sorted rotations
    std::size_t row{};  // the place of the text itself
    auto operator==(const Transformed&) const -> bool = default;
};
// The transform of Burrows and Wheeler, and its inverse. The inverse answers domain_error for a
// value that the transform does not return.
[[nodiscard]] auto burrows_wheeler(std::string_view text) -> Transformed;
[[nodiscard]] auto inverse_burrows_wheeler(const Transformed& transformed) -> Result<std::string>;

// ---- Suffix automaton ------------------------------------------------------------------------

// The smallest deterministic automaton that accepts the suffixes of a text; every substring is a
// path from its start. At most 2n states.
class SuffixAutomaton {
public:
    explicit SuffixAutomaton(std::string_view text);
    [[nodiscard]] auto contains(std::string_view word) const -> bool;
    [[nodiscard]] auto occurrences(std::string_view word) const -> std::size_t;  // n + 1 for ""
    [[nodiscard]] auto distinct_substrings() const -> std::uint64_t;             // without ""
    // The first longest substring of the other text that this text has too.
    [[nodiscard]] auto longest_common(std::string_view other) const -> std::string;
    [[nodiscard]] auto state_count() const -> std::size_t { return states_.size(); }

private:
    struct State {
        std::map<unsigned char, std::size_t> next;
        std::size_t link = 0;
        std::size_t length = 0;
        std::size_t count = 0;  // end positions
    };
    [[nodiscard]] auto walk(std::string_view word) const -> std::optional<std::size_t>;
    auto extend(std::size_t& last, unsigned char byte) -> void;
    std::vector<State> states_;
};

// ---- Palindromes and Lyndon words ------------------------------------------------------------

struct PalindromeCounts {
    std::vector<std::size_t> odd;   // palindromes centred on byte i: lengths 1, 3, ..., 2 odd[i] - 1
    std::vector<std::size_t> even;  // centred before byte i: lengths 2, 4, ..., 2 even[i]
    auto operator==(const PalindromeCounts&) const -> bool = default;
};
// Manacher's linear method.
[[nodiscard]] auto palindromes(std::string_view text) -> PalindromeCounts;
[[nodiscard]] auto longest_palindrome(std::string_view text) -> std::string;  // the first one

// The only way to write the text as Lyndon words that never increase (Duval). A Lyndon word is less
// than all its proper suffixes.
[[nodiscard]] auto lyndon_factors(std::string_view text) -> std::vector<std::string>;
// The first position where the lexicographically least rotation starts; 0 for the empty text.
[[nodiscard]] auto least_rotation(std::string_view text) -> std::size_t;

// ---- Approximate matching --------------------------------------------------------------------

// A longest sequence of bytes that both texts contain in this order, not necessarily together.
// Hirschberg's method: O(|a| |b|) time, linear space. nimblecas.search has its length for sequences
// of integers, and the edit distance of two texts.
[[nodiscard]] auto common_subsequence(std::string_view a, std::string_view b) -> std::string;

struct ApproximateMatch {
    std::size_t end{};       // behind the last byte
    std::size_t distance{};  // of the pattern to the best substring that ends there
    auto operator==(const ApproximateMatch&) const -> bool = default;
};
// Every end position where some substring is within `most` edits of the pattern
// (insertions, deletions and replacements of one byte). Bit-parallel
// (Myers) for patterns of up to 64 bytes, O(n m) otherwise.
[[nodiscard]] auto approximate_search(std::string_view text, std::string_view pattern,
                                      std::size_t most) -> std::vector<ApproximateMatch>;
// Every start position where the window differs from the pattern in at most `most` bytes.
[[nodiscard]] auto mismatch_search(std::string_view text, std::string_view pattern,
                                   std::size_t most) -> Positions;

}  // namespace nimblecas::strings
