// NimbleCAS coding_theory: error-correcting codes over small fields.
// @author Olumuyiwa Oluwasanmi
//
// Symbols are the numbers 0, ..., q-1 of gf::TableField: for a prime q the integers modulo q, for
// q = p^m the numbers whose base p digits are the coefficients. The distance of two words is the
// number of places in which they differ. A code of length n, dimension k and least distance d is
// called an [n, k, d] code. A word of the wrong length, or with a symbol that is not below q, is a
// domain_error everywhere.

export module nimblecas.coding_theory;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.table_field;

export namespace nimblecas::codes {

using Word = std::vector<std::uint32_t>;

struct Decoded {
    Word codeword;
    std::vector<std::size_t> errors;  // the places that were corrected, ascending
    auto operator==(const Decoded&) const -> bool = default;
};

// The number of places in which two words differ; domain_error for different lengths.
[[nodiscard]] auto hamming_distance(std::span<const std::uint32_t> a, std::span<const std::uint32_t> b) -> Result<std::size_t>;

// ---- Linear codes ------------------------------------------------------------------------------

class LinearCode {
public:
    // The code of the given length that these words span. The list may be empty, giving the code {0}.
    // domain_error for length 0 or a word that does not fit the field and the length; overflow for a length above
    // 4096 or when the words hold more than 2^20 entries in all.
    [[nodiscard]] static auto make(gf::TableField field, std::size_t length, std::vector<Word> spanning) -> Result<LinearCode>;
    [[nodiscard]] auto field() const -> const gf::TableField& { return field_; }
    [[nodiscard]] auto length() const -> std::size_t { return length_; }
    [[nodiscard]] auto dimension() const -> std::size_t { return rows_.size(); }
    // The basis in reduced echelon form, which is the same for equal codes.
    [[nodiscard]] auto generator() const -> const std::vector<Word>& { return rows_; }
    // The words with inner product 0 with all of the code. Its generator is a parity check matrix.
    [[nodiscard]] auto dual() const -> LinearCode;
    // The combination of the basis with these k coefficients. They appear unchanged in the places of
    // the leading ones.
    [[nodiscard]] auto encode(std::span<const std::uint32_t> message) const -> Result<Word>;
    // The k coefficients of a codeword; domain_error for another word.
    [[nodiscard]] auto message_of(std::span<const std::uint32_t> codeword) const -> Result<Word>;
    [[nodiscard]] auto contains(std::span<const std::uint32_t> word) const -> Result<bool>;
    // How many codewords have the weight 0, 1, ..., n. The smaller one of the code and its dual is
    // listed; overflow if that one has more than 2^28 symbols, or n > 512 when it is the dual.
    [[nodiscard]] auto weight_distribution() const -> Result<std::vector<BigInt>>;
    // d; undefined_value for the code {0}. Errors as above.
    [[nodiscard]] auto minimum_distance() const -> Result<std::size_t>;
    // With a check symbol that makes every sum 0; without the place i; the words that are 0 at the
    // place i, without it. domain_error for i >= n, or when no place is left.
    [[nodiscard]] auto extended() const -> Result<LinearCode>;
    [[nodiscard]] auto punctured(std::size_t i) const -> Result<LinearCode>;
    [[nodiscard]] auto shortened(std::size_t i) const -> Result<LinearCode>;
    friend auto operator==(const LinearCode& a, const LinearCode& b) -> bool {
        return a.field_.order() == b.field_.order() && a.length_ == b.length_ && a.rows_ == b.rows_;
    }

private:
    LinearCode(gf::TableField field, std::size_t length, std::vector<Word> rows);
    [[nodiscard]] auto fits(std::span<const std::uint32_t> word, std::size_t length) const -> bool;
    gf::TableField field_;
    std::size_t length_;
    std::vector<Word> rows_;
    std::vector<std::size_t> leading_;  // the place of the leading one of each row
};

// Decodes every word to a nearest codeword, with a table of the q^(n-k) syndromes.
class SyndromeDecoder {
public:
    // overflow if the syndromes times q n are above 2^24.
    [[nodiscard]] static auto make(const LinearCode& code) -> Result<SyndromeDecoder>;
    [[nodiscard]] auto decode(std::span<const std::uint32_t> word) const -> Result<Decoded>;
    // The greatest distance of a word from the code.
    [[nodiscard]] auto covering_radius() const -> std::size_t { return radius_; }

private:
    struct Step {
        std::uint32_t symbol = 0;  // what an error adds at the place; 0: not reached
        std::uint32_t place = 0;
    };
    explicit SyndromeDecoder(LinearCode checks) : checks_(std::move(checks)) {}
    LinearCode checks_;
    std::vector<Step> last_error_;  // of a lightest error with this syndrome
    std::size_t radius_ = 0;
};

// All words of length (q^r - 1)/(q - 1) with r checks: d = 3, and every word is within distance 1.
// domain_error for r < 2; overflow for more than 4096 places.
[[nodiscard]] auto hamming_code(std::uint64_t q, std::size_t r) -> Result<LinearCode>;
// The perfect codes [23, 12, 7] over 2 symbols and [11, 6, 5] over 3, in cyclic form.
[[nodiscard]] auto golay_code_binary() -> Result<LinearCode>;
[[nodiscard]] auto golay_code_ternary() -> Result<LinearCode>;
// The values of all polynomials of degree at most r in m bits: [2^m, sum of C(m, i) to i = r,
// 2^(m-r)]. Place x is the point whose coordinate i is bit i of x. domain_error for r > m or m = 0,
// overflow for m > 12 or more than 2^20 symbols in
// the basis.
[[nodiscard]] auto reed_muller_code(std::size_t r, std::size_t m) -> Result<LinearCode>;

// ---- Cyclic codes ------------------------------------------------------------------------------

// The orbits of 0, ..., n-1 under multiplication by q modulo n, by their least elements. They are the
// exponents of the roots of the irreducible factors of x^n - 1. domain_error unless n > 0 and
// q > 1 have no common factor; overflow above n = 4096.
[[nodiscard]] auto cyclotomic_cosets(std::uint64_t q, std::size_t n) -> Result<std::vector<std::vector<std::size_t>>>;

// The multiples of a generator polynomial g modulo x^n - 1. A word is a polynomial, constant term first. Here
// g has the d - 1 roots a^first, a^(first+1), ... for an element a of order n (Bose, Chaudhuri and
// Hocquenghem), so that the least distance is at least the designed distance d. For n = q - 1 these
// are the codes of Reed and Solomon.
class BchCode {
public:
    // domain_error unless 2 <= designed_distance <= n and n and q have no common factor; overflow
    // for n > 4096, or when the roots lie in no field of at most 65536 elements.
    [[nodiscard]] static auto make(std::uint64_t q, std::size_t n, std::size_t designed_distance, std::size_t first = 1) -> Result<BchCode>;
    [[nodiscard]] auto length() const -> std::size_t { return length_; }
    [[nodiscard]] auto dimension() const -> std::size_t { return length_ + 1 - generator_.size(); }
    [[nodiscard]] auto designed_distance() const -> std::size_t { return distance_; }
    [[nodiscard]] auto generator() const -> const Word& { return generator_; }  // monic
    // The message is in the last k places, the checks are before it.
    [[nodiscard]] auto encode(std::span<const std::uint32_t> message) const -> Result<Word>;
    // The codeword within reach: up to e errors besides s erased places whenever 2 e + s < d
    // (Berlekamp and Massey, Forney). undefined_value if there is none; domain_error for an erased
    // place that does not exist or comes twice. Symbols at erased places may be any below q.
    [[nodiscard]] auto decode(std::span<const std::uint32_t> word, std::span<const std::size_t> erased = {}) const -> Result<Decoded>;
    [[nodiscard]] auto linear_code() const -> Result<LinearCode>;  // overflow as in LinearCode::make

private:
    BchCode(gf::TableField field, gf::TableField large) : field_(std::move(field)), large_(std::move(large)) {}
    [[nodiscard]] auto root(std::uint64_t i) const -> std::uint32_t;  // a^i
    [[nodiscard]] auto syndromes(std::span<const std::uint32_t> word) const -> Word;
    gf::TableField field_;
    gf::TableField large_;  // the field of a
    Word into_;             // the symbols as elements of it
    std::size_t length_ = 0;
    std::size_t distance_ = 0;
    std::size_t first_ = 0;
    Word generator_;
};
// The [n, k, n-k+1] code over q symbols, n = q - 1. domain_error unless 0 < k < n.
[[nodiscard]] auto reed_solomon_code(std::uint64_t q, std::size_t k) -> Result<BchCode>;

// ---- Weights and bounds ------------------------------------------------------------------------

// Here q is any size of alphabet above 1 (domain_error) and n is at most 4096 (overflow).

// K_j(i): the sum of (-1)^s (q-1)^(j-s) C(i, s) C(n-i, j-s) over s. domain_error for i or j above n.
[[nodiscard]] auto krawtchouk(std::uint64_t q, std::size_t n, std::size_t j, std::size_t i) -> Result<BigInt>;
// The weights of the dual of a linear code with these weights (MacWilliams). domain_error unless they
// belong to a code as far as that shows in integers: their sum is positive and divides.
// overflow for more than 513 weights.
[[nodiscard]] auto dual_weights(std::uint64_t q, std::span<const BigInt> weights) -> Result<std::vector<BigInt>>;
// The number of words within distance r of one of them.
[[nodiscard]] auto ball_size(std::uint64_t q, std::size_t n, std::size_t r) -> Result<BigInt>;
// No code of length n and distance d has more words than these; domain_error unless 0 < d <= n.
[[nodiscard]] auto singleton_bound(std::uint64_t q, std::size_t n, std::size_t d) -> Result<BigInt>;
[[nodiscard]] auto hamming_bound(std::uint64_t q, std::size_t n, std::size_t d) -> Result<BigInt>;
[[nodiscard]] auto plotkin_bound(std::uint64_t q, std::size_t n, std::size_t d) -> Result<BigInt>;  // undefined_value unless q d > (q - 1) n
// Some code has at least as many words as this (Gilbert).
[[nodiscard]] auto gilbert_bound(std::uint64_t q, std::size_t n, std::size_t d) -> Result<BigInt>;
// No linear code of dimension k and distance d is shorter; domain_error for k = 0 or d = 0, overflow
// beyond 64 bits.
[[nodiscard]] auto griesmer_bound(std::uint64_t q, std::size_t k, std::size_t d) -> Result<std::uint64_t>;

// ---- Convolutional codes -----------------------------------------------------------------------

// Bits go through a shift register; for each one that comes in, every generator gives the parity of
// the bits of the register it selects. Bit 0 of a generator is the newest one.
class ConvolutionalCode {
public:
    // domain_error for no generators or one that is 0; overflow for one above 2^17 - 1, or more than 64.
    [[nodiscard]] static auto make(std::vector<std::uint32_t> generators) -> Result<ConvolutionalCode>;
    [[nodiscard]] auto memory() const -> std::size_t { return memory_; }  // bits that are remembered
    // The output for the bits and for as many zeros as the memory has. domain_error for a bit above 1.
    [[nodiscard]] auto encode(std::span<const std::uint32_t> bits) const -> Result<Word>;
    // A message whose output is nearest to the word (Viterbi). domain_error when no output has its
    // length; overflow when states times steps are above 2^27.
    [[nodiscard]] auto decode(std::span<const std::uint32_t> word) const -> Result<Word>;

private:
    explicit ConvolutionalCode(std::vector<std::uint32_t> generators);
    std::vector<std::uint32_t> generators_;
    std::size_t memory_;
};

}  // namespace nimblecas::codes
