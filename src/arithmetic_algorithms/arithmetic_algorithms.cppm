// NimbleCAS arithmetic_algorithms: fast multiplication and division of long integers, number
// systems, residues, addition chains.
// @author Olumuyiwa Oluwasanmi
//
// Lists of digits begin with the least significant one, unless they are texts.

export module nimblecas.arithmetic_algorithms;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas::arithmetic {

// ---- Long multiplication and division (4.3.3) ----------------------------------------------------
// All of these give exactly what the methods of BigInt give; they differ in time only. BigInt
// multiplies n by n words in time n^2.

// Karatsuba's method: O(n^1.585).
[[nodiscard]] auto karatsuba_multiply(const BigInt& a, const BigInt& b) -> BigInt;
// The three-way method of Toom and Cook: O(n^1.465), with values at 0, 1, -1, 2 and infinity. In
// measurements one of the other two was faster at every size, so fast_multiply does not use it.
[[nodiscard]] auto toom_multiply(const BigInt& a, const BigInt& b) -> BigInt;
// Number-theoretic transforms modulo three primes and the Chinese remainder theorem: O(n lg n).
// Factors with more than 2^22 words together are handed to Karatsuba's method.
[[nodiscard]] auto transform_multiply(const BigInt& a, const BigInt& b) -> BigInt;
// The method that is fastest for the size.
[[nodiscard]] auto fast_multiply(const BigInt& a, const BigInt& b) -> BigInt;
// As BigInt::divmod, by Newton's iteration for the reciprocal of the divisor: a constant times the
// time of a multiplication. division_by_zero.
[[nodiscard]] auto newton_divmod(const BigInt& a, const BigInt& b) -> Result<std::pair<BigInt, BigInt>>;
// The same by the method that is faster for the size.
[[nodiscard]] auto fast_divmod(const BigInt& a, const BigInt& b) -> Result<std::pair<BigInt, BigInt>>;

// ---- Greatest common divisors (4.5.2) --------------------------------------------------------------
// Never negative; that of 0 and 0 is 0. They give what BigInt::gcd gives.

// Shifts and differences only.
[[nodiscard]] auto binary_gcd(const BigInt& a, const BigInt& b) -> BigInt;
// Euclid's algorithm, run on the leading 62 bits as long as they decide the quotients; the long
// numbers then make all these steps at once.
[[nodiscard]] auto lehmer_gcd(const BigInt& a, const BigInt& b) -> BigInt;

// ---- Radix conversion (4.4) ----------------------------------------------------------------------

using Digits = std::vector<std::uint32_t>;
// The digits of a number that is not negative, without zeros at the top; none for 0. By halves, with
// the fast methods above. domain_error for a negative number or a base below 2.
[[nodiscard]] auto to_base(const BigInt& n, std::uint32_t base) -> Result<Digits>;
// The inverse. domain_error for a digit that is not below the base.
[[nodiscard]] auto from_base(std::span<const std::uint32_t> digits, std::uint32_t base) -> Result<BigInt>;
// As BigInt::to_string and from_string, for long numbers.
[[nodiscard]] auto to_decimal(const BigInt& n) -> std::string;
[[nodiscard]] auto from_decimal(std::string_view text) -> Result<BigInt>;

// ---- Other number systems (4.1) --------------------------------------------------------------------

using SignedDigits = std::vector<std::int64_t>;
// Digits from -(b-1)/2 to (b-1)/2 for an odd base b >= 3: every integer has one such form.
[[nodiscard]] auto to_balanced(const BigInt& n, std::int64_t base = 3) -> Result<SignedDigits>;
// Digits 0 to b-1 in the base -b, for 2 <= b <= 2^31: every integer has one such form, without a
// sign.
[[nodiscard]] auto to_negative_base(const BigInt& n, std::int64_t b = 2) -> Result<SignedDigits>;
// Digits -1, 0, 1 in base 2 with no two neighbours that are not 0, so as few of these as possible.
[[nodiscard]] auto nonadjacent_form(const BigInt& n) -> SignedDigits;
// The sum of digit[i] base^i, for any digits and any base.
[[nodiscard]] auto evaluate_digits(std::span<const std::int64_t> digits, const BigInt& base) -> BigInt;

// n = d0 + r0 (d1 + r1 (d2 + ...)) with 0 <= d[i] < r[i]. domain_error for a radix that is not
// positive, a negative n, or one that is not less than the product of the radices.
[[nodiscard]] auto to_mixed_radix(const BigInt& n, std::span<const BigInt> radices) -> Result<std::vector<BigInt>>;
// domain_error for lists of different lengths or a digit outside its range.
[[nodiscard]] auto from_mixed_radix(std::span<const BigInt> digits, std::span<const BigInt> radices) -> Result<BigInt>;
// n = d[0] 1! + d[1] 2! + ... with 0 <= d[i] <= i + 1, and no zero at the top. domain_error for a
// negative n.
[[nodiscard]] auto to_factorial_base(const BigInt& n) -> Result<std::vector<std::uint64_t>>;
[[nodiscard]] auto from_factorial_base(std::span<const std::uint64_t> digits) -> Result<BigInt>;
// The only descending indices k >= 2, no two of them neighbours, whose Fibonacci numbers F(k) add up
// to n (Zeckendorf). domain_error for a negative n.
[[nodiscard]] auto to_fibonacci_base(const BigInt& n) -> Result<std::vector<std::size_t>>;

// ---- Residues (4.3.2) ----------------------------------------------------------------------------

// The least residues that are not negative. domain_error for a modulus that is not positive.
[[nodiscard]] auto residues_of(const BigInt& n, std::span<const BigInt> moduli) -> Result<std::vector<BigInt>>;
// Garner's method: the digits, in the mixed radix of the moduli, of the only number below their
// product with these residues. They allow comparisons without long arithmetic. domain_error unless
// the moduli are positive and have no common factors in pairs, and the lists have the same length.
[[nodiscard]] auto garner_digits(std::span<const BigInt> residues, std::span<const BigInt> moduli)
    -> Result<std::vector<BigInt>>;

// Multiplication modulo an odd m < 2^63 without division (Montgomery).
class Montgomery {
public:
    [[nodiscard]] static auto make(std::uint64_t m) -> Result<Montgomery>;  // domain_error
    [[nodiscard]] auto modulus() const -> std::uint64_t { return m_; }
    // x 2^64 modulo m, for any x, and back.
    [[nodiscard]] auto encode(std::uint64_t x) const -> std::uint64_t { return multiply(x % m_, square_); }
    [[nodiscard]] auto decode(std::uint64_t x) const -> std::uint64_t { return multiply(x, 1); }
    // The encoded product of two encoded numbers.
    [[nodiscard]] auto multiply(std::uint64_t x, std::uint64_t y) const -> std::uint64_t;
    // base^exponent modulo m, not encoded.
    [[nodiscard]] auto power(std::uint64_t base, std::uint64_t exponent) const -> std::uint64_t;

private:
    explicit Montgomery(std::uint64_t m);
    std::uint64_t m_;
    std::uint64_t inverse_ = 1;  // -1/m modulo 2^64
    std::uint64_t square_ = 0;   // 2^128 modulo m
};

// ---- Addition chains (4.6.3) -----------------------------------------------------------------------

// Ascending numbers from 1 to n, each the sum of two before it, which may be the same one. A chain
// of r + 1 numbers computes x^n with r multiplications.
using AdditionChain = std::vector<std::uint64_t>;
[[nodiscard]] auto is_addition_chain(std::span<const std::uint64_t> chain) -> bool;
// The binary method, with the bits from the top. domain_error for n = 0 in all of these.
[[nodiscard]] auto binary_chain(std::uint64_t n) -> Result<AdditionChain>;
// With groups of up to `bits` bits that begin and end with a one, 1 <= bits <= 8. The odd powers up
// to the greatest one that is used come first.
[[nodiscard]] auto windowed_chain(std::uint64_t n, unsigned bits) -> Result<AdditionChain>;
// The path to n in the power tree, which grows level by level: below the node with the path a, b,
// ..., m come m + a, m + b, ..., 2m, those left out that are in the tree already. Shortest for most
// small n; the first exception is 77. overflow for n above 2^22.
[[nodiscard]] auto power_tree_chain(std::uint64_t n) -> Result<AdditionChain>;
// A shortest chain, by iterative deepening over all chains. Exponential time: quick for n below some
// hundreds. not_converged after `budget` partial chains.
[[nodiscard]] auto optimal_chain(std::uint64_t n, std::size_t budget = 20000000) -> Result<AdditionChain>;
// x^n for the last number n of the chain, in any system with an associative product. domain_error
// if it is no addition chain.
template <class T, class Multiply>
[[nodiscard]] auto power_by_chain(const T& x, std::span<const std::uint64_t> chain, Multiply multiply) -> Result<T> {
    if (!is_addition_chain(chain)) {
        return make_error<T>(MathError::domain_error);
    }
    std::map<std::uint64_t, T> powers{{1, x}};
    for (const std::uint64_t n : chain | std::views::drop(1)) {
        const auto part = std::ranges::find_if(powers, [&](const auto& p) { return powers.contains(n - p.first); });
        powers.emplace(n, multiply(part->second, powers.at(n - part->first)));
    }
    return powers.at(chain.back());
}

}  // namespace nimblecas::arithmetic
