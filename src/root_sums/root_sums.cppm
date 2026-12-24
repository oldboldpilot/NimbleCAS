// Exact real numbers c1 sqrt(n1) + ... + ck sqrt(nk) with rational ci and whole ni: an ordered field.
// @author Olumuyiwa Oluwasanmi
//
// The lengths, centres and points of intersection of plane and space geometry over Q are of this kind.
// Every comparison is exact. A sum, difference or product always exists; a quotient too, up to a limit
// on the number of independent roots; a square root only if it is again of this kind, as that of
// 5 + 2 sqrt(6) is, and that of 1 + sqrt(2) is not.

export module nimblecas.root_sums;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

export namespace nimblecas {

struct RootTerm {
    BigRational coefficient;
    BigInt radicand;  // at least 1
};

class RootSum {
public:
    RootSum() = default;  // 0
    [[nodiscard]] static auto from_rational(const BigRational& value) -> RootSum;
    [[nodiscard]] static auto from_int(std::int64_t value) -> RootSum;
    // The sum of the terms, in any order and with any radicands >= 0. domain_error for a negative one.
    [[nodiscard]] static auto make(std::span<const RootTerm> terms) -> Result<RootSum>;
    // The square root of a rational number; domain_error for a negative one.
    [[nodiscard]] static auto root_of(const BigRational& square) -> Result<RootSum>;

    // The terms by rising radicand, none 0, and no two radicands with a square as their product: then
    // the roots are linearly independent, and the value is 0 only without terms. The rational part has
    // radicand 1. A radicand has no square factor p^2 for a prime p < 1000; for a larger p one can
    // stay, and then equal numbers can have different terms. operator== compares the values.
    [[nodiscard]] constexpr auto terms() const noexcept -> const std::vector<RootTerm>& { return terms_; }
    [[nodiscard]] constexpr auto is_zero() const noexcept -> bool { return terms_.empty(); }
    // The value if it is rational.
    [[nodiscard]] auto rational() const -> std::optional<BigRational>;
    [[nodiscard]] auto sign() const -> int;

    [[nodiscard]] auto add(const RootSum& o) const -> RootSum;
    [[nodiscard]] auto subtract(const RootSum& o) const -> RootSum;
    [[nodiscard]] auto multiply(const RootSum& o) const -> RootSum;
    [[nodiscard]] auto negate() const -> RootSum;
    [[nodiscard]] auto scale(const BigRational& factor) const -> RootSum;
    // 1/x without a root in the denominator. division_by_zero; overflow if the radicands need more
    // than 6 of them to make the others by products and squares.
    [[nodiscard]] auto reciprocal() const -> Result<RootSum>;
    [[nodiscard]] auto divide(const RootSum& o) const -> Result<RootSum>;
    // The root that is not negative. domain_error for a negative number, not_implemented if the root is
    // not a number of this kind, or this was not decided; overflow as for reciprocal().
    [[nodiscard]] auto root() const -> Result<RootSum>;

    [[nodiscard]] constexpr auto operator+(const RootSum& o) const -> RootSum { return add(o); }
    [[nodiscard]] constexpr auto operator-(const RootSum& o) const -> RootSum { return subtract(o); }
    [[nodiscard]] constexpr auto operator*(const RootSum& o) const -> RootSum { return multiply(o); }
    [[nodiscard]] constexpr auto operator-() const -> RootSum { return negate(); }
    [[nodiscard]] constexpr auto operator==(const RootSum& o) const -> bool { return subtract(o).is_zero(); }
    [[nodiscard]] constexpr auto operator<=>(const RootSum& o) const -> std::strong_ordering { return subtract(o).sign() <=> 0; }

    // Rational bounds low <= x <= high with high - low <= 2^-bits. overflow for more than 16384 bits.
    [[nodiscard]] auto enclosure(std::size_t bits) const -> Result<std::pair<BigRational, BigRational>>;
    // The value rounded to a double, with a relative error below 2^-52 where the result is not
    // subnormal. overflow beyond the range of double; 0 for a value below it.
    [[nodiscard]] auto approximate() const -> Result<double>;
    // Such as "1/2 - 3*sqrt(5)".
    [[nodiscard]] auto to_string() const -> std::string;

private:
    constexpr explicit RootSum(std::vector<RootTerm> terms) : terms_(std::move(terms)) {}
    std::vector<RootTerm> terms_;
};

}  // namespace nimblecas
