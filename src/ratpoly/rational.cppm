// Rational numbers with 64-bit numerator and denominator, exact and overflow-checked.
// @author Olumuyiwa Oluwasanmi
//
// A part of nimblecas.ratpoly, which exports it again: import this one where no polynomial is needed.

export module nimblecas.ratpoly.rational;

import std;
import nimblecas.core;

export namespace nimblecas {

// The canonical form (den > 0, gcd(|num|, den) == 1, zero represented as 0/1) makes
// equality a field-wise compare and keeps intermediate magnitudes as small as int64
// allows. Every arithmetic operation is overflow-checked and returns Result.
class Rational {
public:
    Rational() = default;  // 0/1

    // Construct num/den in canonical form. Fails with division_by_zero (den == 0) or
    // overflow (an int64 boundary such as INT64_MIN that cannot be sign-normalised).
    [[nodiscard]] static auto make(std::int64_t num, std::int64_t den) -> Result<Rational>;
    [[nodiscard]] static auto from_int(std::int64_t v) -> Rational;

    [[nodiscard]] constexpr auto numerator() const noexcept -> std::int64_t { return num_; }
    [[nodiscard]] constexpr auto denominator() const noexcept -> std::int64_t { return den_; }
    [[nodiscard]] constexpr auto is_zero() const noexcept -> bool { return num_ == 0; }
    [[nodiscard]] constexpr auto is_integer() const noexcept -> bool { return den_ == 1; }

    [[nodiscard]] auto add(const Rational& o) const -> Result<Rational>;
    [[nodiscard]] auto subtract(const Rational& o) const -> Result<Rational>;
    [[nodiscard]] auto multiply(const Rational& o) const -> Result<Rational>;
    // Fails with division_by_zero when o == 0.
    [[nodiscard]] auto divide(const Rational& o) const -> Result<Rational>;
    [[nodiscard]] auto negate() const -> Result<Rational>;  // fails only on INT64_MIN

    [[nodiscard]] constexpr auto operator==(const Rational& o) const noexcept -> bool {
        return num_ == o.num_ && den_ == o.den_;
    }
    [[nodiscard]] auto to_string() const -> std::string;

private:
    constexpr Rational(std::int64_t num, std::int64_t den) : num_(num), den_(den) {}
    std::int64_t num_{0};
    std::int64_t den_{1};
};

}  // namespace nimblecas
