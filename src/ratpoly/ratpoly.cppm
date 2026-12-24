// NimbleCAS dense univariate polynomials over the rationals, Q[x] (ROADMAP 7.17/7.20).
// @author Olumuyiwa Oluwasanmi
//
// The integer ring Z[x] (nimblecas.polynomial) is not a field: a general division of
// one polynomial by another does not stay in Z[x]. Partial-fraction decomposition, true
// division-with-remainder, and a Euclidean GCD that produces a *monic* result all need
// the coefficient field Q. This module supplies that: Rational is an exact reduced
// int64 fraction, and RationalPoly is a dense polynomial over it.
//
// Following the rest of the engine, arithmetic is exact and overflow-checked: when an
// int64 numerator or denominator would overflow, the operation returns
// MathError::overflow rather than silently wrapping (Rule 32). Coefficients are stored
// trimmed (no trailing zeros) so the degree is unambiguous.

export module nimblecas.ratpoly;

import std;
import nimblecas.core;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Rational — an exact fraction num/den in lowest terms with den > 0.
// ---------------------------------------------------------------------------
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

// Quotient/remainder pair from RationalPoly::divide (defined after RationalPoly,
// since it holds RationalPoly members).
struct RationalDivMod;

// ---------------------------------------------------------------------------
// RationalPoly — dense univariate polynomial over Rational.
// ---------------------------------------------------------------------------
// coeffs[i] is the coefficient of x^i, stored trimmed (back() != 0). The field
// structure means divide() always yields an exact quotient and a remainder of
// strictly smaller degree — the operation only fails on overflow or a zero divisor.
class RationalPoly {
public:
    RationalPoly() = default;  // the zero polynomial
    // Coefficients are trimmed on construction; a zero Rational tail is dropped.
    [[nodiscard]] static auto from_coeffs(std::vector<Rational> coeffs) -> RationalPoly;
    // The polynomial with these integer coefficients, the constant first: p.coefficients() of a Polynomial.
    [[nodiscard]] static auto from_integers(std::span<const std::int64_t> coeffs) -> RationalPoly;
    [[nodiscard]] static auto constant(const Rational& c) -> RationalPoly;
    [[nodiscard]] static auto monomial(const Rational& coeff, std::size_t degree) -> RationalPoly;

    [[nodiscard]] constexpr auto is_zero() const noexcept -> bool { return coeffs_.empty(); }
    [[nodiscard]] constexpr auto degree() const noexcept -> std::int64_t {
        return coeffs_.empty() ? -1 : static_cast<std::int64_t>(coeffs_.size()) - 1;
    }
    [[nodiscard]] constexpr auto coefficient(std::size_t i) const -> Rational {
        return i < coeffs_.size() ? coeffs_[i] : Rational{};
    }
    [[nodiscard]] constexpr auto leading_coefficient() const -> Rational {
        return coeffs_.empty() ? Rational{} : coeffs_.back();
    }
    [[nodiscard]] constexpr auto coefficients() const noexcept -> std::span<const Rational> {
        return coeffs_;
    }

    [[nodiscard]] auto add(const RationalPoly& o) const -> Result<RationalPoly>;
    [[nodiscard]] auto subtract(const RationalPoly& o) const -> Result<RationalPoly>;
    [[nodiscard]] auto scale(const Rational& s) const -> Result<RationalPoly>;
    [[nodiscard]] auto multiply(const RationalPoly& o) const -> Result<RationalPoly>;

    // Divide the leading coefficient out, producing a monic polynomial (leading
    // coefficient 1). The zero polynomial maps to itself.
    [[nodiscard]] auto monic() const -> Result<RationalPoly>;

    // Euclidean division: returns (quotient, remainder) with
    // *this == quotient * divisor + remainder and deg(remainder) < deg(divisor).
    // Over a field this is always exact; fails only on a zero divisor or overflow.
    [[nodiscard]] auto divide(const RationalPoly& divisor) const -> Result<RationalDivMod>;

    // Monic greatest common divisor via the Euclidean algorithm (gcd(0,0) == 0).
    [[nodiscard]] auto gcd(const RationalPoly& o) const -> Result<RationalPoly>;

    // Formal derivative d/dx.
    [[nodiscard]] auto derivative() const -> Result<RationalPoly>;

    // The coefficients when all are integers, the constant first, for a Polynomial;
    // domain_error otherwise.
    [[nodiscard]] auto to_integers() const -> Result<std::vector<std::int64_t>>;

    [[nodiscard]] constexpr auto is_equal(const RationalPoly& o) const noexcept -> bool {
        return coeffs_ == o.coeffs_;
    }
    [[nodiscard]] auto to_string(std::string_view var = "x") const -> std::string;

private:
    constexpr explicit RationalPoly(std::vector<Rational> coeffs) : coeffs_(std::move(coeffs)) {}
    std::vector<Rational> coeffs_;  // trimmed: back() != 0, or empty for zero
};

struct RationalDivMod {
    RationalPoly quotient;
    RationalPoly remainder;
};

}  // namespace nimblecas
