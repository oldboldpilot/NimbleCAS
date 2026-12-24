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
export import nimblecas.ratpoly.rational;

export namespace nimblecas {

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
