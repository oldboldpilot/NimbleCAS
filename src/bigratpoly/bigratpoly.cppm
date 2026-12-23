// NimbleCAS dense univariate polynomials over the unbounded rationals, Q[x] on BigRational.
// @author Olumuyiwa Oluwasanmi
//
// This is the arbitrary-precision analogue of nimblecas.ratpoly's RationalPoly. Where
// RationalPoly carries int64 Rational coefficients and reports MathError::overflow the
// moment a numerator or denominator saturates, BigRationalPoly carries BigRational
// coefficients and has NO such ceiling — it is the foundation for a bignum-backed
// splitting-field / Jordan path that must exceed the int64 overflow envelope.
//
// Because BigRational's magnitude-combining operations (add, subtract, multiply, negate)
// are themselves INFALLIBLE (arbitrary precision cannot overflow), the polynomial
// operations built purely on them — add, subtract, multiply, scale, negate, derivative —
// are likewise infallible and return a BigRationalPoly by value, not a Result. Only the
// operations that can genuinely fail return Result (Rule 32): divide/monic/gcd fail on a
// zero divisor (MathError::division_by_zero), and the to_ratpoly() bridge fails with
// MathError::overflow when a coefficient no longer fits the int64 Rational tier. The
// whole point of this module is that MathError::overflow is NEVER produced by the
// arithmetic itself. Coefficients are stored low-degree-first and trimmed (back() != 0)
// so the degree is unambiguous.

export module nimblecas.bigratpoly;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.ratpoly;  // for the from_ratpoly / to_ratpoly int64 <-> bignum bridge

export namespace nimblecas {

// Quotient/remainder pair from BigRationalPoly::divide (defined after BigRationalPoly,
// since it holds BigRationalPoly members).
struct BigRatPolyDivMod;

// ---------------------------------------------------------------------------
// BigRationalPoly — dense univariate polynomial over BigRational.
// ---------------------------------------------------------------------------
// coeffs[i] is the coefficient of x^i, stored trimmed (back() != 0, or empty for the
// zero polynomial). Over the exact field Q, divide() always yields an exact quotient and
// a remainder of strictly smaller degree; unlike the int64 tier it can never overflow, so
// the only failure is a zero divisor.
class BigRationalPoly {
public:
    BigRationalPoly() = default;  // the zero polynomial

    // Coefficients are trimmed on construction; a trailing zero BigRational is dropped.
    [[nodiscard]] static auto from_coeffs(std::vector<BigRational> coeffs) -> BigRationalPoly;
    [[nodiscard]] static auto constant(const BigRational& c) -> BigRationalPoly;
    [[nodiscard]] static auto monomial(const BigRational& coeff, std::size_t degree)
        -> BigRationalPoly;
    [[nodiscard]] static constexpr auto zero() -> BigRationalPoly { return BigRationalPoly{}; }

    // Lift an int64 RationalPoly into the bignum tier. Each int64 Rational coefficient is
    // already canonical (den > 0, reduced), so the widening is exact and cannot fail.
    [[nodiscard]] static auto from_ratpoly(const RationalPoly& p) -> BigRationalPoly;

    [[nodiscard]] constexpr auto is_zero() const noexcept -> bool { return coeffs_.empty(); }
    [[nodiscard]] constexpr auto degree() const noexcept -> std::int64_t {
        return coeffs_.empty() ? -1 : static_cast<std::int64_t>(coeffs_.size()) - 1;
    }
    [[nodiscard]] constexpr auto coefficient(std::size_t i) const -> BigRational {
        return i < coeffs_.size() ? coeffs_[i] : BigRational{};
    }
    [[nodiscard]] constexpr auto leading_coefficient() const -> BigRational {
        return coeffs_.empty() ? BigRational{} : coeffs_.back();
    }
    [[nodiscard]] constexpr auto coefficients() const noexcept -> std::span<const BigRational> {
        return coeffs_;
    }

    // --- Arithmetic (INFALLIBLE — arbitrary precision cannot overflow) ------
    [[nodiscard]] auto add(const BigRationalPoly& o) const -> BigRationalPoly;
    [[nodiscard]] auto subtract(const BigRationalPoly& o) const -> BigRationalPoly;
    [[nodiscard]] auto multiply(const BigRationalPoly& o) const -> BigRationalPoly;
    [[nodiscard]] auto scale(const BigRational& s) const -> BigRationalPoly;
    [[nodiscard]] auto negate() const -> BigRationalPoly;
    [[nodiscard]] auto derivative() const -> BigRationalPoly;  // formal d/dx

    // Horner evaluation at x. Returns Result for signature parity with the algebraic tier;
    // over BigRational it only combines magnitudes and therefore always succeeds.
    [[nodiscard]] auto evaluate(const BigRational& x) const -> Result<BigRational>;

    // --- Field operations (fallible only on a zero divisor) -----------------
    // Divide the leading coefficient out, producing a monic polynomial. Zero maps to zero.
    [[nodiscard]] auto monic() const -> Result<BigRationalPoly>;
    // Euclidean division: (quotient, remainder) with
    // *this == quotient * divisor + remainder and deg(remainder) < deg(divisor). Over the
    // field this is always exact; the only failure is a zero divisor.
    [[nodiscard]] auto divide(const BigRationalPoly& divisor) const -> Result<BigRatPolyDivMod>;
    // Monic greatest common divisor via the Euclidean algorithm (gcd(0,0) == 0).
    [[nodiscard]] auto gcd(const BigRationalPoly& o) const -> Result<BigRationalPoly>;

    // Narrow back down to the int64 RationalPoly tier. Fails with MathError::overflow when
    // any coefficient's numerator or denominator no longer fits an int64.
    [[nodiscard]] auto to_ratpoly() const -> Result<RationalPoly>;

    [[nodiscard]] constexpr auto is_equal(const BigRationalPoly& o) const -> bool {
        return coeffs_ == o.coeffs_;
    }
    [[nodiscard]] auto to_string(std::string_view var = "x") const -> std::string;

private:
    constexpr explicit BigRationalPoly(std::vector<BigRational> coeffs) : coeffs_(std::move(coeffs)) {}
    std::vector<BigRational> coeffs_;  // trimmed: back() != 0, or empty for zero
};

struct BigRatPolyDivMod {
    BigRationalPoly quotient;
    BigRationalPoly remainder;
};

}  // namespace nimblecas
