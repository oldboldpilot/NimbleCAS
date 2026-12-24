// NimbleCAS exact dense univariate polynomials over an algebraic number field Q(alpha)
// (§7 algebra substrate; the shared arithmetic layer for Rothstein-Trager residues over
// extension fields and for Jordan canonical forms over general splitting fields).
// @author Olumuyiwa Oluwasanmi
//
// An AlgebraicPoly is a polynomial in x whose coefficients are elements of ONE NumberField
// L = Q(alpha) = Q[t]/(m(t)). It is the natural home for the two computations that need
// polynomial arithmetic over an extension field:
//   * Rothstein-Trager over Q(alpha): the log argument v(x) = gcd_x(D, A - alpha*D') is a
//     gcd of two L[x] polynomials;
//   * Jordan over a splitting field: Trager's norm factorization and the eigenvalue
//     bookkeeping both manipulate L[x].
//
// REPRESENTATION. A dense coefficient vector, coeffs_[i] the coefficient of x^i, every
// coefficient an AlgebraicNumber in the SAME field (equal minimal polynomials). Trailing
// zero coefficients are trimmed, so the zero polynomial has an empty vector and degree() is
// -1 (matching RationalPoly's convention). Because AlgebraicNumber has no default
// constructor (its residue always names a field), coefficient vectors are always built by
// push_back / field.zero() fill, never resize().
//
// FIELD. L is a field: every nonzero AlgebraicNumber is invertible (extended Euclid in
// Q[t]). Hence general Euclidean division works with only the divisor's leading-coefficient
// inverse, and monic gcd is the plain Euclidean algorithm; remainders are re-normalised to
// monic every step to bound coefficient growth.
//
// HONESTY (Rule 32). Every fallible operation returns Result<T>; nothing throws and nothing
// returns a plausible-but-wrong value. Combining polynomials over different fields is
// MathError::domain_error; dividing (or taking monic / the leading inverse) by the zero
// polynomial is MathError::division_by_zero. All underlying int64 rational arithmetic is
// overflow-checked and surfaces MathError::overflow (inherited from AlgebraicNumber /
// RationalPoly) rather than wrapping.

export module nimblecas.algpoly;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.algnum;

export namespace nimblecas {

struct AlgPolyDivMod;  // { AlgebraicPoly quotient; AlgebraicPoly remainder; } — defined below.

// ---------------------------------------------------------------------------
// AlgebraicPoly — a dense polynomial in x over a single NumberField L.
// ---------------------------------------------------------------------------
class AlgebraicPoly {
public:
    // The zero polynomial over L (empty coefficient vector, degree -1).
    [[nodiscard]] static auto zero(const NumberField& field) -> AlgebraicPoly;

    // Build a polynomial from coefficients (index i is the coefficient of x^i). Every
    // coefficient must live in `field`; a mismatch is MathError::domain_error. Trailing
    // zeros are trimmed.
    [[nodiscard]] static auto from_coeffs(const NumberField& field,
                                          std::vector<AlgebraicNumber> coeffs)
        -> Result<AlgebraicPoly>;

    // Lift a polynomial over Q into L[x], embedding each rational coefficient via
    // NumberField::from_rational (which cannot fail). Trailing zeros are trimmed.
    [[nodiscard]] static auto embed(const NumberField& field, const RationalPoly& p)
        -> AlgebraicPoly;

    [[nodiscard]] auto field() const -> const NumberField& { return field_; }
    [[nodiscard]] auto is_zero() const -> bool { return coeffs_.empty(); }
    // Degree, with the -1 convention for the zero polynomial.
    [[nodiscard]] auto degree() const -> std::int64_t {
        return coeffs_.empty() ? -1 : static_cast<std::int64_t>(coeffs_.size()) - 1;
    }
    [[nodiscard]] auto coefficients() const -> std::span<const AlgebraicNumber> {
        return coeffs_;
    }
    // Coefficient of x^i; the field's zero beyond the stored degree.
    [[nodiscard]] auto coefficient(std::size_t i) const -> AlgebraicNumber;
    // Leading coefficient; the field's zero for the zero polynomial.
    [[nodiscard]] auto leading_coefficient() const -> AlgebraicNumber;
    // Equality: same field AND identical (trimmed) coefficient vectors.
    [[nodiscard]] auto is_equal(const AlgebraicPoly& o) const -> bool;

    // --- ring operations (all exact; overflow-checked; field-mismatch -> domain_error) ---
    [[nodiscard]] auto add(const AlgebraicPoly& o) const -> Result<AlgebraicPoly>;
    [[nodiscard]] auto subtract(const AlgebraicPoly& o) const -> Result<AlgebraicPoly>;
    [[nodiscard]] auto multiply(const AlgebraicPoly& o) const -> Result<AlgebraicPoly>;
    // Scale every coefficient by a field element c (c must live in the same field).
    [[nodiscard]] auto scale(const AlgebraicNumber& c) const -> Result<AlgebraicPoly>;
    // Formal derivative d/dx.
    [[nodiscard]] auto derivative() const -> Result<AlgebraicPoly>;
    // Horner evaluation at a field element x (x must live in the same field).
    [[nodiscard]] auto evaluate(const AlgebraicNumber& x) const -> Result<AlgebraicNumber>;

    // Euclidean division: *this == quotient*o + remainder, deg(remainder) < deg(o).
    // Dividing by the zero polynomial is MathError::division_by_zero.
    [[nodiscard]] auto divide(const AlgebraicPoly& o) const -> Result<AlgPolyDivMod>;
    // Normalise to monic (leading coefficient 1). The zero polynomial has no monic form:
    // MathError::division_by_zero.
    [[nodiscard]] auto monic() const -> Result<AlgebraicPoly>;
    // Monic greatest common divisor via the Euclidean algorithm; gcd(0, 0) == 0. The
    // result is monic (or the zero polynomial when both inputs are zero).
    [[nodiscard]] auto gcd(const AlgebraicPoly& o) const -> Result<AlgebraicPoly>;

    [[nodiscard]] auto to_string(std::string_view var = "x",
                                 std::string_view alpha_var = "a") const -> std::string;

private:
    // Precondition: every element of `coeffs` lives in `field` and trailing zeros are
    // trimmed. Only the factories / operations above (which enforce this) call it.
    AlgebraicPoly(NumberField field, std::vector<AlgebraicNumber> coeffs)
        : field_(std::move(field)), coeffs_(std::move(coeffs)) {}

    NumberField field_;
    std::vector<AlgebraicNumber> coeffs_;  // coeffs_[i] = coeff of x^i; trimmed; empty = 0
};

// Quotient/remainder pair returned by AlgebraicPoly::divide.
struct AlgPolyDivMod {
    AlgebraicPoly quotient;
    AlgebraicPoly remainder;
};

}  // namespace nimblecas
