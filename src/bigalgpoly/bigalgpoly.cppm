// NimbleCAS exact dense univariate polynomials over an algebraic number field Q(alpha) on the
// UNBOUNDED rationals (§7 algebra substrate; the bignum mirror of nimblecas.algpoly for
// Rothstein-Trager residues over extension fields and Jordan canonical forms over general
// splitting fields that must exceed the int64 overflow envelope).
// @author Olumuyiwa Oluwasanmi
//
// A BigAlgebraicPoly is a polynomial in x whose coefficients are elements of ONE
// BigNumberField L = Q(alpha) = Q[t]/(m(t)). It is the arbitrary-precision analogue of
// nimblecas.algpoly's AlgebraicPoly: where AlgebraicPoly carries int64 AlgebraicNumber
// coefficients and surfaces MathError::overflow the moment a residue coefficient saturates,
// BigAlgebraicPoly carries BigAlgebraicNumber coefficients (BigRationalPoly residues) and has
// NO such ceiling. It is the natural home for the two computations that need polynomial
// arithmetic over an extension field beyond the int64 envelope:
//   * Rothstein-Trager over Q(alpha): the log argument v(x) = gcd_x(D, A - alpha*D') is a
//     gcd of two L[x] polynomials;
//   * Jordan over a splitting field: Trager's norm factorization and the eigenvalue
//     bookkeeping both manipulate L[x].
//
// REPRESENTATION. A dense coefficient vector, coeffs_[i] the coefficient of x^i, every
// coefficient a BigAlgebraicNumber in the SAME field (equal minimal polynomials). Trailing
// zero coefficients are trimmed, so the zero polynomial has an empty vector and degree() is
// -1 (matching BigRationalPoly's convention). Because BigAlgebraicNumber has no default
// constructor (its residue always names a field), coefficient vectors are always built by
// push_back / field.zero() fill, never resize().
//
// FIELD. L is a field: every nonzero BigAlgebraicNumber is invertible (extended Euclid in
// Q[t]). Hence general Euclidean division works with only the divisor's leading-coefficient
// inverse, and monic gcd is the plain Euclidean algorithm; remainders are re-normalised to
// monic every step to bound coefficient growth. (Should the modulus be reducible, a residue
// sharing a factor with it surfaces MathError::division_by_zero from inverse() — inherited
// honestly from BigAlgebraicNumber rather than fabricating a wrong value.)
//
// HONESTY (Rule 32). Every fallible operation returns Result<T>; nothing throws and nothing
// returns a plausible-but-wrong value. Combining polynomials over different fields is
// MathError::domain_error; dividing (or taking monic / the leading inverse) by the zero
// polynomial is MathError::division_by_zero. Because the underlying BigRational /
// BigRationalPoly arithmetic only combines magnitudes, it CANNOT overflow — MathError::overflow
// can NEVER arise in this tier, which is the entire point of the bignum mirror.

export module nimblecas.bigalgpoly;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigalgnum;

export namespace nimblecas {

struct BigAlgPolyDivMod;  // { BigAlgebraicPoly quotient; BigAlgebraicPoly remainder; } — below.

// ---------------------------------------------------------------------------
// BigAlgebraicPoly — a dense polynomial in x over a single BigNumberField L.
// ---------------------------------------------------------------------------
class BigAlgebraicPoly {
public:
    // The zero polynomial over L (empty coefficient vector, degree -1).
    [[nodiscard]] static auto zero(const BigNumberField& field) -> BigAlgebraicPoly;

    // Build a polynomial from coefficients (index i is the coefficient of x^i). Every
    // coefficient must live in `field`; a mismatch is MathError::domain_error. Trailing
    // zeros are trimmed.
    [[nodiscard]] static auto from_coeffs(const BigNumberField& field,
                                          std::vector<BigAlgebraicNumber> coeffs)
        -> Result<BigAlgebraicPoly>;

    // Lift a polynomial over Q into L[x], embedding each BigRational coefficient via
    // BigNumberField::from_bigrational (which cannot fail). Trailing zeros are trimmed.
    [[nodiscard]] static auto embed(const BigNumberField& field, const BigRationalPoly& p)
        -> BigAlgebraicPoly;

    [[nodiscard]] auto field() const -> const BigNumberField& { return field_; }
    [[nodiscard]] auto is_zero() const -> bool { return coeffs_.empty(); }
    // Degree, with the -1 convention for the zero polynomial.
    [[nodiscard]] auto degree() const -> std::int64_t {
        return coeffs_.empty() ? -1 : static_cast<std::int64_t>(coeffs_.size()) - 1;
    }
    [[nodiscard]] auto coefficients() const -> std::span<const BigAlgebraicNumber> {
        return coeffs_;
    }
    // Coefficient of x^i; the field's zero beyond the stored degree.
    [[nodiscard]] auto coefficient(std::size_t i) const -> BigAlgebraicNumber;
    // Leading coefficient; the field's zero for the zero polynomial.
    [[nodiscard]] auto leading_coefficient() const -> BigAlgebraicNumber;
    // Equality: same field AND identical (trimmed) coefficient vectors.
    [[nodiscard]] auto is_equal(const BigAlgebraicPoly& o) const -> bool;

    // --- ring operations (all exact; NEVER overflow; field-mismatch -> domain_error) ---
    [[nodiscard]] auto add(const BigAlgebraicPoly& o) const -> Result<BigAlgebraicPoly>;
    [[nodiscard]] auto subtract(const BigAlgebraicPoly& o) const -> Result<BigAlgebraicPoly>;
    [[nodiscard]] auto multiply(const BigAlgebraicPoly& o) const -> Result<BigAlgebraicPoly>;
    // Scale every coefficient by a field element c (c must live in the same field).
    [[nodiscard]] auto scale(const BigAlgebraicNumber& c) const -> Result<BigAlgebraicPoly>;
    // Formal derivative d/dx.
    [[nodiscard]] auto derivative() const -> Result<BigAlgebraicPoly>;
    // Horner evaluation at a field element x (x must live in the same field).
    [[nodiscard]] auto evaluate(const BigAlgebraicNumber& x) const -> Result<BigAlgebraicNumber>;

    // Euclidean division: *this == quotient*o + remainder, deg(remainder) < deg(o).
    // Dividing by the zero polynomial is MathError::division_by_zero.
    [[nodiscard]] auto divide(const BigAlgebraicPoly& o) const -> Result<BigAlgPolyDivMod>;
    // Normalise to monic (leading coefficient 1). The zero polynomial has no monic form:
    // MathError::division_by_zero.
    [[nodiscard]] auto monic() const -> Result<BigAlgebraicPoly>;
    // Monic greatest common divisor via the Euclidean algorithm; gcd(0, 0) == 0. The
    // result is monic (or the zero polynomial when both inputs are zero).
    [[nodiscard]] auto gcd(const BigAlgebraicPoly& o) const -> Result<BigAlgebraicPoly>;

    [[nodiscard]] auto to_string(std::string_view var = "x",
                                 std::string_view alpha_var = "a") const -> std::string;

private:
    // Precondition: every element of `coeffs` lives in `field` and trailing zeros are
    // trimmed. Only the factories / operations above (which enforce this) call it.
    BigAlgebraicPoly(BigNumberField field, std::vector<BigAlgebraicNumber> coeffs)
        : field_(std::move(field)), coeffs_(std::move(coeffs)) {}

    BigNumberField field_;
    std::vector<BigAlgebraicNumber> coeffs_;  // coeffs_[i] = coeff of x^i; trimmed; empty = 0
};

// Quotient/remainder pair returned by BigAlgebraicPoly::divide.
struct BigAlgPolyDivMod {
    BigAlgebraicPoly quotient;
    BigAlgebraicPoly remainder;
};

}  // namespace nimblecas
