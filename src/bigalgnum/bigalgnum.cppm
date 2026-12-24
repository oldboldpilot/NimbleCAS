// NimbleCAS exact arithmetic in a simple algebraic number field Q(alpha) over the UNBOUNDED
// rationals (§7 algebra substrate; bignum groundwork for a splitting-field / Jordan Tier-3).
// @author Olumuyiwa Oluwasanmi
//
// This is the arbitrary-precision analogue of nimblecas.algnum. Where NumberField /
// AlgebraicNumber carry int64 RationalPoly residues and surface MathError::overflow the
// moment a residue coefficient saturates, BigNumberField / BigAlgebraicNumber carry
// BigRationalPoly residues and have NO such ceiling: it is the layer-2 field on which a
// bignum-backed splitting field can exceed the int64 overflow envelope. The public method
// surface mirrors algnum's exactly so this is a drop-in bignum replacement.
//
// A number field here is a simple extension Q(alpha) = Q[x]/(m(x)) for a monic minimal
// polynomial m of degree d >= 1 (a non-monic m is normalised to monic). An element is the
// unique BigRationalPoly residue of degree < d; {1, alpha, ..., alpha^(d-1)} is a Q-basis,
// so the residue is a normal form and equality is a coefficient-vector compare. Add /
// subtract / negate are componentwise; multiply is a polynomial product reduced mod m;
// inverse of a nonzero element uses the extended Euclidean algorithm over BigRationalPoly.
//
// DIVERGENCE FROM algnum (honest, documented). algnum verifies irreducibility of m via
// factor_over_Q, so gcd(a, m) is always a nonzero constant and every nonzero element is
// invertible. There is no bignum polynomial-factoring layer available here, so create()
// does NOT prove irreducibility — it only rejects the zero polynomial and constants and
// normalises to monic. The honesty is preserved at inversion time instead: if the modulus
// is reducible and the residue a shares a nontrivial factor with it, gcd(a, m) has degree
// >= 1 (not a unit) and inverse() reports MathError::division_by_zero rather than
// fabricating a wrong "inverse". Inverting the zero element is division_by_zero as well.
//
// HONESTY (Rule 32). Every fallible operation returns Result<T>; nothing throws. Because
// BigRational / BigRationalPoly arithmetic only combines magnitudes, it CANNOT overflow —
// MathError::overflow never arises from the field arithmetic, which is the entire point of
// this tier. The one exception is pow, which refuses with overflow once a coefficient passes
// 2^16 bits. Combining elements of different fields is MathError::domain_error; a negative
// power is domain_error. The modulus is held behind a CowPtr so copying a field (and every
// element that embeds it) is an O(1) refcount bump (Rule 22).

export module nimblecas.bigalgnum;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

export namespace nimblecas {

class BigAlgebraicNumber;  // element of a BigNumberField; defined below.

// ---------------------------------------------------------------------------
// BigNumberField — a simple algebraic extension Q(alpha) = Q[x]/(m(x)) over BigRational.
// ---------------------------------------------------------------------------
// Constructed from a minimal polynomial m of degree d >= 1 (a non-monic m is normalised to
// monic; a zero or constant m is rejected). Acts as the factory for its elements and carries
// the modulus their arithmetic reduces by.
class BigNumberField {
public:
    // Build Q[x]/(m). The minimal polynomial is normalised to monic (same ideal, same
    // field). Fails with MathError::domain_error when m is the zero polynomial or a nonzero
    // constant (degree < 1). Unlike algnum this does NOT verify irreducibility (no bignum
    // factoring layer); a reducible modulus is accepted and non-invertible residues surface
    // honestly as division_by_zero at inverse() time.
    [[nodiscard]] static auto create(const BigRationalPoly& minimal) -> Result<BigNumberField>;

    // The degree d = deg m of the extension ([Q(alpha):Q]).
    [[nodiscard]] auto degree() const -> std::int64_t { return modulus_.read().degree(); }
    // The monic minimal polynomial m.
    [[nodiscard]] auto modulus() const -> const BigRationalPoly& { return *modulus_; }
    // Same field iff the minimal polynomials are identical.
    [[nodiscard]] auto is_same(const BigNumberField& o) const -> bool {
        return modulus_.read().is_equal(o.modulus_.read());
    }

    // --- element factories ---
    [[nodiscard]] auto zero() const -> BigAlgebraicNumber;   // 0
    [[nodiscard]] auto one() const -> BigAlgebraicNumber;    // 1
    // The constant c as an element (degree 0 < d, already reduced).
    [[nodiscard]] auto from_bigrational(const BigRational& c) const -> BigAlgebraicNumber;
    // The class of an arbitrary p in Q[x], i.e. p reduced mod m.
    [[nodiscard]] auto from_poly(const BigRationalPoly& p) const -> Result<BigAlgebraicNumber>;
    // The generator alpha = x mod m.
    [[nodiscard]] auto generator() const -> Result<BigAlgebraicNumber>;

    [[nodiscard]] auto to_string(std::string_view var = "a") const -> std::string {
        return std::format("Q[{}]/({})", var, modulus_.read().to_string(var));
    }

private:
    explicit BigNumberField(CowPtr<BigRationalPoly> m) : modulus_(std::move(m)) {}
    CowPtr<BigRationalPoly> modulus_;
};

// ---------------------------------------------------------------------------
// BigAlgebraicNumber — an element of a BigNumberField, in canonical residue form.
// ---------------------------------------------------------------------------
// Holds its field and the canonical residue (a BigRationalPoly of degree < d). Binary
// operations require both operands to live in the SAME field (equal minimal polynomials),
// else MathError::domain_error. No default constructor — build via the field factories.
class BigAlgebraicNumber {
public:
    [[nodiscard]] auto field() const -> const BigNumberField& { return field_; }
    // The canonical residue: coefficients of 1, alpha, ..., alpha^(d-1) (degree < d).
    [[nodiscard]] auto value() const -> const BigRationalPoly& { return value_; }

    [[nodiscard]] auto is_zero() const -> bool { return value_.is_zero(); }
    [[nodiscard]] auto is_one() const -> bool {
        return value_.is_equal(BigRationalPoly::constant(BigRational::from_int(1)));
    }
    // Equality: same field AND same residue.
    [[nodiscard]] auto is_equal(const BigAlgebraicNumber& o) const -> bool {
        return field_.is_same(o.field_) && value_.is_equal(o.value_);
    }

    // --- field operations (all exact; NEVER overflow) -----------------------
    [[nodiscard]] auto add(const BigAlgebraicNumber& o) const -> Result<BigAlgebraicNumber>;
    [[nodiscard]] auto subtract(const BigAlgebraicNumber& o) const -> Result<BigAlgebraicNumber>;
    [[nodiscard]] auto negate() const -> Result<BigAlgebraicNumber>;
    [[nodiscard]] auto scale(const BigRational& s) const -> Result<BigAlgebraicNumber>;
    [[nodiscard]] auto multiply(const BigAlgebraicNumber& o) const -> Result<BigAlgebraicNumber>;
    // Multiplicative inverse via the extended Euclidean algorithm over BigRationalPoly. The
    // zero element, or a residue sharing a nontrivial factor with a reducible modulus, has
    // no inverse: MathError::division_by_zero.
    [[nodiscard]] auto inverse() const -> Result<BigAlgebraicNumber>;
    // a / b = a * b^{-1}; division_by_zero when b has no inverse.
    [[nodiscard]] auto divide(const BigAlgebraicNumber& o) const -> Result<BigAlgebraicNumber>;
    // Non-negative integer power by repeated squaring; pow(0) == 1. A negative exponent is
    // MathError::domain_error (use inverse() first for negative powers).
    [[nodiscard]] auto pow(std::int64_t exponent) const -> Result<BigAlgebraicNumber>;

    // The field norm N(a) = det, and trace Tr(a) = trace, of the Q-linear
    // multiplication-by-a map on the basis {1, alpha, ..., alpha^(d-1)}. Both exact rationals.
    [[nodiscard]] auto norm() const -> Result<BigRational>;
    [[nodiscard]] auto trace() const -> Result<BigRational>;

    [[nodiscard]] auto to_string(std::string_view var = "a") const -> std::string {
        return value_.to_string(var);
    }

private:
    friend class BigNumberField;
    BigAlgebraicNumber(BigNumberField f, BigRationalPoly v)
        : field_(std::move(f)), value_(std::move(v)) {}

    // The d x d BigRational matrix of multiplication-by-*this on {1, ..., alpha^(d-1)}:
    // column j holds the residue coordinates of (*this) * alpha^j. Row-major.
    [[nodiscard]] auto mult_matrix() const
        -> Result<std::vector<std::vector<BigRational>>>;

    BigNumberField field_;
    BigRationalPoly value_;  // canonical residue, degree < d
};

}  // namespace nimblecas
