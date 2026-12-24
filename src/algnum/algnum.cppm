// NimbleCAS exact arithmetic in a simple algebraic number field Q(alpha) (§7 algebra
// substrate; groundwork for a Jordan-canonical-form module).
// @author Olumuyiwa Oluwasanmi
//
// A number field here is a simple algebraic extension Q(alpha) = Q[x]/(m(x)), where m is
// a MONIC IRREDUCIBLE polynomial over Q of degree d >= 1. It lets us represent an
// irrational or complex ALGEBRAIC number exactly, as a residue class of RationalPoly:
// sqrt(2) is the class of x in Q[x]/(x^2 - 2), i is the class of x in Q[x]/(x^2 + 1),
// cbrt(2) is the class of x in Q[x]/(x^3 - 2). Every element is the exact rational-
// coefficient polynomial it mathematically is — never a floating-point stand-in — so a
// downstream eigenvalue / canonical-form computation over these fields is exact.
//
// REPRESENTATION. A NumberField holds its monic irreducible minimal polynomial m. An
// AlgebraicNumber (an element of the field) holds that field together with its CANONICAL
// residue: a RationalPoly of degree < d, the unique remainder of any representative mod m.
// Because {1, alpha, ..., alpha^(d-1)} is a Q-basis of the field, this residue is a normal
// form and equality is a plain coefficient-vector compare.
//
// ARITHMETIC. Add / subtract / negate are componentwise on the residue (a sum of two
// degree-<d polynomials is already reduced). Multiply is a polynomial product reduced mod m.
// Inverse of a nonzero element uses the extended Euclidean algorithm in Q[x]: since m is
// irreducible and 0 != a has deg a < d, gcd(a, m) is a nonzero constant g with
// u*a + v*m = g, whence a^{-1} = (u / g) mod m. Division is a * b^{-1}; pow is
// non-negative-exponent repeated squaring. The field norm and trace of an element are the
// exact determinant and trace of its multiplication-by map on the basis {1, ..., alpha^(d-1)}.
//
// HONESTY (Rule 32). Every fallible operation returns Result<T>; nothing throws and nothing
// returns a plausible-but-wrong value. Field construction VERIFIES irreducibility with
// factor_over_Q_int64: a reducible or constant/zero m is MathError::domain_error, so a NumberField
// that exists is always an honest field. Inverting or dividing by the zero element is
// MathError::division_by_zero; combining elements of different fields is domain_error; a
// negative power is domain_error. All exact int64 rational arithmetic is overflow-checked and
// surfaces MathError::overflow rather than wrapping (inherited from Rational / RationalPoly).

export module nimblecas.algnum;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.factor;
import nimblecas.matrix;

export namespace nimblecas {

class AlgebraicNumber;  // element of a NumberField; defined below.

// ---------------------------------------------------------------------------
// NumberField — a simple algebraic extension Q(alpha) = Q[x]/(m(x)).
// ---------------------------------------------------------------------------
// Constructed from a monic irreducible minimal polynomial m of degree d >= 1 (a non-monic
// m is normalised to monic; a reducible, constant, or zero m is rejected). The field acts
// as the factory for its elements and carries the modulus that their arithmetic reduces by.
// The modulus is held behind a CowPtr so copying a field (and thus every element that
// embeds it) is an O(1) refcount bump (Rule 22).
class NumberField {
public:
    // Build Q[x]/(m). The minimal polynomial is normalised to monic (dividing by its
    // leading coefficient — same ideal, same field). Fails with:
    //   * domain_error — m is the zero polynomial, a nonzero constant (degree 0), or
    //     REDUCIBLE over Q (verified via factor_over_Q_int64: m must be a single irreducible
    //     factor of multiplicity 1);
    //   * overflow / not_implemented — propagated from the exact arithmetic or the bounded
    //     irreducibility search inside factor_over_Q_int64.
    [[nodiscard]] static auto create(const RationalPoly& minimal) -> Result<NumberField>;

    // The degree d = deg m of the extension ([Q(alpha):Q]).
    [[nodiscard]] auto degree() const -> std::int64_t { return modulus_.read().degree(); }
    // The monic irreducible minimal polynomial m.
    [[nodiscard]] auto modulus() const -> const RationalPoly& { return *modulus_; }
    // Same field iff the minimal polynomials are identical.
    [[nodiscard]] auto is_same(const NumberField& o) const -> bool {
        return modulus_.read().is_equal(o.modulus_.read());
    }

    // --- element factories ---
    [[nodiscard]] auto zero() const -> AlgebraicNumber;             // 0
    [[nodiscard]] auto one() const -> AlgebraicNumber;              // 1
    [[nodiscard]] auto from_rational(const Rational& c) const -> AlgebraicNumber;  // constant c
    // The generator alpha = x mod m. (For a degree-1 field Q[x]/(x - c) this is the
    // constant c, since x == c there.) Fails only on overflow.
    [[nodiscard]] auto generator() const -> Result<AlgebraicNumber>;
    // The class of an arbitrary p in Q[x], i.e. p reduced mod m. Fails only on overflow.
    [[nodiscard]] auto from_poly(const RationalPoly& p) const -> Result<AlgebraicNumber>;

    [[nodiscard]] auto to_string(std::string_view var = "a") const -> std::string {
        return std::format("Q[{}]/({})", var, modulus_.read().to_string(var));
    }

private:
    explicit NumberField(CowPtr<RationalPoly> m) : modulus_(std::move(m)) {}
    CowPtr<RationalPoly> modulus_;
};

// ---------------------------------------------------------------------------
// AlgebraicNumber — an element of a NumberField, in canonical residue form.
// ---------------------------------------------------------------------------
// Holds its field and the canonical residue (a RationalPoly of degree < d). Binary
// operations require both operands to live in the SAME field (equal minimal polynomials),
// else MathError::domain_error.
class AlgebraicNumber {
public:
    [[nodiscard]] auto field() const -> const NumberField& { return field_; }
    // The canonical residue: coefficients of 1, alpha, ..., alpha^(d-1) (degree < d).
    [[nodiscard]] auto value() const -> const RationalPoly& { return value_; }

    [[nodiscard]] auto is_zero() const -> bool { return value_.is_zero(); }
    [[nodiscard]] auto is_one() const -> bool {
        return value_.is_equal(RationalPoly::constant(Rational::from_int(1)));
    }
    // Equality: same field AND same residue.
    [[nodiscard]] auto is_equal(const AlgebraicNumber& o) const -> bool {
        return field_.is_same(o.field_) && value_.is_equal(o.value_);
    }

    // --- field operations (all exact; overflow-checked) ---
    [[nodiscard]] auto add(const AlgebraicNumber& o) const -> Result<AlgebraicNumber>;
    [[nodiscard]] auto subtract(const AlgebraicNumber& o) const -> Result<AlgebraicNumber>;
    [[nodiscard]] auto negate() const -> Result<AlgebraicNumber>;
    [[nodiscard]] auto multiply(const AlgebraicNumber& o) const -> Result<AlgebraicNumber>;
    // Multiplicative inverse via the extended Euclidean algorithm in Q[x]. The zero
    // element has no inverse: MathError::division_by_zero.
    [[nodiscard]] auto inverse() const -> Result<AlgebraicNumber>;
    // a / b = a * b^{-1}; division_by_zero when b == 0.
    [[nodiscard]] auto divide(const AlgebraicNumber& o) const -> Result<AlgebraicNumber>;
    // Non-negative integer power by repeated squaring; pow(0) == 1. A negative exponent
    // is MathError::domain_error (use inverse() first for negative powers).
    [[nodiscard]] auto pow(std::int64_t exponent) const -> Result<AlgebraicNumber>;

    // The field norm N(a) = det, and trace Tr(a) = trace, of the Q-linear
    // multiplication-by-a map on the basis {1, alpha, ..., alpha^(d-1)}. Both are exact
    // rationals: N(a) = det(M_a) = (-1)^d * (constant term of that map's characteristic
    // polynomial), and Tr(a) is its negated subleading coefficient. (The (-1)^d sign
    // matters for odd d: e.g. N(cbrt2) = +2 while x^3-2 has constant term -2.)
    [[nodiscard]] auto norm() const -> Result<Rational>;
    [[nodiscard]] auto trace() const -> Result<Rational>;

    [[nodiscard]] auto to_string(std::string_view var = "a") const -> std::string {
        return value_.to_string(var);
    }

private:
    friend class NumberField;
    AlgebraicNumber(NumberField f, RationalPoly v)
        : field_(std::move(f)), value_(std::move(v)) {}

    // The d x d rational matrix of multiplication-by-*this on {1, alpha, ..., alpha^(d-1)}:
    // column j holds the residue coordinates of (*this) * alpha^j.
    [[nodiscard]] auto mult_matrix() const -> Result<Matrix>;

    NumberField field_;
    RationalPoly value_;  // canonical residue, degree < d
};

}  // namespace nimblecas
