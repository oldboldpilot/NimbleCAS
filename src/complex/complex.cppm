// NimbleCAS exact complex numbers over the rationals — Gaussian rationals (ROADMAP 7.1).
// @author Olumuyiwa Oluwasanmi
//
// A Complex here is a pair of exact Rationals (real, imaginary), so every field
// operation stays exact: no floating point ever enters. The subring Q + Qi is closed
// under +, -, *, and / (a field, the Gaussian rationals), which is exactly what a CAS
// needs when a computation temporarily crosses into the complex numbers but must return
// an exact answer.
//
// Following the rest of the engine, arithmetic is overflow-checked and railway-oriented
// (Rule 32): when an int64 numerator or denominator inside a Rational part would
// overflow, the operation returns MathError::overflow rather than wrapping. Division by
// the zero complex number returns MathError::division_by_zero.
//
// Intentionally omitted: the modulus |z| = sqrt(a^2 + b^2) and the argument arg(z) are
// irrational in general and have no exact Rational representation. What *is* exact is the
// squared modulus a^2 + b^2, provided here as norm_squared(). |z| and arg(z) belong to a
// later numeric/symbolic layer that can carry radicals or floating-point approximations.

export module nimblecas.complex;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Complex — an exact complex number re + im*i with Rational parts.
// ---------------------------------------------------------------------------
// Both parts are canonical Rationals, so equality is a field-wise compare and the
// default-constructed value is the exact zero 0 + 0i.
class Complex {
public:
    Complex() = default;  // 0 + 0i

    // Assemble re + im*i. The parts are already canonical Rationals, so this cannot fail.
    [[nodiscard]] static auto make(Rational re, Rational im) -> Complex {
        Complex c;
        c.re_ = re;
        c.im_ = im;
        return c;
    }
    // A purely real number re + 0i.
    [[nodiscard]] static auto from_real(Rational re) -> Complex { return make(re, Rational{}); }
    // The integer v as v + 0i.
    [[nodiscard]] static auto from_int(std::int64_t v) -> Complex {
        return make(Rational::from_int(v), Rational{});
    }
    // The imaginary unit 0 + 1i.
    [[nodiscard]] static auto i() -> Complex { return make(Rational{}, Rational::from_int(1)); }

    [[nodiscard]] auto real() const noexcept -> Rational { return re_; }
    [[nodiscard]] auto imag() const noexcept -> Rational { return im_; }
    [[nodiscard]] auto is_real() const noexcept -> bool { return im_.is_zero(); }
    // A purely imaginary value (or zero): the real part vanishes.
    [[nodiscard]] auto is_imaginary() const noexcept -> bool { return re_.is_zero(); }
    [[nodiscard]] auto is_zero() const noexcept -> bool { return re_.is_zero() && im_.is_zero(); }

    [[nodiscard]] auto add(const Complex& o) const -> Result<Complex>;
    [[nodiscard]] auto subtract(const Complex& o) const -> Result<Complex>;
    // (a + bi)(c + di) = (ac - bd) + (ad + bc)i.
    [[nodiscard]] auto multiply(const Complex& o) const -> Result<Complex>;
    [[nodiscard]] auto negate() const -> Result<Complex>;
    // The complex conjugate a - bi. Overflow-free for canonical parts (negating the
    // imaginary part can only fail on an unreachable INT64_MIN), but returns Result to
    // stay uniform with the negate-based railway.
    [[nodiscard]] auto conjugate() const -> Result<Complex>;
    // The exact squared modulus |z|^2 = a^2 + b^2. |z| itself is irrational and omitted.
    [[nodiscard]] auto norm_squared() const -> Result<Rational>;
    // (a + bi)/(c + di) = ((ac + bd) + (bc - ad)i) / (c^2 + d^2).
    // Fails with division_by_zero when o == 0.
    [[nodiscard]] auto divide(const Complex& o) const -> Result<Complex>;
    // 1 / z; fails with division_by_zero when z == 0.
    [[nodiscard]] auto reciprocal() const -> Result<Complex>;

    [[nodiscard]] auto operator==(const Complex& o) const noexcept -> bool {
        return re_ == o.re_ && im_ == o.im_;
    }
    // e.g. "3 - 4i", "2", "5i", "0".
    [[nodiscard]] auto to_string() const -> std::string;

private:
    Rational re_;  // 0/1
    Rational im_;  // 0/1
};

}  // namespace nimblecas
