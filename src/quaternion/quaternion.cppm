// NimbleCAS quaternions, rotations and octonions.
// @author Olumuyiwa Oluwasanmi
//
// Quaternion<BigRational> is exact and unbounded. Quaternion<double> is numerical: every value of
// the type has finite components, and an operation whose result does not is MathError::overflow.
// A NaN or infinity given by a caller is MathError::domain_error. Sums, products and quotients of
// doubles are accurate to a few units in the last place of the NORM of the result, not of each
// component. Octonions are exact only.
//
// The templates are only declared here; the members are defined and instantiated for the two
// scalar types in quaternion.cpp.

export module nimblecas.quaternion;

import std;
import nimblecas.core;
import nimblecas.bigrational;

export namespace nimblecas {

template <class S>
concept QuaternionScalar = std::same_as<S, double> || std::same_as<S, BigRational>;

using Vector3 = std::array<double, 3>;
// Row major: rotation[row][column].
using RotationMatrix = std::array<std::array<double, 3>, 3>;

// A unit axis and an angle in [0, pi].
struct AxisAngle {
    Vector3 axis;
    double angle;
};

// Intrinsic z-y'-x'' angles in radians: q = q_z(yaw) q_y(pitch) q_x(roll). to_euler returns yaw
// and roll in (-pi, pi] and pitch in [-pi/2, pi/2]. At pitch = +-pi/2 only yaw -+ roll is
// determined: then roll is 0 and gimbal_lock is set.
struct EulerAngles {
    double yaw{};
    double pitch{};
    double roll{};
    bool gimbal_lock{};
};

// w + x i + y j + z k with i^2 = j^2 = k^2 = ijk = -1.
template <QuaternionScalar S>
class Quaternion {
public:
    Quaternion() = default;  // zero

    // domain_error for a NaN or infinite double.
    [[nodiscard]] static auto make(S w, S x, S y, S z) -> Result<Quaternion>;

    [[nodiscard]] auto w() const -> const S& { return c_[0]; }
    [[nodiscard]] auto x() const -> const S& { return c_[1]; }
    [[nodiscard]] auto y() const -> const S& { return c_[2]; }
    [[nodiscard]] auto z() const -> const S& { return c_[3]; }
    [[nodiscard]] auto components() const -> const std::array<S, 4>& { return c_; }
    [[nodiscard]] auto is_zero() const -> bool;

    [[nodiscard]] auto add(const Quaternion& o) const -> Result<Quaternion>;
    [[nodiscard]] auto subtract(const Quaternion& o) const -> Result<Quaternion>;
    // The Hamilton product this * o. Not commutative.
    [[nodiscard]] auto multiply(const Quaternion& o) const -> Result<Quaternion>;
    [[nodiscard]] auto scale(const S& s) const -> Result<Quaternion>;
    [[nodiscard]] auto negate() const -> Quaternion;
    [[nodiscard]] auto conjugate() const -> Quaternion;
    // The Euclidean inner product of the four components.
    [[nodiscard]] auto dot(const Quaternion& o) const -> Result<S>;
    // |q|^2. For double it is rounded, so it can be 0 for a nonzero q of tiny norm.
    [[nodiscard]] auto norm_squared() const -> Result<S>;
    // conj(q) / |q|^2; division_by_zero for zero.
    [[nodiscard]] auto inverse() const -> Result<Quaternion>;
    // d^-1 * this: the x that solves d x = this.
    [[nodiscard]] auto divide_left(const Quaternion& d) const -> Result<Quaternion>;
    // this * d^-1: the x that solves x d = this.
    [[nodiscard]] auto divide_right(const Quaternion& d) const -> Result<Quaternion>;
    // The integer power by repeated squaring; a negative exponent inverts, and q^0 = 1. |n| above
    // 4096 (exact) or 2^20 (double) is not_implemented: the result would be too large or too
    // inaccurate.
    [[nodiscard]] auto pow(std::int64_t n) const -> Result<Quaternion>;

    [[nodiscard]] auto operator==(const Quaternion& o) const -> bool;
    // "1 - 2i + 3/4k"; "0" for zero.
    [[nodiscard]] auto to_string() const -> std::string;

    // --- double only -------------------------------------------------------

    // |q|; overflow only when the norm itself exceeds the double range.
    [[nodiscard]] auto norm() const -> Result<double>
        requires std::same_as<S, double>;
    // q / |q|; division_by_zero for zero.
    [[nodiscard]] auto normalized() const -> Result<Quaternion>
        requires std::same_as<S, double>;
    // e^w (cos|v| + v/|v| sin|v|), v the vector part. not_implemented when two or more vector
    // components are nonzero and |v| > 2^20, where rounding |v| loses the phase.
    [[nodiscard]] auto exp() const -> Result<Quaternion>
        requires std::same_as<S, double>;
    // The principal logarithm ln|q| + v/|v| atan2(|v|, w), with angle in [0, pi]. A negative
    // real quaternion has no preferred axis: the angle pi is put on i, as in the complex
    // logarithm. domain_error for zero.
    [[nodiscard]] auto log() const -> Result<Quaternion>
        requires std::same_as<S, double>;
    // exp(t log q). power(0) = 1; zero to a positive power is 0, to a negative one
    // division_by_zero. not_implemented when the angle t atan2(|v|, w) exceeds 2^20, where its
    // rounding loses the phase; use pow for large integer exponents.
    [[nodiscard]] auto power(double t) const -> Result<Quaternion>
        requires std::same_as<S, double>;

    // Rotations. Every nonzero q stands for the rotation v -> q v q^-1, so q and -q and every
    // real multiple give the same one. Zero is division_by_zero.
    [[nodiscard]] auto rotate(const Vector3& v) const -> Result<Vector3>
        requires std::same_as<S, double>;
    [[nodiscard]] auto to_rotation_matrix() const -> Result<RotationMatrix>
        requires std::same_as<S, double>;
    // The unit quaternion with w >= 0 (at w = 0, the first nonzero component positive).
    // domain_error unless every entry of R^T R - I is within 1e-8 and det R > 0.
    [[nodiscard]] static auto from_rotation_matrix(const RotationMatrix& r) -> Result<Quaternion>
        requires std::same_as<S, double>;
    // The rotation by `angle` about `axis`, right-handed; domain_error for a zero axis.
    [[nodiscard]] static auto from_axis_angle(const Vector3& axis, double angle)
        -> Result<Quaternion>
        requires std::same_as<S, double>;
    // The identity has no axis: it is reported as axis (1,0,0), angle 0.
    [[nodiscard]] auto to_axis_angle() const -> Result<AxisAngle>
        requires std::same_as<S, double>;
    // Uses yaw, pitch and roll of `a`.
    [[nodiscard]] static auto from_euler(const EulerAngles& a) -> Result<Quaternion>
        requires std::same_as<S, double>;
    [[nodiscard]] auto to_euler() const -> Result<EulerAngles>
        requires std::same_as<S, double>;

private:
    explicit Quaternion(std::array<S, 4> c) : c_(std::move(c)) {}

    std::array<S, 4> c_{};
};

// Spherical interpolation from a (t = 0) to b (t = 1) as rotations: both are normalized and b is
// negated when a . b < 0, so the path is the short arc; at a . b = 0 both arcs are equally short
// and b is taken as given. domain_error for t outside [0, 1]; division_by_zero for a zero end.
[[nodiscard]] auto slerp(const Quaternion<double>& a, const Quaternion<double>& b, double t)
    -> Result<Quaternion<double>>;

// An exact octonion: the Cayley-Dickson double of the quaternions,
//   (a, b)(c, d) = (a c - conj(d) b, d a + b conj(c)),
// with basis e0 = 1, e1..e3 = (i, j, k; 0), e4..e7 = (0; 1, i, j, k). The units satisfy
// e_i^2 = -1 and e_a e_b = e_c for the cyclic orders of 123, 145, 176, 246, 257, 347, 365, and
// e_b e_a = -e_c. The algebra is alternative but not associative.
class Octonion {
public:
    Octonion() = default;  // zero

    [[nodiscard]] static auto make(std::array<BigRational, 8> c) -> Octonion;
    // e_i; domain_error for i > 7.
    [[nodiscard]] static auto basis(std::size_t i) -> Result<Octonion>;

    [[nodiscard]] auto coefficients() const -> const std::array<BigRational, 8>& { return c_; }
    [[nodiscard]] auto is_zero() const -> bool;

    [[nodiscard]] auto add(const Octonion& o) const -> Octonion;
    [[nodiscard]] auto subtract(const Octonion& o) const -> Octonion;
    [[nodiscard]] auto multiply(const Octonion& o) const -> Octonion;
    [[nodiscard]] auto scale(const BigRational& s) const -> Octonion;
    [[nodiscard]] auto negate() const -> Octonion;
    [[nodiscard]] auto conjugate() const -> Octonion;
    [[nodiscard]] auto norm_squared() const -> BigRational;
    [[nodiscard]] auto inverse() const -> Result<Octonion>;
    // d^-1 * this, which solves d x = this because the algebra is alternative.
    [[nodiscard]] auto divide_left(const Octonion& d) const -> Result<Octonion>;
    // this * d^-1, which solves x d = this.
    [[nodiscard]] auto divide_right(const Octonion& d) const -> Result<Octonion>;

    [[nodiscard]] auto operator==(const Octonion& o) const -> bool { return c_ == o.c_; }
    // "1 - 2e3 + 1/2e7"; "0" for zero.
    [[nodiscard]] auto to_string() const -> std::string;

private:
    std::array<BigRational, 8> c_{};
};

}  // namespace nimblecas
