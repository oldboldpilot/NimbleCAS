// NimbleCAS: projective geometric algebra of space, Cl(3, 0, 1): planes, lines, points and motors.
// @author Olumuyiwa Oluwasanmi
//
// The plane-based model of C. Gunn (Course notes, arXiv:2002.04509): e1, e2, e3 with the square 1 and e4 with the square 0, which books call
// e0. In terms of coordinates
//   the plane a x + b y + c z + d = 0            a e1 + b e2 + c e3 + d e4,
//   the line through p with the direction u      u1 e23 - u2 e13 + u3 e12 - m1 e14 - m2 e24 - m3 e34, m = p x u,
//   the point (x, y, z)                          e123 - x e234 + y e134 - z e124.
// So the outer product is the intersection. Multiples stand for the same plane, line or point; the sign is the direction of a line and
// the side of a plane. Motions are versors, by apply_versor of nimblecas.clifford_versors. The coefficients are BigRational, where all is
// exact, or double. An element that is no plane, line or point where one is asked for, and one of another algebra, is domain_error.

export module nimblecas.projective_algebra;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.quaternion;

export namespace nimblecas {

[[nodiscard]] auto pga_algebra() -> CliffordAlgebra;

// --- Planes, lines, points -----------------------------------------------------------------------------

template <QuaternionScalar S>
[[nodiscard]] auto pga_plane(const std::array<S, 4>& equation) -> Result<CliffordElement<S>>;
template <QuaternionScalar S>
[[nodiscard]] auto pga_line(const std::array<S, 3>& point, const std::array<S, 3>& direction) -> Result<CliffordElement<S>>;
template <QuaternionScalar S>
[[nodiscard]] auto pga_point(const std::array<S, 3>& coordinates) -> Result<CliffordElement<S>>;
// The point at infinity that all lines with this direction share: the point without its part e123.
template <QuaternionScalar S>
[[nodiscard]] auto pga_direction(const std::array<S, 3>& direction) -> Result<CliffordElement<S>>;

// The coordinates of a point; domain_error for a point at infinity.
template <QuaternionScalar S>
[[nodiscard]] auto pga_coordinates(const CliffordElement<S>& point) -> Result<std::array<S, 3>>;
// The direction of a line and its point nearest to the origin. domain_error for a line at infinity. The condition of a line, that u . m = 0, is
// checked for BigRational.
template <QuaternionScalar S>
struct PgaLineParts {
    std::array<S, 3> point;
    std::array<S, 3> direction;
};
template <QuaternionScalar S>
[[nodiscard]] auto pga_line_parts(const CliffordElement<S>& line) -> Result<PgaLineParts<S>>;

// The line from p to q, with the direction q - p; the plane through a point and a line; the plane through three points. 0 where they do not
// determine one.
template <QuaternionScalar S>
[[nodiscard]] auto pga_line_through(const CliffordElement<S>& p, const CliffordElement<S>& q) -> Result<CliffordElement<S>>;
template <QuaternionScalar S>
[[nodiscard]] auto pga_plane_through(const CliffordElement<S>& point, const CliffordElement<S>& line) -> Result<CliffordElement<S>>;

// The orthogonal projection of a plane, line or point A on another one, B: the part of A B of the lowest grade, times B^-1. A point on a plane
// or a line is its foot; a line on a plane is its shadow; a plane or line on a point is the parallel one through the point. The result is 0
// for a line at right angles to a plane. division_by_zero for a B at infinity.
template <QuaternionScalar S>
[[nodiscard]] auto pga_project(const CliffordElement<S>& a, const CliffordElement<S>& b) -> Result<CliffordElement<S>>;

// The square of the distance: point and point, point and line, point and plane, two lines. domain_error for other pairs and for
// elements at infinity. Lines that are parallel have a distance too; for double, lines count as parallel where the sine of their angle
// is below 1e-9.
template <QuaternionScalar S>
[[nodiscard]] auto pga_squared_distance(const CliffordElement<S>& a, const CliffordElement<S>& b) -> Result<S>;

// --- Motions ------------------------------------------------------------------------------------------

// The versor 1 + (t1 e14 + t2 e24 + t3 e34) / 2 of the translation by t.
template <QuaternionScalar S>
[[nodiscard]] auto pga_translator(const std::array<S, 3>& step) -> Result<CliffordElement<S>>;
// 1 - tangent line: the versor, of any norm, of the rotation about the line by the angle 2 arctan(tangent |u|), u the direction of the line, in the
// positive sense as seen from the tip of the direction. So rotations with rational coordinates are exact.
template <QuaternionScalar S>
[[nodiscard]] auto pga_rotation_by_tangent(const CliffordElement<S>& line, const S& tangent) -> Result<CliffordElement<S>>;
// The rotor of the rotation about a line by an angle, with a step along it, in the direction of the line. |angle| up to 2^20.
[[nodiscard]] auto pga_screw(const CliffordElement<double>& line, double angle, double step) -> Result<CliffordElement<double>>;
// The axis, with a direction of length 1, the angle in [0, pi] and the step of a motor of any norm above 0. For a translation the angle is 0 and
// the line is the one through the origin along it; for the identity the direction is (0, 0, 1). domain_error for what is no motor.
struct PgaScrew {
    std::array<double, 3> point;
    std::array<double, 3> direction;
    double angle = 0.0;
    double step = 0.0;
};
[[nodiscard]] auto pga_screw_of(const CliffordElement<double>& motor) -> Result<PgaScrew>;

// The 4 by 4 matrix, by rows, with the last row (0, 0, 0, 1), that takes the column (x, y, z, 1) of a point to that of its image, for a versor; and a
// versor for such a matrix. domain_error for one that is not of this form or not orthogonal, as for versor_of_matrix.
template <QuaternionScalar S>
[[nodiscard]] auto pga_motion_matrix(const CliffordElement<S>& versor) -> Result<std::vector<std::vector<S>>>;
template <QuaternionScalar S>
[[nodiscard]] auto pga_versor_of_matrix(const std::vector<std::vector<S>>& matrix) -> Result<CliffordElement<S>>;

// The motor of the dual quaternion real + epsilon dual, epsilon = e1234: the rotor of `real` plus that of `dual` times e1234. Products go to
// products, and 1 + epsilon (x i + y j + z k) / 2 is the translation by (x, y, z).
template <QuaternionScalar S>
[[nodiscard]] auto pga_motor_of_dual_quaternion(const Quaternion<S>& real, const Quaternion<S>& dual) -> Result<CliffordElement<S>>;
template <QuaternionScalar S>
[[nodiscard]] auto dual_quaternion_of_pga_motor(const CliffordElement<S>& motor) -> Result<std::pair<Quaternion<S>, Quaternion<S>>>;

}  // namespace nimblecas
