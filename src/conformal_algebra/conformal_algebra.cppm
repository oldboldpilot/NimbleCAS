// NimbleCAS: conformal geometric algebra of space, Cl(4, 1): points, spheres, planes, circles, lines and point pairs.
// @author Olumuyiwa Oluwasanmi
//
// e1, e2, e3, e4 have the square 1 and e5 has -1. With infinity = e4 + e5 and origin = (e5 - e4) / 2, both with the square 0 and
// the product -1 (Dorst, Fontijne and Mann, Geometric Algebra for Computer Science, chapter 13),
//   the point x                              origin + x + (x . x / 2) infinity,
//   the sphere with the centre c             c - (r^2 / 2) infinity, c its centre as a point,
//   the plane a x + b y + c z + d = 0        a e1 + b e2 + c e3 - d infinity.
// All objects are in this dual form: a point p lies on X exactly when the contraction p _| X is 0, and the outer product of two objects
// is their intersection. So vectors are spheres and planes, bivectors circles and lines, trivectors point pairs. Multiples stand for
// the same object. Motions, dilations and inversions are versors, by apply_versor of nimblecas.clifford_versors: a sphere is
// the inversion in it, a plane the reflection. Coefficients are BigRational, where all is exact, or double. An element of
// another algebra, or of a kind that does not fit, is domain_error.

export module nimblecas.conformal_algebra;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.quaternion;

export namespace nimblecas {

[[nodiscard]] auto cga_algebra() -> CliffordAlgebra;
template <QuaternionScalar S>
[[nodiscard]] auto cga_infinity() -> Result<CliffordElement<S>>;

template <QuaternionScalar S>
[[nodiscard]] auto cga_point(const std::array<S, 3>& coordinates) -> Result<CliffordElement<S>>;
// The square of the radius may be negative: such a sphere has no points, but can come out of an intersection.
template <QuaternionScalar S>
[[nodiscard]] auto cga_sphere(const std::array<S, 3>& centre, const S& squared_radius) -> Result<CliffordElement<S>>;
template <QuaternionScalar S>
[[nodiscard]] auto cga_plane(const std::array<S, 4>& equation) -> Result<CliffordElement<S>>;
// The object through 2, 3 or 4 points: a point pair, a circle or line, a sphere or plane. With cga_infinity as one of them it is a flat point,
// a line or a plane. domain_error for another number and for points that do not determine one, as three equal ones.
template <QuaternionScalar S>
[[nodiscard]] auto cga_through(const std::vector<CliffordElement<S>>& points) -> Result<CliffordElement<S>>;
// The plane, line, point or versor of nimblecas.projective_algebra here: e4 of that algebra goes to -infinity, and products to products. A
// point of that algebra becomes a flat point, the pair of it and infinity.
template <QuaternionScalar S>
[[nodiscard]] auto cga_of_pga(const CliffordElement<S>& a) -> Result<CliffordElement<S>>;

enum class CgaKind : std::uint8_t { point, sphere, plane, circle, line, point_pair, flat_point };
template <QuaternionScalar S>
struct CgaObject {
    CgaKind kind = CgaKind::point;
    // The centre; for a plane or line its point nearest to the origin.
    std::array<S, 3> centre;
    // The normal of a plane or of the plane of a circle, the direction of a line or of the line of a point pair, of any length and sign; else 0.
    std::array<S, 3> direction;
    // Of a sphere, circle or point pair (half of its distance), else 0. Below 0 the object has no points.
    S squared_radius{};
};
// What a vector, bivector or trivector stands for. domain_error for infinity and for what is no blade; for double, blades are not checked, and an
// object counts as flat where its part that is not is below 1e-12 of the largest coefficient.
template <QuaternionScalar S>
[[nodiscard]] auto cga_describe(const CliffordElement<S>& a) -> Result<CgaObject<S>>;
// The two points of a pair; domain_error where the squared radius is negative.
[[nodiscard]] auto cga_points_of_pair(const CliffordElement<double>& pair) -> Result<std::array<std::array<double, 3>, 2>>;
// Whether the point lies on the object.
[[nodiscard]] auto cga_contains(const CliffordElement<BigRational>& object, const std::array<BigRational, 3>& point) -> Result<bool>;

// The versor, of any norm, of x -> centre + factor (x - centre). domain_error for the factor 0.
template <QuaternionScalar S>
[[nodiscard]] auto cga_dilator(const std::array<S, 3>& centre, const S& factor) -> Result<CliffordElement<S>>;

}  // namespace nimblecas
