// Exact quadrics of space: kinds, centres, axes, sections, poles and polar planes, lines on them.
// @author Olumuyiwa Oluwasanmi
//
// Coefficients are in Q or have roots, comparisons are exact. Every function of a quadric that can fail
// gives a domain_error if the quadratic part is 0. A result that needs the root of a number with roots
// which is no sum of roots is not_implemented, and one with more than 6 independent roots an overflow.

export module nimblecas.quadrics;

import std;
import nimblecas.core;
import nimblecas.conics;
import nimblecas.root_sums;
import nimblecas.space_geometry;
import nimblecas.space_maps;

export namespace nimblecas::geometry {

// The points with xx x^2 + yy y^2 + zz z^2 + xy x y + xz x z + yz y z + x x + y y + z z + one = 0.
struct SpaceQuadric {
    RootSum xx;
    RootSum yy;
    RootSum zz;
    RootSum xy;
    RootSum xz;
    RootSum yz;
    RootSum x;
    RootSum y;
    RootSum z;
    RootSum one;
};
enum class QuadricKind : std::uint8_t {
    ellipsoid,
    sphere,
    one_sheet_hyperboloid,
    two_sheet_hyperboloid,
    elliptic_paraboloid,
    hyperbolic_paraboloid,
    cone,
    elliptic_cylinder,  // also a round one
    hyperbolic_cylinder,
    parabolic_cylinder,
    crossing_planes,
    parallel_planes,
    double_plane,
    line,   // two planes that are not real cross there
    point,  // a cone that is not real has its apex there
    no_real_point
};

// ---- Making quadrics ---------------------------------------------------------------------------

// domain_error unless exactly one quadric goes through them.
[[nodiscard]] auto quadric_through(const std::array<SpacePoint, 9>& points) -> Result<SpaceQuadric>;
[[nodiscard]] auto quadric_of_sphere(const SpaceSphere& s) -> SpaceQuadric;
// The product of the two equations.
[[nodiscard]] auto quadric_of_planes(const SpacePlane& e, const SpacePlane& f) -> SpaceQuadric;
// The points at the distance of this square from the axis; domain_error for a line without a direction
// and for a square below 0.
[[nodiscard]] auto round_cylinder(const SpaceLine& axis, const RootSum& squared_radius) -> Result<SpaceQuadric>;
// The lines through the origin of the axis at an angle to it with this square of the cosine, above 0 and
// below 1; domain_error for another one.
[[nodiscard]] auto round_cone(const SpaceLine& axis, const RootSum& squared_cosine) -> Result<SpaceQuadric>;

// ---- What kind of quadric ----------------------------------------------------------------------

// The left side of the equation at a point.
[[nodiscard]] auto quadric_value(const SpaceQuadric& q, const SpacePoint& p) -> RootSum;
[[nodiscard]] auto quadric_kind(const SpaceQuadric& q) -> Result<QuadricKind>;
// Of an ellipsoid, sphere, hyperboloid, cone or point; domain_error for another one, which has no centre
// or more than one, and for no_real_point.
[[nodiscard]] auto quadric_centre(const SpaceQuadric& q) -> Result<SpacePoint>;
struct QuadricAxis {
    SpacePoint direction;
    RootSum squared_semi_axis;  // below 0 on an axis that does not meet a hyperboloid
};
// Three at right angles to each other, the greatest square first. domain_error for a quadric that is not
// an ellipsoid, sphere or hyperboloid. They come from the eigenvalues of the quadratic part,
// roots of a cubic: not_implemented if none is rational, or a coefficient of the quadratic part is not.
[[nodiscard]] auto quadric_axes(const SpaceQuadric& q) -> Result<std::array<QuadricAxis, 3>>;
// Divided by pi; domain_error for a quadric that is not an ellipsoid or sphere.
[[nodiscard]] auto ellipsoid_volume_over_pi(const SpaceQuadric& q) -> Result<RootSum>;
// The quadric with the images of the points. domain_error for a map without an inverse.
[[nodiscard]] auto map_quadric(const SpaceMap& f, const SpaceQuadric& q) -> Result<SpaceQuadric>;

// ---- Points, lines and planes ------------------------------------------------------------------

// Up to two points, in the order in which one meets them along the direction of the line. domain_error
// for a line without a direction and for one that is part of the quadric.
[[nodiscard]] auto line_meets_quadric(const SpaceLine& l, const SpaceQuadric& q) -> Result<std::vector<SpacePoint>>;
// The tangent plane for a point of the quadric. domain_error for a centre, which has none.
[[nodiscard]] auto quadric_polar_plane(const SpaceQuadric& q, const SpacePoint& p) -> Result<SpacePlane>;
// domain_error for a quadric that is a cone, a cylinder, planes, a line or a point, and for a plane
// through the centre or, for a paraboloid, along its axis.
[[nodiscard]] auto quadric_pole(const SpaceQuadric& q, const SpacePlane& e) -> Result<SpacePoint>;
// The conic in the plane with the points origin + s u + t v, for u and v of the same length and at right
// angles, in the coordinates s and t: similar to the one in space. If the quadratic part of its
// equation is 0, it is a line, nothing, or the whole plane. domain_error for a plane without a normal.
struct QuadricSection {
    SpacePoint origin;
    SpacePoint u;
    SpacePoint v;
    PlaneConic conic;
};
[[nodiscard]] auto quadric_section(const SpaceQuadric& q, const SpacePlane& e) -> Result<QuadricSection>;
// The lines through a point of the quadric that are part of it, none to two. domain_error for a point
// that is not on it, or where there is no tangent plane, or if the whole tangent plane is part of it.
[[nodiscard]] auto lines_on_quadric(const SpaceQuadric& q, const SpacePoint& p) -> Result<std::vector<SpaceLine>>;

}  // namespace nimblecas::geometry
