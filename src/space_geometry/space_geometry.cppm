// Exact geometry of space: points, planes, lines, spheres and tetrahedra with coordinates in Q and roots.
// @author Olumuyiwa Oluwasanmi
//
// As nimblecas.plane_geometry in three dimensions: numbers are RootSums, comparisons are exact,
// not_implemented means that the root of a number with roots is not a sum of roots, and overflow more
// than 6 independent roots at once. Rational arguments give no error but domain_error, where nothing
// else is said. A plane without a normal, a line without a direction and a sphere with a negative
// squared radius are a domain_error for every function that takes one; a sphere of radius 0 is a point.

export module nimblecas.space_geometry;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.root_sums;

export namespace nimblecas::geometry {

struct SpacePoint {  // or a vector
    RootSum x;
    RootSum y;
    RootSum z;
    [[nodiscard]] auto operator==(const SpacePoint&) const -> bool = default;
};
// The points with normal . p + d = 0.
struct SpacePlane {
    SpacePoint normal;
    RootSum d;
};
// The points origin + t direction.
struct SpaceLine {
    SpacePoint origin;
    SpacePoint direction;
};
struct SpaceSphere {
    SpacePoint centre;
    RootSum squared_radius;
    [[nodiscard]] auto operator==(const SpaceSphere&) const -> bool = default;
};
struct SpaceCircle {
    SpacePoint centre;
    SpacePoint normal;  // of its plane, of any length
    RootSum squared_radius;
};

[[nodiscard]] auto space_point(const BigRational& x, const BigRational& y, const BigRational& z) -> SpacePoint;

// ---- Vectors and points -------------------------------------------------------------------------

[[nodiscard]] auto space_dot(const SpacePoint& u, const SpacePoint& v) -> RootSum;
[[nodiscard]] auto space_cross(const SpacePoint& u, const SpacePoint& v) -> SpacePoint;
// p + t (q - p)
[[nodiscard]] auto space_point_between(const SpacePoint& p, const SpacePoint& q, const RootSum& t) -> SpacePoint;
[[nodiscard]] auto squared_space_distance(const SpacePoint& p, const SpacePoint& q) -> RootSum;
// The determinant of b - a, c - a and d - a: 6 times the volume of the tetrahedron, above 0 if a, b, c
// turn to the left as seen from d.
[[nodiscard]] auto six_volumes(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c, const SpacePoint& d) -> RootSum;
// 1 if e is inside of the sphere through a, b, c and d, -1 outside, 0 on it. domain_error for four
// points on a plane.
[[nodiscard]] auto side_of_sphere(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c, const SpacePoint& d, const SpacePoint& e)
    -> Result<int>;
[[nodiscard]] auto on_one_space_line(std::span<const SpacePoint> points) -> bool;
[[nodiscard]] auto on_one_plane(std::span<const SpacePoint> points) -> bool;

// ---- Planes and lines --------------------------------------------------------------------------

// domain_error for points on a line. d is on the side 1 if six_volumes(a, b, c, d) > 0.
[[nodiscard]] auto plane_through(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c) -> Result<SpacePlane>;
// The plane through p at right angles to a vector; domain_error for the vector 0.
[[nodiscard]] auto plane_across(const SpacePoint& normal, const SpacePoint& p) -> Result<SpacePlane>;
// domain_error for equal points.
[[nodiscard]] auto space_line_through(const SpacePoint& p, const SpacePoint& q) -> Result<SpaceLine>;
// The sign of normal . p + d.
[[nodiscard]] auto side_of_plane(const SpacePlane& e, const SpacePoint& p) -> Result<int>;
[[nodiscard]] auto foot_on_plane(const SpacePlane& e, const SpacePoint& p) -> Result<SpacePoint>;
[[nodiscard]] auto mirror_in_plane(const SpacePlane& e, const SpacePoint& p) -> Result<SpacePoint>;
[[nodiscard]] auto foot_on_space_line(const SpaceLine& l, const SpacePoint& p) -> Result<SpacePoint>;
// Nothing for parallel planes; domain_error if they are the same.
[[nodiscard]] auto plane_meets_plane(const SpacePlane& e, const SpacePlane& f) -> Result<std::optional<SpaceLine>>;
// Nothing for a line beside the plane; domain_error for a line in it.
[[nodiscard]] auto line_meets_plane(const SpaceLine& l, const SpacePlane& e) -> Result<std::optional<SpacePoint>>;
// Nothing for parallel and for skew lines; domain_error if they are the same.
[[nodiscard]] auto space_line_meets_line(const SpaceLine& l, const SpaceLine& m) -> Result<std::optional<SpacePoint>>;
// The points of l and of m that are nearest to each other. For parallel lines the first is the origin
// of l, one of many.
[[nodiscard]] auto nearest_points_of_lines(const SpaceLine& l, const SpaceLine& m) -> Result<std::array<SpacePoint, 2>>;

// ---- Angles, by their cosines: arccos_over_pi of nimblecas.plane_geometry knows the rational ones --

// domain_error for the vector 0.
[[nodiscard]] auto cosine_between(const SpacePoint& u, const SpacePoint& v) -> Result<RootSum>;
// Of the angle at the edge ab between the half planes to c and to d; domain_error if c or d is on the
// line ab, or a is b.
[[nodiscard]] auto dihedral_cosine(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c, const SpacePoint& d) -> Result<RootSum>;
// The part of the unit sphere round o, from 0 to 2 pi, that the triangle abc covers: a double with an
// error of a few units in the last place. domain_error if o, a, b, c are on a plane; overflow for
// lengths whose product is beyond the range of double.
[[nodiscard]] auto solid_angle_at(const SpacePoint& o, const SpacePoint& a, const SpacePoint& b, const SpacePoint& c) -> Result<double>;

// ---- Spheres -----------------------------------------------------------------------------------

// domain_error for points on a plane.
[[nodiscard]] auto sphere_through(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c, const SpacePoint& d) -> Result<SpaceSphere>;
// None, one or two points, in the direction of the line.
[[nodiscard]] auto line_meets_sphere(const SpaceLine& l, const SpaceSphere& s) -> Result<std::vector<SpacePoint>>;
// Nothing if they have no common point; radius 0 if they touch.
[[nodiscard]] auto plane_meets_sphere(const SpacePlane& e, const SpaceSphere& s) -> Result<std::optional<SpaceCircle>>;
// The same; domain_error for equal spheres.
[[nodiscard]] auto sphere_meets_sphere(const SpaceSphere& s, const SpaceSphere& t) -> Result<std::optional<SpaceCircle>>;
// The plane of the points of contact of the tangents from p, or the tangent plane if p is on the
// sphere. domain_error for the centre and for the radius 0.
[[nodiscard]] auto polar_plane(const SpaceSphere& s, const SpacePoint& p) -> Result<SpacePlane>;

// ---- Tetrahedra: domain_error for corners on a plane --------------------------------------------

using SpaceTetrahedron = std::array<SpacePoint, 4>;
struct TetrahedronMeasures {
    RootSum volume;                // above 0
    std::array<RootSum, 4> faces;  // the areas, each opposite to its corner
    RootSum surface;
    RootSum inradius;
    RootSum squared_circumradius;
};
[[nodiscard]] auto tetrahedron_measures(const SpaceTetrahedron& t) -> Result<TetrahedronMeasures>;
[[nodiscard]] auto tetrahedron_insphere(const SpaceTetrahedron& t) -> Result<SpaceSphere>;
// The square of the volume from the squares of the edges ab, ac, ad, bc, bd, cd (Cayley and Menger).
// Without a tetrahedron with these edges the value can have any sign.
[[nodiscard]] auto squared_volume_from_edges(const std::array<RootSum, 6>& squares) -> RootSum;

}  // namespace nimblecas::geometry
