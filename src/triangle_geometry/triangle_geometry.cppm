// Exact triangles: from sides and angles, measures, centres, circles and barycentric coordinates.
// @author Olumuyiwa Oluwasanmi
//
// Corners A, B, C are the entries 0, 1, 2 of a triangle; the sides a, b, c are opposite to them.
// A triangle with its corners on a line is a domain_error for every function that takes one. All
// numbers are exact; for rational corners the only error is domain_error. With roots in the corners a
// length may need the root of a sum of roots that has none of that kind (not_implemented), or more
// than 6 independent roots (overflow).

export module nimblecas.triangle_geometry;

import std;
import nimblecas.core;
import nimblecas.plane_geometry;
import nimblecas.root_sums;

export namespace nimblecas::geometry {

using PlaneTriangle = std::array<PlanePoint, 3>;

// ---- Construction: A = (0, 0), B = (c, 0), C above ----------------------------------------------
// domain_error if there is no such triangle: a length must be above 0, an angle between 0 and a half
// turn with cosine^2 + sine^2 = 1.

[[nodiscard]] auto triangle_from_sides(const RootSum& a, const RootSum& b, const RootSum& c) -> Result<PlaneTriangle>;
// Two sides and the angle between them.
[[nodiscard]] auto triangle_from_two_sides(const RootSum& b, const PlaneAngle& at_a, const RootSum& c) -> Result<PlaneTriangle>;
// A side and the angles at both of its ends.
[[nodiscard]] auto triangle_from_one_side(const PlaneAngle& at_a, const RootSum& c, const PlaneAngle& at_b) -> Result<PlaneTriangle>;
// Two angles and the side opposite to the first.
[[nodiscard]] auto triangle_from_two_angles(const PlaneAngle& at_a, const PlaneAngle& at_b, const RootSum& a) -> Result<PlaneTriangle>;
// Two sides and the angle opposite to the first: none, one or two triangles, the one with the
// shorter side b first.
[[nodiscard]] auto triangles_from_opposite_angle(const RootSum& a, const RootSum& c, const PlaneAngle& at_a)
    -> Result<std::vector<PlaneTriangle>>;

// ---- Measures ----------------------------------------------------------------------------------

struct TriangleMeasures {
    std::array<RootSum, 3> sides;  // a, b, c
    RootSum perimeter;
    RootSum area;  // above 0
    RootSum inradius;
    RootSum circumradius;
};
[[nodiscard]] auto triangle_measures(const PlaneTriangle& t) -> Result<TriangleMeasures>;

enum class LargestAngle : std::uint8_t { acute, right, obtuse };
struct TriangleKind {
    LargestAngle angle = LargestAngle::acute;
    std::size_t equal_sides = 1;  // the most sides of one length: 1, 2 or 3
    [[nodiscard]] auto operator==(const TriangleKind&) const -> bool = default;
};
[[nodiscard]] auto triangle_kind(const PlaneTriangle& t) -> Result<TriangleKind>;
// Whether the sides agree, or are in one ratio, in some order: mirror images count.
[[nodiscard]] auto congruent_triangles(const PlaneTriangle& t, const PlaneTriangle& u) -> Result<bool>;
[[nodiscard]] auto similar_triangles(const PlaneTriangle& t, const PlaneTriangle& u) -> Result<bool>;

// ---- Points ------------------------------------------------------------------------------------

// (u A + v B + w C) / (u + v + w); domain_error if the sum is 0.
[[nodiscard]] auto barycentric_point(const PlaneTriangle& t, const std::array<RootSum, 3>& weights) -> Result<PlanePoint>;
// The weights with sum 1. All are above 0 inside of the triangle.
[[nodiscard]] auto barycentric_weights(const PlaneTriangle& t, const PlanePoint& p) -> Result<std::array<RootSum, 3>>;

enum class TriangleCentre : std::uint8_t {
    incentre, centroid, circumcentre, orthocentre, nine_point_centre, symmedian_point,
    gergonne_point, nagel_point, mittenpunkt, spieker_centre, de_longchamps_point,
    feuerbach_point,        // where the incircle touches the nine-point circle; domain_error for three equal sides
    first_isogonic_centre,  // the point with the least sum of distances (Fermat) if no angle is above 120 degrees
    first_isodynamic_point,
    // The centres of the circles that touch one side from outside: a, b or c.
    excentre_a, excentre_b, excentre_c,
};
[[nodiscard]] auto triangle_centre(const PlaneTriangle& t, TriangleCentre which) -> Result<PlanePoint>;
// The point whose lines to the corners are the mirror images of those of p in the bisectors there.
// domain_error for a point on a side line or on the circumcircle.
[[nodiscard]] auto isogonal_conjugate(const PlaneTriangle& t, const PlanePoint& p) -> Result<PlanePoint>;
// The feet of the perpendiculars from p to the side lines a, b and c. They are on a line (Simson) if p
// is on the circumcircle.
[[nodiscard]] auto pedal_triangle(const PlaneTriangle& t, const PlanePoint& p) -> Result<PlaneTriangle>;

// ---- Lines and circles -------------------------------------------------------------------------

// Through circumcentre, centroid and orthocentre; domain_error for three equal sides.
[[nodiscard]] auto euler_line(const PlaneTriangle& t) -> Result<PlaneLine>;
enum class TriangleCircle : std::uint8_t { circumcircle, incircle, nine_point_circle, excircle_a, excircle_b, excircle_c };
[[nodiscard]] auto triangle_circle(const PlaneTriangle& t, TriangleCircle which) -> Result<PlaneCircle>;

}  // namespace nimblecas::geometry
