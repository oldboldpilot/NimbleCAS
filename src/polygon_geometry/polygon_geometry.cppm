// Exact measures of polygons with coordinates in Q and roots: areas, moments, winding, enclosing circles.
// @author Olumuyiwa Oluwasanmi
//
// A polygon is the list of its corners in either sense, without the first one again at the end. It may
// cross itself where a function does not say otherwise. Fewer than 3 corners are a domain_error, more
// than 2000 an overflow. With roots in the corners there can also be the errors not_implemented and
// overflow of nimblecas.plane_geometry; with rational corners there are not.
// Hulls, triangulations and lattice points of integer polygons are in nimblecas.computational_geometry.

export module nimblecas.polygon_geometry;

import std;
import nimblecas.core;
import nimblecas.plane_geometry;
import nimblecas.root_sums;

export namespace nimblecas::geometry {

// ---- Shape -------------------------------------------------------------------------------------

// Whether sides meet only at the corner that they share, and no angle is 0 or half a turn.
[[nodiscard]] auto is_simple_outline(std::span<const PlanePoint> polygon) -> Result<bool>;
// Whether it is simple and all its angles are below half a turn.
[[nodiscard]] auto is_convex_outline(std::span<const PlanePoint> polygon) -> Result<bool>;
// The same closed line without repeated corners and corners between their neighbours, in the positive
// sense and from the least corner on (by x, then y). domain_error if the area with signs is 0.
[[nodiscard]] auto tidy_outline(std::span<const PlanePoint> polygon) -> Result<std::vector<PlanePoint>>;
// The angle inside at each corner of a simple polygon; domain_error for another one.
[[nodiscard]] auto inner_angles(std::span<const PlanePoint> polygon) -> Result<std::vector<PlaneAngle>>;
struct WindingCounts {
    std::int64_t turns = 0;     // how often the sides go round the point in the positive sense
    std::size_t crossings = 0;  // how many of them the ray to the right of the point crosses
    [[nodiscard]] auto operator==(const WindingCounts&) const -> bool = default;
};
// domain_error for a point on a side. A corner at the height of the ray counts as below it: where two
// sides above meet the ray in their corner it crosses both, where they are below none.
[[nodiscard]] auto winding_counts(std::span<const PlanePoint> polygon, const PlanePoint& p) -> Result<WindingCounts>;
// The corners from the given one on, in the positive sense. Exact for 3, 4, 6, 8, 12 and 24 corners; for
// other numbers from 3 on the coordinates are no sums of square roots (not_implemented).
[[nodiscard]] auto regular_outline(const PlanePoint& centre, const PlanePoint& corner, std::size_t corners)
    -> Result<std::vector<PlanePoint>>;

// ---- Measures: of the plane, each point counted as often as the sides go round it --------------

// Positive for corners in the positive sense.
[[nodiscard]] auto polygon_area(std::span<const PlanePoint> polygon) -> Result<RootSum>;
[[nodiscard]] auto polygon_perimeter(std::span<const PlanePoint> polygon) -> Result<RootSum>;
// domain_error for the area 0, here and below.
[[nodiscard]] auto polygon_centroid(std::span<const PlanePoint> polygon) -> Result<PlanePoint>;
// The integral of x^i y^j, with the sign of the area turned to positive. overflow for i + j > 24.
[[nodiscard]] auto polygon_moment(std::span<const PlanePoint> polygon, std::size_t i, std::size_t j) -> Result<RootSum>;
// Second moments about a point, for density 1. about_x is the integral of (y - p.y)^2, about_y that of
// (x - p.x)^2, product that of (x - p.x)(y - p.y); the polar moment is about_x + about_y.
struct SecondMoments {
    RootSum about_x;
    RootSum about_y;
    RootSum product;
    [[nodiscard]] auto operator==(const SecondMoments&) const -> bool = default;
};
[[nodiscard]] auto second_moments(std::span<const PlanePoint> polygon, const PlanePoint& p) -> Result<SecondMoments>;

// ---- What encloses points: 1 to 2000 of them ----------------------------------------------------

struct PlaneBounds {
    PlanePoint low;
    PlanePoint high;
    [[nodiscard]] auto operator==(const PlaneBounds&) const -> bool = default;
};
// The least rectangle with sides along the axes.
[[nodiscard]] auto plane_bounds(std::span<const PlanePoint> points) -> Result<PlaneBounds>;
// The least circle; of radius 0 for one point.
[[nodiscard]] auto smallest_circle(std::span<const PlanePoint> points) -> Result<PlaneCircle>;

}  // namespace nimblecas::geometry
