// NimbleCAS plane geometry with integer points: hulls, closest pairs, triangulations, Voronoi diagrams.
// @author Olumuyiwa Oluwasanmi
//
// Every decision is exact. Coordinates are from -2^29 to 2^29, anything else is an overflow; for other
// points choose a unit. Points are named by their place in the list. A polygon is the list of its
// corners in either sense, without the first one again at the end.

export module nimblecas.computational_geometry;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

export namespace nimblecas::geometry {

struct Point {
    std::int64_t x = 0;
    std::int64_t y = 0;
    [[nodiscard]] auto operator<=>(const Point&) const = default;
    // Written out: with a default one std::find and std::erase do not compile for 16 bytes on Windows.
    [[nodiscard]] auto operator==(const Point& o) const -> bool { return x == o.x && y == o.y; }
};

// ---- Signs -------------------------------------------------------------------------------------

// 1 if a, b, c turn to the left, -1 to the right, 0 on a line.
[[nodiscard]] auto orientation(Point a, Point b, Point c) -> Result<int>;
// 1 if d is inside the circle through a, b and c, -1 outside, 0 on it. domain_error for a line.
[[nodiscard]] auto in_circle(Point a, Point b, Point c, Point d) -> Result<int>;
// Whether the segments ab and cd have a point in common, ends included.
[[nodiscard]] auto segments_meet(Point a, Point b, Point c, Point d) -> Result<bool>;

// ---- Points: at most 2^20 of them (overflow) ---------------------------------------------------

// The corners of the hull in the positive sense from the least point on (by x, then y), without points
// on its sides. Of equal points the first is named. One or two points for a point or a segment.
[[nodiscard]] auto convex_hull(std::span<const Point> points) -> Result<std::vector<std::size_t>>;
struct PointPair {
    std::size_t first = 0;  // below second
    std::size_t second = 0;
    std::uint64_t squared_distance = 0;
    [[nodiscard]] auto operator==(const PointPair&) const -> bool = default;
};
// Two points with the least distance (0 for equal ones), and with the greatest. domain_error for fewer
// than two points.
[[nodiscard]] auto closest_pair(std::span<const Point> points) -> Result<PointPair>;
[[nodiscard]] auto farthest_pair(std::span<const Point> points) -> Result<PointPair>;

// ---- Triangulations: at most 20000 points (overflow) -------------------------------------------

using Triangle = std::array<std::size_t, 3>;  // in the positive sense, the least name first
// Triangles that fill the hull, with no point inside of the circle through the corners of one
// (Delaunay), in ascending order. None if all points are on a line. domain_error for equal points.
// With four points on a circle there is a choice, which is made in some fixed way.
[[nodiscard]] auto delaunay_triangulation(std::span<const Point> points) -> Result<std::vector<Triangle>>;

struct ExactPoint {
    BigRational x;
    BigRational y;
    [[nodiscard]] auto operator==(const ExactPoint&) const -> bool = default;
};
// A part of the line halfway between two points, where no other is nearer.
struct VoronoiEdge {
    std::size_t first = 0;  // the two points, first < second
    std::size_t second = 0;
    // The end on the left of the way from first to second, and on the right; nullopt: it goes on for ever.
    std::optional<ExactPoint> left;
    std::optional<ExactPoint> right;
    [[nodiscard]] auto operator==(const VoronoiEdge&) const -> bool = default;
};
// All edges between two regions, by their points; not those of length 0. domain_error for equal points.
[[nodiscard]] auto voronoi_edges(std::span<const Point> points) -> Result<std::vector<VoronoiEdge>>;

// ---- Polygons: at most 2000 corners (overflow) -------------------------------------------------

// Whether sides meet only at the corner that they share, and no angle is 0 or two right ones.
// domain_error for fewer than 3 corners.
[[nodiscard]] auto is_simple_polygon(std::span<const Point> polygon) -> Result<bool>;
// Twice the area, positive if the corners are in the positive sense; for any closed line the sum of
// its windings. domain_error for fewer than 3 corners; overflow if it
// winds up to 2^63 or more.
[[nodiscard]] auto twice_area(std::span<const Point> polygon) -> Result<std::int64_t>;
enum class Place : std::uint8_t { outside, boundary, inside };
// Where a point is: inside if the sides wind round it an odd number of times. domain_error as before.
[[nodiscard]] auto locate(std::span<const Point> polygon, Point p) -> Result<Place>;
// n - 2 triangles with the corners of the polygon that fill it (cutting off ears). domain_error if it
// is not simple.
[[nodiscard]] auto triangulate_polygon(std::span<const Point> polygon) -> Result<std::vector<Triangle>>;
// The points with integer coordinates inside of a simple polygon, and those on its sides (Pick).
struct LatticePoints {
    std::int64_t inside = 0;
    std::int64_t boundary = 0;
    [[nodiscard]] auto operator==(const LatticePoints&) const -> bool = default;
};
[[nodiscard]] auto count_lattice_points(std::span<const Point> polygon) -> Result<LatticePoints>;

}  // namespace nimblecas::geometry
