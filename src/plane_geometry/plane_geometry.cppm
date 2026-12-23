// Exact plane geometry: points, lines, segments, circles and angles with coordinates in Q and roots.
// @author Olumuyiwa Oluwasanmi
//
// Every number is a RootSum, so that what one function constructs is an argument of the next, and every
// comparison is exact. An error not_implemented means that a result needs the root of a number that is
// not rational and has no root of that kind, and overflow more than 6 independent roots at once: both
// happen only where irrational data were given or two constructions with roots follow each other.
// A line without a direction and a circle with a negative squared radius are a domain_error for every
// function that takes one; a circle of radius 0 is a point.

export module nimblecas.plane_geometry;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.root_sums;

export namespace nimblecas::geometry {

struct PlanePoint {
    RootSum x;
    RootSum y;
    [[nodiscard]] auto operator==(const PlanePoint&) const -> bool = default;
};
// The points with a x + b y + c = 0, for a and b not both 0.
struct PlaneLine {
    RootSum a;
    RootSum b;
    RootSum c;
};
struct PlaneCircle {
    PlanePoint centre;
    RootSum squared_radius;
    [[nodiscard]] auto operator==(const PlaneCircle&) const -> bool = default;
};
// An angle from 0 to a full turn, by its cosine and sine.
struct PlaneAngle {
    RootSum cosine;
    RootSum sine;
    [[nodiscard]] auto operator==(const PlaneAngle&) const -> bool = default;
};

[[nodiscard]] auto plane_point(const BigRational& x, const BigRational& y) -> PlanePoint;

// ---- Points and segments -----------------------------------------------------------------------

[[nodiscard]] auto midpoint(const PlanePoint& p, const PlanePoint& q) -> PlanePoint;
// p + t (q - p)
[[nodiscard]] auto point_between(const PlanePoint& p, const PlanePoint& q, const RootSum& t) -> PlanePoint;
[[nodiscard]] auto squared_distance(const PlanePoint& p, const PlanePoint& q) -> RootSum;
[[nodiscard]] auto distance_between(const PlanePoint& p, const PlanePoint& q) -> Result<RootSum>;
// 1 if a, b, c turn to the left, -1 to the right, 0 on a line.
[[nodiscard]] auto turn_of(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> int;
// Whether all are on one line, or all on one circle. True for up to two different points. More than two
// different points on a line are not on a circle.
[[nodiscard]] auto on_one_line(std::span<const PlanePoint> points) -> bool;
[[nodiscard]] auto on_one_circle(std::span<const PlanePoint> points) -> bool;
// The point of the segment pq that is nearest to a.
[[nodiscard]] auto nearest_on_segment(const PlanePoint& p, const PlanePoint& q, const PlanePoint& a) -> Result<PlanePoint>;
// What the segments ab and cd have in common: nothing, a point, or the two ends of a segment.
[[nodiscard]] auto common_segment(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c, const PlanePoint& d)
    -> Result<std::vector<PlanePoint>>;

// ---- Lines -------------------------------------------------------------------------------------

// domain_error for equal points. Points on the left of the way from p to q have the side 1.
[[nodiscard]] auto line_through(const PlanePoint& p, const PlanePoint& q) -> Result<PlaneLine>;
[[nodiscard]] auto parallel_through(const PlaneLine& l, const PlanePoint& p) -> Result<PlaneLine>;
[[nodiscard]] auto perpendicular_through(const PlaneLine& l, const PlanePoint& p) -> Result<PlaneLine>;
// The points as far from p as from q; domain_error for equal points.
[[nodiscard]] auto perpendicular_bisector(const PlanePoint& p, const PlanePoint& q) -> Result<PlaneLine>;
// The two lines whose points are as far from l as from m. If l and m are parallel, the line between
// them alone; domain_error if they are the same.
[[nodiscard]] auto angle_bisectors(const PlaneLine& l, const PlaneLine& m) -> Result<std::vector<PlaneLine>>;
// The line that halves the angle at b between the rays to a and to c; domain_error if b is a or c.
[[nodiscard]] auto bisector_at(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> Result<PlaneLine>;
[[nodiscard]] auto same_line(const PlaneLine& l, const PlaneLine& m) -> Result<bool>;
[[nodiscard]] auto parallel_lines(const PlaneLine& l, const PlaneLine& m) -> Result<bool>;
[[nodiscard]] auto perpendicular_lines(const PlaneLine& l, const PlaneLine& m) -> Result<bool>;
// Nothing for parallel lines; domain_error if they are the same.
[[nodiscard]] auto common_point(const PlaneLine& l, const PlaneLine& m) -> Result<std::optional<PlanePoint>>;
// Whether some point is on all lines. True for no line.
[[nodiscard]] auto concurrent_lines(std::span<const PlaneLine> lines) -> Result<bool>;
// The sign of a x + b y + c at p.
[[nodiscard]] auto side_of_line(const PlaneLine& l, const PlanePoint& p) -> Result<int>;
[[nodiscard]] auto foot_on_line(const PlaneLine& l, const PlanePoint& p) -> Result<PlanePoint>;
[[nodiscard]] auto mirror_in_line(const PlaneLine& l, const PlanePoint& p) -> Result<PlanePoint>;
[[nodiscard]] auto squared_distance_to_line(const PlaneLine& l, const PlanePoint& p) -> Result<RootSum>;

// ---- Circles ----------------------------------------------------------------------------------

// domain_error for points on a line.
[[nodiscard]] auto circle_through(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> Result<PlaneCircle>;
[[nodiscard]] auto circle_on_diameter(const PlanePoint& p, const PlanePoint& q) -> PlaneCircle;
// |p - centre|^2 - radius^2: below 0 inside, 0 on the circle.
[[nodiscard]] auto power_of_point(const PlaneCircle& k, const PlanePoint& p) -> Result<RootSum>;
// Up to two points, the least first (by x, then y).
[[nodiscard]] auto line_meets_circle(const PlaneLine& l, const PlaneCircle& k) -> Result<std::vector<PlanePoint>>;
// The same; domain_error for equal circles.
[[nodiscard]] auto circle_meets_circle(const PlaneCircle& k, const PlaneCircle& m) -> Result<std::vector<PlanePoint>>;
// The lines through p that touch the circle: none from inside, one on it, two from outside.
// domain_error for a circle of radius 0.
[[nodiscard]] auto tangents_from(const PlaneCircle& k, const PlanePoint& p) -> Result<std::vector<PlaneLine>>;
// The lines that touch both, none to four. domain_error for equal circles and for a radius of 0.
[[nodiscard]] auto common_tangents(const PlaneCircle& k, const PlaneCircle& m) -> Result<std::vector<PlaneLine>>;
// The polar line of a point: through the points of contact of the tangents from it, if it is outside.
// domain_error for the centre. The pole is the point with that polar line; domain_error for a line
// through the centre. Both are a domain_error for a circle of radius 0.
[[nodiscard]] auto polar_of(const PlaneCircle& k, const PlanePoint& p) -> Result<PlaneLine>;
[[nodiscard]] auto pole_of(const PlaneCircle& k, const PlaneLine& l) -> Result<PlanePoint>;
// The points with the same power for both; domain_error for equal centres.
[[nodiscard]] auto radical_axis(const PlaneCircle& k, const PlaneCircle& m) -> Result<PlaneLine>;
// The point on the ray from the centre to p with the product of both distances radius^2.
// domain_error for the centre and for a circle of radius 0.
[[nodiscard]] auto invert_in_circle(const PlaneCircle& k, const PlanePoint& p) -> Result<PlanePoint>;

// ---- Angles -----------------------------------------------------------------------------------

// Steps of 15 degrees, any number of them.
[[nodiscard]] auto angle_of_steps(std::int64_t steps) -> PlaneAngle;
// The angle from 0 to a half turn; domain_error for a cosine outside [-1, 1].
[[nodiscard]] auto angle_of_cosine(const RootSum& cosine) -> Result<PlaneAngle>;
// From the ray ba to the ray bc in the positive sense; domain_error if b is a or c.
[[nodiscard]] auto angle_at(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> Result<PlaneAngle>;
[[nodiscard]] auto sum_of_angles(const PlaneAngle& a, const PlaneAngle& b) -> PlaneAngle;
// The angle divided by pi, in [0, 2), if that is rational: then it is a multiple of 1/12. Nothing is a
// proof that it is not rational. domain_error unless cosine^2 + sine^2 = 1.
[[nodiscard]] auto angle_over_pi(const PlaneAngle& angle) -> Result<std::optional<BigRational>>;
// arccos(c) / pi in [0, 1] if that is rational: a multiple of 1/12 or of 1/5, for no other angle has a
// cosine that is a sum of square roots. domain_error outside [-1, 1].
[[nodiscard]] auto arccos_over_pi(const RootSum& cosine) -> Result<std::optional<BigRational>>;
// From 0 to 2 pi, with an error of a few units in the last place. domain_error as before.
[[nodiscard]] auto angle_in_radians(const PlaneAngle& angle) -> Result<double>;

}  // namespace nimblecas::geometry
