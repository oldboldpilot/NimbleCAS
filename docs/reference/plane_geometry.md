# nimblecas.plane_geometry

Exact plane geometry for single constructions: points, lines, segments, circles and angles.
Coordinates are rationals or `RootSum`s, so a result can be the argument of the next function.
Every comparison is exact. The functions are in `nimblecas::geometry`.

Each function that can fail returns a `Result`. Most of them can return `domain_error`.
Some return `not_implemented` or `overflow`. See Errors.

The number type is `RootSum` from `nimblecas.root_sums`. Every value is exact except the output of `angle_in_radians`.

For integer points in bulk, such as hulls and triangulations, use `nimblecas.computational_geometry` instead.

### Types

| Name | Purpose |
| :--- | :--- |
| `PlanePoint` | `x` and `y` as `RootSum`. Compares with `==`. |
| `PlaneLine` | `a`, `b` and `c` as `RootSum`: the line a x + b y + c = 0. |
| `PlaneCircle` | `centre` as `PlanePoint` and `squared_radius` as `RootSum`. Compares with `==`. |
| `PlaneAngle` | `cosine` and `sine` as `RootSum`, for an angle from 0 to a full turn. Compares with `==`. |
| `plane_point` | The point with `BigRational` coordinates `x` and `y`. |

### Points and segments

| Name | Purpose |
| :--- | :--- |
| `midpoint` | The midpoint of pq. |
| `point_between` | The point p + t (q - p). |
| `squared_distance` | The squared distance between two points. |
| `distance_between` | The distance between two points. `Result`. |
| `turn_of` | 1 if a, b, c turn to the left, -1 to the right, 0 on a line. |
| `on_one_line` | Whether all the points are on one line. |
| `on_one_circle` | Whether all the points are on one circle. |
| `nearest_on_segment` | The point of segment pq that is nearest to a. `Result`. |
| `common_segment` | What segments ab and cd have in common: nothing, a point, or a segment. `Result`. |

### Lines

| Name | Purpose |
| :--- | :--- |
| `line_through` | The line through two points. Points to the left of the way from p to q have `side_of_line` 1. `Result`. |
| `parallel_through` | The line through a point, parallel to a line. `Result`. |
| `perpendicular_through` | The line through a point, perpendicular to a line. `Result`. |
| `perpendicular_bisector` | The line of the points as far from p as from q. `Result`. |
| `angle_bisectors` | The lines that halve the angles between two lines. `Result`. |
| `bisector_at` | The line that halves the angle at b between the rays to a and to c. `Result`. |
| `same_line` | Whether two lines are the same. `Result`. |
| `parallel_lines` | Whether two lines are parallel. `Result`. |
| `perpendicular_lines` | Whether two lines are perpendicular. `Result`. |
| `common_point` | The point of two lines, if they meet in one point. `Result`. |
| `concurrent_lines` | Whether some point is on all the lines. `Result`. |
| `side_of_line` | The sign of a x + b y + c at a point. `Result`. |
| `foot_on_line` | The foot of the perpendicular from a point to a line. `Result`. |
| `mirror_in_line` | The mirror image of a point in a line. `Result`. |
| `squared_distance_to_line` | The squared distance from a point to a line. `Result`. |

### Circles

| Name | Purpose |
| :--- | :--- |
| `circle_through` | The circle through three points. `Result`. |
| `circle_on_diameter` | The circle with the segment pq as a diameter. |
| `power_of_point` | The power of a point with respect to a circle. `Result`. |
| `line_meets_circle` | The points where a line meets a circle, up to two. `Result`. |
| `circle_meets_circle` | The points where two circles meet, up to two. `Result`. |
| `tangents_from` | The lines through a point that touch a circle. `Result`. |
| `common_tangents` | The lines that touch two circles, none to four. `Result`. |
| `polar_of` | The polar line of a point with respect to a circle. `Result`. |
| `pole_of` | The pole of a line with respect to a circle. `Result`. |
| `radical_axis` | The line of the points with the same power for two circles. `Result`. |
| `invert_in_circle` | The inverse of a point in a circle. `Result`. |

### Angles

| Name | Purpose |
| :--- | :--- |
| `angle_of_steps` | The angle of a number of steps of 15 degrees. |
| `angle_of_cosine` | The angle from 0 to a half turn with a given cosine. `Result`. |
| `angle_at` | The angle at b from the ray ba to the ray bc in the positive sense. `Result`. |
| `sum_of_angles` | The sum of two angles. |
| `angle_over_pi` | The angle divided by pi, if that is rational. `Result`. |
| `arccos_over_pi` | arccos(c) / pi, if that is rational. `Result`. |
| `angle_in_radians` | The angle in radians, rounded to a `double`. `Result`. |

## Signatures

The declarations from `src/plane_geometry/plane_geometry.cppm`, in the namespace `nimblecas::geometry`. Comments are left out. The prose above covers them.

```cpp declaration
struct PlanePoint {
    RootSum x;
    RootSum y;
    [[nodiscard]] auto operator==(const PlanePoint&) const -> bool = default;
};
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
struct PlaneAngle {
    RootSum cosine;
    RootSum sine;
    [[nodiscard]] auto operator==(const PlaneAngle&) const -> bool = default;
};

[[nodiscard]] auto plane_point(const BigRational& x, const BigRational& y) -> PlanePoint;

[[nodiscard]] auto midpoint(const PlanePoint& p, const PlanePoint& q) -> PlanePoint;
[[nodiscard]] auto point_between(const PlanePoint& p, const PlanePoint& q, const RootSum& t) -> PlanePoint;
[[nodiscard]] auto squared_distance(const PlanePoint& p, const PlanePoint& q) -> RootSum;
[[nodiscard]] auto distance_between(const PlanePoint& p, const PlanePoint& q) -> Result<RootSum>;
[[nodiscard]] auto turn_of(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> int;
[[nodiscard]] auto on_one_line(std::span<const PlanePoint> points) -> bool;
[[nodiscard]] auto on_one_circle(std::span<const PlanePoint> points) -> bool;
[[nodiscard]] auto nearest_on_segment(const PlanePoint& p, const PlanePoint& q, const PlanePoint& a) -> Result<PlanePoint>;
[[nodiscard]] auto common_segment(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c, const PlanePoint& d)
    -> Result<std::vector<PlanePoint>>;

[[nodiscard]] auto line_through(const PlanePoint& p, const PlanePoint& q) -> Result<PlaneLine>;
[[nodiscard]] auto parallel_through(const PlaneLine& l, const PlanePoint& p) -> Result<PlaneLine>;
[[nodiscard]] auto perpendicular_through(const PlaneLine& l, const PlanePoint& p) -> Result<PlaneLine>;
[[nodiscard]] auto perpendicular_bisector(const PlanePoint& p, const PlanePoint& q) -> Result<PlaneLine>;
[[nodiscard]] auto angle_bisectors(const PlaneLine& l, const PlaneLine& m) -> Result<std::vector<PlaneLine>>;
[[nodiscard]] auto bisector_at(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> Result<PlaneLine>;
[[nodiscard]] auto same_line(const PlaneLine& l, const PlaneLine& m) -> Result<bool>;
[[nodiscard]] auto parallel_lines(const PlaneLine& l, const PlaneLine& m) -> Result<bool>;
[[nodiscard]] auto perpendicular_lines(const PlaneLine& l, const PlaneLine& m) -> Result<bool>;
[[nodiscard]] auto common_point(const PlaneLine& l, const PlaneLine& m) -> Result<std::optional<PlanePoint>>;
[[nodiscard]] auto concurrent_lines(std::span<const PlaneLine> lines) -> Result<bool>;
[[nodiscard]] auto side_of_line(const PlaneLine& l, const PlanePoint& p) -> Result<int>;
[[nodiscard]] auto foot_on_line(const PlaneLine& l, const PlanePoint& p) -> Result<PlanePoint>;
[[nodiscard]] auto mirror_in_line(const PlaneLine& l, const PlanePoint& p) -> Result<PlanePoint>;
[[nodiscard]] auto squared_distance_to_line(const PlaneLine& l, const PlanePoint& p) -> Result<RootSum>;

[[nodiscard]] auto circle_through(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> Result<PlaneCircle>;
[[nodiscard]] auto circle_on_diameter(const PlanePoint& p, const PlanePoint& q) -> PlaneCircle;
[[nodiscard]] auto power_of_point(const PlaneCircle& k, const PlanePoint& p) -> Result<RootSum>;
[[nodiscard]] auto line_meets_circle(const PlaneLine& l, const PlaneCircle& k) -> Result<std::vector<PlanePoint>>;
[[nodiscard]] auto circle_meets_circle(const PlaneCircle& k, const PlaneCircle& m) -> Result<std::vector<PlanePoint>>;
[[nodiscard]] auto tangents_from(const PlaneCircle& k, const PlanePoint& p) -> Result<std::vector<PlaneLine>>;
[[nodiscard]] auto common_tangents(const PlaneCircle& k, const PlaneCircle& m) -> Result<std::vector<PlaneLine>>;
[[nodiscard]] auto polar_of(const PlaneCircle& k, const PlanePoint& p) -> Result<PlaneLine>;
[[nodiscard]] auto pole_of(const PlaneCircle& k, const PlaneLine& l) -> Result<PlanePoint>;
[[nodiscard]] auto radical_axis(const PlaneCircle& k, const PlaneCircle& m) -> Result<PlaneLine>;
[[nodiscard]] auto invert_in_circle(const PlaneCircle& k, const PlanePoint& p) -> Result<PlanePoint>;

[[nodiscard]] auto angle_of_steps(std::int64_t steps) -> PlaneAngle;
[[nodiscard]] auto angle_of_cosine(const RootSum& cosine) -> Result<PlaneAngle>;
[[nodiscard]] auto angle_at(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> Result<PlaneAngle>;
[[nodiscard]] auto sum_of_angles(const PlaneAngle& a, const PlaneAngle& b) -> PlaneAngle;
[[nodiscard]] auto angle_over_pi(const PlaneAngle& angle) -> Result<std::optional<BigRational>>;
[[nodiscard]] auto arccos_over_pi(const RootSum& cosine) -> Result<std::optional<BigRational>>;
[[nodiscard]] auto angle_in_radians(const PlaneAngle& angle) -> Result<double>;
```

## Limits

- Every value is exact except the output of `angle_in_radians`. That output is in [0, 2 pi] with an error of a few units in the last place (measurement conditions not stated).
- A line with `a` and `b` both 0 is a `domain_error` for every function that takes one.
- A circle with a negative `squared_radius` is a `domain_error` for every function that takes one.
- A circle with `squared_radius` 0 is a point.
- `angle_of_steps` takes any number of steps of 15 degrees.
- `angle_over_pi` gives a rational value only if the angle is a multiple of 1/12 of pi. `std::nullopt` does not prove that the angle is irrational. It only means the angle is not such a multiple.
- `arccos_over_pi` gives a rational value only for a multiple of 1/12 or of 1/5. For a cosine that is a sum of square roots, `std::nullopt` means the angle divided by pi is not rational.
- A result that needs the root of a number that is not rational, and has no root of that kind, is `not_implemented`. This happens only where irrational data were given, or where two constructions with roots follow each other.
- More than 6 independent roots at once is an `overflow`.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A line with `a` and `b` both 0, or a circle with a negative `squared_radius`: every function that takes one. |
| `domain_error` | `line_through`, `perpendicular_bisector`: equal points. |
| `domain_error` | `angle_bisectors`: the same lines. `common_point`: the same lines. |
| `domain_error` | `bisector_at`, `angle_at`: `b` is `a` or `c`. |
| `domain_error` | `circle_through`: the points are on a line. |
| `domain_error` | `circle_meets_circle`, `common_tangents`: equal circles. `radical_axis`: equal centres. |
| `domain_error` | `tangents_from`, `common_tangents`, `polar_of`, `pole_of`, `invert_in_circle`: a circle of radius 0. |
| `domain_error` | `polar_of`, `invert_in_circle`: the centre of the circle. `pole_of`: a line through the centre. |
| `domain_error` | `angle_of_cosine` (a root of a negative number), `arccos_over_pi`: a cosine outside [-1, 1]. |
| `domain_error` | `angle_over_pi`, `angle_in_radians`: the cosine squared plus the sine squared is not 1. |
| `not_implemented` | A result needs the root of a number that is not rational and has no root of that kind. Any of `distance_between`, `nearest_on_segment`, `common_segment`, `angle_of_cosine` can return this. |
| none | `plane_point`, `midpoint`, `point_between`, `squared_distance`, `turn_of`, `on_one_line`, `on_one_circle`, `circle_on_diameter`, `angle_of_steps`, `sum_of_angles` have no error. `distance_between`, `nearest_on_segment`, `common_segment` and `angle_of_cosine` return only the errors of a root or a division. |
| `overflow` | More than 6 independent roots at once. |

## Example

From the `lines` test in `tests/plane_geometry_tests.cpp`. The helpers `at`, `line`, `q` and `z` in that file build the points, lines and numbers.

```cpp
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.root_sums;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }

auto at(std::int64_t x, std::int64_t y) -> PlanePoint { return plane_point(q(x), q(y)); }
auto line(std::int64_t a, std::int64_t b, std::int64_t c) -> PlaneLine { return {.a = z(a), .b = z(b), .c = z(c)}; }

                  const PlaneLine l = line_through(at(1, 1), at(4, 3)).value();
                  t.expect(same_line(l, line(2, -3, 1)) == true && side_of_line(l, at(0, 5)) == 1 && side_of_line(l, at(7, 5)) == 0 && line_through(at(1, 1), at(1, 1)).has_value() == false, "through");
                  t.expect(foot_on_line(l, at(0, 5)) == plane_point(q(28, 13), q(23, 13)) && mirror_in_line(l, at(0, 5)) == plane_point(q(56, 13), q(-19, 13)) && squared_distance_to_line(l, at(0, 5)) == z(196, 13), "foot");
                  t.expect(same_line(*parallel_through(l, at(0, 1)), line(2, -3, 3)) == true && same_line(*perpendicular_through(l, at(1, 1)), line(3, 2, -5)) == true && same_line(*perpendicular_bisector(at(0, 0), at(2, 4)), line(1, 2, -5)) == true, "parallel and perpendicular");
```

The test expects the line through (1, 1) and (4, 3) to be 2x - 3y + 1 = 0. The point (0, 5) has side 1, which is to the left of the way from (1, 1) to (4, 3), and (7, 5) lies on the line (side 0). Equal points give no line. The foot of (0, 5) is (28/13, 23/13), its mirror image is (56/13, -19/13), and its squared distance to the line is 196/13. The parallel line through (0, 1) is 2x - 3y + 3 = 0, the perpendicular through (1, 1) is 3x + 2y - 5 = 0, and the perpendicular bisector of (0, 0) and (2, 4) is x + 2y - 5 = 0.

## See also

- [root_sums.md](root_sums.md)
- [computational_geometry.md](computational_geometry.md)
- [algebraic_geometry.md](algebraic_geometry.md)
- [quaternion.md](quaternion.md)
- [Documentation hub](../Index.md)
