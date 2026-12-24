# nimblecas.triangle_geometry

Exact triangles. Build one from sides or angles, then get its measures, its kind, its centres, its circles and its barycentric coordinates.
Corners are `PlanePoint`s, so a result can be the input of the next function.
The functions are in `nimblecas::geometry`.

Every function returns a `Result`. The errors are listed in Errors.

Corners A, B and C are entries 0, 1 and 2 of a `PlaneTriangle`. The sides a, b and c are opposite to them.

### Types

| Name | Purpose |
| :--- | :--- |
| `PlaneTriangle` | The corners A, B and C as `std::array<PlanePoint, 3>`. |
| `TriangleMeasures` | `sides`, `perimeter`, `area`, `inradius` and `circumradius`, all as `RootSum`. |
| `TriangleKind` | `angle` as `LargestAngle` and `equal_sides`. Compares with `==`. |
| `LargestAngle` | `acute`, `right` or `obtuse`: the kind of the largest angle. |
| `TriangleCentre` | The centres that `triangle_centre` can return. |
| `TriangleCircle` | The circles that `triangle_circle` can return. |

`TriangleCentre` has these enumerators:

| Name | Purpose |
| :--- | :--- |
| `incentre` | The centre of the incircle. |
| `centroid` | The centroid. |
| `circumcentre` | The centre of the circumcircle. |
| `orthocentre` | The orthocentre. |
| `nine_point_centre` | The centre of the nine-point circle. |
| `symmedian_point` | The symmedian point. |
| `gergonne_point` | The Gergonne point. |
| `nagel_point` | The Nagel point. |
| `mittenpunkt` | The mittenpunkt. |
| `spieker_centre` | The Spieker centre. |
| `de_longchamps_point` | The de Longchamps point. |
| `feuerbach_point` | Where the incircle touches the nine-point circle. |
| `first_isogonic_centre` | The point with the least sum of distances to the corners, the Fermat point, if no angle is above 120 degrees. |
| `first_isodynamic_point` | The first isodynamic point. |
| `excentre_a` | The centre of the circle that touches side a from outside, opposite to A. |
| `excentre_b` | The centre of the circle that touches side b from outside. |
| `excentre_c` | The centre of the circle that touches side c from outside. |

`TriangleCircle` has these enumerators:

| Name | Purpose |
| :--- | :--- |
| `circumcircle` | The circle through the three corners. |
| `incircle` | The circle inside the triangle that touches the three sides. |
| `nine_point_circle` | The nine-point circle. |
| `excircle_a` | The circle that touches side a from outside and the lines of the other two sides. |
| `excircle_b` | The same for side b. |
| `excircle_c` | The same for side c. |

### Construction

Each construction puts A at (0, 0), B at (c, 0) and C above.

| Name | Purpose |
| :--- | :--- |
| `triangle_from_sides` | The triangle with sides a, b and c. `Result`. |
| `triangle_from_two_sides` | The triangle with two sides and the angle between them. `Result`. |
| `triangle_from_one_side` | The triangle with a side and the angles at both of its ends. `Result`. |
| `triangle_from_two_angles` | The triangle with two angles and the side opposite to the first. `Result`. |
| `triangles_from_opposite_angle` | The triangles with two sides and the angle opposite to the first: an empty list, one or two. The one with the shorter side b comes first. `Result`. |

### Measures

| Name | Purpose |
| :--- | :--- |
| `triangle_measures` | The sides, perimeter, area, inradius and circumradius. `Result`. |
| `triangle_kind` | The kind of the largest angle and the number of equal sides. `Result`. |
| `congruent_triangles` | Whether two triangles are congruent. Mirror images count. `Result`. |
| `similar_triangles` | Whether two triangles are similar. Mirror images count. `Result`. |

### Points

| Name | Purpose |
| :--- | :--- |
| `barycentric_point` | The point of given barycentric weights. `Result`. |
| `barycentric_weights` | The barycentric weights of a point, with sum 1. `Result`. |
| `triangle_centre` | The centre named by a `TriangleCentre`. `Result`. |
| `isogonal_conjugate` | The isogonal conjugate of a point. `Result`. |
| `pedal_triangle` | The triangle of the feet of the perpendiculars from a point to the side lines. `Result`. |

### Lines and circles

| Name | Purpose |
| :--- | :--- |
| `euler_line` | The line through the circumcentre, the centroid and the orthocentre. `Result`. |
| `triangle_circle` | The circle named by a `TriangleCircle`. `Result`. |

## Signatures

The declarations from `src/triangle_geometry/triangle_geometry.cppm`, in the namespace `nimblecas::geometry`. Comments are left out. The prose above covers them.

```cpp declaration
using PlaneTriangle = std::array<PlanePoint, 3>;

[[nodiscard]] auto triangle_from_sides(const RootSum& a, const RootSum& b, const RootSum& c) -> Result<PlaneTriangle>;
[[nodiscard]] auto triangle_from_two_sides(const RootSum& b, const PlaneAngle& at_a, const RootSum& c) -> Result<PlaneTriangle>;
[[nodiscard]] auto triangle_from_one_side(const PlaneAngle& at_a, const RootSum& c, const PlaneAngle& at_b) -> Result<PlaneTriangle>;
[[nodiscard]] auto triangle_from_two_angles(const PlaneAngle& at_a, const PlaneAngle& at_b, const RootSum& a) -> Result<PlaneTriangle>;
[[nodiscard]] auto triangles_from_opposite_angle(const RootSum& a, const RootSum& c, const PlaneAngle& at_a)
    -> Result<std::vector<PlaneTriangle>>;

struct TriangleMeasures {
    std::array<RootSum, 3> sides;
    RootSum perimeter;
    RootSum area;
    RootSum inradius;
    RootSum circumradius;
};
[[nodiscard]] auto triangle_measures(const PlaneTriangle& t) -> Result<TriangleMeasures>;

enum class LargestAngle : std::uint8_t { acute, right, obtuse };
struct TriangleKind {
    LargestAngle angle = LargestAngle::acute;
    std::size_t equal_sides = 1;
    [[nodiscard]] auto operator==(const TriangleKind&) const -> bool = default;
};
[[nodiscard]] auto triangle_kind(const PlaneTriangle& t) -> Result<TriangleKind>;
[[nodiscard]] auto congruent_triangles(const PlaneTriangle& t, const PlaneTriangle& u) -> Result<bool>;
[[nodiscard]] auto similar_triangles(const PlaneTriangle& t, const PlaneTriangle& u) -> Result<bool>;

[[nodiscard]] auto barycentric_point(const PlaneTriangle& t, const std::array<RootSum, 3>& weights) -> Result<PlanePoint>;
[[nodiscard]] auto barycentric_weights(const PlaneTriangle& t, const PlanePoint& p) -> Result<std::array<RootSum, 3>>;

enum class TriangleCentre : std::uint8_t {
    incentre, centroid, circumcentre, orthocentre, nine_point_centre, symmedian_point,
    gergonne_point, nagel_point, mittenpunkt, spieker_centre, de_longchamps_point,
    feuerbach_point,
    first_isogonic_centre,
    first_isodynamic_point,
    excentre_a, excentre_b, excentre_c,
};
[[nodiscard]] auto triangle_centre(const PlaneTriangle& t, TriangleCentre which) -> Result<PlanePoint>;
[[nodiscard]] auto isogonal_conjugate(const PlaneTriangle& t, const PlanePoint& p) -> Result<PlanePoint>;
[[nodiscard]] auto pedal_triangle(const PlaneTriangle& t, const PlanePoint& p) -> Result<PlaneTriangle>;

[[nodiscard]] auto euler_line(const PlaneTriangle& t) -> Result<PlaneLine>;
enum class TriangleCircle : std::uint8_t { circumcircle, incircle, nine_point_circle, excircle_a, excircle_b, excircle_c };
[[nodiscard]] auto triangle_circle(const PlaneTriangle& t, TriangleCircle which) -> Result<PlaneCircle>;
```

## Limits

- Every number is exact. For rational corners the only error is `domain_error`.
- A triangle with its corners on a line is a `domain_error` for every function that takes one.
- A length must be above 0. An angle must be above 0 and below a half turn, with cosine squared plus sine squared equal to 1. Otherwise there is no such triangle, and the construction is a `domain_error`.
- With roots in the corners, a length may need the root of a sum of roots that has none of that kind. That result is `not_implemented`.
- More than 6 independent roots at once is an `overflow`.
- `first_isogonic_centre` is the Fermat point only if no angle is above 120 degrees.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Every function that takes a `PlaneTriangle`: its corners are on a line. |
| `domain_error` | `triangle_from_sides`, `triangle_from_two_sides`, `triangle_from_one_side`, `triangle_from_two_angles`, `triangles_from_opposite_angle`: there is no such triangle. A length is not above 0, or an angle is not above 0 and below a half turn with cosine squared plus sine squared equal to 1. |
| `domain_error` | `barycentric_point`: the sum of the weights is 0. |
| `domain_error` | `isogonal_conjugate`: the point is on a side line or on the circumcircle. |
| `domain_error` | `triangle_centre` with `feuerbach_point`: three equal sides. |
| `domain_error` | `euler_line`: three equal sides. |
| `not_implemented` | A result needs the root of a sum of roots that has none of that kind. |
| `overflow` | More than 6 independent roots at once. |

## Example

These lines from `triangle_geometry_tests.cpp` build the triangle with sides 15, 13 and 14, with corners (0, 0), (14, 0) and (5, 12). They check its measures: the sides, the perimeter 42, the area 84, the inradius 4 and the circumradius 65/8. They also check the area of an equilateral triangle with sides 2, and that a flat triangle is a `domain_error`.

```cpp
import nimblecas.root_sums;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.plane_geometry;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
const PlaneTriangle equal{at(0, 0), at(2, 0), PlanePoint{.x = z(1), .y = root(3)}};
const PlaneTriangle flat{at(0, 0), at(1, 1), at(2, 2)};

auto at(std::int64_t x, std::int64_t y) -> PlanePoint { return plane_point(q(x), q(y)); }

const PlaneTriangle t0{at(0, 0), at(14, 0), at(5, 12)};

auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
constexpr auto kDomain = std::unexpected(MathError::domain_error);
auto root(std::int64_t n) -> RootSum { return RootSum::root_of(q(n)).value_or(RootSum::from_int(-987654321)); }

                  const auto m = triangle_measures(t0);
                  t.expect(m && m->sides == std::array{z(15), z(13), z(14)} && m->perimeter == z(42) && m->area == z(84) && m->inradius == z(4) && m->circumradius == z(65, 8), "13, 14, 15");
                  t.expect(triangle_measures(equal)->area == root(3) && triangle_measures(flat) == kDomain && triangle_measures({t0[1], t0[0], t0[2]})->area == z(84), "area");
```

## See also

- [plane_geometry.md](plane_geometry.md)
- [root_sums.md](root_sums.md)
- [computational_geometry.md](computational_geometry.md)
- [Documentation hub](../Index.md)
