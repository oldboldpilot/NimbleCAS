# nimblecas.polygon_geometry

Exact measures of polygons. A polygon is a list of corners, with no corner repeated at the end.
Corners are `PlanePoint`s with coordinates in Q or in roots, so a result can be the input of the next function.
The functions are in `nimblecas::geometry`.

The polygon may cross itself, unless a function says otherwise.
Each point is counted as often as the sides go round it. A point inside a self-crossing polygon can count 2 or more.

This module works on any exact corners. It does not work on integer points only.
For hulls, triangulations and lattice points of integer polygons, use `nimblecas.computational_geometry`.

Every function returns a `Result`. The errors are listed in Errors.

### Types

| Name | Purpose |
| :--- | :--- |
| `WindingCounts` | `turns` as `std::int64_t` and `crossings` as `std::size_t`. Compares with `==`. |
| `SecondMoments` | `about_x`, `about_y` and `product`, all as `RootSum`. Compares with `==`. |
| `PlaneBounds` | `low` and `high` as `PlanePoint`. Compares with `==`. |

### Shape

| Name | Purpose |
| :--- | :--- |
| `is_simple_outline` | Whether the sides meet only at their shared corners, and no angle is 0 or a half turn. `Result`. |
| `is_convex_outline` | Whether the polygon is simple and all its angles are below a half turn. `Result`. |
| `tidy_outline` | The same closed line without repeated corners or corners between their neighbours, in the positive sense, from the least corner (by x, then y). `Result`. |
| `inner_angles` | The angle inside at each corner of a simple polygon. `Result`. |
| `winding_counts` | How often the sides go round a point, and how many sides the ray to its right crosses. A corner at the height of the ray counts as below it. `Result`. |
| `regular_outline` | The corners of a regular polygon from a given corner on. `Result`. |

### Measures

| Name | Purpose |
| :--- | :--- |
| `polygon_area` | The area, positive for corners in the positive sense. `Result`. |
| `polygon_perimeter` | The length of the sides. `Result`. |
| `polygon_centroid` | The centroid of the area. `Result`. |
| `polygon_moment` | The integral of x^i y^j over the polygon, with the sign turned positive. `Result`. |
| `second_moments` | The second moments about a point, for density 1: `about_x` is the integral of (y - p.y)^2, `about_y` that of (x - p.x)^2, and `product` that of (x - p.x)(y - p.y). `Result`. |

### What encloses points

These take 1 to 2000 points.

| Name | Purpose |
| :--- | :--- |
| `plane_bounds` | The least rectangle with sides along the axes. `Result`. |
| `smallest_circle` | The least circle that holds all the points. Its radius is 0 for one point. `Result`. |

## Signatures

The declarations from `src/polygon_geometry/polygon_geometry.cppm`, in the namespace `nimblecas::geometry`. Comments are left out. The prose above covers them.

```cpp declaration
struct WindingCounts {
    std::int64_t turns = 0;
    std::size_t crossings = 0;
    [[nodiscard]] auto operator==(const WindingCounts&) const -> bool = default;
};

[[nodiscard]] auto is_simple_outline(std::span<const PlanePoint> polygon) -> Result<bool>;
[[nodiscard]] auto is_convex_outline(std::span<const PlanePoint> polygon) -> Result<bool>;
[[nodiscard]] auto tidy_outline(std::span<const PlanePoint> polygon) -> Result<std::vector<PlanePoint>>;
[[nodiscard]] auto inner_angles(std::span<const PlanePoint> polygon) -> Result<std::vector<PlaneAngle>>;
[[nodiscard]] auto winding_counts(std::span<const PlanePoint> polygon, const PlanePoint& p) -> Result<WindingCounts>;
[[nodiscard]] auto regular_outline(const PlanePoint& centre, const PlanePoint& corner, std::size_t corners)
    -> Result<std::vector<PlanePoint>>;

[[nodiscard]] auto polygon_area(std::span<const PlanePoint> polygon) -> Result<RootSum>;
[[nodiscard]] auto polygon_perimeter(std::span<const PlanePoint> polygon) -> Result<RootSum>;
[[nodiscard]] auto polygon_centroid(std::span<const PlanePoint> polygon) -> Result<PlanePoint>;
[[nodiscard]] auto polygon_moment(std::span<const PlanePoint> polygon, std::size_t i, std::size_t j) -> Result<RootSum>;
struct SecondMoments {
    RootSum about_x;
    RootSum about_y;
    RootSum product;
    [[nodiscard]] auto operator==(const SecondMoments&) const -> bool = default;
};
[[nodiscard]] auto second_moments(std::span<const PlanePoint> polygon, const PlanePoint& p) -> Result<SecondMoments>;

struct PlaneBounds {
    PlanePoint low;
    PlanePoint high;
    [[nodiscard]] auto operator==(const PlaneBounds&) const -> bool = default;
};
[[nodiscard]] auto plane_bounds(std::span<const PlanePoint> points) -> Result<PlaneBounds>;
[[nodiscard]] auto smallest_circle(std::span<const PlanePoint> points) -> Result<PlaneCircle>;
```

## Limits

- A polygon has 3 to 2000 corners.
- Every number is exact. With rational corners the errors are `domain_error`, `overflow` from the size and the moment order, and `not_implemented` from `regular_outline`.
- With roots in the corners, a result may need the root of a sum of roots that has none of that kind. That result is `not_implemented`. More than 6 independent roots at once is an `overflow`. Both come from `nimblecas.plane_geometry`.
- `polygon_moment` takes `i + j` up to 24. Above that is an `overflow`.
- `regular_outline` is exact only for 3, 4, 6, 8, 12 and 24 corners.
- `winding_counts` does not take a point on a side.
- Measures count a self-crossing polygon as described above. `tidy_outline` and `polygon_centroid` reject area 0.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Every function that takes a polygon, with fewer than 3 corners. |
| `domain_error` | `tidy_outline`: the area with signs is 0. |
| `domain_error` | `inner_angles`: the polygon is not simple. |
| `domain_error` | `winding_counts`: the point is on a side. |
| `domain_error` | `polygon_centroid`, `polygon_moment` and `second_moments`: the area is 0. |
| `domain_error` | `plane_bounds` and `smallest_circle`: there are no points. |
| `domain_error` | `regular_outline`: fewer than 3 corners, or the corner is the centre. |
| `overflow` | Any polygon with more than 2000 corners. |
| `overflow` | `plane_bounds` and `smallest_circle`: more than 2000 points. |
| `overflow` | `polygon_moment`: `i + j` above 24. |
| `not_implemented` | `regular_outline`: a number of corners other than 3, 4, 6, 8, 12 and 24. |
| `not_implemented` | A result needs the root of a sum of roots that has none of that kind. |

## Example

These lines from `polygon_geometry_tests.cpp` use the pentagon with corners (0, 0), (6, 0), (6, 4), (3, 1) and (1, 5). They check the signed area, the area of the same polygon in the other sense, and the area of a self-crossing bow. They also check the perimeter, which is a sum of square roots.

```cpp
import nimblecas.root_sums;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.plane_geometry;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }

using Points = std::vector<PlanePoint>;
const Points pentagon{at(0, 0), at(6, 0), at(6, 4), at(3, 1), at(1, 5)};
auto at(std::int64_t x, std::int64_t y) -> PlanePoint { return plane_point(q(x), q(y)); }

const Points backwards{pentagon.rbegin(), pentagon.rend()};
const Points bow{at(0, 0), at(2, 2), at(2, 0), at(0, 2)};

auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
auto root(std::int64_t n) -> RootSum { return RootSum::root_of(q(n)).value_or(RootSum::from_int(-987654321)); }

                  t.expect(polygon_area(pentagon) == z(16) && polygon_area(backwards) == z(-16) && polygon_area(bow) == z(0), "area");
                  // 6 + 4 + 3 sqrt(2) + 2 sqrt(5) + sqrt(26) = 23.8137961...
                  t.expect(polygon_perimeter(pentagon) == z(10) + root(18) + root(20) + root(26), "perimeter");
```

## See also

- [plane_geometry.md](plane_geometry.md)
- [triangle_geometry.md](triangle_geometry.md)
- [computational_geometry.md](computational_geometry.md)
- [root_sums.md](root_sums.md)
- [Documentation hub](../Index.md)
