# nimblecas.computational_geometry

Plane geometry on integer points: signs, hulls, closest and farthest pairs, triangulations,
Voronoi diagrams and polygons. The functions are in `nimblecas::geometry`.
Every decision is exact. Points are named by their place in the list.

### Signs

| Name | Purpose |
| :--- | :--- |
| `orientation` | 1 if a, b, c turn to the left, -1 to the right, 0 on a line. |
| `in_circle` | 1 if d is inside the circle through a, b, c, -1 outside, 0 on it. |
| `segments_meet` | Whether segments ab and cd have a point in common, ends included. |

### Points

| Name | Purpose |
| :--- | :--- |
| `convex_hull` | Names of the hull corners, in the positive sense from the least point. |
| `closest_pair` | The two points with the least distance (0 for equal points). |
| `farthest_pair` | The two points with the greatest distance. |

### Triangulations

| Name | Purpose |
| :--- | :--- |
| `delaunay_triangulation` | Triangles that fill the hull, with no point inside a corner circle. |
| `voronoi_edges` | All Voronoi edges between two regions, except those of length 0. |

### Polygons

| Name | Purpose |
| :--- | :--- |
| `is_simple_polygon` | Whether sides meet only at shared corners, with no angle of 0 or 2 right. |
| `twice_area` | Twice the area, positive in the positive sense; else the winding sum. |
| `locate` | `Place` of a point: `inside` if the sides wind round it an odd number of times. |
| `triangulate_polygon` | n - 2 triangles with the corners that fill a simple polygon. |
| `count_lattice_points` | Pick's counts of integer points inside and on the sides of a polygon. |

### Types

| Name | Purpose |
| :--- | :--- |
| `Point` | `x` and `y` as `std::int64_t`. Compares with `==` and `<=>`. |
| `PointPair` | `first` below `second`, and `squared_distance`. Compares with `==`. |
| `Triangle` | `std::array<std::size_t, 3>`: corner names, least name first. |
| `ExactPoint` | `x` and `y` as `BigRational`. Compares with `==`. |
| `VoronoiEdge` | `first` below `second`; `left` and `right` as `optional<ExactPoint>`. |
| `Place` | `enum class`: `outside`, `boundary`, `inside`. |
| `LatticePoints` | `inside` and `boundary` as `std::int64_t`. Compares with `==`. |

`Place` is in the small interface `nimblecas.computational_geometry.place`, which other modules use without this one.

## Signatures

The declarations from `src/computational_geometry/computational_geometry.cppm`, in the namespace `nimblecas::geometry`. The types are in the tables above.

```cpp declaration
auto orientation(Point a, Point b, Point c) -> Result<int>;
auto in_circle(Point a, Point b, Point c, Point d) -> Result<int>;
auto segments_meet(Point a, Point b, Point c, Point d) -> Result<bool>;
auto convex_hull(std::span<const Point> points) -> Result<std::vector<std::size_t>>;
auto closest_pair(std::span<const Point> points) -> Result<PointPair>;
auto farthest_pair(std::span<const Point> points) -> Result<PointPair>;
auto delaunay_triangulation(std::span<const Point> points) -> Result<std::vector<Triangle>>;
auto voronoi_edges(std::span<const Point> points) -> Result<std::vector<VoronoiEdge>>;
auto is_simple_polygon(std::span<const Point> polygon) -> Result<bool>;
auto twice_area(std::span<const Point> polygon) -> Result<std::int64_t>;
auto locate(std::span<const Point> polygon, Point p) -> Result<Place>;
auto triangulate_polygon(std::span<const Point> polygon) -> Result<std::vector<Triangle>>;
auto count_lattice_points(std::span<const Point> polygon) -> Result<LatticePoints>;
```

## Limits

- Coordinates are from -2^29 to 2^29. Other points are an overflow; scale them to fit.
- `convex_hull`, `closest_pair`, `farthest_pair`: at most 2^20 points.
- `delaunay_triangulation`, `voronoi_edges`: at most 20000 points.
- Polygon functions: at most 2000 corners. A polygon is its corners, without the first again.
- With four points on a circle, `delaunay_triangulation` makes its choice in a fixed way.

## Errors

| Error | When |
| :--- | :--- |
| `overflow` | A point outside the coordinate range: `orientation`, `in_circle`, `segments_meet`. |
| `domain_error` | `in_circle`: a, b and c are on a line. |
| `overflow` | More than 2^20 points, or a point out of range: hull and pair functions. |
| `domain_error` | `closest_pair`, `farthest_pair`: fewer than two points. |
| `overflow` | More than 20000 points, or a point out of range: triangulation and Voronoi. |
| `domain_error` | `delaunay_triangulation`, `voronoi_edges`: two equal points. |
| `overflow` | More than 2000 corners, or a corner or point out of range: polygon functions. |
| `domain_error` | Polygon functions: fewer than 3 corners. |
| `overflow` | `twice_area`: the winding sum is 2^63 or more. |
| `domain_error` | `triangulate_polygon`, `count_lattice_points`: the polygon is not simple. |

## Example

These lines from `polygons` in `tests/computational_geometry_tests.cpp` use the arrow {0, 0}, {4, 4}, {0, 2}, {-4, 4}. They check that its twice area is 16, that (0, 1) is inside, that the triangles are {0, 1, 2} and {0, 2, 3}, and that Pick's counts are 3 inside and 12 on the sides.

```cpp
import nimblecas.computational_geometry.place;

using Points = std::vector<Point>;

                  const Points arrow{{0, 0}, {4, 4}, {0, 2}, {-4, 4}};
                  t.expect(is_simple_polygon(arrow) == true && twice_area(arrow) == 16 && is_simple_polygon(Points{{0, 0}, {2, 2}, {2, 0}, {0, 2}}) == false && is_simple_polygon(Points{{0, 0}, {1, 0}, {2, 0}, {0, 2}}) == false && !twice_area(Points{{0, 0}, {1, 1}}), "arrow");
                  t.expect(locate(arrow, {0, 1}) == Place::inside && locate(arrow, {0, 3}) == Place::outside && locate(arrow, {2, 3}) == Place::boundary && locate(arrow, {-9, 0}) == Place::outside, "places");
                  t.expect(triangulate_polygon(arrow) == std::vector<Triangle>{{0, 1, 2}, {0, 2, 3}} && !triangulate_polygon(Points{{0, 0}, {2, 2}, {2, 0}, {0, 2}}), "triangles");
                  // Twice the area is 16, with 4 + 2 + 2 + 4 points on the sides.
                  t.expect(count_lattice_points(arrow) == LatticePoints{.inside = 3, .boundary = 12}, "Pick");
```

## See also

- [spatial_index.md](spatial_index.md)
- [diophantine.md](diophantine.md)
- [discrete-coverage.md](discrete-coverage.md)
- [Documentation hub](../Index.md)
