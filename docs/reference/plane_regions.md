# nimblecas.plane_regions

Exact regions of the plane with straight sides: union, intersection and difference, holes, parts, measures.
Corners are in Q or have roots. Comparisons are exact.
The functions are in `nimblecas::geometry`.

### Types

| Name | Purpose |
| :--- | :--- |
| `FillRule` | An enumeration that determines which points closed outlines enclose. Values: `odd` (an odd number of times), `nonzero` (not 0 times), `positive` (more often than in the negative sense). |
| `PlaneRegion` | A region of the plane with straight sides, possibly with holes and multiple parts, or empty. It has no single lines or points beside its area. |

### PlaneRegion members

| Name | Purpose |
| :--- | :--- |
| `make` | The region that closed outlines enclose, by a `FillRule`. The outlines may cross themselves and each other. `Result<PlaneRegion>`. |
| `loops()` | The boundary with the region on the left: outer loops in the positive sense, holes in the negative one. No loop crosses or touches itself or has an angle of half a turn; two loops can meet in points. Each begins at its least corner (by x, then y), and they are in order of their corners. Returns `const std::vector<std::vector<PlanePoint>>&`. |
| `is_empty()` | Whether the region is empty. Returns `bool`. |
| `operator==` | Equality comparison. Two regions are equal if they have the same points. |

### Sets

Where the result would have a line or a point beside its area, as where two regions only touch, that is left out. A difference has its boundary too.

| Name | Purpose |
| :--- | :--- |
| `plane_union` | The union of two regions. `Result<PlaneRegion>`. |
| `plane_intersection` | The intersection of two regions. `Result<PlaneRegion>`. |
| `plane_difference` | What is in the first region and not in the second. `Result<PlaneRegion>`. |
| `plane_symmetric_difference` | What is in exactly one of two regions. `Result<PlaneRegion>`. |
| `region_beside_line` | The part of a region on the side 1 of a line. `Result<PlaneRegion>`. |
| `is_region_within` | Whether all points of the first region are in the second. `Result<bool>`. |
| `regions_meet` | Whether two regions have a point in common, be it only one of the boundary. `Result<bool>`. |

### Points, parts and holes

| Name | Purpose |
| :--- | :--- |
| `locate_in_region` | The place of a point in a region: `inside`, `boundary`, or `outside`. Returns `Result<Place>`. |
| `region_parts` | The connected parts of the interior, each with its holes, in the order of their outer loops. Returns `Result<std::vector<PlaneRegion>>`. |
| `without_holes` | The region with all that the outer loops enclose. Returns `Result<PlaneRegion>`. |
| `holes_of_region` | What `without_holes` adds; the holes. Returns `Result<PlaneRegion>`. |

### Measures

| Name | Purpose |
| :--- | :--- |
| `plane_region_area` | The area of a region. 0 for the empty region. Returns `Result<RootSum>`. |
| `plane_region_perimeter` | The length of the boundary, with that of the holes. 0 for the empty region. Returns `Result<RootSum>`. |
| `plane_region_centroid` | The centroid of a region. `Result<PlanePoint>`. |
| `plane_region_moment` | The integral of x^i y^j over the region. `Result<RootSum>`. |

## Signatures

The declarations from `src/plane_regions/plane_regions.cppm`, in the namespace `nimblecas::geometry`.

```cpp declaration
enum class FillRule : std::uint8_t {
    odd,      // an odd number of times
    nonzero,  // not 0 times
    positive  // more often than in the negative sense
};

class PlaneRegion {
public:
    PlaneRegion() = default;
    [[nodiscard]] static auto make(std::span<const std::vector<PlanePoint>> outlines, FillRule rule) -> Result<PlaneRegion>;
    [[nodiscard]] auto loops() const noexcept -> const std::vector<std::vector<PlanePoint>>&;
    [[nodiscard]] auto is_empty() const noexcept -> bool;
    [[nodiscard]] auto operator==(const PlaneRegion&) const -> bool = default;
};

[[nodiscard]] auto plane_union(const PlaneRegion& a, const PlaneRegion& b) -> Result<PlaneRegion>;
[[nodiscard]] auto plane_intersection(const PlaneRegion& a, const PlaneRegion& b) -> Result<PlaneRegion>;
[[nodiscard]] auto plane_difference(const PlaneRegion& a, const PlaneRegion& b) -> Result<PlaneRegion>;
[[nodiscard]] auto plane_symmetric_difference(const PlaneRegion& a, const PlaneRegion& b) -> Result<PlaneRegion>;
[[nodiscard]] auto region_beside_line(const PlaneRegion& a, const PlaneLine& l) -> Result<PlaneRegion>;
[[nodiscard]] auto is_region_within(const PlaneRegion& a, const PlaneRegion& b) -> Result<bool>;
[[nodiscard]] auto regions_meet(const PlaneRegion& a, const PlaneRegion& b) -> Result<bool>;

[[nodiscard]] auto locate_in_region(const PlaneRegion& a, const PlanePoint& p) -> Result<Place>;
[[nodiscard]] auto region_parts(const PlaneRegion& a) -> Result<std::vector<PlaneRegion>>;
[[nodiscard]] auto without_holes(const PlaneRegion& a) -> Result<PlaneRegion>;
[[nodiscard]] auto holes_of_region(const PlaneRegion& a) -> Result<PlaneRegion>;

[[nodiscard]] auto plane_region_area(const PlaneRegion& a) -> Result<RootSum>;
[[nodiscard]] auto plane_region_perimeter(const PlaneRegion& a) -> Result<RootSum>;
[[nodiscard]] auto plane_region_centroid(const PlaneRegion& a) -> Result<PlanePoint>;
[[nodiscard]] auto plane_region_moment(const PlaneRegion& a, std::size_t i, std::size_t j) -> Result<RootSum>;
```

## Limits

- Corners are in Q or have roots. Comparisons are exact.
- The corners given to a function are at most 2000 together.
- The sides cross each other at most 100000 times.
- With roots in the corners there can also be the errors `not_implemented` and `overflow` of `nimblecas.plane_geometry`; with rational corners there are not.
- `PlaneRegion::make` refuses fewer than 3 corners in one outline with `domain_error`.
- With the fill rule `positive`, simple outlines in the positive sense give their union.
- The outlines may cross themselves and each other, in either sense.
- `plane_region_moment` returns `overflow` for i + j > 24.
- `locate_in_region` returns a `Place`: `inside`, `boundary`, or `outside`.
- `region_parts` returns connected parts in the order of their outer loops.
- `region_beside_line` requires the line to have a direction, else `domain_error`.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `PlaneRegion::make`: fewer than 3 corners in one outline. |
| `domain_error` | `region_beside_line`: the line has no direction. |
| `domain_error` | `plane_region_centroid`: the region is empty. |
| `overflow` | `PlaneRegion::make`, the functions of sets, `without_holes` and `holes_of_region`: more than 2000 corners together, or more than 100000 crossings of sides. |
| `overflow` | `plane_region_moment`: i + j > 24. |
| `not_implemented` | With roots in corners: where `nimblecas.plane_geometry` returns `not_implemented`. |
| `overflow` | With roots in corners: where `nimblecas.plane_geometry` returns `overflow`. |

## Example

These lines from `tests/plane_regions_tests.cpp` put an island into the hole of a frame, which it touches in four points, and a box beside the frame. They check that these are three parts, each as it was made.

```cpp
import nimblecas.plane_geometry;
import nimblecas.bigint;
import nimblecas.bigrational;

using Points = std::vector<PlanePoint>;
using Loops = std::vector<Points>;
const PlaneRegion frame = region({box(0, 0, 4, 4), box(1, 1, 3, 3)}, FillRule::odd);

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto region(const Loops& loops, FillRule rule = FillRule::nonzero) -> PlaneRegion { return PlaneRegion::make(loops, rule).value_or(PlaneRegion{}); }

auto at(std::int64_t x, std::int64_t y) -> PlanePoint { return plane_point(q(x), q(y)); }
auto box(std::int64_t x, std::int64_t y, std::int64_t u, std::int64_t v) -> Points { return {at(x, y), at(u, y), at(u, v), at(x, v)}; }

                  // An island that touches the inner side of the frame in four points, and a box outside.
                  const PlaneRegion island = region({{at(1, 2), at(2, 1), at(3, 2), at(2, 3)}});
                  const PlaneRegion beside = region({box(4, 4, 5, 5)});
                  const PlaneRegion three = plane_union(plane_union(frame, island).value(), beside).value();
                  t.expect(region_parts(three) == std::vector{frame, island, beside}, "parts that touch in corners");
```

## See also

- [polygon_geometry.md](polygon_geometry.md)
- [computational_geometry.md](computational_geometry.md)
- [plane_geometry.md](plane_geometry.md)
- [root_sums.md](root_sums.md)
- [Documentation hub](../Index.md)
