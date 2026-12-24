# nimblecas.space_geometry

Exact geometry of space: points, planes, lines, spheres and tetrahedra.
Coordinates are rationals or roots, held as `RootSum`s, so a result can be the input of the next function.
Comparisons are exact. The only inexact result is `solid_angle_at`, which gives a `double`.
The functions are in `nimblecas::geometry`.

A plane is the set of points with `normal . p + d = 0`. A line is the set of points `origin + t direction`.
A sphere of radius 0 is a point.

The functions that can fail return a `Result`. An empty `std::optional` in a result means that there is nothing in common. It is not an error.

### Types

| Name | Purpose |
| :--- | :--- |
| `SpacePoint` | `x`, `y` and `z` as `RootSum`. Also used for vectors. Compares with `==`. |
| `SpacePlane` | `normal` as `SpacePoint` and `d` as `RootSum`. |
| `SpaceLine` | `origin` and `direction` as `SpacePoint`. |
| `SpaceSphere` | `centre` as `SpacePoint` and `squared_radius` as `RootSum`. Compares with `==`. |
| `SpaceCircle` | `centre` and `normal` as `SpacePoint`, and `squared_radius` as `RootSum`. The normal has any length. |

### Vectors and points

| Name | Purpose |
| :--- | :--- |
| `space_point` | Makes a `SpacePoint` from three rationals. |
| `space_dot` | The dot product. |
| `space_cross` | The cross product. |
| `space_point_between` | The point `p + t (q - p)`. |
| `squared_space_distance` | The squared distance between two points. |
| `six_volumes` | 6 times the volume of the tetrahedron, with a sign. Above 0 if `a`, `b`, `c` turn to the left as seen from `d`. |
| `side_of_sphere` | Whether `e` is inside, outside or on the sphere through `a`, `b`, `c` and `d`. `Result<int>`. |
| `on_one_space_line` | Whether all the points lie on one line. |
| `on_one_plane` | Whether all the points lie on one plane. |

### Planes and lines

| Name | Purpose |
| :--- | :--- |
| `plane_through` | The plane through three points. |
| `plane_across` | The plane through a point at right angles to a normal. |
| `space_line_through` | The line through two points. |
| `side_of_plane` | The sign of `normal . p + d`. `Result<int>`. |
| `foot_on_plane` | The point of the plane nearest to `p`. |
| `mirror_in_plane` | The mirror image of `p` in the plane. |
| `foot_on_space_line` | The point of the line nearest to `p`. |
| `plane_meets_plane` | The line where two planes meet, or nothing if they are parallel. |
| `line_meets_plane` | The point where a line meets a plane, or nothing if it does not meet. |
| `space_line_meets_line` | The point where two lines meet, or nothing if they are parallel or skew. |
| `nearest_points_of_lines` | The point of each line nearest to the other line. |

### Angles

| Name | Purpose |
| :--- | :--- |
| `cosine_between` | The cosine of the angle between two vectors. `Result<RootSum>`. |
| `dihedral_cosine` | The cosine of the angle at the edge `ab` between the half planes to `c` and to `d`. `Result<RootSum>`. |
| `solid_angle_at` | The solid angle at `o` that the triangle `abc` covers, from 0 to 2 pi. `Result<double>`. |

### Spheres

| Name | Purpose |
| :--- | :--- |
| `sphere_through` | The sphere through four points. |
| `line_meets_sphere` | The points where a line meets a sphere: none, one or two. `Result<std::vector<SpacePoint>>`. |
| `plane_meets_sphere` | The circle where a plane meets a sphere. `Result<std::optional<SpaceCircle>>`. |
| `sphere_meets_sphere` | The circle where two spheres meet. `Result<std::optional<SpaceCircle>>`. |
| `polar_plane` | The plane of the points of contact of the tangents from a point. |

### Tetrahedra

| Name | Purpose |
| :--- | :--- |
| `SpaceTetrahedron` | `std::array<SpacePoint, 4>`, the four corners. |
| `TetrahedronMeasures` | `volume`, `faces`, `surface`, `inradius` and `squared_circumradius`. `faces` holds the area of each face, each opposite to its corner. |
| `tetrahedron_measures` | The measures of a tetrahedron in `TetrahedronMeasures`. `Result`. |
| `tetrahedron_insphere` | The sphere inside the tetrahedron that touches all four faces. `Result`. |
| `squared_volume_from_edges` | The square of the volume from the six squared edges `ab`, `ac`, `ad`, `bc`, `bd`, `cd`. |

## Signatures

The declarations from `src/space_geometry/space_geometry.cppm`, in the namespace `nimblecas::geometry`. Comments are left out. The prose above covers them.

```cpp declaration
struct SpacePoint {
    RootSum x;
    RootSum y;
    RootSum z;
    [[nodiscard]] auto operator==(const SpacePoint&) const -> bool = default;
};

struct SpacePlane {
    SpacePoint normal;
    RootSum d;
};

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
    SpacePoint normal;
    RootSum squared_radius;
};

[[nodiscard]] auto space_point(const BigRational& x, const BigRational& y, const BigRational& z) -> SpacePoint;

[[nodiscard]] auto space_dot(const SpacePoint& u, const SpacePoint& v) -> RootSum;
[[nodiscard]] auto space_cross(const SpacePoint& u, const SpacePoint& v) -> SpacePoint;
[[nodiscard]] auto space_point_between(const SpacePoint& p, const SpacePoint& q, const RootSum& t) -> SpacePoint;
[[nodiscard]] auto squared_space_distance(const SpacePoint& p, const SpacePoint& q) -> RootSum;
[[nodiscard]] auto six_volumes(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c, const SpacePoint& d) -> RootSum;
[[nodiscard]] auto side_of_sphere(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c, const SpacePoint& d, const SpacePoint& e)
    -> Result<int>;
[[nodiscard]] auto on_one_space_line(std::span<const SpacePoint> points) -> bool;
[[nodiscard]] auto on_one_plane(std::span<const SpacePoint> points) -> bool;

[[nodiscard]] auto plane_through(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c) -> Result<SpacePlane>;
[[nodiscard]] auto plane_across(const SpacePoint& normal, const SpacePoint& p) -> Result<SpacePlane>;
[[nodiscard]] auto space_line_through(const SpacePoint& p, const SpacePoint& q) -> Result<SpaceLine>;
[[nodiscard]] auto side_of_plane(const SpacePlane& e, const SpacePoint& p) -> Result<int>;
[[nodiscard]] auto foot_on_plane(const SpacePlane& e, const SpacePoint& p) -> Result<SpacePoint>;
[[nodiscard]] auto mirror_in_plane(const SpacePlane& e, const SpacePoint& p) -> Result<SpacePoint>;
[[nodiscard]] auto foot_on_space_line(const SpaceLine& l, const SpacePoint& p) -> Result<SpacePoint>;
[[nodiscard]] auto plane_meets_plane(const SpacePlane& e, const SpacePlane& f) -> Result<std::optional<SpaceLine>>;
[[nodiscard]] auto line_meets_plane(const SpaceLine& l, const SpacePlane& e) -> Result<std::optional<SpacePoint>>;
[[nodiscard]] auto space_line_meets_line(const SpaceLine& l, const SpaceLine& m) -> Result<std::optional<SpacePoint>>;
[[nodiscard]] auto nearest_points_of_lines(const SpaceLine& l, const SpaceLine& m) -> Result<std::array<SpacePoint, 2>>;

[[nodiscard]] auto cosine_between(const SpacePoint& u, const SpacePoint& v) -> Result<RootSum>;
[[nodiscard]] auto dihedral_cosine(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c, const SpacePoint& d) -> Result<RootSum>;
[[nodiscard]] auto solid_angle_at(const SpacePoint& o, const SpacePoint& a, const SpacePoint& b, const SpacePoint& c) -> Result<double>;

[[nodiscard]] auto sphere_through(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c, const SpacePoint& d) -> Result<SpaceSphere>;
[[nodiscard]] auto line_meets_sphere(const SpaceLine& l, const SpaceSphere& s) -> Result<std::vector<SpacePoint>>;
[[nodiscard]] auto plane_meets_sphere(const SpacePlane& e, const SpaceSphere& s) -> Result<std::optional<SpaceCircle>>;
[[nodiscard]] auto sphere_meets_sphere(const SpaceSphere& s, const SpaceSphere& t) -> Result<std::optional<SpaceCircle>>;
[[nodiscard]] auto polar_plane(const SpaceSphere& s, const SpacePoint& p) -> Result<SpacePlane>;

using SpaceTetrahedron = std::array<SpacePoint, 4>;
struct TetrahedronMeasures {
    RootSum volume;
    std::array<RootSum, 4> faces;
    RootSum surface;
    RootSum inradius;
    RootSum squared_circumradius;
};
[[nodiscard]] auto tetrahedron_measures(const SpaceTetrahedron& t) -> Result<TetrahedronMeasures>;
[[nodiscard]] auto tetrahedron_insphere(const SpaceTetrahedron& t) -> Result<SpaceSphere>;
[[nodiscard]] auto squared_volume_from_edges(const std::array<RootSum, 6>& squares) -> RootSum;
```

## Limits

- Every number is exact, except the `double` from `solid_angle_at`.
- With roots in the input, a result may need the root of a number with roots, and this root is not a sum of roots. That result is `not_implemented`.
- More than 6 independent roots at once is an `overflow`.
- For rational arguments the only error is `domain_error`, except that `solid_angle_at` can also give `overflow`.
- A plane with normal 0, a line with direction 0 and a sphere with a negative squared radius are a `domain_error` in every function that takes one.
- `solid_angle_at` has an error of a few units in the last place.
- `line_meets_sphere` gives none, one or two points, in the direction of the line.
- `plane_meets_sphere` gives radius 0 when the plane touches the sphere.
- `sphere_meets_sphere` gives radius 0 when the spheres touch.
- `nearest_points_of_lines` gives, for parallel lines, the origin of `l` as the first point. The choice is one of many.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Every function that takes a plane with normal 0, a line with direction 0, or a sphere with a negative squared radius. |
| `domain_error` | `side_of_sphere`: four points on a plane. |
| `domain_error` | `plane_through`: points on a line. |
| `domain_error` | `plane_across`: normal 0. |
| `domain_error` | `space_line_through`: equal points. |
| `domain_error` | `plane_meets_plane`: the same planes. |
| `domain_error` | `line_meets_plane`: a line in the plane. |
| `domain_error` | `space_line_meets_line`: the same lines. |
| `domain_error` | `cosine_between`: a vector 0. |
| `domain_error` | `dihedral_cosine`: `c` or `d` on the line `ab`, or `a` equal to `b`. |
| `domain_error` | `solid_angle_at`: `o`, `a`, `b` and `c` on a plane. |
| `domain_error` | `sphere_through`: points on a plane. |
| `domain_error` | `sphere_meets_sphere`: the same spheres. |
| `domain_error` | `polar_plane`: the centre of the sphere, or radius 0. |
| `domain_error` | `tetrahedron_measures` and `tetrahedron_insphere`: corners on a plane. |
| `overflow` | `solid_angle_at`: lengths whose product is beyond the range of `double`. |
| `overflow` | More than 6 independent roots at once. |
| `not_implemented` | A result needs the root of a number with roots, and this root is not a sum of roots. |

An empty optional is not an error. It means that the objects have nothing in common. For example, `plane_meets_plane` gives nothing for parallel planes.

## Example

These lines from `space_geometry_tests.cpp` check the planes and lines. They build two planes from a point and a normal. They check the plane through three points, and the refusals for a zero normal and for three points on a line. They also check the foot and the mirror image of a point in a plane, and the side of a plane that a point lies on.

```cpp
import nimblecas.root_sums;
import nimblecas.bigint;
import nimblecas.bigrational;

constexpr auto kDomain = std::unexpected(MathError::domain_error);

auto refused(const auto& r) -> bool { return r.transform([](const auto&) { return 0; }) == kDomain; }

const SpacePoint o = at(0, 0, 0);

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }

auto at(std::int64_t x, std::int64_t y, std::int64_t w) -> SpacePoint { return space_point(q(x), q(y), q(w)); }
auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }

                  const SpacePlane e = plane_across(at(1, 2, 3), at(1, 0, 0)).value();
                  const SpacePlane f = plane_across(at(2, -1, 1), at(0, 1, 1)).value();
                  t.expect(e.d == z(-1) && f.d == z(0) && refused(plane_across(o, o)) && refused(plane_through(o, at(1, 1, 1), at(2, 2, 2))) && plane_through(at(1, 0, 0), at(0, 1, 0), at(0, 0, 1))->d == z(-1), "planes");
                  t.expect(foot_on_plane(e, at(4, 5, 6)) == space_point(q(25, 14), q(4, 7), q(-9, 14)) && mirror_in_plane(e, at(4, 5, 6)) == space_point(q(-3, 7), q(-27, 7), q(-51, 7)) && side_of_plane(e, at(4, 5, 6)) == 1 && side_of_plane(e, o) == -1, "foot and mirror");
```

## See also

- [plane_geometry.md](plane_geometry.md)
- [triangle_geometry.md](triangle_geometry.md)
- [polygon_geometry.md](polygon_geometry.md)
- [root_sums.md](root_sums.md)
- [Documentation hub](../Index.md)
