# nimblecas.quadrics

Exact quadrics of space: their kinds, centres, axes, sections, poles and polar planes, and the lines on them.
A quadric is the set of points where a quadratic equation in `x`, `y` and `z` is 0.
Coefficients are in Q or have roots. Comparisons are exact.
The functions are in `nimblecas::geometry`.

### Types

| Name | Purpose |
| :--- | :--- |
| `SpaceQuadric` | The quadric of the equation `xx x^2 + yy y^2 + zz z^2 + xy x y + xz x z + yz y z + x x + y y + z z + one = 0`. Fields: `xx`, `yy`, `zz`, `xy`, `xz`, `yz`, `x`, `y`, `z` and `one`, each a `RootSum`. |
| `QuadricAxis` | An axis of a quadric. Fields: `direction`, a `SpacePoint`, and `squared_semi_axis`, a `RootSum`. |
| `QuadricSection` | A plane section of a quadric. Fields: `origin`, `u` and `v`, each a `SpacePoint`, and `conic`, a `PlaneConic`. The conic is in the plane with the points `origin + s u + t v`, in the coordinates `s` and `t`. |

### Making quadrics

| Name | Purpose |
| :--- | :--- |
| `quadric_through` | The one quadric through nine points. `Result<SpaceQuadric>`. |
| `quadric_of_sphere` | The quadric of a sphere. `SpaceQuadric`. |
| `quadric_of_planes` | The product of the equations of two planes. `SpaceQuadric`. |
| `round_cylinder` | The points at a fixed square distance from a line. `Result<SpaceQuadric>`. |
| `round_cone` | The lines through the origin of an axis, at an angle to it with a fixed square of the cosine. `Result<SpaceQuadric>`. |

### What kind of quadric

| Name | Purpose |
| :--- | :--- |
| `QuadricKind` | The kind of a quadric. The values are listed below. |
| `quadric_value` | The left side of the equation at a point. `RootSum`. |
| `quadric_kind` | The `QuadricKind` of a quadric. `Result<QuadricKind>`. |
| `quadric_centre` | The centre of an ellipsoid, sphere, hyperboloid, cone or point. `Result<SpacePoint>`. |
| `quadric_axes` | The three axes at right angles to each other, the greatest square first. `Result<std::array<QuadricAxis, 3>>`. |
| `ellipsoid_volume_over_pi` | The volume of an ellipsoid or sphere, divided by pi. `Result<RootSum>`. |
| `map_quadric` | The quadric of the images of the points of a quadric under a map. `Result<SpaceQuadric>`. |

### Points, lines and planes

| Name | Purpose |
| :--- | :--- |
| `line_meets_quadric` | The points where a line meets a quadric, up to two, in their order along the direction of the line. `Result<std::vector<SpacePoint>>`. |
| `quadric_polar_plane` | The polar plane of a point; for a point of the quadric it is the tangent plane. `Result<SpacePlane>`. |
| `quadric_pole` | The pole of a plane with respect to a quadric. `Result<SpacePoint>`. |
| `quadric_section` | The conic that a plane cuts from a quadric, as a `QuadricSection`. `Result<QuadricSection>`. |
| `lines_on_quadric` | The lines through a point of a quadric that are part of it, none to two. `Result<std::vector<SpaceLine>>`. |

## Kinds

The values of `QuadricKind`:

- `ellipsoid`: an ellipsoid.
- `sphere`: a sphere.
- `one_sheet_hyperboloid`: a hyperboloid of one sheet.
- `two_sheet_hyperboloid`: a hyperboloid of two sheets.
- `elliptic_paraboloid`: an elliptic paraboloid.
- `hyperbolic_paraboloid`: a hyperbolic paraboloid.
- `cone`: a cone.
- `elliptic_cylinder`: an elliptic cylinder, or a round one.
- `hyperbolic_cylinder`: a hyperbolic cylinder.
- `parabolic_cylinder`: a parabolic cylinder.
- `crossing_planes`: two planes that cross.
- `parallel_planes`: two parallel planes.
- `double_plane`: one plane, counted twice.
- `line`: a line. Two planes that are not real cross there.
- `point`: a point. A cone that is not real has its apex there.
- `no_real_point`: no real point lies on the quadric.

## Signatures

The declarations from `src/quadrics/quadrics.cppm`, in the namespace `nimblecas::geometry`. Comments are left out.

```cpp declaration
struct SpaceQuadric {
    RootSum xx;
    RootSum yy;
    RootSum zz;
    RootSum xy;
    RootSum xz;
    RootSum yz;
    RootSum x;
    RootSum y;
    RootSum z;
    RootSum one;
};
enum class QuadricKind : std::uint8_t {
    ellipsoid,
    sphere,
    one_sheet_hyperboloid,
    two_sheet_hyperboloid,
    elliptic_paraboloid,
    hyperbolic_paraboloid,
    cone,
    elliptic_cylinder,
    hyperbolic_cylinder,
    parabolic_cylinder,
    crossing_planes,
    parallel_planes,
    double_plane,
    line,
    point,
    no_real_point
};

[[nodiscard]] auto quadric_through(const std::array<SpacePoint, 9>& points) -> Result<SpaceQuadric>;
[[nodiscard]] auto quadric_of_sphere(const SpaceSphere& s) -> SpaceQuadric;
[[nodiscard]] auto quadric_of_planes(const SpacePlane& e, const SpacePlane& f) -> SpaceQuadric;
[[nodiscard]] auto round_cylinder(const SpaceLine& axis, const RootSum& squared_radius) -> Result<SpaceQuadric>;
[[nodiscard]] auto round_cone(const SpaceLine& axis, const RootSum& squared_cosine) -> Result<SpaceQuadric>;

[[nodiscard]] auto quadric_value(const SpaceQuadric& q, const SpacePoint& p) -> RootSum;
[[nodiscard]] auto quadric_kind(const SpaceQuadric& q) -> Result<QuadricKind>;
[[nodiscard]] auto quadric_centre(const SpaceQuadric& q) -> Result<SpacePoint>;
struct QuadricAxis {
    SpacePoint direction;
    RootSum squared_semi_axis;
};
[[nodiscard]] auto quadric_axes(const SpaceQuadric& q) -> Result<std::array<QuadricAxis, 3>>;
[[nodiscard]] auto ellipsoid_volume_over_pi(const SpaceQuadric& q) -> Result<RootSum>;
[[nodiscard]] auto map_quadric(const SpaceMap& f, const SpaceQuadric& q) -> Result<SpaceQuadric>;

[[nodiscard]] auto line_meets_quadric(const SpaceLine& l, const SpaceQuadric& q) -> Result<std::vector<SpacePoint>>;
[[nodiscard]] auto quadric_polar_plane(const SpaceQuadric& q, const SpacePoint& p) -> Result<SpacePlane>;
[[nodiscard]] auto quadric_pole(const SpaceQuadric& q, const SpacePlane& e) -> Result<SpacePoint>;
struct QuadricSection {
    SpacePoint origin;
    SpacePoint u;
    SpacePoint v;
    PlaneConic conic;
};
[[nodiscard]] auto quadric_section(const SpaceQuadric& q, const SpacePlane& e) -> Result<QuadricSection>;
[[nodiscard]] auto lines_on_quadric(const SpaceQuadric& q, const SpacePoint& p) -> Result<std::vector<SpaceLine>>;
```

## Limits

- A quadric is the set of points where the equation in `SpaceQuadric` is 0.
- Coefficients are rationals or have roots. Comparisons are exact.
- Every function of a quadric that can fail gives a `domain_error` if the quadratic part is 0.
- A result that needs the root of a number with roots is `not_implemented` when that root is no sum of roots.
- A result with more than 6 independent roots is an `overflow`.
- `quadric_axes` takes the squares from the eigenvalues of the quadratic part, which are roots of a cubic. It is `not_implemented` if none of the eigenvalues is rational, or if a coefficient of the quadratic part is not rational.
- `quadric_axes` gives three axes at right angles to each other, the greatest square first.
- A `QuadricAxis` has a `squared_semi_axis` below 0 on an axis that does not meet a hyperboloid.
- `line_meets_quadric` gives up to two points, in their order along the direction of the line.
- `round_cone` needs a square of the cosine above 0 and below 1.
- `quadric_section` gives a `QuadricSection`. If the quadratic part of the conic's equation is 0, the conic is a line, nothing, or the whole plane.
- `map_quadric` needs a map with an inverse.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Every function of a quadric that can fail: the quadratic part is 0. |
| `domain_error` | `quadric_through`: the nine points do not have exactly one quadric through them. |
| `domain_error` | `round_cylinder`: the line has no direction, or the squared radius is below 0. |
| `domain_error` | `round_cone`: the line has no direction, or the square of the cosine is not above 0 and below 1. |
| `domain_error` | `quadric_centre`: the quadric is not an ellipsoid, sphere, hyperboloid, cone or point, or it is `no_real_point`. |
| `domain_error` | `quadric_axes`: the quadric is not an ellipsoid, sphere or hyperboloid. |
| `domain_error` | `ellipsoid_volume_over_pi`: the quadric is not an ellipsoid or sphere. |
| `domain_error` | `map_quadric`: the map has no inverse. |
| `domain_error` | `line_meets_quadric`: the line has no direction, or it is part of the quadric. |
| `domain_error` | `quadric_polar_plane`: the point is a centre of the quadric. |
| `domain_error` | `quadric_section`: the plane has no normal. |
| `domain_error` | `quadric_pole`: the quadric is a cone, a cylinder, planes, a line or a point; or the plane goes through the centre, or, for a paraboloid, runs along its axis. |
| `domain_error` | `lines_on_quadric`: the point is not on the quadric, or there is no tangent plane there; or the whole tangent plane is part of the quadric. |
| `not_implemented` | `quadric_axes`: no eigenvalue of the quadratic part is rational, or a coefficient of the quadratic part is not. |
| `not_implemented` | Only where a result needs the root of a number with roots, and that root is no sum of roots. |
| `overflow` | Only for coefficients with roots: more than 6 independent roots. |

## Example

These lines from `tests/quadrics_tests.cpp` make a round cylinder and a round cone. They check the kinds of both, some points on them, and that a cylinder about a line with no direction and a cone with square of the cosine 1 are refused.

```cpp
import nimblecas.space_geometry;
import nimblecas.root_sums;
import nimblecas.bigint;
import nimblecas.bigrational;

constexpr auto kDomain = std::unexpected(MathError::domain_error);

auto refused(const auto& r) -> bool { return r.transform([](const auto&) { return 0; }) == kDomain; }

const SpacePoint o = at(0, 0, 0);

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }

auto at(std::int64_t x, std::int64_t y, std::int64_t w) -> SpacePoint { return space_point(q(x), q(y), q(w)); }
auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }

                  const SpaceQuadric tube = round_cylinder({.origin = at(1, 1, 0), .direction = at(0, 0, 2)}, z(4)).value();
                  t.expect(quadric_kind(tube) == QuadricKind::elliptic_cylinder && quadric_value(tube, at(3, 1, 9)).is_zero() && !quadric_value(tube, at(1, 1, 2)).is_zero() && refused(round_cylinder({.origin = o, .direction = o}, z(1))), "a cylinder");
                  const SpaceQuadric round = round_cone({.origin = at(0, 0, 1), .direction = at(0, 0, 1)}, z(1, 2)).value();
                  t.expect(quadric_kind(round) == QuadricKind::cone && quadric_value(round, at(3, 4, 6)).is_zero() && quadric_value(round, at(3, 4, -4)).is_zero() && refused(round_cone({.origin = o, .direction = at(1, 0, 0)}, z(1))), "a cone");
```

## See also

- [conics.md](conics.md)
- [space_geometry.md](space_geometry.md)
- [space_maps.md](space_maps.md)
- [root_sums.md](root_sums.md)
- [Documentation hub](../Index.md)
