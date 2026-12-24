# nimblecas.polyhedra

Exact polyhedra: hulls, uniform solids, duals, volumes and moments.
Coordinates are rationals or roots, held as `RootSum`s, so a result can be the input of the next function.
Every number is exact, except the `double` from `corner_angle`.
The functions are in `nimblecas::geometry`.

A `Polyhedron` is a list of corners and a list of faces. Each face is a list of corner numbers, turning to the left as seen from outside.
The functions check a `Polyhedron` before they use it. They check that the surface is closed and that each face is flat.
They do not check that the surface does not cross itself.

The functions that can fail return a `Result`. The error is a `MathError`.

### Types

| Name | Purpose |
| :--- | :--- |
| `Polyhedron` | `corners` as `SpacePoint`s and `faces` as lists of corner numbers. Compares with `==`. |
| `UniformSolid` | The 16 uniform solids, listed below. |
| `PolyhedronEdge` | `corners` and `faces`: the two corner numbers, the first below the second, and the two face numbers. Compares with `==`. |

### Making polyhedra

| Name | Purpose |
| :--- | :--- |
| `convex_polyhedron` | The hull of 4 to 1000 points, with the corners of the hull and whole faces. |
| `uniform_solid` | A `UniformSolid` with the usual coordinates. The centre is the origin. All edges of a solid are equal, but not those of two solids. |
| `prism_over` | The prism over a simple polygon in the plane z = 0, with the given height. |
| `pyramid_over` | The pyramid over a polygon in the plane z = 0, with the given apex. |
| `parallelepiped` | The parallelepiped with the corners origin + a u + b v + c w, for a, b, c from 0 and 1. |
| `dual_polyhedron` | The dual of a convex polyhedron, for a centre inside it. |
| `truncated_polyhedron` | The hull of the points at the parts `t` and `1 - t` of each edge of a convex polyhedron. This cuts off its corners. |

### Shape

| Name | Purpose |
| :--- | :--- |
| `polyhedron_edges` | The edges of a polyhedron, each with its two corners and its two faces. |
| `is_convex_polyhedron` | Whether the polyhedron is the boundary of the hull of its corners, with whole faces. |
| `place_in_polyhedron` | Whether a point is inside, outside or on the boundary. |
| `edge_angle` | The angle inside between the two faces of an edge. |
| `corner_angle` | The solid angle inside at a corner, from 0 to 4 pi, as a `double`. |

### Measures

Volume, moments and inertia count each point as often as the surface goes round it.

| Name | Purpose |
| :--- | :--- |
| `polyhedron_volume` | The volume. Negative if the faces turn to the left as seen from inside. |
| `polyhedron_surface` | The sum of the areas of the faces. |
| `polyhedron_centroid` | The centroid. |
| `polyhedron_moment` | The integral of x^i y^j z^k, with the sign of the volume turned to positive. |
| `polyhedron_inertia` | The tensor of inertia about a point, for density 1: the integral of \|r\|^2 I - r r^T. |

### Uniform solids

The 16 values of `UniformSolid`, in order:

1. `tetrahedron`
2. `cube`
3. `octahedron`
4. `dodecahedron`
5. `icosahedron`
6. `truncated_tetrahedron`
7. `cuboctahedron`
8. `truncated_cube`
9. `truncated_octahedron`
10. `rhombicuboctahedron`
11. `truncated_cuboctahedron`
12. `icosidodecahedron`
13. `truncated_dodecahedron`
14. `truncated_icosahedron`
15. `rhombicosidodecahedron`
16. `truncated_icosidodecahedron`

## Signatures

The declarations from `src/polyhedra/polyhedra.cppm`, in the namespace `nimblecas::geometry`. Comments are left out. The prose above covers them.

```cpp declaration
struct Polyhedron {
    std::vector<SpacePoint> corners;
    std::vector<std::vector<std::size_t>> faces;
    [[nodiscard]] auto operator==(const Polyhedron&) const -> bool = default;
};

[[nodiscard]] auto convex_polyhedron(std::span<const SpacePoint> points) -> Result<Polyhedron>;

enum class UniformSolid : std::uint8_t {
    tetrahedron,
    cube,
    octahedron,
    dodecahedron,
    icosahedron,
    truncated_tetrahedron,
    cuboctahedron,
    truncated_cube,
    truncated_octahedron,
    rhombicuboctahedron,
    truncated_cuboctahedron,
    icosidodecahedron,
    truncated_dodecahedron,
    truncated_icosahedron,
    rhombicosidodecahedron,
    truncated_icosidodecahedron
};

[[nodiscard]] auto uniform_solid(UniformSolid solid) -> Result<Polyhedron>;
[[nodiscard]] auto prism_over(std::span<const PlanePoint> base, const RootSum& height) -> Result<Polyhedron>;
[[nodiscard]] auto pyramid_over(std::span<const PlanePoint> base, const SpacePoint& apex) -> Result<Polyhedron>;
[[nodiscard]] auto parallelepiped(const SpacePoint& origin, const SpacePoint& u, const SpacePoint& v, const SpacePoint& w) -> Result<Polyhedron>;
[[nodiscard]] auto dual_polyhedron(const Polyhedron& p, const SpacePoint& centre) -> Result<Polyhedron>;
[[nodiscard]] auto truncated_polyhedron(const Polyhedron& p, const RootSum& t) -> Result<Polyhedron>;

struct PolyhedronEdge {
    std::array<std::size_t, 2> corners{};
    std::array<std::size_t, 2> faces{};
    [[nodiscard]] auto operator==(const PolyhedronEdge&) const -> bool = default;
};

[[nodiscard]] auto polyhedron_edges(const Polyhedron& p) -> Result<std::vector<PolyhedronEdge>>;
[[nodiscard]] auto is_convex_polyhedron(const Polyhedron& p) -> Result<bool>;
[[nodiscard]] auto place_in_polyhedron(const Polyhedron& p, const SpacePoint& at) -> Result<Place>;
[[nodiscard]] auto edge_angle(const Polyhedron& p, std::size_t from, std::size_t to) -> Result<PlaneAngle>;
[[nodiscard]] auto corner_angle(const Polyhedron& p, std::size_t corner) -> Result<double>;

[[nodiscard]] auto polyhedron_volume(const Polyhedron& p) -> Result<RootSum>;
[[nodiscard]] auto polyhedron_surface(const Polyhedron& p) -> Result<RootSum>;
[[nodiscard]] auto polyhedron_centroid(const Polyhedron& p) -> Result<SpacePoint>;
[[nodiscard]] auto polyhedron_moment(const Polyhedron& p, std::size_t i, std::size_t j, std::size_t k) -> Result<RootSum>;
[[nodiscard]] auto polyhedron_inertia(const Polyhedron& p, const SpacePoint& about) -> Result<std::array<SpacePoint, 3>>;
```

## Limits

- Every number is exact, except the `double` from `corner_angle`. That `double` has an error of a few units in the last place for each face at the corner.
- A `Polyhedron` is checked before use. Its surface must be closed: each side of a face must be a side of one other face, taken in the other sense.
- Each face must have at least 3 corners, and its corners must lie on one plane with an area that is not 0.
- A corner index that is no corner of the polyhedron is a `domain_error`.
- More than 2000 corners in a polyhedron, or more than 2000 corners in one face, is an `overflow`. So is more than 10000 corners summed over all faces.
- That the surface does not cross itself is not checked.
- `convex_polyhedron` takes 4 to 1000 points. More than 1000 points is an `overflow`.
- `polyhedron_moment` gives an `overflow` for a degree `i + j + k` above 12.
- `truncated_polyhedron` takes `t` with 0 < t <= 1/2. With `t` = 1/2 the new corners are the middles of the edges.
- Roots in the input can give `not_implemented` or `overflow`, as in [space_geometry.md](space_geometry.md).

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A `Polyhedron` that fails a check: an index that is no corner, a face with fewer than 3 corners, a face that is not on a plane or has area 0, or a surface that is not closed. |
| `domain_error` | `convex_polyhedron`: no points, or points on a plane. |
| `domain_error` | `prism_over`: a base that is not a simple polygon in the plane z = 0, or height 0. |
| `domain_error` | `pyramid_over`: a base that is not a simple polygon, or the apex in the plane of the base. |
| `domain_error` | `parallelepiped`: vectors on a plane. |
| `domain_error` | `dual_polyhedron`: a polyhedron that is not convex, or a centre that is not inside it. |
| `domain_error` | `truncated_polyhedron`: a polyhedron that is not convex, or `t` not in 0 < t <= 1/2. |
| `domain_error` | `edge_angle`: no edge between the two corners. |
| `domain_error` | `corner_angle`: the faces at the corner do not make one ring. |
| `domain_error` | `polyhedron_centroid`, `polyhedron_moment` and `polyhedron_inertia`: a volume of 0. |
| `overflow` | More than 2000 corners in a polyhedron or in one face, or more than 10000 corners over all faces. |
| `overflow` | `convex_polyhedron`: more than 1000 points. |
| `overflow` | `polyhedron_moment`: a degree `i + j + k` above 12, or an index that is too large. |
| `overflow` | Roots: more than 6 independent roots at once. |
| `not_implemented` | Roots: a result needs the root of a number with roots, and this root is not a sum of roots. |

## Example

These lines from `polyhedra_tests.cpp` check a pyramid. The pyramid is `pyramid_over` the square with corners (0, 0), (2, 0), (2, 2) and (0, 2), with apex (1, 3, 4). The first two lines check its volume, its centroid, two of its moments and its inertia about the origin. The third line checks that moments of the cube with degree 13, or with an index too large, are `overflow`.

```cpp
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.root_sums;
import nimblecas.space_geometry;

constexpr auto kOverflow = std::unexpected(MathError::overflow);

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
auto at(std::int64_t x, std::int64_t y, std::int64_t w) -> SpacePoint { return space_point(q(x), q(y), q(w)); }

                  t.expect(polyhedron_volume(pyramid) == z(16, 3) && polyhedron_centroid(pyramid) == space_point(q(1), q(3, 2), q(1)) && polyhedron_moment(pyramid, 0, 2, 0) == z(208, 15) && polyhedron_moment(pyramid, 2, 3, 1) == z(40472, 945), "a pyramid");
                  t.expect(polyhedron_inertia(pyramid, at(0, 0, 0)) == std::array{space_point(q(112, 5), q(-8), q(-16, 3)), space_point(q(-8), q(224, 15), q(-48, 5)), space_point(q(-16, 3), q(-48, 5), q(304, 15))}, "inertia");
                  t.expect(polyhedron_moment(cube, 6, 6, 1) == kOverflow && polyhedron_moment(cube, std::numeric_limits<std::size_t>::max(), 1, 0) == kOverflow, "limits");
```

## See also

- [space_geometry.md](space_geometry.md)
- [polygon_geometry.md](polygon_geometry.md)
- [computational_geometry.md](computational_geometry.md)
- [root_sums.md](root_sums.md)
- [Documentation hub](../Index.md)
