# nimblecas.plane_maps

Exact maps of the plane: motions, similarities, affine and projective maps.
A map is a 3 by 3 matrix of `RootSum`s that acts on points in homogeneous form.
The module makes maps, applies them to points, lines and conics, and reports their kind.
It also gives the cross ratio and the harmonic point of four points on a line.
Points, lines and conics are the types of `nimblecas.plane_geometry` and `nimblecas.conics`. Comparisons are exact.
The functions are in `nimblecas::geometry`.

### Types

| Name | Purpose |
| :--- | :--- |
| `PlaneMap` | The map, with `rows`: a 3 by 3 array of `RootSum`, by rows. |
| `PlaneMotion` | The kind of a map, with its data: `kind`, `centre`, `angle`, `axis` and `step`. |

### Making maps

| Name | Purpose |
| :--- | :--- |
| `plane_translation` | The translation by a vector. |
| `plane_rotation` | The rotation about a centre by an angle. |
| `plane_stretch` | The map that multiplies the distance from a line by a factor. `Result<PlaneMap>`. |
| `plane_shear` | The shear along a line by a factor. `Result<PlaneMap>`. |
| `plane_scaling` | The scaling about a centre by a factor. `Result<PlaneMap>`. |
| `affine_plane_map` | The affine map that takes three points to three points. `Result<PlaneMap>`. |
| `projective_plane_map` | The projective map that takes four points to four points. `Result<PlaneMap>`. |
| `plane_map_after` | The composition of two maps. `Result<PlaneMap>`. |
| `inverse_plane_map` | The inverse of a map. `Result<PlaneMap>`. |

### Using maps

| Name | Purpose |
| :--- | :--- |
| `same_plane_map` | Whether two maps are the same map. `Result<bool>`. |
| `map_point` | The image of a point. `Result<PlanePoint>`. |
| `map_line` | The image of a line. `Result<PlaneLine>`. |
| `map_conic` | The image of a conic. `Result<PlaneConic>`. |

### What kind of map

| Name | Purpose |
| :--- | :--- |
| `PlaneMapKind` | The kind of a map. The values are listed below. |
| `plane_map_kind` | The `PlaneMapKind` of a map. `Result<PlaneMapKind>`. |
| `area_factor` | The factor by which areas change. `Result<RootSum>`. |
| `plane_motion` | The `PlaneMotion` of a map that keeps distances. `Result<PlaneMotion>`. |
| `affine_fixed_point` | The one point that an affine map leaves in place. `Result<PlanePoint>`. |

### Points of a line

| Name | Purpose |
| :--- | :--- |
| `plane_cross_ratio` | The cross ratio of four points on a line. `Result<RootSum>`. |
| `harmonic_point` | The point with cross ratio -1 with three given points on a line. `Result<PlanePoint>`. |

### Kinds

The values of `PlaneMapKind`. The first kind in this order that a map is, is the kind it gets.

- `identity`: the map that leaves every point where it is.
- `translation`: a translation.
- `rotation`: a rotation.
- `reflection`: a mirror in a line.
- `glide_reflection`: a reflection in a line, followed by a translation along that line.
- `similarity`: a map that multiplies distances by a fixed factor.
- `affine`: an affine map that is not a similarity.
- `projective`: a map that is not affine.

## Signatures

The declarations from `src/plane_maps/plane_maps.cppm`, in the namespace `nimblecas::geometry`. Comments are left out.

```cpp declaration
struct PlaneMap {
    std::array<std::array<RootSum, 3>, 3> rows;
};

[[nodiscard]] auto plane_translation(const PlanePoint& step) -> PlaneMap;
[[nodiscard]] auto plane_rotation(const PlanePoint& centre, const PlaneAngle& angle) -> PlaneMap;
[[nodiscard]] auto plane_stretch(const PlaneLine& axis, const RootSum& factor) -> Result<PlaneMap>;
[[nodiscard]] auto plane_shear(const PlaneLine& axis, const RootSum& factor) -> Result<PlaneMap>;
[[nodiscard]] auto plane_scaling(const PlanePoint& centre, const RootSum& factor) -> Result<PlaneMap>;
[[nodiscard]] auto affine_plane_map(const std::array<PlanePoint, 3>& from, const std::array<PlanePoint, 3>& to) -> Result<PlaneMap>;
[[nodiscard]] auto projective_plane_map(const std::array<PlanePoint, 4>& from, const std::array<PlanePoint, 4>& to) -> Result<PlaneMap>;
[[nodiscard]] auto plane_map_after(const PlaneMap& f, const PlaneMap& g) -> Result<PlaneMap>;
[[nodiscard]] auto inverse_plane_map(const PlaneMap& f) -> Result<PlaneMap>;

[[nodiscard]] auto same_plane_map(const PlaneMap& f, const PlaneMap& g) -> Result<bool>;
[[nodiscard]] auto map_point(const PlaneMap& f, const PlanePoint& p) -> Result<PlanePoint>;
[[nodiscard]] auto map_line(const PlaneMap& f, const PlaneLine& l) -> Result<PlaneLine>;
[[nodiscard]] auto map_conic(const PlaneMap& f, const PlaneConic& k) -> Result<PlaneConic>;

enum class PlaneMapKind : std::uint8_t { identity, translation, rotation, reflection, glide_reflection, similarity, affine, projective };
[[nodiscard]] auto plane_map_kind(const PlaneMap& f) -> Result<PlaneMapKind>;
[[nodiscard]] auto area_factor(const PlaneMap& f) -> Result<RootSum>;
struct PlaneMotion {
    PlaneMapKind kind = PlaneMapKind::identity;
    PlanePoint centre;
    PlaneAngle angle;
    PlaneLine axis;
    PlanePoint step;
};
[[nodiscard]] auto plane_motion(const PlaneMap& f) -> Result<PlaneMotion>;
[[nodiscard]] auto affine_fixed_point(const PlaneMap& f) -> Result<PlanePoint>;

[[nodiscard]] auto plane_cross_ratio(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c, const PlanePoint& d) -> Result<RootSum>;
[[nodiscard]] auto harmonic_point(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> Result<PlanePoint>;
```

## Limits

- A map is a 3 by 3 matrix. The point `(x, y)` goes to `(X / W, Y / W)`, where `(X, Y, W)` is the matrix times `(x, y, 1)`.
- The map is affine when the last row is `(0, 0, w)`.
- Multiples of a map are the same map. `same_plane_map` says so.
- Every map has to be invertible. A matrix with determinant 0 is a `domain_error` for every function that takes one.
- Coefficients are rationals or have roots. Comparisons are exact.
- `not_implemented` and `overflow` can come from roots. They do not come from rational coefficients.
- `plane_rotation` turns in the positive sense.
- `plane_motion` gives the `angle` of a rotation, in the positive sense. For every other kind the `angle` is 0.
- In a `PlaneMotion`, `centre` is the centre of a rotation. `axis` is the axis of a reflection or a glide reflection. `step` is the step of a translation, or the step along the axis.
- Maps for drawings with doubles are in `nimblecas.graphics`.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Every function that takes a map: the matrix has determinant 0. |
| `domain_error` | `plane_stretch`: the factor is 0, or the line has no direction. |
| `domain_error` | `plane_shear`: the line has no direction. |
| `domain_error` | `plane_scaling`: the factor is 0. |
| `domain_error` | `affine_plane_map`: the three points `from`, or the three points `to`, are on a line. |
| `domain_error` | `projective_plane_map`: three of the four points `from`, or of the points `to`, are on a line. |
| `domain_error` | `map_point`: the point goes to infinity. |
| `domain_error` | `map_line`: the line goes to infinity. |
| `domain_error` | `map_conic`: the quadratic part of the image is 0. |
| `domain_error` | `area_factor`: the map is not affine. |
| `domain_error` | `plane_motion`: the map changes distances. |
| `domain_error` | `affine_fixed_point`: the map has no fixed point, or more than one. |
| `domain_error` | `plane_cross_ratio`: the points are not on a line, `a` equals `b`, or the divisor is 0. |
| `domain_error` | `harmonic_point`: the points are not on a line, `a` equals `b`, or `c` is equal to `a` or `b` or is their middle. |
| `not_implemented` | Only where a result needs the root of a number with roots, and that root is not a sum of roots. |
| `overflow` | Only for coefficients with roots: more than 6 independent roots at once. |

## Example

These lines from `plane_maps_tests.cpp` check the motions, then the stretch, shear and scaling maps on sample points. They also check that a stretch or scaling with factor 0, and a shear along a line with no direction, are refused.

```cpp
import nimblecas.plane_geometry;
import nimblecas.root_sums;
import nimblecas.bigint;
import nimblecas.bigrational;

const PlaneMap quarter = plane_rotation(at(1, 2), angle_of_steps(6));

constexpr auto kDomain = std::unexpected(MathError::domain_error);

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
auto refused(const auto& r) -> bool { return r.transform([](const auto&) { return 0; }) == kDomain; }

auto at(std::int64_t x, std::int64_t y) -> PlanePoint { return plane_point(q(x), q(y)); }
auto line(std::int64_t a, std::int64_t b, std::int64_t c) -> PlaneLine { return {.a = z(a), .b = z(b), .c = z(c)}; }

                  t.expect(map_point(quarter, at(4, 2)) == at(1, 5) && map_point(plane_translation(at(3, -1)), at(1, 1)) == at(4, 0), "motions");
                  t.expect(map_point(*plane_stretch(line(1, 1, 0), z(-1)), at(3, 1)) == at(-1, -3) && map_point(*plane_stretch(line(0, 1, -1), z(3)), at(5, 2)) == at(5, 4) && map_point(*plane_shear(line(0, 1, 0), z(2)), at(1, 3)) == at(7, 3) && map_point(*plane_scaling(at(1, 1), z(-2)), at(2, 3)) == at(-1, -3), "stretch, shear, scaling");
                  t.expect(refused(plane_stretch(line(1, 0, 0), z(0))) && refused(plane_scaling(at(0, 0), z(0))) && refused(plane_shear(line(0, 0, 1), z(1))), "no maps");
```

## See also

- [plane_geometry.md](plane_geometry.md)
- [conics.md](conics.md)
- [graphics.md](graphics.md)
- [conformal_maps.md](conformal_maps.md)
- [root_sums.md](root_sums.md)
- [Documentation hub](../Index.md)
