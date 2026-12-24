# nimblecas.space_maps

Exact affine maps of space: motions with their axes, mirrors and angles, similarities, and images of solids.
A map is a 3 by 3 array of points, with a shift. It takes a point `p` to `(rows[0] . p, rows[1] . p, rows[2] . p) + shift`.
The module makes maps, applies them to points, planes, lines, spheres and polyhedra, and reports their kind.
Points, planes, lines, spheres and polyhedra are the types of `nimblecas.space_geometry`, `nimblecas.plane_geometry`, `nimblecas.polyhedra` and `nimblecas.root_sums`. Comparisons are exact.
The functions are in `nimblecas::geometry`.

### Types

| Name | Purpose |
| :--- | :--- |
| `SpaceMap` | The map, with `rows`: an array of three `SpacePoint`, and `shift`: a `SpacePoint`. |
| `SpaceMotion` | The kind of a map that keeps distances, with its data: `kind`, `axis`, `angle`, `step`, `mirror` and `centre`. |

### Making maps

| Name | Purpose |
| :--- | :--- |
| `space_translation` | The translation by a vector. `SpaceMap`. |
| `space_rotation` | The rotation about a line by an angle. `Result<SpaceMap>`. |
| `space_stretch` | The map that multiplies the distance from a plane by a factor, on the same perpendicular. `Result<SpaceMap>`. |
| `space_scaling` | The scaling about a centre by a factor. `Result<SpaceMap>`. |
| `affine_space_map` | The affine map that takes four points to four points. `Result<SpaceMap>`. |
| `space_map_after` | The composition of two maps. `Result<SpaceMap>`. |
| `inverse_space_map` | The inverse of a map. `Result<SpaceMap>`. |

### Using maps

| Name | Purpose |
| :--- | :--- |
| `map_space_point` | The image of a point. `Result<SpacePoint>`. |
| `map_plane` | The image of a plane. `Result<SpacePlane>`. |
| `map_space_line` | The image of a line. `Result<SpaceLine>`. |
| `map_sphere` | The image of a sphere. `Result<SpaceSphere>`. |
| `map_polyhedron` | The image of a polyhedron. `Result<Polyhedron>`. |

### What kind of map

| Name | Purpose |
| :--- | :--- |
| `SpaceMapKind` | The kind of a map. The values are listed below. |
| `space_map_kind` | The `SpaceMapKind` of a map. `Result<SpaceMapKind>`. |
| `volume_factor` | The factor by which volumes change, below 0 if the sense is turned. `Result<RootSum>`. |
| `space_motion` | The `SpaceMotion` of a map that keeps distances. `Result<SpaceMotion>`. |
| `space_fixed_point` | The one point that a map leaves in place. `Result<SpacePoint>`. |

### Kinds

The values of `SpaceMapKind`. The first kind in this order that a map is, is the kind it gets.

- `identity`: the map that leaves every point where it is.
- `translation`: a translation.
- `rotation`: a rotation about an axis.
- `screw`: a rotation and a step along the axis.
- `reflection`: a mirror in a plane.
- `glide_reflection`: a reflection and a step along the mirror.
- `rotary_reflection`: a rotation and the reflection in a plane across the axis.
- `point_inversion`: the inversion in a point, which is the only fixed point.
- `similarity`: a map that multiplies distances by a fixed factor.
- `affine`: an affine map that is not a similarity.

The fields of `SpaceMotion` that each kind uses:

| Kind | Fields used |
| :--- | :--- |
| `identity` | None. |
| `translation` | `step`. |
| `rotation` | `axis`, `angle`. |
| `screw` | `axis`, `angle`, `step`. |
| `reflection` | `mirror`. |
| `glide_reflection` | `mirror`, `step`. |
| `rotary_reflection` | `axis`, `angle`, `mirror`, `centre`. |
| `point_inversion` | `centre`. |
| `similarity`, `affine` | No `SpaceMotion`: `space_motion` refuses these maps. |

## Signatures

The declarations from `src/space_maps/space_maps.cppm`, in the namespace `nimblecas::geometry`. Comments are left out.

```cpp declaration
struct SpaceMap {
    std::array<SpacePoint, 3> rows;
    SpacePoint shift;
    [[nodiscard]] auto operator==(const SpaceMap&) const -> bool = default;
};

[[nodiscard]] auto space_translation(const SpacePoint& step) -> SpaceMap;
[[nodiscard]] auto space_rotation(const SpaceLine& axis, const PlaneAngle& angle) -> Result<SpaceMap>;
[[nodiscard]] auto space_stretch(const SpacePlane& mirror, const RootSum& factor) -> Result<SpaceMap>;
[[nodiscard]] auto space_scaling(const SpacePoint& centre, const RootSum& factor) -> Result<SpaceMap>;
[[nodiscard]] auto affine_space_map(const std::array<SpacePoint, 4>& from, const std::array<SpacePoint, 4>& to) -> Result<SpaceMap>;
[[nodiscard]] auto space_map_after(const SpaceMap& f, const SpaceMap& g) -> Result<SpaceMap>;
[[nodiscard]] auto inverse_space_map(const SpaceMap& f) -> Result<SpaceMap>;

[[nodiscard]] auto map_space_point(const SpaceMap& f, const SpacePoint& p) -> Result<SpacePoint>;
[[nodiscard]] auto map_plane(const SpaceMap& f, const SpacePlane& e) -> Result<SpacePlane>;
[[nodiscard]] auto map_space_line(const SpaceMap& f, const SpaceLine& l) -> Result<SpaceLine>;
[[nodiscard]] auto map_sphere(const SpaceMap& f, const SpaceSphere& s) -> Result<SpaceSphere>;
[[nodiscard]] auto map_polyhedron(const SpaceMap& f, const Polyhedron& p) -> Result<Polyhedron>;

enum class SpaceMapKind : std::uint8_t {
    identity,
    translation,
    rotation,
    screw,
    reflection,
    glide_reflection,
    rotary_reflection,
    point_inversion,
    similarity,
    affine
};
[[nodiscard]] auto space_map_kind(const SpaceMap& f) -> Result<SpaceMapKind>;
[[nodiscard]] auto volume_factor(const SpaceMap& f) -> Result<RootSum>;
struct SpaceMotion {
    SpaceMapKind kind = SpaceMapKind::identity;
    SpaceLine axis;
    PlaneAngle angle;
    SpacePoint step;
    SpacePlane mirror;
    SpacePoint centre;
};
[[nodiscard]] auto space_motion(const SpaceMap& f) -> Result<SpaceMotion>;
[[nodiscard]] auto space_fixed_point(const SpaceMap& f) -> Result<SpacePoint>;
```

## Limits

- A map is the array `rows` of three points, and the `shift`. `shift` is added after the rows act on the point.
- Every map has to be invertible. A matrix with determinant 0 is a `domain_error` for every function that takes one.
- Coefficients are rationals or have roots. Comparisons are exact.
- `not_implemented` and `overflow` can come from roots, as in `nimblecas.space_geometry`. They do not come from rational coefficients.
- Quaternions and Euler angles are in `nimblecas.quaternion`.
- `space_rotation` turns in the positive sense, as seen from the tip of the direction of the axis.
- `space_stretch` moves each point to its distance from the plane times the factor, on the same perpendicular. A factor of -1 is the mirror in the plane.
- `space_scaling` moves `p` to `centre + factor (p - centre)`. A factor of -1 is the inversion in the point.
- `space_map_after(f, g)` applies `g` first, then `f`.
- `space_map_kind` gives the first kind in the order of `SpaceMapKind` that the map is.
- `map_plane` takes the side 1 of the plane to the side 1.
- `map_sphere` needs a similarity. A map that is not a similarity makes an ellipsoid.
- `map_polyhedron` turns the faces round where the map turns the sense, so that the outside stays outside.
- In a `SpaceMotion`, `angle` is above 0 and up to half a turn, and is 0 for kinds that have no angle.
- In a `SpaceMotion`, `axis` is used by a rotation, a screw and a rotary reflection. `mirror` is used by a reflection, a glide reflection and a rotary reflection. `step` is used by a translation, a screw and a glide reflection. `centre` is used by a point inversion and a rotary reflection, and it is the only fixed point there.
- `volume_factor` is below 0 if the map turns the sense.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Every function that takes a map: the matrix has determinant 0. |
| `domain_error` | `space_rotation`: the line has no direction. |
| `domain_error` | `space_stretch`: the factor is 0, or the plane has no normal. |
| `domain_error` | `space_scaling`: the factor is 0. |
| `domain_error` | `affine_space_map`: the four points `from`, or the four points `to`, are on a plane. |
| `domain_error` | `map_plane`: the plane has no normal. |
| `domain_error` | `map_space_line`: the line has no direction. |
| `domain_error` | `map_polyhedron`: not a polyhedron, as in [polyhedra.md](polyhedra.md): no faces, faces that are not flat, or a surface that is not closed. |
| `domain_error` | `map_sphere`: the map is not a similarity, or the squared radius is below 0. |
| `domain_error` | `space_motion`: the map changes distances. |
| `domain_error` | `space_fixed_point`: the map has no fixed point, or more than one. |
| `not_implemented` | Only where a result needs the root of a number with roots, and that root is not a sum of roots. |
| `overflow` | Only for coefficients with roots: more than 6 independent roots at once. |

## Example

These lines from `tests/space_maps_tests.cpp` check rotations, stretches and scalings on sample points. They also check that a rotation about a line with no direction, a stretch by a plane with no normal, and a scaling by factor 0 are refused.

```cpp
import nimblecas.plane_geometry;
import nimblecas.matstruct;
import nimblecas.space_geometry;
import nimblecas.root_sums;
import nimblecas.bigint;
import nimblecas.bigrational;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }

auto at(std::int64_t x, std::int64_t y, std::int64_t w) -> SpacePoint { return space_point(q(x), q(y), q(w)); }
auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }

                  t.expect(space_rotation(diagonal, angle_of_steps(8)) == third && map_space_point(*space_rotation({.origin = at(1, 0, 0), .direction = at(0, 0, 5)}, angle_of_steps(6)), at(2, 0, 7)) == at(1, 1, 7) && refused(space_rotation({.origin = o, .direction = o}, angle_of_steps(6))), "rotations");
                  t.expect(space_stretch({.normal = at(1, -1, 0), .d = {}}, z(-1)) == map_of(at(0, 1, 0), at(1, 0, 0), at(0, 0, 1), o) && map_space_point(*space_stretch({.normal = at(0, 0, 2), .d = z(-2)}, z(3)), at(5, 6, 2)) == at(5, 6, 4) && refused(space_stretch({.normal = o, .d = z(1)}, z(2))), "stretch");
                  t.expect(map_space_point(*space_scaling(at(1, 1, 1), z(-1)), at(2, 3, 4)) == at(0, -1, -2) && refused(space_scaling(o, z(0))) && map_space_point(space_translation(at(1, 2, 3)), at(1, 1, 1)) == at(2, 3, 4), "scaling");
```

## See also

- [space_geometry.md](space_geometry.md)
- [polyhedra.md](polyhedra.md)
- [plane_maps.md](plane_maps.md)
- [quaternion.md](quaternion.md)
- [root_sums.md](root_sums.md)
- [Documentation hub](../Index.md)
