// Exact affine maps of space: motions with their axes, mirrors and angles, similarities, images of solids.
// @author Olumuyiwa Oluwasanmi
//
// Coefficients are in Q or have roots, comparisons are exact. Every map has to be invertible: a matrix
// with the determinant 0 is a domain_error for every function that takes one. not_implemented and
// overflow can come from roots, as in nimblecas.space_geometry; for rational coefficients they do not.
// Quaternions and Euler angles are in nimblecas.quaternion.

export module nimblecas.space_maps;

import std;
import nimblecas.core;
import nimblecas.plane_geometry;
import nimblecas.polyhedra;
import nimblecas.root_sums;
import nimblecas.space_geometry;

export namespace nimblecas::geometry {

// p goes to (rows[0] . p, rows[1] . p, rows[2] . p) + shift.
struct SpaceMap {
    std::array<SpacePoint, 3> rows;
    SpacePoint shift;
    [[nodiscard]] auto operator==(const SpaceMap&) const -> bool = default;
};

// ---- Making maps -------------------------------------------------------------------------------

[[nodiscard]] auto space_translation(const SpacePoint& step) -> SpaceMap;
// In the positive sense as seen from the tip of the direction of the axis; domain_error for a line
// without a direction.
[[nodiscard]] auto space_rotation(const SpaceLine& axis, const PlaneAngle& angle) -> Result<SpaceMap>;
// Moves each point to its distance from the plane times the factor, on the same perpendicular: -1 is the
// mirror. domain_error for the factor 0 and for a plane without a normal.
[[nodiscard]] auto space_stretch(const SpacePlane& mirror, const RootSum& factor) -> Result<SpaceMap>;
// centre + factor (p - centre): -1 is the inversion in a point. domain_error for the factor 0.
[[nodiscard]] auto space_scaling(const SpacePoint& centre, const RootSum& factor) -> Result<SpaceMap>;
// The map with from[i] to to[i]; domain_error for four points on a plane.
[[nodiscard]] auto affine_space_map(const std::array<SpacePoint, 4>& from, const std::array<SpacePoint, 4>& to) -> Result<SpaceMap>;
// First g, then f.
[[nodiscard]] auto space_map_after(const SpaceMap& f, const SpaceMap& g) -> Result<SpaceMap>;
[[nodiscard]] auto inverse_space_map(const SpaceMap& f) -> Result<SpaceMap>;

// ---- Using them: domain_error also for what is no plane, line, sphere or polyhedron --------------

[[nodiscard]] auto map_space_point(const SpaceMap& f, const SpacePoint& p) -> Result<SpacePoint>;
// The side 1 goes to the side 1.
[[nodiscard]] auto map_plane(const SpaceMap& f, const SpacePlane& e) -> Result<SpacePlane>;
[[nodiscard]] auto map_space_line(const SpaceMap& f, const SpaceLine& l) -> Result<SpaceLine>;
// domain_error for a map that is not a similarity: it makes an ellipsoid.
[[nodiscard]] auto map_sphere(const SpaceMap& f, const SpaceSphere& s) -> Result<SpaceSphere>;
// With faces that are turned round where the map turns the sense, so that outside stays outside.
[[nodiscard]] auto map_polyhedron(const SpaceMap& f, const Polyhedron& p) -> Result<Polyhedron>;

// ---- What kind of map --------------------------------------------------------------------------

enum class SpaceMapKind : std::uint8_t {
    identity,
    translation,
    rotation,
    screw,              // a rotation and a step along the axis
    reflection,
    glide_reflection,   // a reflection and a step along the mirror
    rotary_reflection,  // a rotation and the reflection in a plane across the axis
    point_inversion,
    similarity,
    affine
};
// The first kind in this order that it is.
[[nodiscard]] auto space_map_kind(const SpaceMap& f) -> Result<SpaceMapKind>;
// Volumes grow by this factor, below 0 if the sense is turned.
[[nodiscard]] auto volume_factor(const SpaceMap& f) -> Result<RootSum>;
struct SpaceMotion {
    SpaceMapKind kind = SpaceMapKind::identity;
    SpaceLine axis;     // of a rotation, screw or rotary reflection
    PlaneAngle angle;   // about the axis, above 0 and up to half a turn; else 0
    SpacePoint step;    // of a translation, screw or glide reflection
    SpacePlane mirror;  // of a reflection, glide reflection or rotary reflection
    SpacePoint centre;  // of a point inversion or rotary reflection: the only fixed point
};
// domain_error for a map that changes distances.
[[nodiscard]] auto space_motion(const SpaceMap& f) -> Result<SpaceMotion>;
// The only point that stays where it is; domain_error if there is none, or more.
[[nodiscard]] auto space_fixed_point(const SpaceMap& f) -> Result<SpacePoint>;

}  // namespace nimblecas::geometry
