// Exact maps of the plane: motions, similarities, affine and projective maps.
// @author Olumuyiwa Oluwasanmi
//
// Coefficients are in Q or have roots, comparisons are exact. Every map has to be invertible: a matrix
// with the determinant 0 is a domain_error for every function that takes one. not_implemented and
// overflow can come from roots, as in nimblecas.plane_geometry, but not for rational coefficients.
// Maps for drawings with doubles are in nimblecas.graphics.

export module nimblecas.plane_maps;

import std;
import nimblecas.core;
import nimblecas.conics;
import nimblecas.plane_geometry;
import nimblecas.root_sums;

export namespace nimblecas::geometry {

// (x, y) goes to (X / W, Y / W), where (X, Y, W) is the matrix, by rows, times (x, y, 1). The map is
// affine if the last row is (0, 0, w). Multiples are the same map (same_plane_map).
struct PlaneMap {
    std::array<std::array<RootSum, 3>, 3> rows;
};

// ---- Making maps -------------------------------------------------------------------------------

[[nodiscard]] auto plane_translation(const PlanePoint& step) -> PlaneMap;
// In the positive sense.
[[nodiscard]] auto plane_rotation(const PlanePoint& centre, const PlaneAngle& angle) -> PlaneMap;
// Moves each point to its distance from the line times the factor, on the same perpendicular: -1 is the
// mirror. domain_error for the factor 0 and for a line without a direction.
[[nodiscard]] auto plane_stretch(const PlaneLine& axis, const RootSum& factor) -> Result<PlaneMap>;
// Moves each point along the line by its distance from it times the factor: the points where
// a x + b y + c > 0 in the direction (b, -a). domain_error for a line without a direction.
[[nodiscard]] auto plane_shear(const PlaneLine& axis, const RootSum& factor) -> Result<PlaneMap>;
// centre + factor (p - centre); domain_error for the factor 0.
[[nodiscard]] auto plane_scaling(const PlanePoint& centre, const RootSum& factor) -> Result<PlaneMap>;
// The affine map with from[i] to to[i]; domain_error for three points on a line, here or there.
[[nodiscard]] auto affine_plane_map(const std::array<PlanePoint, 3>& from, const std::array<PlanePoint, 3>& to) -> Result<PlaneMap>;
// The projective map; domain_error where three of four points are on a line.
[[nodiscard]] auto projective_plane_map(const std::array<PlanePoint, 4>& from, const std::array<PlanePoint, 4>& to) -> Result<PlaneMap>;
// First g, then f.
[[nodiscard]] auto plane_map_after(const PlaneMap& f, const PlaneMap& g) -> Result<PlaneMap>;
[[nodiscard]] auto inverse_plane_map(const PlaneMap& f) -> Result<PlaneMap>;

// ---- Using them --------------------------------------------------------------------------------

[[nodiscard]] auto same_plane_map(const PlaneMap& f, const PlaneMap& g) -> Result<bool>;
// domain_error for a point that goes to infinity.
[[nodiscard]] auto map_point(const PlaneMap& f, const PlanePoint& p) -> Result<PlanePoint>;
// domain_error for the line that goes to infinity.
[[nodiscard]] auto map_line(const PlaneMap& f, const PlaneLine& l) -> Result<PlaneLine>;
// domain_error if the quadratic part of the image is 0.
[[nodiscard]] auto map_conic(const PlaneMap& f, const PlaneConic& k) -> Result<PlaneConic>;

// ---- What kind of map --------------------------------------------------------------------------

enum class PlaneMapKind : std::uint8_t { identity, translation, rotation, reflection, glide_reflection, similarity, affine, projective };
// The first kind in this order that it is.
[[nodiscard]] auto plane_map_kind(const PlaneMap& f) -> Result<PlaneMapKind>;
// Areas grow by this factor, below 0 if the sense is turned; domain_error for a map that is not affine.
[[nodiscard]] auto area_factor(const PlaneMap& f) -> Result<RootSum>;
struct PlaneMotion {
    PlaneMapKind kind = PlaneMapKind::identity;
    PlanePoint centre;  // of a rotation
    PlaneAngle angle;   // of a rotation, in the positive sense; else 0
    PlaneLine axis;     // of a reflection or a glide reflection
    PlanePoint step;    // of a translation, or along the axis
};
// domain_error for a map that changes distances.
[[nodiscard]] auto plane_motion(const PlaneMap& f) -> Result<PlaneMotion>;
// The only point that an affine map leaves where it is; domain_error if there is none, or more.
[[nodiscard]] auto affine_fixed_point(const PlaneMap& f) -> Result<PlanePoint>;

// ---- Points of a line --------------------------------------------------------------------------

// (c - a)(d - b) / ((c - b)(d - a)) on their common line: projective maps leave it as it is.
// domain_error for points not on a line, for a = b, and where the divisor is 0.
[[nodiscard]] auto plane_cross_ratio(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c, const PlanePoint& d) -> Result<RootSum>;
// The point d with the cross ratio -1: domain_error for c in the middle of a and b, where it is at
// infinity, and as above.
[[nodiscard]] auto harmonic_point(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> Result<PlanePoint>;

}  // namespace nimblecas::geometry
