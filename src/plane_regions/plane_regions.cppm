// Exact regions of the plane with straight sides: union, intersection and difference, holes, parts, measures.
// @author Olumuyiwa Oluwasanmi
//
// Corners are in Q or have roots, comparisons are exact. The corners given to a function are at most 2000
// together, and the sides cross each other at most 100000 times, else there is an overflow. With roots in
// the corners there can also be the errors not_implemented and overflow of nimblecas.plane_geometry; with
// rational corners there are not.

export module nimblecas.plane_regions;

import std;
import nimblecas.core;
import nimblecas.computational_geometry.place;
import nimblecas.plane_geometry;
import nimblecas.root_sums;

namespace nimblecas::geometry {
struct RegionMaker;
}

export namespace nimblecas::geometry {

// Which points closed lines enclose, by how often they go round a point in the positive sense.
enum class FillRule : std::uint8_t {
    odd,      // an odd number of times
    nonzero,  // not 0 times
    positive  // more often than in the negative sense
};

// What closed lines enclose, with its boundary: it may have holes and more than one part, or be empty. It
// has no single lines or points beside its area. Two regions are equal if they have the same points.
class PlaneRegion {
public:
    PlaneRegion() = default;  // empty
    // The outlines may cross themselves and each other, in either sense. Fewer than 3 corners in one of
    // them are a domain_error. With the rule positive, simple outlines in the positive sense give their
    // union.
    [[nodiscard]] static auto make(std::span<const std::vector<PlanePoint>> outlines, FillRule rule) -> Result<PlaneRegion>;

    // The boundary with the region on the left: outer loops in the positive sense, holes in the negative
    // one. No loop crosses or touches itself or has an angle of half a turn; two loops can meet in points.
    // Each begins at its least corner (by x, then y), and they are in order of their corners.
    [[nodiscard]] auto loops() const noexcept -> const std::vector<std::vector<PlanePoint>>& { return loops_; }
    [[nodiscard]] auto is_empty() const noexcept -> bool { return loops_.empty(); }
    [[nodiscard]] auto operator==(const PlaneRegion&) const -> bool = default;

private:
    friend struct RegionMaker;
    std::vector<std::vector<PlanePoint>> loops_;
};

// ---- Sets --------------------------------------------------------------------------------------
// Where the result would have a line or a point beside its area, as where two regions only touch, that is
// left out. A difference has its boundary too.

[[nodiscard]] auto plane_union(const PlaneRegion& a, const PlaneRegion& b) -> Result<PlaneRegion>;
[[nodiscard]] auto plane_intersection(const PlaneRegion& a, const PlaneRegion& b) -> Result<PlaneRegion>;
// What is in a and not in b.
[[nodiscard]] auto plane_difference(const PlaneRegion& a, const PlaneRegion& b) -> Result<PlaneRegion>;
// What is in exactly one of them.
[[nodiscard]] auto plane_symmetric_difference(const PlaneRegion& a, const PlaneRegion& b) -> Result<PlaneRegion>;
// The part of it on the side 1 of the line. domain_error for a line without a direction.
[[nodiscard]] auto region_beside_line(const PlaneRegion& a, const PlaneLine& l) -> Result<PlaneRegion>;
// Whether all points of a are in b.
[[nodiscard]] auto is_region_within(const PlaneRegion& a, const PlaneRegion& b) -> Result<bool>;
// Whether they have a point in common, be it only one of the boundary.
[[nodiscard]] auto regions_meet(const PlaneRegion& a, const PlaneRegion& b) -> Result<bool>;

// ---- Points, parts and holes -------------------------------------------------------------------

[[nodiscard]] auto locate_in_region(const PlaneRegion& a, const PlanePoint& p) -> Result<Place>;
// The connected parts of the interior, each with its holes, in the order of their outer loops.
[[nodiscard]] auto region_parts(const PlaneRegion& a) -> Result<std::vector<PlaneRegion>>;
// With all that the outer loops enclose.
[[nodiscard]] auto without_holes(const PlaneRegion& a) -> Result<PlaneRegion>;
// What without_holes adds.
[[nodiscard]] auto holes_of_region(const PlaneRegion& a) -> Result<PlaneRegion>;

// ---- Measures ----------------------------------------------------------------------------------

// 0 for the empty region, here and for the perimeter and the moments.
[[nodiscard]] auto plane_region_area(const PlaneRegion& a) -> Result<RootSum>;
// The length of the boundary, with that of the holes.
[[nodiscard]] auto plane_region_perimeter(const PlaneRegion& a) -> Result<RootSum>;
// domain_error for the empty region.
[[nodiscard]] auto plane_region_centroid(const PlaneRegion& a) -> Result<PlanePoint>;
// The integral of x^i y^j. overflow for i + j > 24.
[[nodiscard]] auto plane_region_moment(const PlaneRegion& a, std::size_t i, std::size_t j) -> Result<RootSum>;

}  // namespace nimblecas::geometry
