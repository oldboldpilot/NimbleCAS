// Where a point is with regard to a polygon, a region or a solid.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.computational_geometry.place;

import std;

export namespace nimblecas::geometry {

enum class Place : std::uint8_t { outside, boundary, inside };

}  // namespace nimblecas::geometry
