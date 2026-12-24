// Exact polyhedra: hulls, uniform solids, duals, volumes and moments, with coordinates in Q and roots.
// @author Olumuyiwa Oluwasanmi
//
// Each function that takes a Polyhedron first checks it: domain_error for an index that is no corner, a
// face with fewer than 3 corners, not on a plane or of area 0, and for a surface that is not closed,
// where each side of a face must be a side of one other face in the other sense. overflow for more than
// 2000 corners, also of one face, or 10000 corners of all faces. That the surface does not cross itself
// is not checked. not_implemented and overflow can also come from roots, as in nimblecas.space_geometry.

export module nimblecas.polyhedra;

import std;
import nimblecas.core;
import nimblecas.computational_geometry.place;
import nimblecas.plane_geometry;
import nimblecas.root_sums;
import nimblecas.space_geometry;

export namespace nimblecas::geometry {

struct Polyhedron {
    std::vector<SpacePoint> corners;
    std::vector<std::vector<std::size_t>> faces;  // turning to the left as seen from outside
    [[nodiscard]] auto operator==(const Polyhedron&) const -> bool = default;
};

// ---- Making polyhedra --------------------------------------------------------------------------

// The hull of 4 to 1000 points: only its corners, in the order given, and whole faces, also where more
// than three corners are on a plane. domain_error for points on a plane, overflow for too many.
[[nodiscard]] auto convex_polyhedron(std::span<const SpacePoint> points) -> Result<Polyhedron>;
// The five regular solids, and eleven of the thirteen others with regular faces and equal corners: the
// coordinates of the two snub solids are no sums of square roots. The centre is the origin.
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
// With the usual coordinates: all edges of a solid are equal, but not those of two solids.
[[nodiscard]] auto uniform_solid(UniformSolid solid) -> Result<Polyhedron>;
// Over a simple polygon in the plane z = 0. domain_error for another one, for the height 0 and for an
// apex in this plane.
[[nodiscard]] auto prism_over(std::span<const PlanePoint> base, const RootSum& height) -> Result<Polyhedron>;
[[nodiscard]] auto pyramid_over(std::span<const PlanePoint> base, const SpacePoint& apex) -> Result<Polyhedron>;
// The corners origin + a u + b v + c w for a, b, c from 0 and 1; domain_error for vectors on a plane.
[[nodiscard]] auto parallelepiped(const SpacePoint& origin, const SpacePoint& u, const SpacePoint& v, const SpacePoint& w) -> Result<Polyhedron>;
// Of a convex polyhedron with the centre inside, in the unit sphere round the centre: corner i is the
// pole of face i and face i belongs to corner i. domain_error for another one.
[[nodiscard]] auto dual_polyhedron(const Polyhedron& p, const SpacePoint& centre) -> Result<Polyhedron>;
// The hull of the points that divide each edge of a convex polyhedron in the ratio t to 1 - t from either
// end, 0 < t <= 1/2: its corners cut off, by one plane each where three edges meet. 1/2 leaves the middles
// of the edges.
[[nodiscard]] auto truncated_polyhedron(const Polyhedron& p, const RootSum& t) -> Result<Polyhedron>;

// ---- Shape -------------------------------------------------------------------------------------

struct PolyhedronEdge {
    std::array<std::size_t, 2> corners{};  // the first below the second
    std::array<std::size_t, 2> faces{};    // the first turns from the first corner to the second
    [[nodiscard]] auto operator==(const PolyhedronEdge&) const -> bool = default;
};
// By their corners.
[[nodiscard]] auto polyhedron_edges(const Polyhedron& p) -> Result<std::vector<PolyhedronEdge>>;
// Whether it is the boundary of the hull of its corners, with whole faces.
[[nodiscard]] auto is_convex_polyhedron(const Polyhedron& p) -> Result<bool>;
// inside where the surface goes round the point (in any sense), boundary on a face.
[[nodiscard]] auto place_in_polyhedron(const Polyhedron& p, const SpacePoint& at) -> Result<Place>;
// The angle inside between the two faces of an edge between two corners, from 0 to a whole turn;
// domain_error if there is no such edge. For faces that turn the other way angles are those outside.
[[nodiscard]] auto edge_angle(const Polyhedron& p, std::size_t from, std::size_t to) -> Result<PlaneAngle>;
// The solid angle inside at a corner, from 0 to 4 pi: a double with an error of a few units in the last
// place for each face there. domain_error if the faces there do not make one ring.
[[nodiscard]] auto corner_angle(const Polyhedron& p, std::size_t corner) -> Result<double>;

// ---- Measures: of space, each point counted as often as the surface goes round it ---------------

// Negative if the faces turn to the left as seen from inside.
[[nodiscard]] auto polyhedron_volume(const Polyhedron& p) -> Result<RootSum>;
// The sum of the areas of the faces.
[[nodiscard]] auto polyhedron_surface(const Polyhedron& p) -> Result<RootSum>;
// domain_error for the volume 0, here and below.
[[nodiscard]] auto polyhedron_centroid(const Polyhedron& p) -> Result<SpacePoint>;
// The integral of x^i y^j z^k, with the sign of the volume turned to positive. overflow for a degree
// i + j + k above 12.
[[nodiscard]] auto polyhedron_moment(const Polyhedron& p, std::size_t i, std::size_t j, std::size_t k) -> Result<RootSum>;
// The tensor of inertia about a point for density 1: the integral of |r|^2 I - r r^T.
[[nodiscard]] auto polyhedron_inertia(const Polyhedron& p, const SpacePoint& about) -> Result<std::array<SpacePoint, 3>>;

}  // namespace nimblecas::geometry
