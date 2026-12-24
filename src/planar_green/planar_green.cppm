// NimbleCAS Green functions of the Laplacian in the plane by conformal maps onto the unit disc.
// @author Olumuyiwa Oluwasanmi
//
// Convention: -Delta G(x, s) = delta(x - s), points as complex numbers. With w = f(x) and w' = f(s) in the disc:
//   u = 0 on the boundary:  G = -log|(w - w') / (1 - conj(w') w)| / (2 pi)
//   no source of flux:      N = -(log|w - w'| + log|1 - conj(w') w|) / (2 pi), with dN/dn = -|f'| / (2 pi) on the boundary, since the flux of the source
//                           has to leave somewhere: N gives the solution of a problem with du/dn = g up to a constant.
// Only the Laplacian keeps its form under such maps; for other operators see nimblecas.product_green, nimblecas.round_green and nimblecas.layer_potentials.
// Far out in a strip or a half strip, in units of its width, the points of the disc run together: digits are lost like exp(pi |x| / width).
// Sources: Nehari, Conformal Mapping, chapters 1 and 5; Driscoll and Trefethen, Schwarz-Christoffel Mapping, chapters 2 and 4.
//
// Errors: domain_error for points outside of the domain (more than 1e-12 outside of the disc after the map) or equal ones, and sizes that are not positive;
// the errors of a map of the caller.

export module nimblecas.planar_green;

import std;
import nimblecas.core;
import nimblecas.conformal_maps;

export namespace nimblecas::green {

using PlanePoint = std::complex<double>;
using PlaneMap = std::function<Result<PlanePoint>(PlanePoint)>;

// A map of a simply connected domain onto the unit disc, one to one, with its derivative and its inverse.
struct DiscMap {
    PlaneMap to_disc;
    PlaneMap slope;
    PlaneMap from_disc;
};
[[nodiscard]] auto disc_map(PlanePoint centre, double radius) -> Result<DiscMap>;
[[nodiscard]] auto half_plane_map() -> DiscMap;                     // Im z > 0
[[nodiscard]] auto strip_map(double width) -> Result<DiscMap>;       // 0 < Im z < width
[[nodiscard]] auto half_strip_map(double width) -> Result<DiscMap>;  // 0 < Re z < width, Im z > 0
[[nodiscard]] auto wedge_map(double opening) -> Result<DiscMap>;     // 0 < arg z < opening <= 2 pi
[[nodiscard]] auto sector_map(double opening, double radius) -> Result<DiscMap>;  // and |z| < radius
// The outside of a disc and of an ellipse around 0 with the half axes a along x and b along y, 0 <= b <= a: for b = 0 a slit. Infinity goes to 0, so that G stays
// bounded there.
[[nodiscard]] auto disc_outside_map(PlanePoint centre, double radius) -> Result<DiscMap>;
[[nodiscard]] auto ellipse_outside_map(double a, double b) -> Result<DiscMap>;
// The inside of a polygon, by the map of Schwarz and Christoffel; its accuracy() is that of the kernels.
[[nodiscard]] auto polygon_map(std::span<const PlanePoint> vertices) -> Result<DiscMap>;

[[nodiscard]] auto conformal_green(const DiscMap& map, PlanePoint x, PlanePoint s) -> Result<double>;
[[nodiscard]] auto conformal_neumann_green(const DiscMap& map, PlanePoint x, PlanePoint s) -> Result<double>;
// The regular part of G at its own source: log(radius) / (2 pi) with the conformal radius (1 - |w|^2) / |f'|. G(x, s) + log|x - s| / (2 pi) tends to it.
[[nodiscard]] auto conformal_radius(const DiscMap& map, PlanePoint s) -> Result<double>;
// -dG/dn at a point y of the boundary that is no corner.
[[nodiscard]] auto conformal_poisson_kernel(const DiscMap& map, PlanePoint x, PlanePoint y) -> Result<double>;
// The harmonic function with the values g on the boundary: the mean of g over the circle after a turn that brings x to the middle, by adaptive quadrature.
// `breaks` are points of the boundary where g jumps, not more than 50; corners are good ones too. not_converged when the tolerance is not reached, which for a polygon
// cannot be below the accuracy of its map.
[[nodiscard]] auto conformal_harmonic(const DiscMap& map, const std::function<double(PlanePoint)>& g, PlanePoint x, std::span<const PlanePoint> breaks = {}, double tolerance = 1e-10) -> Result<double>;
// The probability that a Brownian motion from x leaves through the part of the boundary from a counterclockwise to b: the harmonic function that is 1 there.
[[nodiscard]] auto harmonic_measure(const DiscMap& map, PlanePoint x, PlanePoint a, PlanePoint b) -> Result<double>;

}  // namespace nimblecas::green
