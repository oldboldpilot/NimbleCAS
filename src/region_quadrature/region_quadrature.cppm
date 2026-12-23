// Integrals over simplices of any dimension, balls, spheres and boxes without a bound.
// @author Olumuyiwa Oluwasanmi
//
// Tolerances and errors are those of nimblecas.quadrature; breakpoints are not supported (domain_error).

export module nimblecas.region_quadrature;

import std;
import nimblecas.core;
import nimblecas.quadrature;

export namespace nimblecas {

using RegionPoint = std::vector<double>;

// --- Simplices ---------------------------------------------------------------------------------------------

// The rule of Grundmann and Moeller for the simplex with dimension + 1 vertices: a polynomial of degree up to
// 2 order + 1 has the integral volume * sum of weight * value at the point with these barycentric coordinates. Some
// weights are negative; their absolute values add up to `magnification`, by which it can amplify rounding.
struct SimplexRule {
    std::vector<std::vector<double>> coordinates;  // each dimension + 1 positive numbers with the sum 1
    std::vector<double> weights;                   // with the sum 1
    double magnification = 1.0;
};
// domain_error unless 1 <= dimension <= 20 and 0 <= order <= 10; overflow above 2^20 points.
[[nodiscard]] auto simplex_rule(int dimension, int order) -> Result<SimplexRule>;

// k + 1 points in n >= k dimensions: a segment, a triangle in the plane or in space, a tetrahedron, ..
using IntegrationSimplex = std::vector<RegionPoint>;
[[nodiscard]] auto simplex_volume(const IntegrationSimplex& simplex) -> Result<double>;

// The integral over all simplices together, with respect to length, area or volume, by adaptive bisection of the
// longest edges. The integrand is never evaluated on a boundary, so it may be singular there; a singular point inside
// should be made a vertex. domain_error without simplices, for unequal numbers of points, or more than 10 dimensions.
[[nodiscard]] auto integrate_simplices(const FieldIntegrand& f, std::span<const IntegrationSimplex> simplices,
                                       const QuadratureOptions& options) -> Result<QuadratureResult>;

// --- Balls and spheres, in 1 to 10 dimensions ----------------------------------------------------------------
//
// By rules for the directions with more and more points: very accurate for functions that are smooth on each sphere, in
// few dimensions. Where they jump or have a kink, a tolerance below about 1e-3 is often refused (not_converged).

struct Ball {
    RegionPoint centre;
    double radius = 1.0;
};
// Over all points with |x - centre| <= radius, by integrals along rays, which may have a singularity at
// the centre. The error may be up to twice the tolerance.
[[nodiscard]] auto integrate_ball(const FieldIntegrand& f, const Ball& ball, const QuadratureOptions& options)
    -> Result<QuadratureResult>;
// Over the surface |x - centre| = radius, from 2 dimensions on.
[[nodiscard]] auto integrate_sphere(const FieldIntegrand& f, const Ball& ball, const QuadratureOptions& options)
    -> Result<QuadratureResult>;

// --- Boxes whose limits may be infinite, in 1 to 15 dimensions -------------------------------------------------

// domain_error unless each lower limit is below its upper one. A peak far from the finite limits, or from 0 where there
// are none, is easily missed.
[[nodiscard]] auto integrate_unbounded_box(const FieldIntegrand& f, std::span<const double> lower,
                                           std::span<const double> upper, const QuadratureOptions& options)
    -> Result<QuadratureResult>;

}  // namespace nimblecas
