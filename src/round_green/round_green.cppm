// NimbleCAS Green functions on round domains: disc, ball, their outsides, annulus and shell, wedge, cylinder, the surface of a sphere, clamped plates.
// @author Olumuyiwa Oluwasanmi
//
// Convention: (-Delta + sigma) G(x, s) = delta(x - s) with the conditions of the domain in x, and G = 0 at infinity; waves are outgoing for
// exp(-i w t), with sigma = -k^2. For the clamped plates Delta^2 G = delta.
//
// Method: the kernel in all of space plus the reflection at the boundary as a series over angular numbers (nimblecas.singular_green), whose terms fall like
// (|x| |s| / R^2)^l, or like the inverse outside; next to the boundary it takes many terms. For sigma = 0 there are closed forms for the ball and its outside.
// The wedge is a sum of images and an integral for what its edge scatters. Sources: Sommerfeld, Partial Differential Equations in Physics, section 23
// (image in the sphere) and Math. Ann. 47 (1896) 317 (half plane); Carslaw, Proc. London Math. Soc. 18 (1920) 291 (wedge); Boggio, Rend. Circ. Mat. Palermo 20
// (1905) 97 (clamped balls); Weideman and Trefethen, Math. Comp. 76 (2007) 1341 (inverse Laplace transforms).
//
// Errors: domain_error for sizes that do not agree, points outside, x = s, and sigma at an eigenvalue; not_converged for more than 3000 angular numbers;
// not_implemented where a statement says so, for |sigma|^(1/2) times the size of the domain above 100000, and where the functions of Bessel lose their digits.

export module nimblecas.round_green;

import std;
import nimblecas.core;
import nimblecas.product_green;

export namespace nimblecas::green {

// ---- Balls and shells ------------------------------------------------------------------------------------------------------------------------

// inner < |x| < outer in 2 to 20 dimensions; inner = 0 is a ball, outer = infinity the outside.
struct RoundDomain {
    int dimension = 2;
    double inner = 0.0;
    double outer = std::numeric_limits<double>::infinity();
    DomainEnd at_inner;
    DomainEnd at_outer;
};
// For sigma = 0 with du/dn = 0 on all of the boundary of a bounded domain: the generalized function, -Delta G = delta(x - s) - 1 / volume with the mean 0.
// Outside of a disc for sigma = 0 it is the bounded one, which with du/dn = 0 does not exist (domain_error).
[[nodiscard]] auto round_green(const RoundDomain& domain, std::complex<double> sigma, std::span<const double> x, std::span<const double> s) -> Result<std::complex<double>>;
// The kernel that carries boundary data at y to x: -dG/dn for the kind value, G for the others.
[[nodiscard]] auto round_poisson_kernel(const RoundDomain& domain, std::complex<double> sigma, std::span<const double> x, std::span<const double> y) -> Result<std::complex<double>>;
// d/dt - Delta, from round_green for 24 values of sigma on a parabola in the complex plane: with an absolute error of about 1e-10 of the kernel in all
// of space at its maximum. For a generalized function too: there it keeps the constant.
[[nodiscard]] auto round_heat_kernel(const RoundDomain& domain, double t, std::span<const double> x, std::span<const double> s) -> Result<double>;

// Delta^2 with u = du/dn = 0, for |x| < radius and for the half space where the last coordinate is above 0, in 2 to 20 dimensions. It is positive.
[[nodiscard]] auto clamped_ball_green(double radius, std::span<const double> x, std::span<const double> s) -> Result<double>;
[[nodiscard]] auto clamped_half_space_green(std::span<const double> x, std::span<const double> s) -> Result<double>;

// ---- Wedge ---------------------------------------------------------------------------------------------------------------------------------------

// r > 0 and 0 < angle < opening in the plane, 0 < opening <= 2 pi (a screen), times a line for a point with a height. Ends of the kinds value and slope.
struct Wedge {
    double opening = std::numbers::pi / 2.0;
    EndCondition first = EndCondition::value;   // at the angle 0
    EndCondition second = EndCondition::value;  // at the opening
};
struct WedgePoint {
    double r = 1.0;
    double angle = 0.0;
};
// In two dimensions without a height, in three with the difference of the heights. For sigma = 0 in the plane with du/dn = 0 on both sides a constant is left open.
[[nodiscard]] auto wedge_green(const Wedge& wedge, std::complex<double> sigma, const WedgePoint& x, const WedgePoint& s, std::optional<double> height = std::nullopt) -> Result<std::complex<double>>;
[[nodiscard]] auto wedge_heat_kernel(const Wedge& wedge, double t, const WedgePoint& x, const WedgePoint& s) -> Result<double>;

// ---- Cylinder and sphere ------------------------------------------------------------------------------------------------------------------------------

// A disc, annulus or the outside of a disc times a factor for the third coordinate: a line, a half line, an interval or a circle, without films on that
// factor. For an unbounded one the integral over its wave numbers takes some hundred series, and thousands for waves, sigma = -k^2, where a disc guides about k radius / 3
// of them for each angular number: not_converged when they are not resolved, as next to the cutoff of one of them. For a bounded one
// not_converged when the wave number k = sqrt(-sigma) needs more than about a million terms: k^2 length radius / pi in the order of 1e6.
[[nodiscard]] auto cylinder_green(const RoundDomain& section, const DomainFactor& height, std::complex<double> sigma, std::span<const double> x, std::span<const double> s) -> Result<std::complex<double>>;

// -Laplace-Beltrami + sigma on the sphere of a radius, for two points on it at an angle in (0, pi]: -P(-cos angle) / (4 sin(nu pi)) with the function of
// Legendre of the degree nu, nu (nu + 1) = -sigma radius^2. For sigma = 0 the generalized one with the mean 0. Eigenvalues: whole nu.
[[nodiscard]] auto sphere_surface_green(double radius, std::complex<double> sigma, double angle) -> Result<std::complex<double>>;

}  // namespace nimblecas::green
