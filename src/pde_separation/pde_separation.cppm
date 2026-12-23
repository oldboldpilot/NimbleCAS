// Separation of variables: the separated equations, Sturm-Liouville problems, and eigenfunction series on boxes,
// disks and balls.
// @author Olumuyiwa Oluwasanmi
//
// separate_variables is exact. The rest is numerical in double precision; each comment says what bounds or
// estimates the error. A truncated series is exact for data in the span of its modes only.
//
// Errors:
//   domain_error     arguments outside the range that is stated, or data that are not finite at a node
//   not_implemented  an equation that is not of the stated class, or an eigenfunction whose number of zeros
//                    contradicts its index
//   not_converged    a boundary function that the largest rule does not resolve

export module nimblecas.pde_separation;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.tensor_algebra;
import nimblecas.collocation;
import nimblecas.pde_analysis;

export namespace nimblecas {

// --- The method -----------------------------------------------------------------

// u = product of f_i(x_i). The ordinary equation for f_i is written with the unknown f in the variable x_i.
struct SeparatedEquations {
    std::vector<Pde> factors;             // in the order in which the variables separate
    std::vector<std::string> constants;  // of separation: k1, k2, .., one less than the variables
};
// Every solution set of the factors for common constants gives a solution. For a linear homogeneous equation,
// where after division by u and multiplication by 1/c for a coefficient c the terms split variable by variable.
// domain_error for one variable, or when F contains f or a name k1, k2, ..; not_implemented when no such split
// is found, which does not prove that there is none.
[[nodiscard]] auto separate_variables(const Pde& pde) -> Result<SeparatedEquations>;

// --- Sturm-Liouville problems ------------------------------------------------------

// -(p y')' + q y = lambda w y on [a, b] with left[0] y + left[1] p y' = 0 at a, and right at b in the same way.
// Regular: p and w are positive on [a, b], which is checked at 1001 points only.
struct SturmLiouville {
    Expr p = Expr::integer(1);
    Expr q = Expr::integer(0);
    Expr w = Expr::integer(1);
    std::string variable = "x";
    double a = 0.0;
    double b = 1.0;
    std::array<double, 2> left{1.0, 0.0};
    std::array<double, 2> right{1.0, 0.0};
};
struct SturmLiouvilleMode {
    double value = 0.0;
    double error = 0.0;         // the change of the value between the last two resolutions: an estimate
    SpectralSolution function;  // with integral w y^2 = 1, positive just inside a
};
// The `count` smallest eigenvalues, 1 <= count <= 40, in increasing order, by Chebyshev collocation. Mode k has
// exactly k zeros inside (a, b), as the theory demands, or the answer is refused.
[[nodiscard]] auto sturm_liouville_modes(const SturmLiouville& problem, std::size_t count) -> Result<std::vector<SturmLiouvilleMode>>;

// The k-th positive zero of J_nu, k >= 1: 0 <= nu <= 100 and k <= 1000. Relative error about 1e-14.
[[nodiscard]] auto bessel_j_zero(double nu, std::size_t k) -> Result<double>;

// --- Eigenfunction series --------------------------------------------------------------

enum class BoxEnd : std::uint8_t { dirichlet, neumann };
// The product of the intervals (0, length), one to three of them, with a condition at each end.
struct BoxDomain {
    std::vector<double> lengths;
    std::vector<std::array<BoxEnd, 2>> ends;
};
// |x| < radius in the plane, u = 0 on the circle.
struct DiskDomain {
    double radius = 1.0;
};
using SpatialDomain = std::variant<BoxDomain, DiskDomain>;

// An eigenfunction of -Delta, normalized in L^2. On a box index[i] counts from 0 the sine or cosine in x_i. On a
// disk the function is J_m(j_(m,k) r / R) times cos(m theta) or sin(m theta): m = index[0], k = index[1] + 1,
// index[2] = 1 for the sine.
struct EigenMode {
    std::array<std::size_t, 3> index{};
    double eigenvalue = 0.0;
    double coefficient = 0.0;
};
struct EigenSeries {
    SpatialDomain domain;
    std::vector<EigenMode> modes;
};
using SpatialFunction = std::function<double(std::span<const double> x)>;

// The coefficients of f for the modes with every index below n (2 n^2 - n functions on the disk), by Gauss
// quadrature. n <= 100 in one dimension and on the interval, 40 in two, 16 in three. The quadrature is
// accurate for f without features finer than the modes.
[[nodiscard]] auto expand_in_modes(const SpatialDomain& domain, const SpatialFunction& f, std::size_t n) -> Result<EigenSeries>;
[[nodiscard]] auto evaluate_modes(const EigenSeries& series, std::span<const double> x) -> Result<double>;

// The series at time t of u_t = D Delta u from this one: D, t >= 0.
[[nodiscard]] auto diffuse_modes(const EigenSeries& initial, double diffusivity, double t) -> Result<EigenSeries>;
// u_tt = c^2 Delta u from a displacement and a velocity over the same modes.
[[nodiscard]] auto oscillate_modes(const EigenSeries& displacement, const EigenSeries& velocity, double c, double t) -> Result<EigenSeries>;
// -Delta u + sigma u = f. domain_error when a mode with a coefficient above 1e-12 times the largest has
// eigenvalue + sigma = 0 to rounding; a smaller one is dropped, so the solution is the one orthogonal to it.
[[nodiscard]] auto solve_poisson_modes(const EigenSeries& f, double sigma = 0.0) -> Result<EigenSeries>;

// The harmonic function in |x| < R with the values g(theta) on the circle, at polar (r, theta), 0 <= r < R: the
// Fourier form of Poisson's integral. g is sampled at 64, 128, .. 65536 points until two values agree to 1e-12.
[[nodiscard]] auto disk_harmonic(const std::function<double(double)>& g, double radius, double r, double theta) -> Result<double>;
// The same in the ball for values g(cos theta) that depend on the polar angle only, as a series of Legendre
// polynomials; rules of 16, 32, .. 512 points.
[[nodiscard]] auto ball_harmonic(const std::function<double(double)>& g, double radius, double r, double cos_theta) -> Result<double>;

}  // namespace nimblecas
