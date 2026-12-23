// Numerical integration of functions given as code.
// @author Olumuyiwa Oluwasanmi
//
// Every integrator returns its value with an error estimate, or refuses. The estimate compares two rules or
// two steps, corrects for agreement by accident, and has a safety factor; in one dimension it adds what a
// singularity still hides, from the rate at which the estimates or the terms fall next to it.
//
// It is an estimate, not a bound. It is made for functions that are smooth between the limits and the
// breakpoints, with at most algebraic or logarithmic singularities there. On such functions with known
// integrals it was measured to cover the true error (docs/reference/quadrature.md). It is NOT reliable for a
// kink, a jump or a singularity that is not at a breakpoint, or for a peak that falls between all points.

export module nimblecas.quadrature;

import std;
import nimblecas.core;

export namespace nimblecas {

using Integrand = std::function<double(double)>;

struct QuadratureOptions {
    double absolute = 1e-12;  // stop when the error is at most max(absolute, relative * |value|)
    double relative = 1e-10;
    std::size_t max_evaluations = 1'000'000;
    std::vector<double> breakpoints = {};  // interior points where the integrand is not smooth
};

struct QuadratureResult {
    double value;
    double error;  // an estimate of |value - integral|, see above
    std::size_t evaluations;
};

// Errors of every integrator below:
//   domain_error   a limit that is NaN, a negative or NaN tolerance, or tolerances that are both 0;
//                  an integrand value that is not finite
//   not_converged  the tolerance was not met within max_evaluations or within double precision,
//                  which is also what a divergent integral gives when it diverges like a power,
//                  x^p with p <= -1. One that diverges as slowly as 1 / (x log x) can pass at a
//                  tolerance near 1

// The integral from a to b by adaptive bisection with the Gauss-Kronrod pair of 10 and 21 points.
// Either limit may be infinite. A peak far from the finite limit, or from 0 when there is none, is
// easily missed on an infinite range: put a breakpoint at it. The integrand is never evaluated at a limit or a breakpoint.
[[nodiscard]] auto integrate_adaptive(const Integrand& f, double a, double b,
                                      const QuadratureOptions& options = {}) -> Result<QuadratureResult>;

// The integral over finite [a, b] by the double exponential (tanh-sinh) rule, for integrands that
// are analytic inside and have algebraic or logarithmic singularities at the ends. Breakpoints
// split the interval. The part closer to an end than the smallest double is in the error: x^p on
// [0, 1] has about 2^(-1022 (1 + p)) / (1 + p) there, too much for the default tolerance below
// p = -0.96. A singularity at an end other than 0 is limited by the spacing of doubles
// there, and is refused when that matters: use the next function.
[[nodiscard]] auto integrate_endpoint_singular(const Integrand& f, double a, double b,
                                               const QuadratureOptions& options = {})
    -> Result<QuadratureResult>;

// The same for f(x, x - a, b - x), whose distances are exact even where x rounds to an end. Write
// the singular factor with them: 1 / sqrt(1 - x) is 1 / sqrt(to_b). Breakpoints are not supported
// (domain_error).
using EndpointIntegrand = std::function<double(double x, double from_a, double to_b)>;
[[nodiscard]] auto integrate_endpoint_distances(const EndpointIntegrand& f, double a, double b,
                                                const QuadratureOptions& options = {})
    -> Result<QuadratureResult>;

// The Cauchy principal value of the integral of f(x) / (x - pole) over finite [a, b], with
// a < pole < b (domain_error otherwise).
[[nodiscard]] auto integrate_principal_value(const Integrand& f, double a, double b, double pole,
                                             const QuadratureOptions& options = {})
    -> Result<QuadratureResult>;

// The integral over a finite box in 2 to 15 dimensions by adaptive subdivision with the
// Genz-Malik rules of degree 5 and 7. The function has to be smooth in the whole box; at a kink or a jump the
// error can be far above the estimate. domain_error for another dimension, limits of different
// sizes or infinite limits, and for breakpoints.
using FieldIntegrand = std::function<double(std::span<const double>)>;
[[nodiscard]] auto integrate_box(const FieldIntegrand& f, std::span<const double> lower,
                                 std::span<const double> upper, const QuadratureOptions& options = {})
    -> Result<QuadratureResult>;

// The n-point Gauss rule for a weight function: exact for polynomials of degree up to 2n - 1.
struct GaussRule {
    std::vector<double> nodes;  // ascending
    std::vector<double> weights;
};
constexpr std::size_t kMaxGaussPoints = 1000;

// Each returns domain_error for n == 0 or n > kMaxGaussPoints, or a parameter outside its range.
// Weights below 1e-300 are returned as 0.
[[nodiscard]] auto gauss_legendre(std::size_t n) -> Result<GaussRule>;  // 1 on [-1, 1]
// (1 - x)^alpha (1 + x)^beta on [-1, 1], -1 < alpha, beta <= 50.
[[nodiscard]] auto gauss_jacobi(std::size_t n, double alpha, double beta) -> Result<GaussRule>;
// x^alpha exp(-x) on [0, inf), -1 < alpha <= 50.
[[nodiscard]] auto gauss_laguerre(std::size_t n, double alpha = 0.0) -> Result<GaussRule>;
[[nodiscard]] auto gauss_hermite(std::size_t n) -> Result<GaussRule>;  // exp(-x^2) on the real line

}  // namespace nimblecas
