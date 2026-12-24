// Spectral and pseudospectral methods: nodes, differentiation, boundary value and eigenvalue
// problems, time stepping, and bases on the disk and the sphere.
// @author Olumuyiwa Oluwasanmi
//
// Everything is double precision. Accuracy is that of the method: a result is the solution of the
// discretized problem, and it approximates the continuous one only as far as the basis resolves it.
// Where that can be judged from the decay of coefficients, the adaptive functions do so, and that
// judgement is a heuristic (see fit_chebyshev).
//
// Errors: domain_error for sizes out of range, mismatched lengths, repeated nodes, non-finite
// input or a non-finite value of a supplied function; division_by_zero for a singular system, that
// is one whose solution rounding errors could change by about a hundredth or more;
// overflow when a result is not finite; not_converged when an adaptive limit is reached.

export module nimblecas.collocation;

import std;
import nimblecas.core;
import nimblecas.quadrature;
import nimblecas.dense_matrix;

export namespace nimblecas {

// The most points of one-dimensional dense matrices.
constexpr std::size_t kMaxCollocationPoints = 1000;

// --- Nodes, weights and polynomials -------------------------------------------

enum class NodeType : std::uint8_t { gauss, radau_left, radau_right, lobatto };

// n nodes and weights for (1 - x)^alpha (1 + x)^beta on [-1, 1]; Chebyshev is (-1/2, -1/2),
// Legendre (0, 0) and Gegenbauer C^lambda (lambda - 1/2 twice). The rule is exact to degree
// 2n-1 (gauss), 2n-2 (radau) or 2n-3 (lobatto, n >= 2). -1 < alpha, beta <= 50.
[[nodiscard]] auto jacobi_rule(std::size_t n, double alpha, double beta, NodeType type = NodeType::gauss)
    -> Result<GaussRule>;
// x^alpha exp(-x) on [0, inf), gauss or radau_left (which includes 0). For Hermite nodes use
// gauss_hermite of nimblecas.quadrature.
[[nodiscard]] auto laguerre_rule(std::size_t n, double alpha, NodeType type = NodeType::gauss)
    -> Result<GaussRule>;

enum class Family : std::uint8_t { chebyshev, legendre, gegenbauer, jacobi, hermite, laguerre };
// A family of orthogonal polynomials in the standard normalization of DLMF 18.3: T_n, P_n,
// C_n^(alpha) (alpha > -1/2, not 0), P_n^(alpha, beta), H_n, L_n^(alpha).
struct Basis {
    Family family = Family::chebyshev;
    double alpha = 0.0;
    double beta = 0.0;
};

// The derivative of the given order of p_0 .. p_{n-1} at x. Order above 16, or n above
// kMaxCollocationPoints (1000), is domain_error.
[[nodiscard]] auto basis_values(const Basis& basis, std::size_t n, double x, std::size_t order = 0)
    -> Result<std::vector<double>>;
// sum c_k p_k(x), or its derivative.
[[nodiscard]] auto series_value(const Basis& basis, std::span<const double> coefficients, double x,
                                std::size_t order = 0) -> Result<double>;
// Coefficients from values at the nodes of the matching rule, by discrete orthogonality: the
// inverse of series_value at those nodes.
[[nodiscard]] auto to_coefficients(const Basis& basis, const GaussRule& rule, std::span<const double> values)
    -> Result<std::vector<double>>;

// --- Interpolation and differentiation ------------------------------------------

// The barycentric weights of distinct nodes, scaled to largest modulus 1. overflow if one is then
// below the smallest normal double, as for nodes at very different distances.
[[nodiscard]] auto barycentric_weights(std::span<const double> nodes) -> Result<std::vector<double>>;
// The derivative of the given order (0 for the value) at x of the polynomial through the data.
// inexact where rounding of the data could change the answer by more than a thousandth of it and of
// the data, as between clustered nodes and one far away; overflow where its terms are too large.
[[nodiscard]] auto interpolate(std::span<const double> nodes, std::span<const double> values, double x,
                               std::size_t order = 0) -> Result<double>;

// The weight in f = w p: none, exp(-x^2 / 2) for Hermite functions, exp(-x / 2) for Laguerre.
enum class Weight : std::uint8_t { none, hermite, laguerre };
// The matrix that takes values of w p at the nodes to values of its derivative of the given order,
// exact for polynomials p of degree below the number of nodes (Welfert's recursion). Its rounding
// error grows like n^(2 order) at Chebyshev nodes. Order above 16 is domain_error.
[[nodiscard]] auto differentiation_matrix(std::span<const double> nodes, std::size_t order = 1,
                                          Weight weight = Weight::none) -> Result<DenseMatrix>;
// The matrix that takes values at the nodes to the integral of the interpolant from `lower` to
// each node.
[[nodiscard]] auto integration_matrix(std::span<const double> nodes, double lower)
    -> Result<DenseMatrix>;

// Differentiation at x_j = 2 pi j / n, exact for trigonometric polynomials of degree below n/2.
// Order 1 with an even n is fourier_differentiation_matrix of nimblecas.spectral.
[[nodiscard]] auto fourier_derivative_matrix(std::size_t n, std::size_t order = 1) -> Result<DenseMatrix>;
// Differentiation of the sinc interpolant at x_j = (j - (n-1)/2) h; order at most 8.
[[nodiscard]] auto sinc_derivative_matrix(std::size_t n, double h, std::size_t order = 1) -> Result<DenseMatrix>;

// Rational Chebyshev functions (Boyd): the Chebyshev points t mapped to x = scale t / sqrt(1-t^2)
// on the line, or x = scale (1+t) / (1-t) on the half line, with the differentiation matrix in x.
enum class RationalDomain : std::uint8_t { line, half_line };
struct RationalGrid {
    std::vector<double> nodes;
    DenseMatrix derivative;
};
// Exact for functions that are polynomials in t; order at most 8.
[[nodiscard]] auto rational_chebyshev(std::size_t n, double scale, std::size_t order, RationalDomain domain)
    -> Result<RationalGrid>;

// --- Chebyshev series ------------------------------------------------------------

struct ChebyshevSeries {
    double a = -1.0;
    double b = 1.0;
    std::vector<double> coefficients;
};
[[nodiscard]] auto evaluate_series(const ChebyshevSeries& series, double x) -> Result<double>;
// Adaptive degree, a heuristic like Chebfun's but simpler: interpolate at 17, 33, ... 4097
// Chebyshev points until the last eighth (at least 3) of the coefficients is below tolerance times
// the largest, then drop the tail below that level. A function with features finer than the
// sampling (a narrow spike between points, an alias) can be accepted and be wrong.
[[nodiscard]] auto fit_chebyshev(const std::function<double(double)>& f, double a, double b,
                                 double tolerance = 1e-13) -> Result<ChebyshevSeries>;

// --- Linear boundary value and eigenvalue problems -----------------------------------

using Coefficient = std::function<ComplexDouble(double)>;
// sum_k coefficient[k](x) u^(k)(x). An empty function is zero.
using DifferentialOperator = std::vector<Coefficient>;
// sum_k (left[k] u^(k)(a) + right[k] u^(k)(b)) = value.
struct LinearCondition {
    std::vector<ComplexDouble> left;
    std::vector<ComplexDouble> right;
    ComplexDouble value = {};
};
struct BoundaryValueProblem {
    DifferentialOperator op;  // its length - 1 is the order m
    Coefficient rhs;
    std::vector<LinearCondition> conditions;  // exactly m of them
    double a = -1.0;
    double b = 1.0;
};
// A solution as a Chebyshev series on [a, b].
struct SpectralSolution {
    double a = -1.0;
    double b = 1.0;
    ComplexVector coefficients;
};
[[nodiscard]] auto evaluate_solution(const SpectralSolution& u, double x, std::size_t order = 0)
    -> Result<ComplexDouble>;

// Rectangular collocation (Driscoll and Hale) with n coefficients: the equation at n - m
// Chebyshev points and the m conditions.
[[nodiscard]] auto solve_collocation(const BoundaryValueProblem& problem, std::size_t n) -> Result<SpectralSolution>;
// n = 17, 33, ... 513 until the coefficients of the solution have decayed as in fit_chebyshev. Close to
// a problem without a unique solution the next n must also give the same to 1e-3.
[[nodiscard]] auto solve_adaptive(const BoundaryValueProblem& problem, double tolerance = 1e-11)
    -> Result<SpectralSolution>;

// The spectral methods that work with expansion coefficients.
enum class Method : std::uint8_t {
    tau,             // Chebyshev coefficients, the residual's first n - m Chebyshev coefficients zero
    galerkin,        // trial functions satisfying the homogeneous conditions, tested with themselves
    petrov_galerkin  // the same trial functions, tested with Legendre polynomials
};
// Inner products by 2n + 16 Gauss points.
[[nodiscard]] auto solve_weighted_residual(const BoundaryValueProblem& problem, std::size_t n, Method method)
    -> Result<SpectralSolution>;

// Olver and Townsend: coefficients in C^(m) bases, where differentiation and conversion are
// banded. The variable coefficients are fitted by fit_chebyshev (real and imaginary parts).
struct UltrasphericalSystem {
    DenseMatrix matrix;  // the conditions first, then the banded operator
    ComplexVector rhs;
    std::size_t upper_bandwidth = 0;  // of the rows below the conditions
    std::size_t lower_bandwidth = 0;
};
[[nodiscard]] auto ultraspherical_system(const BoundaryValueProblem& problem, std::size_t n)
    -> Result<UltrasphericalSystem>;
// Solves it, with dense LU.
[[nodiscard]] auto solve_ultraspherical(const BoundaryValueProblem& problem, std::size_t n)
    -> Result<SpectralSolution>;

struct CollocationMode {
    ComplexDouble value;
    SpectralSolution function;
    double residual;  // of the discrete pencil, relative to its norms
};
// L u = lambda M u with the conditions homogeneous (their values are ignored), by rectangular
// collocation on the functions that satisfy them; by increasing |lambda|, all n - m of them. Only
// those of smallest modulus resolve the continuous problem: compare two n. M's order must not
// exceed L's. division_by_zero if the elimination of the discrete M meets a zero pivot; an M that is
// singular only up to rounding gives some very large eigenvalues instead.
[[nodiscard]] auto collocation_eigenvalues(const DifferentialOperator& l, const DifferentialOperator& m,
                                           std::span<const LinearCondition> conditions, double a, double b,
                                           std::size_t n) -> Result<std::vector<CollocationMode>>;

// --- Periodic problems -------------------------------------------------------------
// Fourier coefficients are in the order of fft of nimblecas.fft divided by n: u_j = sum_k
// c_k exp(i k x_j) with k = 0, 1, .., -2, -1.

enum class Dealias : std::uint8_t { none, three_halves, two_thirds };
// The coefficients of the product u v. With three_halves (padding) or two_thirds (truncation)
// the retained modes are free of aliasing; the Nyquist mode of an even n is set to zero.
[[nodiscard]] auto dealiased_product(std::span<const ComplexDouble> u, std::span<const ComplexDouble> v,
                                     Dealias rule) -> Result<ComplexVector>;

// phi_1(z) = (e^z - 1)/z, phi_2 = (phi_1 - 1)/z, phi_3 = (phi_2 - 1/2)/z, by series for |z| < 1.
[[nodiscard]] auto phi_functions(ComplexDouble z) -> Result<std::array<ComplexDouble, 3>>;

// u_t = L u + N(u) in coefficient space: linear[k] is the multiplier of mode k.
using Nonlinearity = std::function<ComplexVector(std::span<const ComplexDouble>)>;
enum class TimeScheme : std::uint8_t { integrating_factor_rk4, etdrk4 };
// `steps` steps of size dt. An empty N is zero.
[[nodiscard]] auto integrate_stiff(std::span<const ComplexDouble> linear, const Nonlinearity& nonlinear,
                                   std::span<const ComplexDouble> initial, double dt, std::size_t steps,
                                   TimeScheme scheme = TimeScheme::etdrk4) -> Result<ComplexVector>;

// --- Tensor products -----------------------------------------------------------------

// Applies d along one axis of an array of the given shape, the last index fastest.
[[nodiscard]] auto apply_along_axis(const DenseMatrix& d, std::span<const ComplexDouble> values,
                                    std::span<const std::size_t> shape, std::size_t axis)
    -> Result<ComplexVector>;

struct BoxSolution {
    std::vector<double> nodes;  // the Chebyshev-Lobatto points of one axis, ascending
    std::vector<double> values;  // n^dimension values, the last index fastest
};
// -laplacian u + sigma u = f on [-1, 1]^d, d = 2 or 3, u = 0 on the boundary, n points per axis
// (4 to 40 in 3 dimensions, to 200 in 2), by collocation and diagonalization of the 1-D operator.
[[nodiscard]] auto helmholtz_box(std::size_t dimension, std::size_t n, double sigma,
                                 const std::function<double(std::span<const double>)>& f) -> Result<BoxSolution>;

// --- Sphere and disk -------------------------------------------------------------------

// A grid for functions of degree at most `degree`: Gauss points in cos(theta) (sphere) or in r^2
// (disk), equally spaced angles phi_j = 2 pi j / count.
struct PolarGrid {
    std::vector<double> radial;   // theta on the sphere, r on the disk
    std::vector<double> weights;  // of the radial points
    std::size_t angles = 0;
};
[[nodiscard]] auto sphere_grid(std::size_t degree) -> Result<PolarGrid>;
[[nodiscard]] auto disk_grid(std::size_t degree) -> Result<PolarGrid>;

// Coefficients of the orthonormal spherical harmonics Y_l^m, l <= degree, at index l(l+1) + m,
// from values row by row (radial index, then angle) on sphere_grid(degree); and back at a point.
// degree <= 100.
[[nodiscard]] auto sphere_analysis(std::size_t degree, std::span<const ComplexDouble> values)
    -> Result<ComplexVector>;
[[nodiscard]] auto sphere_synthesis(std::span<const ComplexDouble> coefficients, double theta, double phi)
    -> Result<ComplexDouble>;

// Zernike polynomials R_l^{|m|}(r) exp(i m phi), l <= degree, l - |m| even, ordered by l and then
// m = -l, -l+2, .., l; not normalized (R(1) = 1). degree <= 60.
[[nodiscard]] auto disk_analysis(std::size_t degree, std::span<const ComplexDouble> values)
    -> Result<ComplexVector>;
[[nodiscard]] auto disk_synthesis(std::span<const ComplexDouble> coefficients, double r, double phi)
    -> Result<ComplexDouble>;

// --- Spectral elements ---------------------------------------------------------------------

// -(p u')' + q u = f. At each end u = value (dirichlet) or p du/dn + robin u = value.
struct EndCondition {
    bool dirichlet = true;
    double value = 0.0;
    double robin = 0.0;
};
struct ElementSolution {
    std::vector<double> mesh;
    std::vector<std::vector<double>> nodes;   // the Gauss-Lobatto points of each element
    std::vector<std::vector<double>> values;
};
// Continuous elements with their own degrees (1 to 40): h- and p-refinement.
[[nodiscard]] auto spectral_elements(const std::function<double(double)>& p, const std::function<double(double)>& q,
                                     const std::function<double(double)>& f, std::span<const double> mesh,
                                     std::span<const std::size_t> degrees, EndCondition left, EndCondition right)
    -> Result<ElementSolution>;
[[nodiscard]] auto evaluate_elements(const ElementSolution& u, double x) -> Result<double>;

// --- Filtering and reconstruction at jumps ------------------------------------------------

// c_k times exp(-strength (k/(n-1))^order), k the index: for Legendre or Chebyshev coefficients.
[[nodiscard]] auto exponential_filter(std::span<const double> coefficients, double order,
                                      double strength = 36.0) -> Result<std::vector<double>>;
// Gottlieb and Shu: on a smooth piece [a, b], re-expand a slowly converging approximation in
// Gegenbauer polynomials C^lambda up to degree m and evaluate at x. lambda and m should grow
// with the resolution of the data (both about N (b - a) / 8); 0 < lambda <= 50. The integrals are
// taken by 250, 500 and 1000 points until two agree, else not_converged.
[[nodiscard]] auto gegenbauer_reconstruct(const std::function<double(double)>& approximation, double a,
                                          double b, double lambda, std::size_t m, double x) -> Result<double>;

}  // namespace nimblecas
