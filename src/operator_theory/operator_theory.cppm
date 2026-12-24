// Operator theory: generation of semigroups, resolvents and spectra of standard operators, product
// formulae, fractional powers, cosine families, Fredholm index, numerical range, functional calculus.
// @author Olumuyiwa Oluwasanmi
//
// Three kinds of answer, kept apart:
//   exact       functions of Matrix and of rational polynomials. A `true` or a number is a theorem
//               about the given operator, because every hypothesis was checked in Q.
//   catalogue   standard_operator() states known theorems about named differential operators;
//               verify_standard_operator() proves the formulas in an entry by substitution.
//   numerical   functions of ZMatrix (double precision). They are evidence and prove nothing. An
//               `error_bound` bounds the truncation of a formula; rounding is not in it.
//
// The semigroup of a matrix, its resolvent and dissipativity in the 2-norm are in nimblecas.semigroup.

export module nimblecas.operator_theory;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.matrix_functions;
import nimblecas.tensor_algebra.zero;

export namespace nimblecas {

// --- Generation of semigroups by matrices: exact -------------------------------

enum class OperatorNorm : std::uint8_t { one, two, infinity };

// The logarithmic norm mu(A) = lim (|I + hA| - 1) / h, h -> 0+: the least w with |exp(tA)| <= exp(wt)
// for all t >= 0. not_implemented for the 2-norm, where it is irrational in general: use
// is_quasi_contraction_generator. domain_error unless A is square and not empty.
[[nodiscard]] auto logarithmic_norm(const Matrix& a, OperatorNorm norm) -> Result<Rational>;

// Lumer and Phillips: is |exp(tA)| <= exp(omega t) for all t >= 0? It holds exactly when A - omega is
// dissipative in that norm; the range condition holds in finite dimension, where a dissipative
// lambda - A is injective and so onto.
[[nodiscard]] auto is_quasi_contraction_generator(const Matrix& a, const Rational& omega, OperatorNorm norm)
    -> Result<bool>;

// (lambda - omega)^n |R(lambda, A)^n|, lambda > omega, n >= 1. Hille and Yosida: |exp(tA)| <= M exp(omega t)
// for all t >= 0 exactly when this is at most M for ALL such lambda and n. A value above M therefore
// refutes the bound; values below it are evidence only. not_implemented for the 2-norm; domain_error if
// lambda <= omega or lambda is an eigenvalue.
[[nodiscard]] auto hille_yosida_constant(const Matrix& a, const Rational& omega, const Rational& lambda, std::int64_t n,
                                         OperatorNorm norm) -> Result<Rational>;

// Yosida's approximation lambda A R(lambda, A) = lambda^2 R(lambda, A) - lambda, lambda > 0. It tends to A as
// lambda grows, with the error A^2 R(lambda, A).
[[nodiscard]] auto yosida_approximation(const Matrix& a, const Rational& lambda) -> Result<Matrix>;

// Hille's exponential formula (I - (t/n) A)^-n, which tends to exp(tA): the implicit Euler method.
// domain_error for t < 0, n < 1, or n/t an eigenvalue.
[[nodiscard]] auto exponential_formula(const Matrix& a, const Rational& t, std::int64_t n) -> Result<Matrix>;

// |R(lambda, A) - R(lambda, B)|: the quantity that has to vanish in the theorem of Trotter and Kato.
[[nodiscard]] auto resolvent_gap(const Matrix& a, const Matrix& b, const Rational& lambda, OperatorNorm norm)
    -> Result<Rational>;

// --- Normal operators given by a symbol: exact -----------------------------------

// The operator of multiplication by a(k) = re(k) + i im(k) on L^2 of the domain: a diagonal operator on
// sequences (naturals 0, 1, .. or integers), or a differential operator with constant coefficients on the
// real line after a Fourier transform (reals).
enum class SymbolDomain : std::uint8_t { naturals, integers, reals };
struct OperatorSymbol {
    RationalPoly re;
    RationalPoly im;
};
// The symbol of sum_j c_j d^j/dx^j on the line: d/dx becomes i k.
[[nodiscard]] auto symbol_of_operator(const RationalPoly& coefficients) -> Result<OperatorSymbol>;

// Which families the operator generates. The hypotheses of the theorems for normal operators are
// conditions on the values of a, decided here in Q, so each verdict is proved.
struct GenerationReport {
    bool generates = false;     // a C0-semigroup: re is bounded above
    bool contraction = false;   // re <= 0 everywhere
    bool group = false;         // a C0-group: re is bounded
    bool analytic = false;      // the values lie in a sector |arg(omega - a)| <= c < pi/2
    bool cosine = false;        // a cosine family: the values lie inside a parabola
    bool bounded = false;       // the operator is bounded
    bool self_adjoint = false;
    bool skew_adjoint = false;  // then the group is unitary (Stone)
    bool compact_resolvent = false;
};
// not_implemented when the real roots of re cannot be separated within the limits of nimblecas.roots.
[[nodiscard]] auto classify_symbol(const OperatorSymbol& symbol, SymbolDomain domain) -> Result<GenerationReport>;

// --- Standard differential operators: the catalogue --------------------------------

enum class StandardOperator : std::uint8_t {
    laplacian_dirichlet,           // u'' on (0, L), u(0) = u(L) = 0
    laplacian_neumann,             // u'' on (0, L), u'(0) = u'(L) = 0
    laplacian_mixed,               // u'' on (0, L), u(0) = u'(L) = 0
    laplacian_periodic,            // u'' on the circle of length L
    laplacian_line,                // u'' on the line
    laplacian_half_line_dirichlet, // u'' on (0, oo), u(0) = 0
    laplacian_half_line_neumann,   // u'' on (0, oo), u'(0) = 0
    oscillator,                    // u'' - x^2 u on the line
    backward_heat,                 // -u'' on the line
    derivative_line,               // u' on the line
    derivative_periodic,           // u' on the circle of length L
    derivative_interval,           // u' on (0, L), u(L) = 0
    derivative_half_line,          // u' on (0, oo)
    absorbing_half_line,           // -u' on (0, oo), u(0) = 0
};
enum class SpectrumShape : std::uint8_t {
    eigenvalues,       // only the eigenvalues in the entry
    negative_axis,     // (-oo, 0], continuous spectrum
    positive_axis,     // [0, oo), continuous spectrum
    imaginary_axis,    // continuous spectrum
    left_half_plane,   // Re <= 0
    empty,
};
struct BoundaryPoint {
    bool right_end = false;  // at x = L, otherwise at x = 0
    int order = 0;           // the derivative that vanishes there
};
// All on L^2. Expressions use x, y (positions), L (length > 0), n (index), t (time) and, in the
// resolvent, lambda for operators of order 1 and mu = sqrt(lambda), Re mu > 0, for those of order 2.
struct OperatorFacts {
    std::array<Expr, 3> coefficients = {Expr::integer(0), Expr::integer(0), Expr::integer(0)};  // of u, u', u''
    std::vector<BoundaryPoint> conditions;
    bool periodic = false;
    SpectrumShape spectrum = SpectrumShape::empty;
    std::optional<Expr> eigenvalue;       // in n
    bool imaginary_eigenvalue = false;    // the eigenvalue is i times that, with the function phi_0 + i phi_1
    std::int64_t first_index = 0;         // n = first_index, first_index + 1, ..; all integers when imaginary
    std::vector<Expr> eigenfunctions;     // in x and n, not normalized
    // R(lambda) f (x) = integral G(x, y) f(y) dy: G for x < y and for x > y.
    std::optional<std::pair<Expr, Expr>> resolvent_kernel;
    std::optional<Expr> semigroup_kernel; // exp(tA) f (x) = integral K(t, x, y) f(y) dy, t > 0
    GenerationReport generation;          // compact_resolvent and the adjointness included
    std::optional<Expr> growth_bound;     // absent: -oo for a nilpotent semigroup, or no semigroup
};
[[nodiscard]] auto standard_operator(StandardOperator which) -> Result<OperatorFacts>;

// Substitutes the formulas of an entry: the eigenfunctions in their equation, for every n, and in the
// boundary conditions, for the first four n; the resolvent kernel in (lambda - A) G = delta, with
// continuity, the jump at x = y and the boundary conditions; the semigroup kernel in its equation.
// `yes` proves these identities. The spectrum, decay at infinity and completeness are not checked here.
[[nodiscard]] auto verify_standard_operator(StandardOperator which) -> Result<Proof>;

// --- Fredholm operators: exact ------------------------------------------------------

// `kernel`, `cokernel` and `index` = kernel - cokernel are meaningful only when `fredholm`.
struct FredholmData {
    bool fredholm = false;
    std::int64_t kernel = 0;
    std::int64_t cokernel = 0;
    std::int64_t index = 0;
};
[[nodiscard]] auto fredholm_data(const Matrix& a) -> FredholmData;
// The Toeplitz operator on the Hardy space of the circle with the symbol sum_j c_j z^(lowest + j), with c the
// coefficients of p. It is Fredholm exactly when the symbol has no zero on the circle; the index is minus the
// winding number (Gohberg and Krein), and the kernel or the cokernel is 0 (Coburn). |lowest| <= 1e6.
[[nodiscard]] auto toeplitz_fredholm(const RationalPoly& p, std::int64_t lowest) -> Result<FredholmData>;

// --- Compact integral operators: numerical --------------------------------------------

using IntegralKernel = std::function<double(double, double)>;
struct NumericalValue {
    double value = 0.0;
    double change = 0.0;  // the difference from half the number of nodes: evidence of the error
};
// det(1 - z K) for K f(x) = integral_a^b k(x, y) f(y) dy, by a Gauss rule of n nodes, 2 <= n <= 200 (Bornemann).
// It converges fast only for a kernel that is smooth on the whole square.
[[nodiscard]] auto fredholm_determinant(const IntegralKernel& kernel, double a, double b, double z, std::size_t n)
    -> Result<NumericalValue>;
// The eigenvalues of the discretized operator, largest modulus first. Only the leading ones approximate
// eigenvalues of K.
[[nodiscard]] auto integral_operator_eigenvalues(const IntegralKernel& kernel, double a, double b, std::size_t n)
    -> Result<std::vector<std::complex<double>>>;

// --- Product formulae: numerical --------------------------------------------------------

struct ProductFormula {
    ZMatrix value;
    double error_bound = 0.0;  // on the 1-norm of the error, proved for exact arithmetic
    int order = 0;             // the error is O(n^-order) for bounded operators
};
// (exp(tA/n) exp(tB/n))^n, error at most t^2/(2n) |[A, B]| exp(t(|A| + |B|)). t >= 0, 1 <= n <= 1e6 in all of
// these; overflow when a factor or the bound leaves double.
[[nodiscard]] auto lie_trotter_product(const ZMatrix& a, const ZMatrix& b, double t, std::int64_t n) -> Result<ProductFormula>;
// (exp(tA/2n) exp(tB/n) exp(tA/2n))^n, with an error of order n^-2.
[[nodiscard]] auto strang_product(const ZMatrix& a, const ZMatrix& b, double t, std::int64_t n) -> Result<ProductFormula>;
// Chernoff: F(t/n)^n. It tends to exp(tA) when F(0) = 1, |F(h)^k| stays bounded for kh <= t, and
// (F(h) - 1)/h tends to A. chernoff_defect gives |(F(h) - 1)/h - A| for one h.
using OperatorFamily = std::function<Result<ZMatrix>(double)>;
[[nodiscard]] auto chernoff_product(const OperatorFamily& f, double t, std::int64_t n) -> Result<ZMatrix>;
[[nodiscard]] auto chernoff_defect(const OperatorFamily& f, const ZMatrix& a, double h) -> Result<double>;
// t |E| exp(t (mu(A) + |E|)), mu the logarithmic 1-norm: a bound on |exp(t(A + E)) - exp(tA)|, t >= 0.
[[nodiscard]] auto semigroup_perturbation_bound(const ZMatrix& a, const ZMatrix& e, double t) -> Result<double>;

// --- Functions of an operator: numerical ---------------------------------------------------

// A^alpha, the principal power, for finite real |alpha| <= 64. domain_error for an eigenvalue on (-oo, 0], as
// for principal_log.
[[nodiscard]] auto fractional_power(const ZMatrix& a, double alpha) -> Result<ZMatrix>;
// exp(-t A^alpha), 0 < alpha <= 1, t >= 0: the subordinated semigroup of Bochner.
[[nodiscard]] auto subordinate_semigroup(const ZMatrix& a, double alpha, double t) -> Result<ZMatrix>;

// The solution operators of u'' = A u: u(t) = cosine u(0) + sine u'(0).
struct CosineFamily {
    ZMatrix cosine;
    ZMatrix sine;
};
// overflow when exp(|t| sqrt|A|) leaves double. A has at most 256 rows.
[[nodiscard]] auto cosine_family(const ZMatrix& a, double t) -> Result<CosineFamily>;

// f(A) = 1/(2 pi i) integral f(z) R(z, A) dz over a circle around the spectrum, or around a part of it, by the
// trapezoidal rule with n nodes, 4 <= n <= 4096. f has to be analytic in the disc. domain_error when an
// eigenvalue is closer to the circle than 1e-6 of its radius.
using HolomorphicFunction = std::function<std::complex<double>(std::complex<double>)>;
struct ContourValue {
    ZMatrix value;
    double change = 0.0;           // 1-norm of the difference from n/2 nodes: evidence of the error
    std::size_t eigenvalues = 0;   // inside the circle, with multiplicity
};
[[nodiscard]] auto dunford_integral(const ZMatrix& a, const HolomorphicFunction& f, std::complex<double> centre,
                                    double radius, std::size_t n) -> Result<ContourValue>;
// The projection of Riesz onto the eigenvalues inside the circle.
[[nodiscard]] auto riesz_projection(const ZMatrix& a, std::complex<double> centre, double radius, std::size_t n)
    -> Result<ContourValue>;

// --- Numerical range: numerical ----------------------------------------------------------------

// For the angle theta_j = 2 pi j / n: support = max Re(exp(-i theta) z) over the range W(A), and a point of W(A)
// that attains it. The polygon of the points lies in W(A), and W(A) in the intersection of the half-planes.
struct NumericalRangeSample {
    double angle = 0.0;
    double support = 0.0;
    std::complex<double> point;
};
// 3 <= n <= 10000.
[[nodiscard]] auto numerical_range(const ZMatrix& a, std::size_t n) -> Result<std::vector<NumericalRangeSample>>;
// The numerical radius max |z| over W(A) between two bounds; upper = lower / cos(pi/n).
struct RadiusEnclosure {
    double lower = 0.0;
    double upper = 0.0;
};
[[nodiscard]] auto numerical_radius(const ZMatrix& a, std::size_t n) -> Result<RadiusEnclosure>;
// The least theta with W(-A) in the sector |arg z| <= theta. When it is below pi/2, A generates an analytic
// contraction semigroup on the sector |arg t| < pi/2 - theta. domain_error when -(A + A*) is not positive
// definite to rounding.
[[nodiscard]] auto sector_angle(const ZMatrix& a) -> Result<double>;

}  // namespace nimblecas
