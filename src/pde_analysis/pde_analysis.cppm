// Partial differential equations, symbolically: classification, characteristics, reductions, fundamental
// solutions and Green's functions, integral representations, and verification by substitution.
// @author Olumuyiwa Oluwasanmi
//
// An equation is F = 0 with F an expression in the independent variables (one letter each), the unknown and
// its derivatives. The derivative of the unknown u once in x and twice in t is the symbol u_xtt, the letters
// in the order of `variables`; make_pde accepts them in any order. Other symbols are constants.
//
// Every solution returned here was substituted into its equation first, and the zero test proved the result
// zero. A solution for which that proof fails is not returned (not_implemented). Solutions are classical ones,
// valid where their expression is smooth.
//
// Errors:
//   domain_error     a malformed equation, or arguments outside the range that is stated
//   not_implemented  an equation outside the stated class, or a check that the zero test cannot decide

export module nimblecas.pde_analysis;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly;
import nimblecas.bigrational;
import nimblecas.bigmatrix;
import nimblecas.tensor_algebra;
import nimblecas.operator_theory;

export namespace nimblecas {

// --- Equations and derivatives -------------------------------------------------

inline constexpr std::size_t kMaxPdeVariables = 6;
inline constexpr std::size_t kMaxPdeOrder = 8;

struct Pde {
    Expr equation = Expr::integer(0);    // F, which has to vanish
    std::vector<std::string> variables;  // distinct single letters
    std::string unknown = "u";
};
using DerivativeOrders = std::vector<std::size_t>;  // one order for each variable

// Checks the names and writes every derivative in its standard form. domain_error for no or more than
// kMaxPdeVariables variables, names that are not distinct letters, the names e and pi, or a derivative of order above kMaxPdeOrder.
[[nodiscard]] auto make_pde(const Expr& equation, std::vector<std::string> variables, std::string unknown = "u") -> Result<Pde>;

// The symbol of a derivative, and the orders of a symbol: nothing if it is not the unknown or a derivative.
[[nodiscard]] auto derivative_symbol(const Pde& pde, const DerivativeOrders& orders) -> Result<Expr>;
[[nodiscard]] auto derivative_orders(const Pde& pde, std::string_view symbol) -> std::optional<DerivativeOrders>;
// The derivatives that occur, the unknown included, each once, highest total order first.
[[nodiscard]] auto derivatives_in(const Pde& pde, const Expr& e) -> std::vector<DerivativeOrders>;
// D_i e, the total derivative of an expression in the variables, the unknown and its derivatives.
[[nodiscard]] auto jet_derivative(const Pde& pde, const Expr& e, std::size_t variable) -> Result<Expr>;

// F with u replaced by an expression in the variables.
[[nodiscard]] auto pde_residual(const Pde& pde, const Expr& solution) -> Result<Expr>;
// Is it a solution? yes and no are proofs, as for prove_zero.
[[nodiscard]] auto verify_solution(const Pde& pde, const Expr& solution) -> Result<Proof>;
// Is every function u with relation(variables, u) = 0 and d relation / du != 0 a solution? `yes` is a proof;
// otherwise undecided, because the relation itself is not used to simplify.
[[nodiscard]] auto verify_implicit_solution(const Pde& pde, const Expr& relation) -> Result<Proof>;

// --- Second order: type and characteristics ----------------------------------------

enum class PdeType : std::uint8_t {
    elliptic,         // all signs equal, none zero
    hyperbolic,       // one sign differs from all others, none zero
    ultrahyperbolic,  // at least two of each sign, none zero
    parabolic,        // exactly one zero, the others of one sign
    degenerate,       // anything else
};
// Counts the signs of the symmetric matrix A of the principal part sum A_ij u_ij. With y = transform^T x the
// principal part becomes a sum of squares: transform^T A transform is diagonal.
struct SecondOrderType {
    PdeType type = PdeType::degenerate;
    std::size_t positive = 0;
    std::size_t negative = 0;
    std::size_t zero = 0;
    BigMatrix transform;
};
// A_ij = dF/du_ij, halved off the diagonal. domain_error for an equation that is not of order 2.
[[nodiscard]] auto principal_part(const Pde& pde) -> Result<std::vector<std::vector<Expr>>>;
// The type at a point, exactly. `at` gives rational values to the symbols that occur in A: variables, and for
// a quasilinear equation the unknown and first derivatives. domain_error when one is missing, not_implemented
// when a value is not rational.
[[nodiscard]] auto classify_pde(const Pde& pde, std::span<const std::pair<std::string, Rational>> at = {}) -> Result<SecondOrderType>;

// Two variables x, y and the principal part a u_xx + 2 b u_xy + c u_yy. The characteristics satisfy
// a dy^2 - 2 b dx dy + c dx^2 = 0: dy/dx = (b +- sqrt(b^2 - a c)) / a, which are real where the discriminant is
// not negative. Without slopes when a is identically zero: x = const is then one family.
struct CharacteristicSlopes {
    Expr discriminant = Expr::integer(0);
    std::optional<std::pair<Expr, Expr>> slopes;
};
[[nodiscard]] auto characteristic_slopes(const Pde& pde) -> Result<CharacteristicSlopes>;

// --- First order -----------------------------------------------------------------------

// The equations of Charpit (Lagrange when F is linear in the derivatives), along a parameter s:
// dx_i/ds = dF/dp_i, du/ds = sum p_i dF/dp_i, dp_i/ds = -dF/dx_i - p_i dF/du.
struct CharacteristicSystem {
    std::vector<Expr> variables;
    Expr unknown = Expr::integer(0);
    std::vector<Expr> derivatives;
};
[[nodiscard]] auto characteristic_system(const Pde& pde) -> Result<CharacteristicSystem>;

struct CharacteristicPoint {
    std::vector<double> x;
    double u = 0.0;
    std::vector<double> p;
};
struct CharacteristicStrip {
    std::vector<CharacteristicPoint> points;  // at s = length k / (count - 1)
    double drift = 0.0;                       // the largest |F| along it: evidence of the error
};
// Integrates the system numerically, relative tolerance 1e-10. domain_error unless |F| <= 1e-8 at the start,
// 2 <= count <= 10000 and every other symbol of F is bound in `constants`.
[[nodiscard]] auto trace_characteristic(const Pde& pde, const CharacteristicPoint& start, double length, std::size_t count,
                                        const Bindings& constants = {}) -> Result<CharacteristicStrip>;

// A complete integral, with as many constants (a1, a2, ..) as variables: for F free of the variables and of u,
// linear in some p_k or with p_k^2 only; and for Clairaut's equation u = sum x_i p_i + g(p).
[[nodiscard]] auto complete_integral(const Pde& pde) -> Result<Expr>;

// u_t + sum speeds_i u_(x_i) = c u + d with u = initial at t = 0. Speeds, c and d are constants: free of the
// variables, of which the last is the time.
struct TransportProblem {
    std::vector<std::string> variables;
    std::vector<Expr> speeds;  // one for each variable but the last
    Expr growth = Expr::integer(0);
    Expr source = Expr::integer(0);
    Expr initial = Expr::integer(0);
};
// A growth c that is not proved zero is taken as nonzero.
[[nodiscard]] auto solve_transport(const TransportProblem& problem) -> Result<Expr>;

// u_t + a(u) u_x = 0 with u = initial(x) at t = 0: the relation u - initial(x - a(u) t) = 0, which defines the
// solution until the first shock.
[[nodiscard]] auto conservation_law_solution(const Expr& speed, const Expr& initial) -> Result<Expr>;
// The time -1 / min over [lower, upper] of d/dx a(initial(x)) when that slope is negative somewhere, else nothing.
// Numerical: the minimum over 4096 sample points, refined. A narrower minimum is missed.
[[nodiscard]] auto breaking_time(const Expr& speed, const Expr& initial, double lower, double upper, const Bindings& constants = {})
    -> Result<std::optional<double>>;

// --- Constant coefficients: evolution and waves ---------------------------------------------

// The operator P of a linear equation u_t = P(d/dx) u with rational constants in the variables (x, t), as its
// Fourier symbol; classify_symbol then decides whether the initial value problem on the line is well posed in L^2.
[[nodiscard]] auto evolution_symbol(const Pde& pde) -> Result<OperatorSymbol>;

// d'Alembert: u_tt = c^2 u_xx with u = displacement(x), u_t = velocity(x) at t = 0. not_implemented when the
// velocity has no antiderivative that nimblecas.symint finds.
[[nodiscard]] auto dalembert_solution(const Expr& displacement, const Expr& velocity, const Expr& c) -> Result<Expr>;

// --- Reduction ---------------------------------------------------------------------------------

// An ordinary differential equation for f(z), written as a Pde in the variable z with the unknown f, and
// u = amplitude f(argument).
struct ReducedEquation {
    Pde equation;
    Expr argument = Expr::integer(0);
    Expr amplitude = Expr::integer(1);
};
// u = f(sum k_i x_i) for constants k_i. domain_error when F contains a variable explicitly, or a constant z or f.
[[nodiscard]] auto travelling_wave_reduction(const Pde& pde, std::span<const Expr> wave_vector) -> Result<ReducedEquation>;

// x_i -> s^(variables_i) x_i, u -> s^unknown u.
struct ScalingSymmetry {
    std::vector<Rational> variables;
    Rational unknown;
};
// A basis of all scalings that multiply F by a power of s. F has to be, after expansion, a sum of products of
// powers of symbols; not_implemented otherwise. Constants are not scaled.
[[nodiscard]] auto scaling_symmetries(const Pde& pde) -> Result<std::vector<ScalingSymmetry>>;
// Two variables: with weights (a, b) of (x, t) and c of u, u = t^(c/b) f(x t^(-a/b)). domain_error for b = 0 or
// for a scaling that is not a symmetry.
[[nodiscard]] auto similarity_reduction(const Pde& pde, const ScalingSymmetry& scaling) -> Result<ReducedEquation>;
// u from a function f of z.
[[nodiscard]] auto lift_reduction(const ReducedEquation& reduced, const Expr& f) -> Expr;

// --- Fundamental solutions and Green's functions --------------------------------------------------

enum class FundamentalOperator : std::uint8_t {
    laplace,            // -Delta
    screened_laplace,   // -Delta + k^2, k > 0 (Yukawa)
    biharmonic,         // Delta^2
    heat,               // d/dt - D Delta, D > 0
    advection_diffusion // d/dt - D Delta + v d/dx
};
// L G = delta at the origin (and at t = 0, with G = 0 before) in the variables x, y, z and t.
struct FundamentalSolution {
    Pde pde;
    Expr value = Expr::integer(0);
    // Without time: G as a function of r = |x|, which is then a symbol.
    std::optional<Expr> radial;
};
// dimension 1, 2 or 3.
[[nodiscard]] auto fundamental_solution(FundamentalOperator which, std::size_t dimension) -> Result<FundamentalSolution>;
// `yes`: L G = 0 away from the origin, and the weight of the point source is 1. The weight is the flux through a
// small sphere, or for the heat kernel the integral over space, from its antiderivative.
[[nodiscard]] auto verify_fundamental_solution(FundamentalOperator which, std::size_t dimension) -> Result<Proof>;

enum class GreenDomain : std::uint8_t {
    half_space_dirichlet,  // last coordinate > 0
    half_space_neumann,
    ball_dirichlet,        // |x| < R; not in dimension 1
};
// -Delta G = delta(x - s) in the domain. value = G0(distance) -+ G0(image), G0 the fundamental solution of
// -Delta, with the squared distances given. The source point is (a, b, c), as many as the dimension, 2 or 3.
struct GreenFunction {
    std::vector<std::string> variables;
    Expr value = Expr::integer(0);
    Expr distance_squared = Expr::integer(0);
    Expr image_squared = Expr::integer(0);
};
[[nodiscard]] auto laplace_green_function(GreenDomain domain, std::size_t dimension) -> Result<GreenFunction>;
// `yes`: G is harmonic away from the source and satisfies the boundary condition, and the image term has no
// singularity where the source point is inside the domain (the image point is outside: from the formula).
[[nodiscard]] auto verify_green_function(GreenDomain domain, std::size_t dimension) -> Result<Proof>;

// --- Named exact solutions ---------------------------------------------------------------------------

enum class ExactSolution : std::uint8_t {
    heat_gaussian,       // u_t = D u_xx from a Gaussian of variance w^2
    heat_step,           // from the unit step
    heat_half_line,      // x > 0, u(0, t) = 1, u(x, 0) = 0
    burgers_shock,       // u_t + u u_x = v u_xx
    kdv_soliton,         // u_t + 6 u u_x + u_xxx = 0
    kdv_two_solitons,    // the same, with the wave numbers 1 and 2
    mkdv_soliton,        // u_t + 6 u^2 u_x + u_xxx = 0
    fisher_front,        // u_t = u_xx + u (1 - u) at the speed 5/sqrt(6) (Ablowitz and Zeppetella)
    sine_gordon_kink,    // u_tt - u_xx + sin u = 0
    liouville,           // u_xt = exp(u)
    porous_medium,       // u_t = (u^2)_xx (Barenblatt), where it is positive
};
struct NamedSolution {
    Pde pde;
    Expr solution = Expr::integer(0);
};
// Substituted and proved before it is returned, with sin(4 atan w) = 4 w (1 - w^2) / (1 + w^2)^2 for the kink.
[[nodiscard]] auto exact_solution(ExactSolution which) -> Result<NamedSolution>;

// --- Linear algebra shared with nimblecas.pde_symmetry ---------------------------------------------------

// A basis of the x with sum over (column, value) of value x_column = 0 for every row. domain_error for a column
// index not below `columns`, or more than 5000 columns.
using SparseRow = std::map<std::size_t, BigRational>;
[[nodiscard]] auto rational_null_space(std::vector<SparseRow> rows, std::size_t columns) -> Result<std::vector<std::vector<BigRational>>>;

}  // namespace nimblecas
