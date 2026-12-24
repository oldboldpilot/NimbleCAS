// NimbleCAS Green functions of linear ordinary differential equations, exactly.
// @author Olumuyiwa Oluwasanmi
//
// Convention: L G(x, s) = delta(x - s) with L = c_n D^n + ... + c_0 as it is given, the sign of c_n included. So derivatives of G up to
// the order n - 2 are continuous at x = s, and the one of order n - 1 jumps by +1 / c_n(s). For -u'' the slope jumps by -1. The solution of
// L u = f with homogeneous conditions is the integral of G(x, s) f(s) ds.
//
// Solutions of L u = 0 are found for constant coefficients, Euler's equation, equations of the first order, and those of Airy and Bessel
// (any argument k x); for others they are given by the caller. What is returned was put into the equation, the jump and the conditions, and
// the zero test proved it, or the answer is not_implemented. Parameters are generic: a determinant that is not proved to be 0 is taken as
// different from 0, and it is returned. Sources: Stakgold and Holst, Green's Functions and Boundary Value Problems (3rd ed.), chapters 1
// and 3; Duffy, Green's Functions with Applications (2nd ed.), chapter 2.
//
// Errors: domain_error for sizes that do not agree, an operator without a leading coefficient or of an order outside 1 to 6, names that are
// used twice; not_implemented where solutions, integrals or proofs are out of reach.

export module nimblecas.exact_green;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.matrix;
import nimblecas.pde_separation;
import nimblecas.tensor_algebra.zero;

export namespace nimblecas::green {

// ---- Operators ------------------------------------------------------------------------------------------------------------

inline constexpr std::size_t kMostOrder = 6;

struct LinearOperator {
    std::vector<Expr> coefficients;  // c_0, c_1, .., c_n, in the variable
    std::string variable = "x";
};
[[nodiscard]] auto apply_linear(const LinearOperator& op, const Expr& u) -> Result<Expr>;
// L* v = the sum of (-1)^k D^k (c_k v), so that v L u - u L* v is a derivative.
[[nodiscard]] auto adjoint_linear(const LinearOperator& op) -> Result<LinearOperator>;
[[nodiscard]] auto is_formally_self_adjoint(const LinearOperator& op) -> Result<Proof>;
// Order 2: L u = f is -(p u')' + q u = w f with p = exp(integral of c_1 / c_2), w = -p / c_2, q = c_0 w. The interval and the conditions of
// the answer are left as they are by default.
[[nodiscard]] auto sturm_liouville_form(const LinearOperator& op) -> Result<SturmLiouville>;

struct FundamentalSet {
    std::vector<Expr> functions;  // n independent solutions of L u = 0
    Expr wronskian = Expr::integer(1);
};
[[nodiscard]] auto homogeneous_solutions(const LinearOperator& op) -> Result<FundamentalSet>;
// Those of the caller. domain_error when one is proved to be no solution, or the determinant of Wronski is proved to be 0;
// not_implemented when nothing is proved.
[[nodiscard]] auto fundamental_set(const LinearOperator& op, std::vector<Expr> functions) -> Result<FundamentalSet>;

// ---- Conditions --------------------------------------------------------------------------------------------------------------

// The sum over points j and orders k of weights[j][k] u^(k)(points[j]) = value.
struct BoundaryForm {
    std::vector<std::vector<Expr>> weights;
    Expr value = Expr::integer(0);
};
// The points increase, which is not checked. With two or more of them the problem lives between the first and the last.
struct BoundaryProblem {
    LinearOperator op;
    std::vector<Expr> points;
    std::vector<BoundaryForm> conditions;  // n of them, with orders below n
};
// u and its derivatives below n vanish at one point.
[[nodiscard]] auto initial_problem(LinearOperator op, Expr point) -> BoundaryProblem;
// u^(k)(b) = u^(k)(a) for all k < n.
[[nodiscard]] auto periodic_problem(LinearOperator op, Expr a, Expr b) -> BoundaryProblem;
// Order 2: left[0] u + left[1] u' = 0 at a, and right at b in the same way.
[[nodiscard]] auto separated_problem(LinearOperator op, Expr a, Expr b, std::array<Expr, 2> left, std::array<Expr, 2> right) -> BoundaryProblem;

// ---- Green functions ---------------------------------------------------------------------------------------------------------------

// For sources between two points, or beyond the only one (`to` is empty) or before it (`from` is empty).
struct GreenPiece {
    std::optional<Expr> from;
    std::optional<Expr> to;
    Expr below = Expr::integer(0);  // G(x, s) for x < s
    Expr above = Expr::integer(0);  // for x > s
};
struct OdeGreen {
    BoundaryProblem problem;
    std::string source = "s";
    std::vector<GreenPiece> pieces;
    // L r_j = 0 with the condition j equal to 1 and the others to 0: the sum of value_j r_j is what values of the conditions add.
    std::vector<Expr> responses;
    Expr determinant = Expr::integer(1);  // of the conditions on the solutions: assumed to be different from 0
    // Not empty for a generalized Green function only: the solutions of L u = 0 with all conditions, and those of the adjoint problem,
    // each list orthogonal.
    std::vector<Expr> null_functions;
    std::vector<Expr> adjoint_null_functions;
};
// domain_error when the determinant is proved to be 0: then the homogeneous problem has solutions, and generalized_green is for it. For one
// point the sources before it get the backward solution, so that the integral from the point to x solves the equation on both sides.
[[nodiscard]] auto ode_green(const BoundaryProblem& problem, const std::optional<FundamentalSet>& solutions = std::nullopt, std::string source = "s") -> Result<OdeGreen>;
// Two points. With orthogonal bases v_i of the solutions with all conditions, and w_i of those of the adjoint problem:
// L G = delta(x - s) - sum w_i(x) w_i(s) / |w_i|^2, G has all conditions in x and is orthogonal to the v_i. L u = f can be solved exactly
// for f orthogonal to the w_i, and G gives the solution orthogonal to the v_i. domain_error when there is no such v_i, or when
// the conditions depend on each other.
[[nodiscard]] auto generalized_green(const BoundaryProblem& problem, const std::optional<FundamentalSet>& solutions = std::nullopt, std::string source = "s") -> Result<OdeGreen>;

// Where an end is infinite or singular: G below in the span of those solutions that are admitted at the left end, and above of those at the
// right end, k and n - k of them: exp(k x) and exp(-k x) for the bounded one of -u'' + k^2 u on the line. domain_error for another number.
struct SplitGreen {
    LinearOperator op;
    std::string source = "s";
    Expr below = Expr::integer(0);
    Expr above = Expr::integer(0);
};
[[nodiscard]] auto split_green(const LinearOperator& op, const std::vector<Expr>& left, const std::vector<Expr>& right, std::string source = "s") -> Result<SplitGreen>;
// 0 for x < s, and 0 for x > s.
[[nodiscard]] auto causal_green(const LinearOperator& op, std::string source = "s") -> Result<SplitGreen>;
[[nodiscard]] auto anticausal_green(const LinearOperator& op, std::string source = "s") -> Result<SplitGreen>;

// The equation on both sides of x = s, the jump and the conditions, for all pieces; with null functions also orthogonality.
[[nodiscard]] auto verify_ode_green(const OdeGreen& g) -> Result<Proof>;
[[nodiscard]] auto verify_split_green(const SplitGreen& g) -> Result<Proof>;
// G(x, s) = G(s, x), as for a self-adjoint problem. domain_error for more than one piece.
[[nodiscard]] auto is_symmetric_green(const OdeGreen& g) -> Result<Proof>;
// The value with numbers for x, s and the parameters; not for functions that eval_double does not know. domain_error for a source outside
// of all pieces.
[[nodiscard]] auto ode_green_value(const OdeGreen& g, const Bindings& at) -> Result<double>;

// ---- Solutions -------------------------------------------------------------------------------------------------------------------------------

// L u = f with the values of the conditions: the integral of G(x, s) f(s) ds and the responses. For f a sum of products of powers,
// exponentials, sines and cosines of linear functions, or of powers and logarithms, with solutions of the same kind. domain_error if f is
// proved not to be orthogonal to the adjoint null functions; values of conditions are not_implemented with a generalized Green function.
[[nodiscard]] auto solve_with_green(const OdeGreen& g, const Expr& f) -> Result<Expr>;
[[nodiscard]] auto verify_ode_solution(const BoundaryProblem& problem, const Expr& f, const Expr& u) -> Result<Proof>;

// ---- Systems of first order ----------------------------------------------------------------------------------------------------------------

using ExprMatrix = std::vector<std::vector<Expr>>;
// y' = A y + f on [0, length] with first y(0) + last y(length) = c. G' = A G + delta(x - s) I: G jumps by the unit matrix.
struct SystemGreen {
    Matrix a;
    Matrix first;
    Matrix last;
    Expr length = Expr::integer(1);
    ExprMatrix below;  // in x and s
    ExprMatrix above;
    ExprMatrix responses;  // y = responses c for f = 0
    Expr determinant = Expr::integer(1);  // assumed to be different from 0
};
// A of 1 to 4 rows whose characteristic polynomial has factors of degree 1 and 2 only. domain_error when the determinant is proved to be 0.
[[nodiscard]] auto system_green(const Matrix& a, const Matrix& first, const Matrix& last, const Expr& length) -> Result<SystemGreen>;
[[nodiscard]] auto verify_system_green(const SystemGreen& g) -> Result<Proof>;

}  // namespace nimblecas::green

// Between the units of this module.
namespace nimblecas::green {

using Exprs = std::vector<Expr>;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void>;
auto at_point(const Expr& e, const std::string& name, const Expr& point) -> Expr;
// Hyperbolic functions as exponentials, sines of sums as products, and functions of Bessel and Airy by two of them with the relation of
// Wronski: equal expressions become equal for the zero test.
auto reduced(const Expr& e) -> Result<Expr>;
auto neat(const Expr& e) -> Result<Expr>;  // reduced and tidy
// For answers: neat, or only tidy where that is shorter, as sin(3 x) is than its form in the sine and cosine of x.
auto presented(const Expr& e) -> Result<Expr>;
auto proved_zero(const Exprs& all) -> Result<Proof>;
auto derivatives(const Expr& u, const std::string& variable, std::size_t count) -> Result<Exprs>;  // of the orders 0 to count - 1
auto determinant_of(const ExprMatrix& m) -> Expr;
// The solution of m x = b by Cramer's rule, with the determinant that is given.
auto cramer(const ExprMatrix& m, const Expr& determinant, const Exprs& b) -> Result<Exprs>;
// An antiderivative, for the functions that solve_with_green names.
auto antiderivative(const Expr& e, const std::string& variable) -> Result<Expr>;

}  // namespace nimblecas::green
