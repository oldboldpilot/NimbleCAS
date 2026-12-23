// Adomian decomposition, homotopy perturbation and homotopy analysis for systems of equations of any order, with
// initial or boundary conditions, exact over the rational numbers.
// @author Olumuyiwa Oluwasanmi
//
// Each method writes the solution as u = u_0 + u_1 + u_2 + ..., where every u_n is a polynomial in x. nimblecas.perturbation
// does this for u' = f(u), u(0) = u0; nimblecas.inteq and nimblecas.pde for integral and evolution equations.

export module nimblecas.decomposition_methods;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.symbolic;

export namespace nimblecas {

// The sum over `terms` of coefficient * u^(derivative)(point) = value.
struct PointTerm {
    std::size_t derivative;
    BigRational point;
    BigRational coefficient = BigRational::from_int(1);
};
struct PointCondition {
    std::vector<PointTerm> terms;
    BigRational value;
};

// u^(order) + (singular / x) u^(order - 1) = rhs for one unknown u.
struct DecomposedEquation {
    // The symbols of u, u', .., up to the highest derivative of u that any equation uses, below `order`.
    std::vector<std::string> names;
    std::size_t order;
    // An expression in the variable and the names of all unknowns.
    Expr rhs;
    // On this unknown alone: `order` of them. With singular > 0 one fewer, since only the solution that is regular at 0,
    // with u^(order - 1)(0) = 0, is sought.
    std::vector<PointCondition> conditions;
    BigRational singular = {};  // >= 0
    // u_0 for the homotopy methods, meeting the conditions; without it the polynomial of lowest degree that does.
    std::optional<BigRationalPoly> guess = std::nullopt;
};
struct DecompositionProblem {
    std::string variable;
    std::vector<DecomposedEquation> equations;
};

// With L u the left side, rhs = g(x) + N(x, u) and A_n the Adomian polynomials of N:
enum class DecompositionMethod : std::uint8_t {
    adomian,                // L u_0 = g, L u_(n+1) = A_n
    homotopy_perturbation,  // u_0 the guess, L u_1 = g + A_0 - L u_0, L u_(n+1) = A_n
    homotopy_analysis,      // L (u_n - c_n u_(n-1)) = hbar (L u_(n-1) - A_(n-1) - (1 - c_n) g), c_1 = 0, else 1
};
struct DecompositionOptions {
    DecompositionMethod method = DecompositionMethod::adomian;
    std::size_t terms = 8;                            // u_0 .. u_(terms - 1), 1 to 24
    BigRational hbar = BigRational::from_int(-1);  // for homotopy_analysis, not 0; -1 is homotopy perturbation
};
struct DecompositionSolution {
    std::vector<std::vector<BigRationalPoly>> components;  // by n, then by unknown
    std::vector<BigRationalPoly> sums;                     // by unknown
};

// The terms are exact; whether and where their sum converges is not decided: see decomposition_residual.
//
// rhs is made of numbers, the symbols, + *, whole powers, and of exp, sin, cos, sinh, cosh, ln, sqrt and rational or
// negative powers where they are applied to an expression whose part of order 0 is a constant for which the value is
// rational: exp(u) needs u_0 = 0, ln(u) needs u_0 = 1, 1/u a constant u_0.
//
// domain_error for a symbol that is not named, a name used twice, sizes that do not fit, conditions that do not determine the
// solution of L u = g, a guess that does not meet them, an order that is not 1 to 8, no or more than 8 equations, and options out of range;
// not_implemented for another rhs, a degree above 400, or numbers of more than 20000 bits.
[[nodiscard]] auto solve_by_decomposition(const DecompositionProblem& problem, const DecompositionOptions& options = {}) -> Result<DecompositionSolution>;

// L u - rhs at x for each equation, u being `sums`: how well these solve the equations there. Errors of eval_double, and
// domain_error at x = 0 when singular > 0 and u^(order - 1)(0) is not 0.
[[nodiscard]] auto decomposition_residual(const DecompositionProblem& problem, std::span<const BigRationalPoly> sums, const BigRational& x)
    -> Result<std::vector<double>>;

struct HbarChoice {
    BigRational hbar;  // a multiple of 1/100 in [-2, -1/100]
    double residual;   // the root mean square of the residuals at 12 points inside [lower, upper]
};
// The hbar with the smallest residual for this number of terms: the best multiple of 1/10, then the best multiple of 1/100
// next to it. A smaller residual between the multiples of 1/10 can be missed. domain_error unless lower < upper.
[[nodiscard]] auto choose_hbar(const DecompositionProblem& problem, std::size_t terms, const BigRational& lower, const BigRational& upper) -> Result<HbarChoice>;

// A_0 .. A_(count - 1) of an expression N in the symbols `names`, where the component k of the unknown `u` is the symbol
// "u" + k: for u^2 they are u0^2, 2 u0 u1, 2 u0 u2 + u1^2. Any function that nimblecas.diff differentiates is allowed, and
// other symbols are constants. domain_error for no names or an empty one, and when N holds a component symbol already; not_implemented for
// count 0 or above 10.
[[nodiscard]] auto adomian_expressions(const Expr& nonlinearity, std::span<const std::string> names, std::size_t count) -> Result<std::vector<Expr>>;

}  // namespace nimblecas
