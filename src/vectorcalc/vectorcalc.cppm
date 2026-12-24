// NimbleCAS vector calculus: gradient, divergence, curl, Laplacian, Jacobian,
// Hessian, and directional / total derivatives (ROADMAP 7.19).
// @author Olumuyiwa Oluwasanmi
//
// These operators are thin, exact compositions over the symbolic differentiation engine
// (nimblecas.diff): a partial derivative is differentiate(f, x_i) with the other symbols
// held fixed, and the vector operators assemble partials into gradients, matrices, and the
// classical field operators. Every result is passed through automatic simplification so
// that, for concrete fields, the calculus identities collapse exactly — e.g. the mixed
// partials of a gradient cancel by Clairaut's theorem, giving curl(grad f) = 0 and
// div(curl F) = 0. Dimension mismatches are reported as MathError::domain_error and any
// differentiation/simplification failure propagates (Result / MathError, Rule 32).

export module nimblecas.vectorcalc;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.simplify;

export namespace nimblecas {

using ExprVector = std::vector<Expr>;
using ExprMatrix = std::vector<std::vector<Expr>>;

// Gradient nabla f = (df/dx_1, ..., df/dx_n), one entry per variable.
[[nodiscard]] auto gradient(const Expr& f, const std::vector<std::string>& vars)
    -> Result<ExprVector>;

// Divergence nabla . F = sum_i dF_i/dx_i. Requires field.size() == vars.size().
[[nodiscard]] auto divergence(const ExprVector& field, const std::vector<std::string>& vars)
    -> Result<Expr>;

// Curl nabla x F in three dimensions. Requires field.size() == vars.size() == 3.
[[nodiscard]] auto curl(const ExprVector& field, const std::vector<std::string>& vars)
    -> Result<ExprVector>;

// Laplacian nabla^2 f = sum_i d^2f/dx_i^2.
[[nodiscard]] auto laplacian(const Expr& f, const std::vector<std::string>& vars)
    -> Result<Expr>;

// Jacobian matrix J_{ij} = dF_i/dx_j (field.size() rows, vars.size() columns).
[[nodiscard]] auto jacobian(const ExprVector& field, const std::vector<std::string>& vars)
    -> Result<ExprMatrix>;

// Hessian matrix H_{ij} = d^2f/(dx_i dx_j), symmetric by Clairaut's theorem.
[[nodiscard]] auto hessian(const Expr& f, const std::vector<std::string>& vars)
    -> Result<ExprMatrix>;

// Directional derivative nabla_u f = grad f . u. Requires direction.size() == vars.size();
// the direction is used as given (not normalised).
[[nodiscard]] auto directional_derivative(const Expr& f, const std::vector<std::string>& vars,
                                          const ExprVector& direction) -> Result<Expr>;

// Total derivative df/dt = df/dt|_explicit + sum_i (df/dx_i)(dx_i/dt) via the
// multivariable chain rule. dep_vars are the x_i(t) and dep_derivs[i] is dx_i/dt.
// Requires dep_vars.size() == dep_derivs.size().
[[nodiscard]] auto total_derivative(const Expr& f, std::string_view indep,
                                    const std::vector<std::string>& dep_vars,
                                    const ExprVector& dep_derivs) -> Result<Expr>;

}  // namespace nimblecas
