// Functions of exact matrices as expressions.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.matrix_functions.symbolic;

import std;
import nimblecas.core;
import nimblecas.matrix;
import nimblecas.symbolic;
import nimblecas.matrix_functions;

export namespace nimblecas {

// The entries as expressions in the symbol `t`, using exp, cos, sin, cosh and sinh.
[[nodiscard]] auto form_to_expr(const ExponentialForm& f, const std::string& t)
    -> Result<std::vector<std::vector<Expr>>>;

// f^(order)(point) as an expression.
using SymbolicDerivatives =
    std::function<Result<Expr>(std::size_t order, const Expr& point)>;

// f(A) by Hermite interpolation on the spectrum: the sum over components of
// f^(j)(lambda) N^j / j!. `f` is assumed analytic at the eigenvalues. Rational and real quadratic
// eigenvalues (written with sqrt(beta) = beta^(1/2)); a complex pair is not_implemented, since
// Expr has no imaginary unit.
[[nodiscard]] auto primary_matrix_function(const Matrix& a, const SymbolicDerivatives& f)
    -> Result<std::vector<std::vector<Expr>>>;

}  // namespace nimblecas
