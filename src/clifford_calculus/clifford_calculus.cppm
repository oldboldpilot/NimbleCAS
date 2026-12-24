// NimbleCAS: calculus of functions with values in a Clifford algebra: the vector derivative (Dirac operator), monogenic functions,
// differential forms with a constant metric, and integrals over Grassmann variables.
// @author Olumuyiwa Oluwasanmi
//
// A function is an element with Expr coefficients in the coordinates x_1 .. x_n, one name for each generator: the point is the sum of the
// x_k e_k. The form g of the algebra is constant. The reciprocal vectors e^i = sum_j (g^-1)_ij e_j have e^i . e_k = 1 for i = k and 0
// else, and the vector derivative is D = sum_i e^i d/dx_i. In Euclidean space D D is the Laplacian. Coefficients are expanded, so for
// polynomials results are 0 exactly when they should be. domain_error for a wrong number of names, equal names, and a form with det g = 0
// where the reciprocal vectors are needed.

export module nimblecas.clifford_calculus;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_algebra.symbolic;
import nimblecas.forms;
import nimblecas.symbolic;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;

export namespace nimblecas {

using CoordinateNames = std::vector<std::string>;

// --- The vector derivative ----------------------------------------------------------------------------

// D F = sum e^i dF/dx_i, and F D = sum dF/dx_i e^i.
[[nodiscard]] auto vector_derivative(const CliffordElement<Expr>& f, const CoordinateNames& names) -> Result<CliffordElement<Expr>>;
[[nodiscard]] auto right_vector_derivative(const CliffordElement<Expr>& f, const CoordinateNames& names) -> Result<CliffordElement<Expr>>;
// D F = D _| F + D ^ F: the parts that lower and raise the grade, as divergence and curl.
struct DerivativeParts {
    CliffordElement<Expr> inner;
    CliffordElement<Expr> outer;
};
[[nodiscard]] auto vector_derivative_parts(const CliffordElement<Expr>& f, const CoordinateNames& names) -> Result<DerivativeParts>;
// D D F = sum (g^-1)_ij d^2 F / dx_i dx_j.
[[nodiscard]] auto clifford_laplacian(const CliffordElement<Expr>& f, const CoordinateNames& names) -> Result<CliffordElement<Expr>>;

// Whether D F = 0: yes and no are proofs, as for prove_all_zero of nimblecas.tensor_algebra.
[[nodiscard]] auto is_monogenic(const CliffordElement<Expr>& f, const CoordinateNames& names) -> Result<Proof>;
// The monogenic function that is f for x_1 = 0: the extension of Cauchy and Kovalevskaya, exp(-x_1 (e^1)^-1 (D - e^1 d/dx_1)) f. f must not
// contain x_1 (domain_error), and has to be a polynomial of degree at most 20 in the others, else not_implemented. domain_error where e^1
// has the square 0.
[[nodiscard]] auto monogenic_extension(const CliffordElement<Expr>& f, const CoordinateNames& names) -> Result<CliffordElement<Expr>>;

// --- Differential forms with a constant metric --------------------------------------------------------

// g_ij by rows, the squares of the coordinate vectors. For the forms dx_i . dx_j = (g^-1)_ij, so a form is an element of the algebra of g^-1, with
// dx_k for e_k: products of forms are those of nimblecas.clifford_algebra, and its outer product is that of forms.
using ConstantMetric = std::vector<std::vector<BigRational>>;
[[nodiscard]] auto clifford_of_form(const DifferentialForm& w, const ConstantMetric& g) -> Result<CliffordElement<Expr>>;
// The parts of each grade, from 0 to n.
[[nodiscard]] auto forms_of_clifford(const CliffordElement<Expr>& a, const CoordinateNames& names) -> Result<std::vector<DifferentialForm>>;
// *w with u ^ *w = <u, w> sqrt|det g| dx_1 ^ .. ^ dx_n. not_implemented where |det g| is no square of a rational number.
[[nodiscard]] auto constant_metric_hodge_star(const DifferentialForm& w, const ConstantMetric& g) -> Result<DifferentialForm>;
// delta w = -sum dx_i _| dw/dx_i, the adjoint of the exterior derivative d.
[[nodiscard]] auto constant_metric_codifferential(const DifferentialForm& w, const ConstantMetric& g) -> Result<DifferentialForm>;

// The operator of Kaehler and Dirac, sum e_i da/dx_i with the generators themselves: for elements made by clifford_of_form it is d - delta, and its
// square is the Laplacian of the metric. It is the vector derivative for orthogonal generators with the squares 1, not for others.
[[nodiscard]] auto kaehler_dirac_operator(const CliffordElement<Expr>& a, const CoordinateNames& names) -> Result<CliffordElement<Expr>>;

// --- Grassmann variables ------------------------------------------------------------------------------

// The generators as variables that anticommute, for any form: only outer products are meant. The derivative by e_k from the left takes e_k ^ A + B,
// A and B without e_k, to A. domain_error for k outside 1 .. n.
template <CliffordScalar S>
[[nodiscard]] auto grassmann_derivative(const CliffordElement<S>& f, std::size_t k) -> Result<CliffordElement<S>>;
// The integral of Berezin: the coefficient of e_1 ^ .. ^ e_n. That of exp(A) for A = sum over i < j of a_ij e_i ^ e_j is the Pfaffian of a.
template <CliffordScalar S>
[[nodiscard]] auto berezin_integral(const CliffordElement<S>& f) -> Result<S>;
// The sum of the outer powers f ^ .. ^ f / k!, which ends: for an f without a part of grade 0, else domain_error.
template <CliffordScalar S>
[[nodiscard]] auto outer_exponential(const CliffordElement<S>& f) -> Result<CliffordElement<S>>;

}  // namespace nimblecas
