// NimbleCAS operator method: linear ODEs with constant rational coefficients P(D) y = f solved
// by the inverse operator, and Cauchy-Euler equations.
// @author Olumuyiwa Oluwasanmi
//
// P is a BigRationalPoly whose coefficient i multiplies D^i (D = d/dx). The right-hand side is
// an exponential polynomial: a finite sum of e^(ax) (C(x) cos bx + S(x) sin bx) with rational
// a, b and polynomials C, S over Q. Anything else is not_implemented. All arithmetic is exact and
// every solution is substituted back into the equation before it is returned.

export module nimblecas.operator_method;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.symbolic;

export namespace nimblecas {

// e^(a x) (cos_part(x) cos(b x) + sin_part(x) sin(b x)), b >= 0, and sin_part = 0 when b = 0.
struct ExpPolyTerm {
    BigRational a;
    BigRational b;
    BigRationalPoly cos_part;
    BigRationalPoly sin_part;

    [[nodiscard]] auto operator==(const ExpPolyTerm& o) const -> bool {
        return a == o.a && b == o.b && cos_part.is_equal(o.cos_part) && sin_part.is_equal(o.sin_part);
    }
};

// Terms ordered by (a, b), no two alike and none zero. The zero function has no terms.
using ExpPolynomial = std::vector<ExpPolyTerm>;

// Reads f as an exponential polynomial in `variable`: sums, products and non-negative integer
// powers of rationals, the variable, exp, sin, cos, sinh and cosh of k*variable (rational k,
// no constant phase). not_implemented for anything else, more than 64 terms or a polynomial
// degree above 64.
[[nodiscard]] auto to_exp_polynomial(const Expr& f, std::string_view variable = "x")
    -> Result<ExpPolynomial>;

[[nodiscard]] auto exp_polynomial_expr(const ExpPolynomial& f, std::string_view variable = "x")
    -> Result<Expr>;

// P(D) y. not_implemented when the degree of P is above 32.
[[nodiscard]] auto apply_operator(const BigRationalPoly& p, const ExpPolynomial& y)
    -> Result<ExpPolynomial>;

// The monic operator of least degree among products of ((D-a)^2 + b^2)^k and (D-a)^k that sends
// f to zero (1 for f = 0). not_implemented when its degree would pass 128 or the digits of a and
// b times that degree would pass 200.
[[nodiscard]] auto annihilator(const ExpPolynomial& f) -> Result<BigRationalPoly>;

// A solution of P(D) y = f, by 1/P(D) with the exponential shift; resonance is included.
// domain_error for P = 0, not_implemented when the degree of P is above 32 or the numbers are
// too large: (digits of all coefficients of P together, of a and of b) * (order + degree
// of the polynomial) above 200, or a coefficient of the polynomial above 60 digits.
[[nodiscard]] auto particular_solution(const BigRationalPoly& p, const ExpPolynomial& f)
    -> Result<ExpPolynomial>;

struct LinearOdeSolution {
    Expr particular;
    // The general solution is particular + any linear combination of these (as many as the
    // order of the equation).
    std::vector<Expr> basis;
};

// The solutions of P(D) y = 0: x^j e^(rx), x^j e^((u +- sqrt d)x), and x^j e^(ux) cos, sin of
// sqrt(-d) x. domain_error for P = 0, not_implemented for an irreducible factor of degree 3 or
// more or a degree above 32.
[[nodiscard]] auto complementary_basis(const BigRationalPoly& p, std::string_view variable = "x")
    -> Result<std::vector<Expr>>;

[[nodiscard]] auto solve_linear_ode(const BigRationalPoly& p, const Expr& f,
                                    std::string_view variable = "x") -> Result<LinearOdeSolution>;

// Sum of coefficients[k] x^k y^(k) = f, on x > 0; the last coefficient is not zero
// (domain_error). f is a sum of products of x^a (rational a), log(x), and cos or sin of
// b*log(x). The substitution t = log x turns it into a constant-coefficient equation.
[[nodiscard]] auto solve_cauchy_euler(std::span<const BigRational> coefficients, const Expr& f,
                                      std::string_view variable = "x") -> Result<LinearOdeSolution>;

}  // namespace nimblecas
