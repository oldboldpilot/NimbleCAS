// NimbleCAS: the factorization of Hadamard and Weierstrass of an entire function given by a formula: f = c z^m P(z) exp(Q(z)) times the
// products of E_p(z / a) over its zeros a, exactly, and its value with any number of digits.
// @author Olumuyiwa Oluwasanmi
//
// E_p(u) = (1 - u) exp(u + u^2 / 2 + .. + u^p / p). As log E_p(u) starts with u^(p + 1), a product over zeros with the genus p adds nothing to
// log f up to z^p: there Q is the Taylor polynomial of log(f / (c z^m P)). So Q follows exactly from the Taylor coefficients of the functions, and no zero
// has to be known for it (Boas, Entire Functions, chapter 2). The functions are those of nimblecas.entire_growth, whose errors are given back.

export module nimblecas.hadamard_products;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.big_complex;
import nimblecas.entire_growth;

export namespace nimblecas {

enum class ZeroIndex : std::uint8_t { all_whole, from_zero };  // n = .., -1, 0, 1, .., or n = 0, 1, ..

// The zeros of g(w(z))^multiplicity but for those with w(z) = w(0): the solutions z of w(z) = w_n for the zeros w_n of g. Each is a zero with this
// multiplicity, or a multiple of it where w'(z) = 0.
struct ZeroFamily {
    EntireFactor factor;                        // g, its parameters, w and the multiplicity
    std::int64_t genus = 0;                     // the p of its product, the least one
    std::optional<Expr> zero;                   // w_n as an expression in the symbol n; nothing where there is no formula, as for Airy functions
    ZeroIndex index = ZeroIndex::all_whole;
    std::optional<std::int64_t> left_out;       // the n with w_n = w(0): those solutions are in z^m P(z)
};
struct HadamardFactorization {
    Expr constant = Expr::integer(1);
    std::int64_t multiplicity = 0;    // m
    std::vector<Expr> polynomial;     // P from z^0 on, P(0) = 1: finitely many zeros, with p = 0
    std::vector<Expr> exponent;       // Q from z^0 on, Q(0) = 0
    std::vector<ZeroFamily> families;
};
// For the functions that entire_factors knows. sin, cos, sinh, cosh and the reciprocal of gamma may have any w(0); the constants of the last one are expressions with
// gamma (Euler), zeta(k), digamma and polygamma. The others need w(0) = 0, and riemann_xi a genus of 1; not_implemented else, and for jacobi_theta.
// not_implemented also where it is not decided whether g(w(0)) = 0.
[[nodiscard]] auto hadamard_factorization(const Expr& f, std::string_view var) -> Result<HadamardFactorization>;

// The value at z from the factorization alone, with the error of to_precision in nimblecas.big_zeta: the factors of the zeros near 0 one by one, and the
// others by sums of a_n^-k, which are Hurwitz zeta functions. For families with a formula for w_n and a w of degree 1, else not_implemented;
// domain_error for a constant with a parameter.
[[nodiscard]] auto hadamard_value(const HadamardFactorization& f, const balls::ComplexBall& z, std::int64_t prec) -> Result<balls::ComplexBounded>;

// A constant expression as a ball: numbers, pi, e, i, gamma (Euler), phi, + * ^, exp, ln, sqrt, sin, cos, sinh, cosh, gamma, reciprocal_gamma, digamma, polygamma
// and zeta. A failure domain_error for anything else.
[[nodiscard]] auto constant_ball(const Expr& e, const balls::ComplexArithmetic& a) -> balls::ComplexBall;

}  // namespace nimblecas
