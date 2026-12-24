// NimbleCAS: the gamma function, its logarithm and derivatives, and the zeta functions of Hurwitz, Riemann and Dirichlet, for a complex
// argument with any number of digits and a proved bound of the error.
// @author Olumuyiwa Oluwasanmi
//
// Gamma and polygamma: the series of Stirling after a shift of the argument, with the remainder of F. Johansson, Arbitrary-precision
// computation of the gamma function (arXiv:2109.08392, Theorem 3.3). Zeta functions: the summation of Euler and Maclaurin with the
// remainder of F. Johansson, Rigorous high-precision computation of the Hurwitz zeta function and its derivatives (arXiv:1309.2877, Theorem 1).
//
// The functions big_... take a number of bits and repeat with more bits until the error is below 2^-prec times the modulus of the value, or, where
// the value is that small, below 2^-(2 prec). Those in the namespace balls compute once: the result holds the value for all numbers of the arguments.
//
// Errors: domain_error at a pole and for prec < 2; not_implemented for prec > 10000, for more work than about 13000 bits need, and where stated;
// not_converged for an argument that is itself not known well enough. To the left of its pole at 0 log gamma is the
// analytic continuation from the right through the upper half plane onto the cut (-inf, 0].

export module nimblecas.big_zeta;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.diophantine;

export namespace nimblecas::balls {

// not_implemented where Re z < -20000, but for gamma and its reciprocal.
[[nodiscard]] auto log_gamma(const ComplexArithmetic& a, const ComplexBall& z) -> ComplexBall;
[[nodiscard]] auto gamma(const ComplexArithmetic& a, const ComplexBall& z) -> ComplexBall;
[[nodiscard]] auto reciprocal_gamma(const ComplexArithmetic& a, const ComplexBall& z) -> ComplexBall;  // entire
// The m-th derivative of digamma, 0 <= m <= 1000.
[[nodiscard]] auto polygamma(const ComplexArithmetic& a, std::int64_t m, const ComplexBall& z) -> ComplexBall;

// The coefficients of x^0 .. x^order in zeta(s + x, q), the continuation of the sum of (q + k)^-(s + x) over k >= 0 with principal powers. With
// `finite_part` those of zeta(s + x, q) - 1 / (s + x - 1), also at s = 1. 0 <= order <= 200.
[[nodiscard]] auto hurwitz_zeta_series(const ComplexArithmetic& a, const ComplexBall& s, const ComplexBall& q, std::int64_t order, bool finite_part = false) -> std::vector<ComplexBall>;
[[nodiscard]] auto zeta(const ComplexArithmetic& a, const ComplexBall& s) -> ComplexBall;
[[nodiscard]] auto dirichlet_eta(const ComplexArithmetic& a, const ComplexBall& s) -> ComplexBall;   // the sum of (-1)^(n-1) n^-s
[[nodiscard]] auto dirichlet_beta(const ComplexArithmetic& a, const ComplexBall& s) -> ComplexBall;  // the sum of (-1)^n (2n + 1)^-s
[[nodiscard]] auto dirichlet_l(const ComplexArithmetic& a, const ComplexBall& s, const diophantine::DirichletCharacter& chi) -> ComplexBall;

}  // namespace nimblecas::balls

export namespace nimblecas {

[[nodiscard]] auto big_log_gamma(const balls::ComplexBall& z, std::int64_t prec) -> Result<balls::ComplexBounded>;
[[nodiscard]] auto big_gamma(const balls::ComplexBall& z, std::int64_t prec) -> Result<balls::ComplexBounded>;
[[nodiscard]] auto big_polygamma(std::int64_t m, const balls::ComplexBall& z, std::int64_t prec) -> Result<balls::ComplexBounded>;
// The derivative of the given order with respect to s; order 0 is the function.
[[nodiscard]] auto big_hurwitz_zeta(const balls::ComplexBall& s, const balls::ComplexBall& q, std::int64_t order, std::int64_t prec) -> Result<balls::ComplexBounded>;
[[nodiscard]] auto big_zeta(const balls::ComplexBall& s, std::int64_t prec) -> Result<balls::ComplexBounded>;
[[nodiscard]] auto big_dirichlet_eta(const balls::ComplexBall& s, std::int64_t prec) -> Result<balls::ComplexBounded>;
[[nodiscard]] auto big_dirichlet_beta(const balls::ComplexBall& s, std::int64_t prec) -> Result<balls::ComplexBounded>;
[[nodiscard]] auto big_dirichlet_l(const balls::ComplexBall& s, const diophantine::DirichletCharacter& chi, std::int64_t prec) -> Result<balls::ComplexBounded>;
// gamma_n(q), with zeta(s, q) = 1 / (s - 1) + the sum of (-1)^n gamma_n(q) (s - 1)^n / n!. gamma_0(1) is the constant of Euler. 0 <= n <= 200.
[[nodiscard]] auto big_stieltjes(std::int64_t n, const balls::ComplexBall& q, std::int64_t prec) -> Result<balls::ComplexBounded>;

// Calls f(ComplexArithmetic) with more and more bits until the error is as stated above, for other modules.
using BallFunction = std::function<balls::ComplexBall(const balls::ComplexArithmetic&)>;
[[nodiscard]] auto to_precision(const BallFunction& f, std::int64_t prec) -> Result<balls::ComplexBounded>;

}  // namespace nimblecas
