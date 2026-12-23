// Exact q-analysis over the rationals: q-binomial coefficients, terminating basic hypergeometric sums,
// the q-derivative, and the orthogonal polynomials of the q-Hahn and Askey-Wilson classes (DLMF 17.2,
// 17.3, 18.27, 18.28, 26.9).
// @author Olumuyiwa Oluwasanmi
//
// (a; q)_n = (1 - a)(1 - aq) .. (1 - aq^(n-1)), [n] = (1 - q^n) / (1 - q). Polynomials are in x, with the
// normalisation of DLMF. A parameter q^alpha there is a parameter a here.
//
// domain_error: a negative order, q = 0 where q^(-1) occurs, or a denominator that is 0, such as (q; q)_n
// for q = -1 or q = 1. not_implemented: an order above 200.

export module nimblecas.q_polynomials;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

export namespace nimblecas {

constexpr std::int64_t kMaxQOrder = 200;

// --- Factorials and sums -----------------------------------------------------------

// (a; q)_n for |n| <= kMaxQOrder; (a; q)_(-n) = 1 / (a q^(-n); q)_n.
[[nodiscard]] auto exact_q_pochhammer(const BigRational& a, const BigRational& q, std::int64_t n) -> Result<BigRational>;
// The Gaussian polynomial [n, k]_q, whose coefficient of q^m counts the partitions of m into at most k
// parts not above n - k. 0 for k < 0 and k > n.
[[nodiscard]] auto gaussian_polynomial(std::int64_t n, std::int64_t k) -> Result<BigRationalPoly>;
// [n, k]_q at a number, for every q; q = 1 gives the binomial coefficient.
[[nodiscard]] auto q_binomial(std::int64_t n, std::int64_t k, const BigRational& q) -> Result<BigRational>;
// (r+1) phi s (q^(-n), a; b; q, z), a finite sum (17.4.1).
[[nodiscard]] auto exact_basic_hypergeometric(std::int64_t n, std::span<const BigRational> a, std::span<const BigRational> b,
                                              const BigRational& q, const BigRational& z) -> Result<BigRational>;
// The q-Stirling numbers a_(m, s)(q) and the q-Euler numbers A_(m, s)(q) of 17.3.9 and 17.3.8, q != 1:
// as q -> 1 the first are the Stirling numbers of the second kind.
[[nodiscard]] auto q_stirling(std::int64_t m, std::int64_t s, const BigRational& q) -> Result<BigRational>;
[[nodiscard]] auto q_euler_number(std::int64_t m, std::int64_t s, const BigRational& q) -> Result<BigRational>;

// The polynomial P with beta_n(x, q) = P(q^x) for the q-Bernoulli polynomials beta_n of 17.3.7. domain_error for
// q = 0 and for q^k = 1 with 1 <= k <= n + 1.
[[nodiscard]] auto q_bernoulli_polynomial(std::int64_t n, const BigRational& q) -> Result<BigRationalPoly>;

// (f(x) - f(qx)) / ((1 - q) x), the derivative for q = 1, and its inverse without a constant term (the q-integral from 0 to x).
[[nodiscard]] auto q_derivative(const BigRationalPoly& f, const BigRational& q) -> Result<BigRationalPoly>;
[[nodiscard]] auto q_antiderivative(const BigRationalPoly& f, const BigRational& q) -> Result<BigRationalPoly>;

// --- The q-Hahn class -----------------------------------------------------------------

// Q_n(x; alpha, beta, N; q), 0 <= n <= N (18.27.3).
[[nodiscard]] auto q_hahn(std::int64_t n, const BigRational& alpha, const BigRational& beta, std::int64_t N, const BigRational& q)
    -> Result<BigRationalPoly>;
// P_n(x; a, b, c; q) (18.27.5).
[[nodiscard]] auto big_q_jacobi(std::int64_t n, const BigRational& a, const BigRational& b, const BigRational& c, const BigRational& q)
    -> Result<BigRationalPoly>;
// p_n(x; a, b; q) (18.27.13).
[[nodiscard]] auto little_q_jacobi(std::int64_t n, const BigRational& a, const BigRational& b, const BigRational& q) -> Result<BigRationalPoly>;
// L_n^(alpha)(x; q) with a = q^alpha (18.27.15).
[[nodiscard]] auto q_laguerre(std::int64_t n, const BigRational& a, const BigRational& q) -> Result<BigRationalPoly>;
// S_n(x; q) (18.27.18).
[[nodiscard]] auto stieltjes_wigert(std::int64_t n, const BigRational& q) -> Result<BigRationalPoly>;
// h_n(x; q) and h~_n(x; q) (18.27.21, 18.27.23).
[[nodiscard]] auto discrete_q_hermite_1(std::int64_t n, const BigRational& q) -> Result<BigRationalPoly>;
[[nodiscard]] auto discrete_q_hermite_2(std::int64_t n, const BigRational& q) -> Result<BigRationalPoly>;

// --- The Askey-Wilson class ---------------------------------------------------------------

// p_n(x; a, b, c, d | q), symmetric in its four parameters, x = cos(theta) (18.28.1).
[[nodiscard]] auto askey_wilson(std::int64_t n, const BigRational& a, const BigRational& b, const BigRational& c, const BigRational& d,
                                const BigRational& q) -> Result<BigRationalPoly>;
// Q_n(x; a, b | q) = p_n(x; a, b, 0, 0 | q) (18.28.7). With 1 / q for q: the polynomials of 18.28(iv).
[[nodiscard]] auto al_salam_chihara(std::int64_t n, const BigRational& a, const BigRational& b, const BigRational& q) -> Result<BigRationalPoly>;
// C_n(x; beta | q) (18.28.13).
[[nodiscard]] auto continuous_q_ultraspherical(std::int64_t n, const BigRational& beta, const BigRational& q) -> Result<BigRationalPoly>;
// H_n(x | q) and h_n(x | q) = i^(-n) H_n(ix | 1/q) (18.28.16, 18.28.18).
[[nodiscard]] auto continuous_q_hermite(std::int64_t n, const BigRational& q) -> Result<BigRationalPoly>;
[[nodiscard]] auto continuous_q_inverse_hermite(std::int64_t n, const BigRational& q) -> Result<BigRationalPoly>;
// P_n^(alpha, beta)(x | q) with a = q^(alpha/2 + 1/4), b = q^(beta/2 + 1/4) and r = q^(1/2) (18.28.24).
[[nodiscard]] auto continuous_q_jacobi(std::int64_t n, const BigRational& a, const BigRational& b, const BigRational& r) -> Result<BigRationalPoly>;
// R_n(x; alpha, beta, gamma, delta | q), x = q^(-y) + gamma delta q^(y+1) (18.28.19). For any parameters
// without a zero denominator; the family is orthogonal and finite when one of alpha q, beta delta q,
// gamma q is q^(-N).
[[nodiscard]] auto q_racah(std::int64_t n, const BigRational& alpha, const BigRational& beta, const BigRational& gamma, const BigRational& delta,
                           const BigRational& q) -> Result<BigRationalPoly>;

}  // namespace nimblecas
