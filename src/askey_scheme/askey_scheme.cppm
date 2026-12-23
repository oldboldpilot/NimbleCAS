// Exact orthogonal polynomials over the rationals (DLMF 18): the shifted families, the Jacobi, ultraspherical and
// Laguerre polynomials with rational parameters, the Hahn and Wilson classes, the polynomials of Bessel and Pollaczek,
// associated polynomials, and two families in two variables. The q-analogues are in nimblecas.q_polynomials.
// @author Olumuyiwa Oluwasanmi
//
// Polynomials are in x, or in the variable that is named, with the normalisation of DLMF. The parameters may have any
// value for which the coefficients are defined, also where the family is not orthogonal.
//
// domain_error: a negative order, n > N, or a denominator that is 0. not_implemented: an order above 200.

export module nimblecas.askey_scheme;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

export namespace nimblecas {

constexpr std::int64_t kMaxAskeyOrder = 200;

// --- Classical polynomials -----------------------------------------------------------

// T*_n(x) = T_n(2x - 1), U*_n(x) = U_n(2x - 1) and P*_n(x) = P_n(2x - 1) (18.7(i)).
[[nodiscard]] auto shifted_chebyshev_t(std::int64_t n) -> Result<BigRationalPoly>;
[[nodiscard]] auto shifted_chebyshev_u(std::int64_t n) -> Result<BigRationalPoly>;
[[nodiscard]] auto shifted_legendre(std::int64_t n) -> Result<BigRationalPoly>;
// P_n^(alpha, beta)(x), C_n^(lambda)(x) and L_n^(alpha)(x) (18.5(iii)).
[[nodiscard]] auto exact_jacobi(std::int64_t n, const BigRational& alpha, const BigRational& beta) -> Result<BigRationalPoly>;
[[nodiscard]] auto exact_ultraspherical(std::int64_t n, const BigRational& lambda) -> Result<BigRationalPoly>;
[[nodiscard]] auto exact_laguerre(std::int64_t n, const BigRational& alpha) -> Result<BigRationalPoly>;

// --- The Hahn class ---------------------------------------------------------------------

// Q_n(x; alpha, beta, N), 0 <= n <= N (18.20.5).
[[nodiscard]] auto hahn_polynomial(std::int64_t n, const BigRational& alpha, const BigRational& beta, std::int64_t N) -> Result<BigRationalPoly>;
// K_n(x; p, N), 0 <= n <= N (18.20.6).
[[nodiscard]] auto krawtchouk_polynomial(std::int64_t n, const BigRational& p, std::int64_t N) -> Result<BigRationalPoly>;
// M_n(x; beta, c) (18.20.7) and C_n(x; a) (18.20.8).
[[nodiscard]] auto meixner_polynomial(std::int64_t n, const BigRational& beta, const BigRational& c) -> Result<BigRationalPoly>;
[[nodiscard]] auto charlier_polynomial(std::int64_t n, const BigRational& a) -> Result<BigRationalPoly>;
struct GaussianRational {
    BigRational re;
    BigRational im;
};
// p_n(x; a, b, conj(a), conj(b)) (18.20.9), which has real coefficients.
[[nodiscard]] auto continuous_hahn_polynomial(std::int64_t n, const GaussianRational& a, const GaussianRational& b) -> Result<BigRationalPoly>;
// P_n^(lambda)(x; phi) with t = tan(phi / 2), so that cos(phi) and sin(phi) are rational (18.20.10).
[[nodiscard]] auto meixner_pollaczek_polynomial(std::int64_t n, const BigRational& lambda, const BigRational& t) -> Result<BigRationalPoly>;

// --- The Wilson class ---------------------------------------------------------------------

// W_n(y; a, b, c, d) and S_n(y; a, b, c) in y = x^2 (18.26.1, 18.26.2). They are symmetric in the parameters.
[[nodiscard]] auto wilson_polynomial(std::int64_t n, const BigRational& a, const BigRational& b, const BigRational& c, const BigRational& d) -> Result<BigRationalPoly>;
[[nodiscard]] auto continuous_dual_hahn_polynomial(std::int64_t n, const BigRational& a, const BigRational& b, const BigRational& c) -> Result<BigRationalPoly>;
// R_n(y (y + gamma + delta + 1); alpha, beta, gamma, delta) (18.26.3) and R_n(y (y + gamma + delta + 1); gamma, delta, N)
// (18.26.4), as polynomials in the first argument. 0 <= n <= N.
[[nodiscard]] auto racah_polynomial(std::int64_t n, const BigRational& alpha, const BigRational& beta, const BigRational& gamma, const BigRational& delta) -> Result<BigRationalPoly>;
[[nodiscard]] auto dual_hahn_polynomial(std::int64_t n, const BigRational& gamma, const BigRational& delta, std::int64_t N) -> Result<BigRationalPoly>;

// --- Other families -------------------------------------------------------------------------

// y_n(x; a) = 2F0(-n, n + a - 1; ; -x / 2) (18.34.1).
[[nodiscard]] auto bessel_polynomial(std::int64_t n, const BigRational& a) -> Result<BigRationalPoly>;
// P_n^(lambda)(x; a, b, c) (18.35.2): the coefficients of the recurrence have n + c for n.
[[nodiscard]] auto pollaczek_polynomial(std::int64_t n, const BigRational& lambda, const BigRational& a, const BigRational& b, const BigRational& c) -> Result<BigRationalPoly>;
// The associated polynomials of 18.30: the recurrence of the family with n + c for n, started with 0 for the order -1 and 1 for the
// order 0. Associated
// Legendre polynomials are the case alpha = beta = 0.
[[nodiscard]] auto associated_jacobi(std::int64_t n, const BigRational& alpha, const BigRational& beta, const BigRational& c) -> Result<BigRationalPoly>;
[[nodiscard]] auto associated_laguerre(std::int64_t n, const BigRational& alpha, const BigRational& c) -> Result<BigRationalPoly>;
[[nodiscard]] auto associated_hermite(std::int64_t n, const BigRational& c) -> Result<BigRationalPoly>;
// R_(m,n)^(alpha)(z) (18.37.1) is the sum of c_j z^(m - j) conj(z)^(n - j); the result has c_0, .., c_min(m, n).
[[nodiscard]] auto disk_polynomial(std::int64_t m, std::int64_t n, const BigRational& alpha) -> Result<std::vector<BigRational>>;
// P_(m,n)^(alpha, beta, gamma)(x, y), 0 <= n <= m (18.37.7) is the sum of p_k(x) y^k; the result has p_0, .., p_n.
[[nodiscard]] auto triangle_polynomial(std::int64_t m, std::int64_t n, const BigRational& alpha, const BigRational& beta, const BigRational& gamma) -> Result<std::vector<BigRationalPoly>>;

}  // namespace nimblecas
