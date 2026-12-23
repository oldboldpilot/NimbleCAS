// q-functions of complex arguments: shifted factorials, q-gamma and q-beta, q-exponential and
// q-trigonometric functions, basic hypergeometric series and those of Appell (DLMF 5.18, 17).
// @author Olumuyiwa Oluwasanmi
//
// (a; q)_n = (1 - a)(1 - aq) .. (1 - aq^(n-1)). The arithmetic has 512 bits, and a value of which
// fewer than 60 bits are certain is refused; the relative error of the modulus is a few units of
// 2^-53 for the arguments as given. A parameter such as q^(-n) is usually not a double, so a series
// that should end does not end exactly: terminating_basic_hypergeometric takes n instead, and gives 0
// when its terms cancel to less than an error of below 2^-400.
//
// domain_error: an argument that is not finite, a pole hit exactly, or a series that has no value.
// overflow: the modulus is above the range of double; below the range the value is 0.
// not_implemented: more than 300000 terms or factors are needed (|q| near 1), or too many digits cancel.

export module nimblecas.q_functions;

import std;
import nimblecas.core;

export namespace nimblecas {

// --- Shifted factorials and gamma -------------------------------------------------

// (a; q)_n for every integer n and every q; (a; q)_(-n) = 1 / (a q^(-n); q)_n.
[[nodiscard]] auto q_pochhammer(std::complex<double> a, std::complex<double> q, std::int64_t n) -> Result<std::complex<double>>;
// (a; q)_infinity, |q| < 1.
[[nodiscard]] auto q_pochhammer_infinite(std::complex<double> a, std::complex<double> q) -> Result<std::complex<double>>;
// Gamma_q(z) for 0 < q < 1, which tends to Gamma(z) as q -> 1. not_implemented for |z| > 1e6, and for
// 1 - q < 1e-4 when |z| (1 - q) is above about 2.
[[nodiscard]] auto q_gamma(std::complex<double> z, double q) -> Result<std::complex<double>>;
// Gamma_q(a) Gamma_q(b) / Gamma_q(a + b).
[[nodiscard]] auto q_beta(std::complex<double> a, std::complex<double> b, double q) -> Result<std::complex<double>>;
// The q-Bernoulli polynomial beta_n(x, q) of 17.3.7 for q > 0, and B_n(x) at q = 1; not_implemented for n > 1000. It is
// a polynomial in q^x: nimblecas.q_polynomials has its coefficients.
[[nodiscard]] auto q_bernoulli(std::int64_t n, std::complex<double> x, double q) -> Result<std::complex<double>>;

// --- Exponential and trigonometric functions -----------------------------------------

// DLMF 17.3 for |q| < 1. Small letters, from e_q(x) = 1 / ((1-q)x; q)_inf, are meromorphic in x; capital
// letters, from E_q(x) = (-(1-q)x; q)_inf, are entire. e_q(x) E_q(-x) = 1.
[[nodiscard]] auto small_q_exponential(std::complex<double> x, std::complex<double> q) -> Result<std::complex<double>>;
[[nodiscard]] auto big_q_exponential(std::complex<double> x, std::complex<double> q) -> Result<std::complex<double>>;
[[nodiscard]] auto small_q_sine(std::complex<double> x, std::complex<double> q) -> Result<std::complex<double>>;
[[nodiscard]] auto small_q_cosine(std::complex<double> x, std::complex<double> q) -> Result<std::complex<double>>;
[[nodiscard]] auto big_q_sine(std::complex<double> x, std::complex<double> q) -> Result<std::complex<double>>;
[[nodiscard]] auto big_q_cosine(std::complex<double> x, std::complex<double> q) -> Result<std::complex<double>>;

// --- Basic hypergeometric series ----------------------------------------------------------

// r phi s (a; b; q, z) of DLMF 17.4.1, |q| != 1. For |q| < 1 and r = s + 1 also the continuation to
// |z| >= 1, which has poles at z = q^(-k). For |q| > 1 the sum of 17.4.1, or its continuation, when no
// parameter is 0. A series that diverges is not_implemented.
[[nodiscard]] auto basic_hypergeometric(std::span<const std::complex<double>> a, std::span<const std::complex<double>> b,
                                        std::complex<double> q, std::complex<double> z) -> Result<std::complex<double>>;
// (r+1) phi s (q^(-n), a; b; q, z), a sum of n + 1 terms for any q other than 0. domain_error for n < 0.
[[nodiscard]] auto terminating_basic_hypergeometric(std::int64_t n, std::span<const std::complex<double>> a,
                                                    std::span<const std::complex<double>> b, std::complex<double> q,
                                                    std::complex<double> z) -> Result<std::complex<double>>;
// The bilateral r psi s of DLMF 17.4.3, 0 < |q| < 1, r <= s, where it converges: |b1 .. bs / (a1 .. ar)| < |z|,
// and |z| < 1 when r = s. not_implemented elsewhere.
[[nodiscard]] auto bilateral_basic_hypergeometric(std::span<const std::complex<double>> a, std::span<const std::complex<double>> b,
                                                  std::complex<double> q, std::complex<double> z) -> Result<std::complex<double>>;

// --- Appell's functions ---------------------------------------------------------------------

// Phi^(1) .. Phi^(4) of DLMF 17.4.5 - 17.4.8 for |q| < 1, |x| < 1, |y| < 1. The first is a single sum. The
// others are double sums, and for |x| or |y| near 1 sums of products of single series. not_implemented when more
// than 300000 terms are needed: |q| above about 0.99 with |x| or |y| above about 0.8.
[[nodiscard]] auto q_appell_1(std::complex<double> a, std::complex<double> b, std::complex<double> b2, std::complex<double> c,
                              std::complex<double> q, std::complex<double> x, std::complex<double> y) -> Result<std::complex<double>>;
[[nodiscard]] auto q_appell_2(std::complex<double> a, std::complex<double> b, std::complex<double> b2, std::complex<double> c,
                              std::complex<double> c2, std::complex<double> q, std::complex<double> x, std::complex<double> y)
    -> Result<std::complex<double>>;
[[nodiscard]] auto q_appell_3(std::complex<double> a, std::complex<double> a2, std::complex<double> b, std::complex<double> b2,
                              std::complex<double> c, std::complex<double> q, std::complex<double> x, std::complex<double> y)
    -> Result<std::complex<double>>;
[[nodiscard]] auto q_appell_4(std::complex<double> a, std::complex<double> b, std::complex<double> c, std::complex<double> c2,
                              std::complex<double> q, std::complex<double> x, std::complex<double> y) -> Result<std::complex<double>>;

}  // namespace nimblecas
