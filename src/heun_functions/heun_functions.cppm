// Heun's functions (DLMF 31): the local solution Hl at z = 0, the functions Hf that are analytic at 0 and 1, and
// the polynomials Hp, for the equation
//   w'' + (gamma / z + delta / (z - 1) + epsilon / (z - a)) w' + (alpha beta z - q) / (z (z - 1) (z - a)) w = 0
// with epsilon = alpha + beta + 1 - gamma - delta.
//
// Accuracy: within 4 units of the last place of the modulus of the result, near the zeros too; not_implemented
// where 512 bits do not reach, for Hl also when |z| is above about 1e30 or when 1 or a is very close to the line from 0 to z.
//
// Errors: domain_error for an argument that is not finite, for a = 0, and for gamma = 0, -1, ..; for the others
// see the functions. overflow above the range of double.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.heun_functions;

import std;
import nimblecas.core;

export namespace nimblecas {

struct HeunParameters {
    std::complex<double> a;
    std::complex<double> q;
    std::complex<double> alpha;
    std::complex<double> beta;
    std::complex<double> gamma;
    std::complex<double> delta;
};

// Hl(a, q; alpha, beta, gamma, delta; z) with Hl = 1 at z = 0 (31.3.1), and its derivative in z, continued along
// the straight line from 0 to z. domain_error when 1 or a lies on that line: the function is cut from there
// outwards.
[[nodiscard]] auto heun_l(const HeunParameters& p, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto heun_l_derivative(const HeunParameters& p, std::complex<double> z) -> Result<std::complex<double>>;

// (0,1)Hf_m (31.4) for real a > 1, alpha, beta, gamma, delta > 0. The eigenvalues q_m fall with m, which is the
// number of zeros between 0 and 1; Hf_m = Hl(a, q_m; ..) is analytic for |z| < a. domain_error for m < 0,
// for parameters outside of these ranges and for |z| >= a; not_implemented for m > 300 and a below about 1.4.
struct HeunRealParameters {
    double a;
    double alpha;
    double beta;
    double gamma;
    double delta;
};
[[nodiscard]] auto heun_f_eigenvalue(int m, const HeunRealParameters& p) -> Result<double>;
[[nodiscard]] auto heun_f(int m, const HeunRealParameters& p, std::complex<double> z) -> Result<std::complex<double>>;

// Hp_(n,m) (31.5): Hl for alpha = -n and the m-th of the n + 1 eigenvalues q in ascending order. alpha of p is
// not used. The eigenvalues are real and simple for real a and beta > 0, where the middle one of the points
// 0, 1 and a on the real line must have a positive parameter (gamma for 0, delta for 1, epsilon for a); domain_error otherwise and
// unless 0 <= m <= n. not_implemented for n > 300.
[[nodiscard]] auto heun_p_eigenvalue(int n, int m, const HeunRealParameters& p) -> Result<double>;
[[nodiscard]] auto heun_p(int n, int m, const HeunRealParameters& p, std::complex<double> z) -> Result<std::complex<double>>;

}  // namespace nimblecas
