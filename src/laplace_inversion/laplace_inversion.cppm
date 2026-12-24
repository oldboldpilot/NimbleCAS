// NimbleCAS: values f(t) of the inverse Laplace transform of an F(s) that is given as a function, by numerical integration.
// @author Olumuyiwa Oluwasanmi
//
// For a formula F with a known inverse, nimblecas.laplace.inverse_laplace gives f itself. Here f(t) is a number for one t > 0, from values of F: on a
// hyperbola around the singularities (Weideman and Trefethen, Math. Comp. 76 (2007) 1341), on a vertical line as a Fourier series summed by the epsilon
// algorithm (de Hoog, Knight and Stokes, SIAM J. Sci. Stat. Comput. 3 (1982) 357), or at real s only (Gaver and Stehfest, Comm. ACM 13 (1970) 47).
//
// Everywhere f is real, so F(conj(s)) = conj(F(s)); domain_error where one value of F shows that this is not so. Errors of F are given back.

export module nimblecas.laplace_inversion;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.big_complex;

export namespace nimblecas {

using LaplaceImage = std::function<Result<std::complex<double>>(std::complex<double>)>;

// Where F is not analytic: only for Re s <= abscissa and |Im s| <= height. With a finite height F has to tend to 0 for large |s| in all directions,
// which a delay exp(-c s) does not. These are statements of the caller: wrong ones can give a wrong value with a small error.
struct LaplaceSingularities {
    double abscissa = 0.0;
    double height = std::numeric_limits<double>::infinity();
};
// The error is an estimate from results with different numbers of points, no proof.
struct LaplaceEstimate {
    double value = 0.0;
    double error = 0.0;
};

// f(t): on the hyperbola for height * t <= 4, else on the line. domain_error unless t > 0; overflow; not_converged where the estimated error is so large
// that no digits are left, as next to a jump of f; not_implemented for a finite height * t above 15000. On the line F is taken at heights up to 380 / t at
// least: f(t) with faster oscillations than that needs a finite height, without it the value can be wrong with a small error.
// The line also adds about 10^-14 exp(-4 t abscissa) f(5 t), which is not in the estimated error.
[[nodiscard]] auto inverse_laplace_at(const LaplaceImage& f, double t, const LaplaceSingularities& where = {}) -> Result<LaplaceEstimate>;
// The same for a formula in s; domain_error for other symbols.
[[nodiscard]] auto inverse_laplace_at(const Expr& f, std::string_view s, double t, const LaplaceSingularities& where = {}) -> Result<LaplaceEstimate>;

// f(t) is about the sum of Re(weight F(s)), for singularities with Re s <= abscissa on the real axis: the hyperbola with n points above the axis. The
// error is about 10^-n + 2^-52 exp(0.35 n). The points depend on t. 1 <= n <= 200.
struct LaplaceNode {
    std::complex<double> s;
    std::complex<double> weight;
};
[[nodiscard]] auto laplace_contour(double t, std::int64_t n, double abscissa = 0.0) -> Result<std::vector<LaplaceNode>>;

// From values at real s > abscissa only. This problem is badly posed: values of F in double precision give about 4 to 6 digits of a smooth f without fast
// oscillations. The big form has no such limit.
[[nodiscard]] auto inverse_laplace_from_real(const std::function<Result<double>(double)>& f, double t, double abscissa = 0.0) -> Result<LaplaceEstimate>;

// With any number of digits: F as a function of balls. The radius bounds all errors of rounding; the error of the method in it is an estimate as above.
// It is at most about 2^-prec |f(t)|, or 2^(-2 prec) for a value near 0. 2 <= prec <= 10000; the height finite, height * t <= 1000.
using BigLaplaceImage = std::function<balls::ComplexBall(const balls::ComplexArithmetic&, const balls::ComplexBall&)>;
[[nodiscard]] auto big_inverse_laplace_at(const BigLaplaceImage& f, const BigRational& t, const LaplaceSingularities& where, std::int64_t prec) -> Result<balls::Bounded>;
// From real s only, f analytic about the half line t > 0. 2 <= prec <= 1000; not_converged for one that oscillates much.
using BigRealLaplaceImage = std::function<balls::Ball(const balls::Arithmetic&, const balls::Ball&)>;
[[nodiscard]] auto big_inverse_laplace_from_real(const BigRealLaplaceImage& f, const BigRational& t, double abscissa, std::int64_t prec) -> Result<balls::Bounded>;

}  // namespace nimblecas
