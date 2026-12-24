// Symbolic stochastic calculus for diffusions with jumps.
// @author Olumuyiwa Oluwasanmi
//
// The process X = (X_1 .. X_n) satisfies
//     dX_i = a_i(t, X) dt + sum_j b_ij(t, X) dW_j + sum_k c_ik(t, X-) dN_k,
// W a Brownian motion with d[W_j, W_k] = rho_jk dt, and N_k independent Poisson processes with the
// intensities lambda_k(t, X-), independent of W. The jump terms are not compensated.
//
// The value of the integral against W depends on where in each step b is evaluated: at the fraction
// alpha of the step. alpha = 0 is the integral of Ito, 1/2 that of Stratonovich, 1 the backward
// (Haenggi-Klimontovich) integral. A Sde carries its alpha, and every function here respects it.
//
// The results are formal: that a solution exists, that derivatives and expectations may be
// interchanged, and that a local martingale is a martingale, is not checked.

export module nimblecas.stochastic_calculus;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;

export namespace nimblecas {

using ExprRow = std::vector<Expr>;

struct JumpTerm {
    ExprRow size;     // c_ik, one entry for each variable
    Expr intensity;   // lambda_k
};

struct Sde {
    std::vector<std::string> variables;
    ExprRow drift;                      // a_i
    std::vector<ExprRow> noise;         // b_ij, a row for each variable
    std::vector<ExprRow> correlation{}; // rho; empty for independent Brownian motions
    std::vector<JumpTerm> jumps{};
    Rational alpha{};                   // 0: Ito
    std::string time{"t"};
};

// The differential of a function of X, in the same form as the equation of X.
struct Differential {
    Expr drift;
    ExprRow noise;  // one entry for each Brownian motion
    ExprRow jumps;  // f(t, X- + c_k) - f(t, X-), one entry for each Poisson process
};

// domain_error unless the sizes agree, the names are distinct, not empty and not the time, alpha is
// in [0, 1], and rho, when given, is symmetric with a unit diagonal. That rho is positive
// semidefinite is not checked. Every function below begins with this check.
[[nodiscard]] auto check_sde(const Sde& sde) -> Result<void>;

// The same process with its integral written for another alpha: the drift changes by
// (alpha_old - alpha_new) sum_jkl b_kj rho_jl d b_il / dx_k.
[[nodiscard]] auto convert_integral(const Sde& sde, const Rational& alpha) -> Result<Sde>;

// The formula of Ito for f(t, X), for the alpha of the equation. With alpha = 1/2 it is the
// ordinary chain rule.
[[nodiscard]] auto ito_formula(const Sde& sde, const Expr& f) -> Result<Differential>;

// The density of the quadratic covariation of the continuous parts, d[f(X), g(X)]^c / dt.
[[nodiscard]] auto covariation(const Sde& sde, const Expr& f, const Expr& g) -> Result<Expr>;

// The generator L f, without the derivative in time: sum a_i f_i + 1/2 sum (b rho b^T)_ij f_ij +
// sum lambda_k (f(x + c_k) - f(x)), with a the drift for alpha = 0.
[[nodiscard]] auto generator(const Sde& sde, const Expr& f) -> Result<Expr>;

// The adjoint L* p of the generator, so that dp/dt = L* p is the Fokker-Planck (forward Kolmogorov)
// equation of the density. not_implemented when there are jumps.
[[nodiscard]] auto fokker_planck(const Sde& sde, const Expr& density) -> Result<Expr>;

// du/dt + L u - r u + g. It is zero when u(t, x) is the expectation of Feynman-Kac: the discounted
// final value plus the running income g, discounted at the rate r. r = g = 0 gives the backward
// Kolmogorov equation.
[[nodiscard]] auto feynman_kac_residual(const Sde& sde, const Expr& u, const Expr& rate, const Expr& income)
    -> Result<Expr>;

struct GirsanovResult {
    Sde sde;               // the equation of X under Q, driven by dW^Q = dW + rho theta dt
    Differential log_density;  // of log dQ/dP, under P
    Expr novikov;          // Q is a probability if E exp(integral of this dt) is finite: not checked
};
// The change of measure with the kernel theta(t, x), one entry for each Brownian motion:
// dQ/dP = exp(-integral theta . dW - 1/2 integral theta^T rho theta dt). The integrals are those
// of Ito, and the result keeps the alpha of the equation. Jumps are not affected.
[[nodiscard]] auto girsanov(const Sde& sde, const ExprRow& theta) -> Result<GirsanovResult>;

enum class Martingale : std::uint8_t {
    local,      // the drift is identically 0: proved
    no,         // the drift is not 0 at a point that was evaluated
    undecided,
};
// Whether f(t, X), with its jumps compensated, is a local martingale.
[[nodiscard]] auto martingale_test(const Sde& sde, const Expr& f) -> Result<Martingale>;

// --- One dimension -----------------------------------------------------------

// For dX = a(x) dt + b(x) dW: Y = F(X), F' = 1 / b, has unit noise. Returns F and the drift of Y
// as functions of x. not_implemented when the integral has no form that is known here.
struct LampertiResult {
    Expr transform;
    Expr drift;
};
[[nodiscard]] auto lamperti_transform(const Sde& sde) -> Result<LampertiResult>;

// exp(2 integral a / b^2 dx) / b^2, a the drift for alpha = 0: the density without probability
// current, up to a constant factor. It is the stationary density if its integral is finite, which
// is not checked.
[[nodiscard]] auto stationary_density(const Sde& sde) -> Result<Expr>;

// The linear equation dX = (a X + c) dt + (b X + d) dW of Ito with constant coefficients and
// X(0) = x0: the mean and variance at time t. The coefficients may be symbols; the cases with a
// vanishing denominator (a = 0, a = -b^2, 2a = -b^2) are recognised when it simplifies to 0.
struct Moments {
    Expr mean;
    Expr variance;
};
[[nodiscard]] auto linear_sde_moments(const Expr& a, const Expr& c, const Expr& b, const Expr& d, const Expr& x0,
                                      std::string_view time = "t") -> Result<Moments>;

// The solution x0 exp((a - b^2 / 2) t + b W) of dX = a X dt + b X dW, of Ito, constant a and b.
[[nodiscard]] auto geometric_brownian_motion(const Expr& a, const Expr& b, const Expr& x0,
                                             std::string_view time = "t", std::string_view brownian = "W")
    -> Result<Expr>;

// The iterated integral of Ito of 1, dW(t_1) .. dW(t_n) over 0 < t_1 < .. < t_n < t, as a
// polynomial in W(t) and t: t^(n/2) He_n(W / sqrt t) / n!. domain_error for n above 20.
[[nodiscard]] auto iterated_ito_integral(std::size_t n, std::string_view time = "t", std::string_view brownian = "W")
    -> Result<Expr>;

}  // namespace nimblecas
