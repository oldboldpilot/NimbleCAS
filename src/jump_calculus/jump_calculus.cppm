// Symbolic stochastic calculus with jumps: Levy processes by their triplets and exponents, and equations
// that are driven by a compensated Poisson random measure.
// @author Olumuyiwa Oluwasanmi
//
// A Levy process X from 0 has E exp(s X_t) = exp(t kappa(s)) for s in a strip around the imaginary axis;
// its characteristic exponent is kappa(i u). Its jumps have the measure nu(dz) for each unit of time. The integrals against
// nu are found exactly from kappa and its derivatives, so they need no antiderivative of the density.
//
// Parameters may be symbols. That they are in the stated range is not checked for symbols, and is
// checked for numbers. The measure variable is always named "z" and the variable of the exponent "s"; parameters must not
// have these names.
//
// For processes with numerical parameters, their densities and their paths see nimblecas.processes; for simulation of
// jump diffusions, nimblecas.sde. As in nimblecas.stochastic_calculus, integrability is not checked.

export module nimblecas.jump_calculus;

import std;
import nimblecas.core;
import nimblecas.rng;
import nimblecas.symbolic;

export namespace nimblecas {

struct JumpAtom {
    Expr size;  // not 0
    Expr rate;  // the mean number of jumps of this size for each unit of time
};

struct LevyModel {
    Expr exponent;                  // kappa(s)
    Expr gaussian;                  // the variance of the continuous part, for each unit of time
    std::vector<JumpAtom> atoms;    // the discrete part of nu
    std::optional<Expr> positive;   // the density of nu at z > 0 and at z < 0; absent when it is 0, or
    std::optional<Expr> negative;   // when `density_known` is false
    bool density_known = true;
    std::optional<Expr> drift;      // X_t - drift t - the continuous martingale is the sum of the jumps;
                                    // absent when that sum diverges or the drift is not known
    std::optional<Expr> intensity;  // nu(R), absent when it is infinite or not known
    std::optional<Expr> lower;      // kappa is finite for lower < s < upper; absent when unlimited
    std::optional<Expr> upper;
};

// --- Standard processes. domain_error for a number outside the range --------------------------

[[nodiscard]] auto levy_brownian(const Expr& drift, const Expr& variance) -> Result<LevyModel>;  // variance >= 0
// Finitely many jump sizes. domain_error for a size 0 or a rate that is not positive.
[[nodiscard]] auto levy_jumps(std::vector<JumpAtom> atoms) -> Result<LevyModel>;
// Jumps at this rate with a normal law (Merton), and with the density p up exp(-up z) for z > 0 and
// (1 - p) down exp(down z) for z < 0 (Kou). rate, variance, up, down > 0, 0 <= p <= 1.
[[nodiscard]] auto levy_normal_jumps(const Expr& rate, const Expr& mean, const Expr& variance) -> Result<LevyModel>;
[[nodiscard]] auto levy_double_exponential_jumps(const Expr& rate, const Expr& p, const Expr& up, const Expr& down)
    -> Result<LevyModel>;
// X_t is gamma distributed with the shape a t and the rate b.
[[nodiscard]] auto levy_gamma(const Expr& a, const Expr& b) -> Result<LevyModel>;
// The time at which a Brownian motion with drift c first reaches the level d t; d, c > 0.
[[nodiscard]] auto levy_inverse_gaussian(const Expr& d, const Expr& c) -> Result<LevyModel>;
// Brownian motion with this drift and variance at a gamma time of mean t and variance `rate` t.
[[nodiscard]] auto levy_variance_gamma(const Expr& drift, const Expr& variance, const Expr& rate) -> Result<LevyModel>;
// kappa = d (sqrt(a^2 - b^2) - sqrt(a^2 - (b + s)^2)), |b| < a, d > 0. The density, which has a Bessel
// function, is not given.
[[nodiscard]] auto levy_normal_inverse_gaussian(const Expr& a, const Expr& b, const Expr& d) -> Result<LevyModel>;
// nu(dz) = c z^(-1 - alpha) exp(-decay z) dz on z > 0, 0 < alpha < 2, alpha not 1, c > 0; an alpha that is a
// symbol is taken to be below 1. For decay = 0, the
// stable case, alpha < 1 is required, the mean is infinite, and kappa(s) holds for s <= 0. Above alpha = 1 it is
// the process with mean 0. The process of Carr, Geman, Madan and Yor is a difference of two of these.
[[nodiscard]] auto levy_tempered_stable(const Expr& c, const Expr& alpha, const Expr& decay) -> Result<LevyModel>;

// --- Operations --------------------------------------------------------------------------------

// The sum of independent processes, and the process -X.
[[nodiscard]] auto levy_sum(const LevyModel& a, const LevyModel& b) -> Result<LevyModel>;
[[nodiscard]] auto levy_reflected(const LevyModel& a) -> Result<LevyModel>;
// X at the time of an independent increasing process: kappa_clock(kappa_X(s)). The measure is not given.
// That the clock increases is not checked, and the strip is left out.
[[nodiscard]] auto levy_subordinate(const LevyModel& x, const LevyModel& clock) -> Result<LevyModel>;
// The n-th cumulant of X_1; those of X_t are t times as large. n is 1 .. 12. undefined_value when it is infinite.
[[nodiscard]] auto levy_cumulant(const LevyModel& a, std::size_t n) -> Result<Expr>;

// The process under dQ/dP = exp(theta X_t - t kappa(theta)): kappa(s + theta) - kappa(theta), and nu
// times exp(theta z). domain_error for numbers outside the strip.
[[nodiscard]] auto esscher_transform(const LevyModel& a, const Expr& theta) -> Result<LevyModel>;
// The theta for which exp(X_t - r t) is a martingale under that measure, for a model without symbols:
// kappa(theta + 1) - kappa(theta) = r, whose left side increases. undefined_value when there is none, or none
// within 1e6; domain_error for a model with symbols.
[[nodiscard]] auto esscher_martingale_parameter(const LevyModel& a, double r) -> Result<double>;

// The integral of g(z) nu(dz), g a sum of terms c z^n exp(k z). With it, the sum of g(jump) over the jumps up to t minus
// t times the integral is a martingale, and the variance of that martingale is t times the integral of g^2.
// undefined_value when the integral diverges at 0, or needs a drift or an intensity that is not known;
// domain_error for another g.
[[nodiscard]] auto jump_compensator(const LevyModel& a, const Expr& g) -> Result<Expr>;

// --- Stochastic exponentials -------------------------------------------------------------------

// The exponential of Doleans-Dade of a semimartingale, from its continuous part at time t, the quadratic
// variation of that part, and its jumps up to t: exp(C - [C] / 2) times the product of (1 + jump).
[[nodiscard]] auto stochastic_exponential(const Expr& continuous, const Expr& bracket, std::span<const Expr> jumps) -> Result<Expr>;
// The process L with exp(L) = E(X), and the X with E(X) = exp(L), when the jumps have finitely many sizes; they
// become ln(1 + z) and exp(z) - 1. not_implemented when nu has a density; domain_error for a jump of -1 or below in the first.
[[nodiscard]] auto log_of_stochastic_exponential(const LevyModel& x) -> Result<LevyModel>;
[[nodiscard]] auto stochastic_logarithm(const LevyModel& l) -> Result<LevyModel>;
// The rate g with E[E(X)_t^n] = exp(g t), n = 0 .. 12.
[[nodiscard]] auto stochastic_exponential_growth(const LevyModel& x, std::size_t n) -> Result<Expr>;

// --- Equations ---------------------------------------------------------------------------------

// dX = drift dt + noise dW + integral of jump(X-, z) (N - nu dt)(dt, dz), of Ito, where N counts the jumps of
// `driver`; the drift and the continuous part of the driver are not used. All coefficients may depend on the time.
struct LevySde {
    std::string variable;
    Expr drift;
    Expr noise;
    Expr jump;  // in "z" and the variable
    LevyModel driver;
    std::string time{"t"};
};

struct LevyDifferential {
    Expr drift;  // with the integral of f(x + jump) - f(x) - jump f'(x) against nu
    Expr noise;
    Expr jump;   // f(x + jump) - f(x), against N - nu dt
};
// The formula of Ito and Levy for f(t, X). The errors are those of jump_compensator, and domain_error for an
// empty name, equal names or the name "z".
[[nodiscard]] auto ito_levy_formula(const LevySde& sde, const Expr& f) -> Result<LevyDifferential>;
// The generator, an integro-differential operator: the drift above without the derivative in time.
[[nodiscard]] auto levy_generator(const LevySde& sde, const Expr& f) -> Result<Expr>;
// The same operator before the integration: `local` + integral of `integrand` nu(dz). For any f.
struct IntegroDifferential {
    Expr local;
    Expr integrand;
};
[[nodiscard]] auto integro_differential_operator(const LevySde& sde, const Expr& f) -> Result<IntegroDifferential>;
// du/dt + L u - r u + g, which is zero for the expectation of Feynman and Kac.
[[nodiscard]] auto levy_feynman_kac_residual(const LevySde& sde, const Expr& u, const Expr& rate, const Expr& income) -> Result<Expr>;
// The equation under Q, where dQ/dP is the stochastic exponential of
//     integral of brownian dW + integral of (exp(tilt z) - 1) (N - nu dt).
// Under Q, dW - brownian dt is a Brownian motion and the jumps have the measure exp(tilt z) nu(dz).
// `brownian` may depend on t and X; `tilt` is constant.
[[nodiscard]] auto levy_girsanov(const LevySde& sde, const Expr& brownian, const Expr& tilt) -> Result<LevySde>;

// --- Exact simulation --------------------------------------------------------------------------

// A draw from the stable law with E exp(i u X) = exp(-|u|^alpha (1 - i beta tan(pi alpha / 2) sign u)), and for alpha = 1
// exp(-|u| (1 + i beta (2 / pi) sign(u) ln|u|)): the method of Chambers, Mallows and Stuck. 0 < alpha <= 2, |beta| <= 1; overflow where
// the draw is beyond the range of double, which small alpha make likely.
[[nodiscard]] auto draw_stable(double alpha, double beta, Rng& rng) -> Result<double>;
// The increment of levy_tempered_stable(c, alpha, decay) over the time t >= 0, 0 < alpha < 1, decay >= 0, by rejection
// from the stable law on equal steps. not_implemented for more than 3e5 steps, each of which takes at most e draws in the
// mean; there are c t gamma(1 - alpha) / alpha decay^alpha of them.
struct TemperedStable {
    double c;
    double alpha;
    double decay;
};
[[nodiscard]] auto draw_tempered_stable(const TemperedStable& law, double t, Rng& rng) -> Result<double>;

}  // namespace nimblecas
