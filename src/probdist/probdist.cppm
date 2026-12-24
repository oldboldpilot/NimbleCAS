// NimbleCAS exact symbolic probability-distribution catalog (ROADMAP §7.7.3 /
// §7.7.4 / §7.7.6): generating functions, moments, cumulants, and tail bounds.
// @author Olumuyiwa Oluwasanmi
//
// This module is an EXACT SYMBOLIC catalog. For each standard distribution it
// returns the moment generating function M_X(t) — and, for the lattice/discrete
// families, the probability generating function G_X(z) — together with the mean
// and variance, all as `Expr` trees in the parameter symbols and a transform
// variable ("t" for the MGF, "z" for the PGF). Nothing is numeric: a parameter
// such as p, lambda, mu, or sigma^2 is a symbol (or any caller-supplied `Expr`),
// and every result is the expression it mathematically IS.
//
// Honesty boundary (Rule 32 — nothing throws; fallible steps return a MathError):
//   * Generating functions, mean, variance: exact closed-form `Expr`, built by
//     hand from the standard definitions. These never fail. Where a family's MGF
//     (or PGF) has no elementary closed form or does not exist at all, the field
//     is std::nullopt — an honest not-available signal, never a fabricated form.
//   * Integral transforms (characteristic function, factorial moment, Laplace-
//     Stieltjes) are formal substitutions / derivatives of a supplied generating
//     function; factorial_moment may return an exact-but-unsimplified `Expr`.
//   * raw_moment / cumulant: the k-th raw moment is [d^k/dt^k M_X(t)]_{t=0} and
//     the k-th cumulant is [d^k/dt^k log M_X(t)]_{t=0}, computed by iterating
//     `nimblecas.diff::differentiate` and substituting t = 0, then running
//     `simplify`. The RESULT IS EXACT symbolically. It may not be maximally
//     simplified — if the engine cannot fold it to the textbook closed form the
//     (correct) unsimplified derivative `Expr` is returned; a plausible-but-wrong
//     "cleaned up" answer is NEVER fabricated. A failure inside differentiation
//     or simplification (e.g. overflow) is propagated as its MathError.
//   * Tail bounds: each function returns the exact bounding `Expr` (the RHS of a
//     classical inequality). It is an exact inequality under the hypotheses
//     stated in docs/reference/probdist.md — not a claim of tightness. The
//     Chernoff helper returns the PRE-optimization bound e^{-t*alpha}*M_X(t); the
//     infimum over t > 0 is the caller's to take.
//
// Division is represented as multiplication by a reciprocal power,
// x^(-1) = Expr::power(x, Expr::integer(-1)), matching the rest of the engine
// (see nimblecas.diff); no `Expr::rational` is required by this module.

export module nimblecas.probdist;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// Names of the transform variables. The MGF is a function of "t"; the PGF is a
// function of "z". raw_moment / cumulant differentiate with respect to "t".
inline constexpr std::string_view mgf_variable = "t";
inline constexpr std::string_view pgf_variable = "z";
// The Laplace–Stieltjes transform variable: LST(s) = M_X(-s), a function of "s".
inline constexpr std::string_view laplace_variable = "s";

// The exact symbolic transform data of one distribution. `pgf` is present only
// for the discrete (integer-supported) families; it is std::nullopt otherwise.
// `mgf` is std::nullopt for the families whose moment generating function has no
// elementary closed form (Hypergeometric, Beta), or does not exist as a function
// on a neighbourhood of t = 0 at all (Student-t, Pareto, Log-normal, Weibull) —
// see the honesty boundary below. A not-available MGF is signalled by the empty
// optional; a plausible-but-wrong closed form is NEVER fabricated in its place.
struct DistInfo {
    std::optional<Expr> mgf;     // moment generating function  M_X(t) = E[e^{tX}]
    std::optional<Expr> pgf;     // probability generating fn    G_X(z) = E[z^X]
    Expr mean;                   // E[X]
    Expr variance;               // Var(X)
};

// --- Distribution catalog -------------------------------------------------
// Every parameter is a caller-supplied symbolic `Expr` (typically a symbol such
// as Expr::symbol("p")). None of these constructors can fail.

// Bernoulli(p):  MGF 1 - p + p e^t ;  PGF 1 - p + p z ;  mean p ;  var p(1-p).
[[nodiscard]] auto bernoulli(const Expr& p) -> DistInfo;

// Binomial(n, p): MGF (1 - p + p e^t)^n ; PGF (1 - p + p z)^n ;
//                 mean n p ; var n p (1-p).
[[nodiscard]] auto binomial(const Expr& n, const Expr& p) -> DistInfo;

// Poisson(lambda): MGF exp(lambda(e^t - 1)) ; PGF exp(lambda(z - 1)) ;
//                  mean lambda ; var lambda.
[[nodiscard]] auto poisson(const Expr& lambda) -> DistInfo;

// Geometric(p), support k = 1, 2, ... (number of trials up to first success):
//   PGF  p z / (1 - (1-p) z) ;  MGF  p e^t / (1 - (1-p) e^t) ;
//   mean 1/p ;  var (1-p)/p^2.
[[nodiscard]] auto geometric(const Expr& p) -> DistInfo;

// Exponential(lambda) (continuous): MGF lambda/(lambda - t) ;
//   mean 1/lambda ; var 1/lambda^2 ; no PGF.
[[nodiscard]] auto exponential(const Expr& lambda) -> DistInfo;

// Normal(mu, sigma2) where sigma2 = sigma^2 is the variance (continuous):
//   MGF exp(mu t + sigma2 t^2 / 2) ; mean mu ; var sigma2 ; no PGF.
[[nodiscard]] auto normal(const Expr& mu, const Expr& sigma2) -> DistInfo;

// Gamma(alpha, theta) with shape alpha and scale theta (continuous):
//   MGF (1 - theta t)^(-alpha) ; mean alpha theta ; var alpha theta^2 ; no PGF.
[[nodiscard]] auto gamma(const Expr& alpha, const Expr& theta) -> DistInfo;

// Discrete Uniform on the integers {a, a+1, ..., b}, a <= b, with n = b - a + 1
// equally likely values:
//   PGF  (z^a - z^(b+1)) / (n (1 - z)) ;  MGF  (e^(a t) - e^((b+1) t)) / (n (1 - e^t)) ;
//   mean (a + b)/2 ;  var (n^2 - 1)/12.
[[nodiscard]] auto discrete_uniform(const Expr& a, const Expr& b) -> DistInfo;

// Negative Binomial(r, p): number of failures X in {0, 1, 2, ...} before the
// r-th success (Pascal convention):
//   PGF  (p / (1 - (1-p) z))^r ;  MGF  (p / (1 - (1-p) e^t))^r ;
//   mean r(1-p)/p ;  var r(1-p)/p^2.
[[nodiscard]] auto negative_binomial(const Expr& r, const Expr& p) -> DistInfo;

// Hypergeometric(N, K, n): draw n without replacement from N items, K of which
// are successes. The MGF/PGF are Gauss hypergeometric ( ~ 2F1 ) forms with NO
// elementary closed form, so both are std::nullopt (honest not-available signal):
//   mean n K / N ;  var n (K/N)((N-K)/N)((N-n)/(N-1)).
[[nodiscard]] auto hypergeometric(const Expr& N, const Expr& K, const Expr& n) -> DistInfo;

// Continuous Uniform(a, b), a < b (continuous):
//   MGF (e^(t b) - e^(t a)) / (t (b - a)) ; mean (a+b)/2 ; var (b-a)^2/12 ; no PGF.
[[nodiscard]] auto continuous_uniform(const Expr& a, const Expr& b) -> DistInfo;

// Chi-squared(k) with k degrees of freedom (continuous):
//   MGF (1 - 2 t)^(-k/2) ; mean k ; var 2 k ; no PGF.
[[nodiscard]] auto chi_squared(const Expr& k) -> DistInfo;

// Student-t(nu) with nu degrees of freedom (continuous). The MGF DOES NOT EXIST
// (the integral E[e^{tX}] diverges for every t != 0), so mgf is std::nullopt:
//   mean 0 (defined for nu > 1) ; var nu/(nu - 2) (defined for nu > 2) ; no PGF.
[[nodiscard]] auto student_t(const Expr& nu) -> DistInfo;

// Beta(alpha, beta) on (0, 1) (continuous). The MGF is a confluent hypergeometric
// ( ~ 1F1 ) function with no elementary closed form, so mgf is std::nullopt:
//   mean alpha/(alpha+beta) ; var alpha beta / ((alpha+beta)^2 (alpha+beta+1)) ; no PGF.
[[nodiscard]] auto beta(const Expr& alpha, const Expr& beta) -> DistInfo;

// Weibull(k, lambda) with shape k and scale lambda (continuous). The MGF has no
// elementary closed form (an infinite series of Gamma values), so mgf is
// std::nullopt; the mean/variance use the Gamma function apply("gamma", .):
//   mean lambda * Gamma(1 + 1/k) ;
//   var  lambda^2 * ( Gamma(1 + 2/k) - Gamma(1 + 1/k)^2 ) ; no PGF.
[[nodiscard]] auto weibull(const Expr& k, const Expr& lambda) -> DistInfo;

// Pareto(xm, alpha) with scale xm > 0 and shape alpha > 0 (continuous). The MGF
// does not exist for any t > 0, so mgf is std::nullopt:
//   mean alpha xm/(alpha - 1) (defined for alpha > 1) ;
//   var  xm^2 alpha / ((alpha - 1)^2 (alpha - 2)) (defined for alpha > 2) ; no PGF.
[[nodiscard]] auto pareto(const Expr& xm, const Expr& alpha) -> DistInfo;

// Log-normal(mu, sigma2): X = e^Y with Y ~ Normal(mu, sigma2) and sigma2 = the
// variance of the underlying normal. The MGF DOES NOT EXIST (diverges for every
// t > 0), so mgf is std::nullopt, but the moments still have closed forms:
//   mean exp(mu + sigma2/2) ;
//   var  (exp(sigma2) - 1) exp(2 mu + sigma2) ; no PGF.
[[nodiscard]] auto lognormal(const Expr& mu, const Expr& sigma2) -> DistInfo;

// --- Moments and cumulants from the MGF -----------------------------------

// k-th raw moment  E[X^k] = [ d^k/dt^k M_X(t) ]_{t=0}. Differentiates `mgf`
// k times with respect to "t" (nimblecas.diff), substitutes t = 0, and
// simplifies. k = 0 yields M_X(0) = 1. Exact; may be unsimplified. An MGF that has the
// form 0/0 at t = 0, as those of the uniform distributions, is expanded in a series there.
// Propagates a MathError raised by differentiation or simplification.
[[nodiscard]] auto raw_moment(const Expr& mgf, std::size_t k) -> Result<Expr>;

// k-th cumulant  kappa_k = [ d^k/dt^k log M_X(t) ]_{t=0}, with the cumulant
// generating function taken as log M_X(t) = ln(M_X(t)). kappa_1 is the mean and
// kappa_2 is the variance. Exact; may be unsimplified. Same error propagation.
[[nodiscard]] auto cumulant(const Expr& mgf, std::size_t k) -> Result<Expr>;

// --- Integral transforms of the MGF/PGF -----------------------------------

// Characteristic function  phi_X(t) = E[e^{i t X}] = M_X(i t), formed by the
// symbolic substitution t -> i*t where the imaginary unit i is represented as
// (-1)^(1/2) = Expr::power(Expr::integer(-1), Expr::power(Expr::integer(2),
// Expr::integer(-1))). No simplification of the resulting i^2 = -1 is performed;
// the result is the exact substituted `Expr`. Unlike the MGF, phi_X always
// exists, but this helper only performs the formal substitution on a supplied
// MGF expression (pass one only when the MGF is available).
[[nodiscard]] auto characteristic_function(const Expr& mgf) -> Expr;

// k-th factorial moment  E[X (X-1) ... (X-k+1)] = [ d^k/dz^k G_X(z) ]_{z=1}.
// Differentiates the PGF `pgf` k times with respect to "z" (nimblecas.diff),
// substitutes z = 1, and simplifies. k = 0 yields G_X(1) = 1. Exact; may be
// unsimplified. Propagates a MathError raised by differentiation or simplify.
[[nodiscard]] auto factorial_moment(const Expr& pgf, std::size_t k) -> Result<Expr>;

// Laplace–Stieltjes transform  LST_X(s) = E[e^{-s X}] = M_X(-s), formed by the
// symbolic substitution t -> -s. Exact substituted `Expr` (no simplification).
[[nodiscard]] auto laplace_stieltjes(const Expr& mgf) -> Expr;

// --- Tail inequalities (exact bounding expressions) -----------------------
// Each returns the RHS of a classical bound; the hypotheses are in the doc.

// Markov:    P(X >= alpha) <= E[X] / alpha   (X >= 0, alpha > 0).
[[nodiscard]] auto markov_bound(const Expr& mean, const Expr& alpha) -> Expr;

// Chebyshev: P(|X - mu| >= k) <= sigma^2 / k^2   (k > 0).
[[nodiscard]] auto chebyshev_bound(const Expr& variance, const Expr& k) -> Expr;

// Cantelli (one-sided): P(X - mu >= k) <= sigma^2 / (sigma^2 + k^2)   (k > 0).
[[nodiscard]] auto cantelli_bound(const Expr& variance, const Expr& k) -> Expr;

// Chernoff (generic, pre-optimization): P(X >= alpha) <= e^{-t alpha} M_X(t) for
// every t > 0; the tightest bound is the infimum over t > 0, left to the caller.
[[nodiscard]] auto chernoff_bound(const Expr& mgf, const Expr& alpha) -> Expr;

// --- Concentration inequalities for sums / functions of independent vars ---
// Each returns the RHS bound as an `Expr`; `widths`/`diffs` are the per-variable
// range or bounded-difference constants, and the sum of their squares is built
// internally. The vectors must be non-empty; hypotheses are in the doc.

// Hoeffding: for S = sum of independent X_i with X_i in [a_i, b_i], with
//   t > 0:  P(S - E[S] >= t) <= exp( -2 t^2 / sum_i (b_i - a_i)^2 ).
// `widths` holds the range widths (b_i - a_i).
[[nodiscard]] auto hoeffding_bound(const Expr& t, const std::vector<Expr>& widths) -> Expr;

// Bernstein (variance-aware): for a sum of independent mean-zero X_i with
//   |X_i| <= M and total variance v = sum_i Var(X_i), for t > 0:
//   P(S >= t) <= exp( - t^2 / ( 2 (v + M t / 3) ) ).
[[nodiscard]] auto bernstein_bound(const Expr& t, const Expr& variance, const Expr& bound)
    -> Expr;

// McDiarmid (bounded differences): for f with bounded differences c_i and t > 0,
//   P(f - E[f] >= t) <= exp( -2 t^2 / sum_i c_i^2 ).
// `diffs` holds the bounded-difference constants c_i.
[[nodiscard]] auto mcdiarmid_bound(const Expr& t, const std::vector<Expr>& diffs) -> Expr;

// Azuma–Hoeffding (martingale): for a martingale with |X_k - X_{k-1}| <= c_k and
//   t > 0:  P(X_n - X_0 >= t) <= exp( - t^2 / ( 2 sum_i c_i^2 ) ).
// `diffs` holds the martingale-difference bounds c_i.
[[nodiscard]] auto azuma_bound(const Expr& t, const std::vector<Expr>& diffs) -> Expr;

}  // namespace nimblecas
