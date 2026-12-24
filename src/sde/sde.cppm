// NimbleCAS stochastic differential equations — seeded, parallelisable strong/weak schemes.
// @author Olumuyiwa Oluwasanmi
//
// Deterministic (seeded) numerical integrators for scalar Itô stochastic differential
// equations  dX = a(X) dt + b(X) dW_t,  X(0) = x0,  on [0, T] with `steps` uniform steps
// dt = T / steps and standard-normal Wiener increments dW = sqrt(dt) · Z, Z ~ N(0, 1). Five
// schemes are provided (all consuming the SAME one-normal-per-step Brownian stream, so a given
// (seed, path) is reproducible across schemes and b ≡ 0 makes the Itô schemes coincide):
//
//   • Euler-Maruyama  — strong order 1/2, weak order 1                    (Itô).
//   • Milstein        — strong order 1, adds ½ b b' (dW² − dt)           (Itô; needs b').
//   • Stochastic Heun — strong order 1, predictor-corrector trapezoid    (STRATONOVICH — see below).
//   • SRK (Platen)    — strong order 1, derivative-FREE Milstein variant  (Itô; needs no b').
//   • Tamed Euler     — strong order 1/2, drift-tamed for stiff/superlinear drift (Itô).
//
// CONVENTION WARNING (Itô vs Stratonovich). Euler-Maruyama, Milstein, the derivative-free SRK
// and Tamed Euler all approximate the Itô solution of dX = a dt + b dW. Stochastic Heun, being
// a predictor-corrector that re-uses the SAME increment dW in both stages, instead converges to
// the STRATONOVICH solution of dX = a dt + b ∘ dW — equivalently the Itô SDE with drift
// a + ½ b b'. The two agree only when b b' ≡ 0 (e.g. additive noise). For geometric Brownian
// motion a = μx, b = σx this means E[X_T] = x0·e^{μT} for the Itô schemes but x0·e^{(μ+½σ²)T}
// for Heun; the tests reflect exactly this. Do not mix the conventions unknowingly.
//
// HONESTY. This is a NUMERICAL solver in IEEE-754 double precision, NOT an exact symbolic
// one. The paths of an SDE are almost surely non-differentiable and are not representable
// over ℚ, so — unlike the exact power-series ODE tools (nimblecas.ode / nimblecas.perturbation),
// which return exact rational/series coefficients — these routines return floating-point
// approximations carrying both discretisation error (O(√dt) or O(dt) strong, per the orders
// listed above) and Monte Carlo sampling error in any ensemble average. What they DO guarantee
// is determinism: every draw is a pure function of a seed, so equal seeds reproduce bit-identical
// paths. None of these schemes is exact; none claims exactness over ℚ.
//
// LIMITS. A path that leaves the range of a double, as an explicit scheme does for a stiff drift with
// large steps, is the error overflow: no path holds an infinity or a NaN. More than 10^8 steps or
// paths are a domain_error.
//
// PARALLELISM. Each path is generated from the STATELESS counter core counter_u64(key, i)
// of nimblecas.rng: for a fixed key, increment i of the driving Brownian motion is a pure
// function of i alone, and each path index p in an ensemble is seeded independently via
// splitmix64(seed ^ p) — mirroring mcmc's run_parallel_chains contract. Consequently a path
// is a pure function of (seed, p): any split of the path range 0..paths-1 across workers,
// reassembled in index order, reproduces the same ensemble bit-for-bit, regardless of worker
// count or scheduling. There is no time/entropy seeding and no global mutable state, and all
// failure travels the railway (Result<T> / MathError), never an exception.

export module nimblecas.sde;

import std;
import nimblecas.core;

export namespace nimblecas {

// A single simulated sample path: `times[n]` is the grid time n·dt (with the final entry set
// exactly to T) and `values[n]` the scheme's approximation of X at that time. Both vectors
// have length steps + 1 (the initial point X(0) = x0 included), so times.size() == values.size().
struct SdePath {
    std::vector<double> times;
    std::vector<double> values;
};

// Numerical integration scheme selector for the generic ensemble drivers
// (simulate_terminal_scheme / terminal_moments_scheme). Each value names one of the
// single-path integrators below; see the file header for convergence orders and the
// Itô/Stratonovich convention of each. `milstein` is the only value that consumes `b_prime`.
enum class Scheme : std::uint8_t {
    euler_maruyama,   // strong 1/2, weak 1   (Itô)
    milstein,         // strong 1             (Itô; requires b')
    stochastic_heun,  // strong 1             (STRATONOVICH)
    srk,              // strong 1             (Itô; derivative-free)
    tamed_euler,      // strong 1/2           (Itô; stiff-stable)
};

// Euler-Maruyama integration of dX = a(X) dt + b(X) dW on [0, T]:
//
//     X_{n+1} = X_n + a(X_n) dt + b(X_n) dW_n,   dW_n = sqrt(dt) · Z_n,  Z_n ~ N(0, 1).
//
// Strong order 1/2, weak order 1. The Brownian increments are drawn from the stateless
// counter core keyed by splitmix64(seed): increment n consumes counter draws 2n and 2n+1 and
// is a pure function of n, so the path is fully reproducible from `seed`. Returns
// domain_error if steps == 0, T <= 0, or either `a` or `b` is an empty std::function.
[[nodiscard]] auto euler_maruyama(const std::function<double(double)>& a,
                                  const std::function<double(double)>& b, double x0, double T,
                                  std::uint64_t steps, std::uint64_t seed)
    -> Result<SdePath>;

// Derivative-free weak order-2 Platen Runge-Kutta scheme (Kloeden & Platen §15.1, Itô).
// Reduces to classical Heun RK2 when b == 0. Same seeded Brownian stream and domain guards.
[[nodiscard]] auto weak_platen_rk2(const std::function<double(double)>& a,
                                   const std::function<double(double)>& b, double x0, double T,
                                   std::uint64_t steps, std::uint64_t seed)
    -> Result<SdePath>;

// Milstein integration of dX = a(X) dt + b(X) dW on [0, T], adding the first-order Itô
// correction that raises the strong order to 1:
//
//     X_{n+1} = X_n + a(X_n) dt + b(X_n) dW_n + ½ b(X_n) b'(X_n) (dW_n² − dt).
//
// `b_prime` is the derivative b'(x) of the diffusion coefficient, supplied by the caller (the
// scheme needs it explicitly). Uses the same seeded Brownian increments as euler_maruyama, so
// with b ≡ 0 the two schemes coincide. Returns domain_error if steps == 0, T <= 0, or any of
// `a`, `b`, `b_prime` is an empty std::function.
[[nodiscard]] auto milstein(const std::function<double(double)>& a,
                            const std::function<double(double)>& b,
                            const std::function<double(double)>& b_prime, double x0, double T,
                            std::uint64_t steps, std::uint64_t seed) -> Result<SdePath>;

// Simulate `paths` independent sample paths and return only their terminal values X_T (the
// natural input for estimating a terminal expectation such as an option price). With
// use_milstein == false the Euler-Maruyama scheme is used and `b_prime` is ignored (pass {});
// with use_milstein == true the Milstein scheme is used and `b_prime` must be non-empty.
//
// PARTITION-INDEPENDENCE: path p is seeded with splitmix64(seed ^ p), so X_T for path p is a
// pure function of (seed, p) and independent of `paths` and of the order the paths are run —
// any decomposition of 0..paths-1 across workers reproduces the same vector element-wise.
// Returns domain_error if steps == 0, T <= 0, paths == 0, `a`/`b` is empty, or use_milstein
// is set with an empty `b_prime`.
[[nodiscard]] auto simulate_terminal(const std::function<double(double)>& a,
                                     const std::function<double(double)>& b,
                                     const std::function<double(double)
    >& b_prime, double x0, double T,
                                     std::uint64_t steps, std::uint64_t paths, std::uint64_t seed,
                                     bool use_milstein) -> Result<std::vector<double>>;

// Estimate the first two moments of the terminal distribution of X_T over `paths` independent
// seeded paths: returns { sample mean, sample variance } of the terminal values. The variance
// uses the unbiased (Bessel, n − 1) estimator when paths >= 2 and is 0 for a single path.
// Scheme selection and the seeding/partition contract are exactly as for simulate_terminal.
// Returns domain_error under the same conditions as simulate_terminal.
[[nodiscard]] auto terminal_moments(const std::function<double(double)>& a,
                                    const std::function<double(double)>& b,
                                    const std::function<double(double)>& b_prime, double x0,
                                    double T, std::uint64_t steps, std::uint64_t paths,
                                    std::uint64_t seed, bool use_milstein)
    -> Result<std::pair<double, double>>;

// ---------------------------------------------------------------------------
// Additional single-path integrators. Each mirrors euler_maruyama's signature/return style and
// draws from the SAME seeded Brownian stream (one N(0,1) per step via standard_normal), so with
// b ≡ 0 the Itô schemes reproduce euler_maruyama bit-for-bit, and (seed, path) is reproducible
// across schemes. All reject steps == 0, non-finite/non-positive T, non-finite x0, or an empty
// `a`/`b` with MathError::domain_error, exactly as the existing solvers do. None needs b'(x).
// ---------------------------------------------------------------------------

// Stochastic Heun (predictor-corrector trapezoidal) integration of dX = a(X) dt + b(X) dW:
//
//     X̃      = X_n + a(X_n) dt + b(X_n) dW_n                              (Euler predictor)
//     X_{n+1} = X_n + ½(a(X_n)+a(X̃)) dt + ½(b(X_n)+b(X̃)) dW_n            (trapezoidal corrector)
//
// CONVENTION: because the SAME increment dW_n is used in predictor and corrector, this scheme
// converges to the STRATONOVICH solution dX = a dt + b ∘ dW (equivalently the Itô SDE with drift
// a + ½ b b'), NOT the Itô solution the other schemes target. Strong order 1.0, weak order 1.0.
// Derivative-free (no b' needed). With b ≡ 0 it reduces to the deterministic Heun/RK2 ODE step,
// so it does NOT coincide with Euler-Maruyama there (Euler-Maruyama is forward Euler on the drift).
[[nodiscard]] auto stochastic_heun(const std::function<double(double)>& a,
                                   const std::function<double(double)>& b, double x0, double T,
                                   std::uint64_t steps, std::uint64_t seed)
    -> Result<SdePath>;

// Derivative-free stochastic Runge-Kutta (Platen's order-1.0 SRK, a.k.a. the derivative-free
// Milstein scheme, Kloeden-Platen §11.1) integration of dX = a(X) dt + b(X) dW:
//
//     Ŷ      = X_n + a(X_n) dt + b(X_n) √dt                               (supporting value)
//     X_{n+1} = X_n + a(X_n) dt + b(X_n) dW_n
//               + (b(Ŷ) − b(X_n)) (dW_n² − dt) / (2 √dt)
//
// This reproduces Milstein's strong order 1.0 in the ITÔ sense while replacing the analytic
// derivative b'(x) that Milstein requires with a finite difference of b — so it composes with
// the plain a/b callback signature and needs no b'. Weak order 1.0. With b ≡ 0 the correction
// term vanishes and it coincides with euler_maruyama bit-for-bit.
[[nodiscard]] auto srk(const std::function<double(double)>& a,
                       const std::function<double(double)>& b, double x0, double T,
                       std::uint64_t steps, std::uint64_t seed) -> Result<SdePath>;

// Tamed Euler-Maruyama (Hutzenthaler-Jentzen-Kloeden 2012) integration of dX = a(X) dt + b(X) dW:
//
//     X_{n+1} = X_n + a(X_n) dt / (1 + |a(X_n)| dt) + b(X_n) dW_n
//
// STABILITY MOTIVATION: for superlinearly growing drift (e.g. a(x) = −x³, one-sided Lipschitz
// but NOT globally Lipschitz) explicit Euler-Maruyama diverges — its absolute moments blow up to
// +∞ as the step count grows, because a single large excursion is amplified by the unbounded
// drift. Taming caps the per-step drift increment at 1/dt in magnitude (|a dt/(1+|a|dt)| < 1),
// so the step stays finite where plain Euler overflows, while leaving the scheme's strong order
// at 1/2 and its weak/strong limit unchanged (the taming perturbation is O(dt) per step). Itô
// convention. Derivative-free.
[[nodiscard]] auto tamed_euler(const std::function<double(double)>& a,
                               const std::function<double(double)>& b, double x0, double T,
                               std::uint64_t steps, std::uint64_t seed)
    -> Result<SdePath>;

// ---------------------------------------------------------------------------
// Generic ensemble drivers (scheme-parameterised). These mirror simulate_terminal /
// terminal_moments exactly — same per-path seeding path_seed = splitmix64(seed ^ p), same
// deterministic in-index-order reduction, same partition/thread-count independence — but select
// the integrator through the Scheme enum instead of the use_milstein bool, so the Heun, SRK and
// tamed schemes get the same reproducible multi-path driver the original schemes have.
// ---------------------------------------------------------------------------

// Simulate `paths` independent seeded paths with the chosen `scheme` and return their terminal
// values X_T (index p is a pure function of (seed, p), independent of `paths` and of how the
// range 0..paths-1 is partitioned across workers). `b_prime` is consulted ONLY when
// scheme == Scheme::milstein; for every other scheme it is ignored (pass {}). Returns
// domain_error if steps == 0, T is non-finite or ≤ 0, x0 is non-finite, paths == 0, `a`/`b` is
// empty, or scheme == Scheme::milstein with an empty `b_prime`.
[[nodiscard]] auto simulate_terminal_scheme(const std::function<double(double)>& a,
                                            const std::function<double(double)>& b,
                                            const std::function<double(double)>& b_prime, double x0,
                                            double T, std::uint64_t steps, std::uint64_t paths,
                                            std::uint64_t seed, Scheme scheme)
    -> Result<std::vector<double>>;

// Estimate { sample mean, unbiased (n−1) sample variance } of X_T over `paths` seeded paths using
// the chosen `scheme`. Seeding/partition contract and domain-error conditions are exactly as for
// simulate_terminal_scheme.
[[nodiscard]] auto terminal_moments_scheme(const std::function<double(double)>& a,
                                           const std::function<double(double)>& b,
                                           const std::function<double(double)>& b_prime, double x0,
                                           double T, std::uint64_t steps, std::uint64_t paths,
                                           std::uint64_t seed, Scheme scheme)
    -> Result<std::pair<double, double>>;

// ---------------------------------------------------------------------------
// Jump-diffusion and drift-implicit (theta) additions. ADDITIVE ONLY: none of the
// schemes above change, and every scheme here consumes the Brownian stream EXACTLY as
// euler_maruyama does — standard_normal(key, n) at counter indices 2n/2n+1 of
// key = splitmix64(seed) — so a variable jump count or an implicit drift solve can
// never shift a Brownian draw. All jump randomness (Poisson counts and jump marks)
// lives on a SEPARATE, domain-separated sub-key derived from the same path key, so it
// is likewise a pure function of (seed, path, step, mark index) and never touches the
// Brownian indices. CONSEQUENCES, both bit-for-bit and tested: lambda == 0 makes
// jump_euler_maruyama IDENTICAL to euler_maruyama, and theta == 0 makes theta_euler
// IDENTICAL to euler_maruyama (both special-cased to the exact same arithmetic
// expression, not merely "close").
// ---------------------------------------------------------------------------

// A compound-Poisson jump specification for a jump-diffusion SDE
// dX = a(X) dt + b(X) dW + dJ, where dJ is a compound Poisson process with intensity
// `lambda` (jumps per unit time): `size_quantile(u)` maps a uniform u in (0,1) to a
// jump mark J via the inverse CDF of the mark distribution (so marks are drawn by
// inversion, one uniform per mark), and `impulse(x, J)` maps the PRE-JUMP state x and a
// mark J to the state increment applied at a jump (e.g. a multiplicative return jump
// for a price process, or an additive shock for an additive process). lambda == 0.0
// (the default) disables jumps entirely; `size_quantile`/`impulse` may then be empty.
struct JumpSpec {
    double lambda{0.0};                                // jump intensity (jumps / unit time)
    std::function<double(double)> size_quantile;      // u in (0,1) -> jump mark J
    std::function<double(double, double)> impulse;    // (x, J) -> state increment c(x, J)
};

// Builds a Merton (1976) log-normal jump specification: jump marks J ~ N(mu_j, sigma_j^2),
// drawn by the inverse-normal quantile transform of a single uniform, applied to a
// price-like process via the multiplicative impulse c(x, J) = x * (e^J - 1) = x * expm1(J)
// (a jump multiplies the pre-jump state by e^J). Returns domain_error if lambda is
// negative or non-finite, mu_j is non-finite, or sigma_j is negative or non-finite.
[[nodiscard]] auto merton_jumps(double lambda, double mu_j, double sigma_j) -> Result<JumpSpec>;

// Jump-diffusion Euler-Maruyama: explicit Euler-Maruyama on the diffusion PLUS an
// explicit compound-Poisson jump sum, per step:
//
//     X_{n+1} = X_n + a(X_n) dt + b(X_n) dW_n + sum_{i=1}^{N_n} impulse(X_n, J_{n,i}),
//     N_n ~ Poisson(lambda dt).
//
// The Brownian draw dW_n is EXACTLY euler_maruyama's (same key, same counter indices);
// the Poisson count N_n and every mark J_{n,i} are drawn from a domain-separated
// sub-key (see the file-level charter above), so they never perturb the Brownian
// stream. With jumps.lambda == 0.0 this is BIT-FOR-BIT IDENTICAL to euler_maruyama (the
// jump sum is an exact 0.0 added to the Euler step, and the domain-separated draws are
// simply not made). Returns domain_error if steps == 0, T is non-finite or <= 0, x0 is
// non-finite, `a`/`b` is empty, jumps.lambda is negative/non-finite, jumps.lambda * dt
// exceeds 700 (the point at which e^{-lambda dt} underflows to 0 in double precision),
// or jumps.lambda > 0 with an empty `size_quantile`/`impulse`.
[[nodiscard]] auto jump_euler_maruyama(const std::function<double(double)>& a,
                                       const std::function<double(double)
    >& b, const JumpSpec& jumps,
                                       double x0, double T, std::uint64_t steps,
                                       std::uint64_t seed) -> Result<SdePath>;

// Drift-implicit (theta) Euler-Maruyama for stiff SDEs, diffusion explicit (Itô):
//
//     xi = X_n + (theta a(xi) + (1-theta) a(X_n)) dt + b(X_n) dW_n,   X_{n+1} = xi,
//
// solved for xi at each step via nlsolve::newton_scalar on the residual
// r(xi) = xi - X_n - (theta a(xi) + (1-theta) a(X_n)) dt - b(X_n) dW_n, using the
// analytic Jacobian 1 - theta a'(xi) dt when `a_prime` is supplied (empty falls back to
// nlsolve's finite-difference Jacobian). theta == 1 is fully implicit backward Euler on
// the drift (unconditionally A-stable in the deterministic/linear sense); theta == 0.5
// is the (drift) trapezoidal / Crank-Nicolson rule; theta == 0.0 is EXACTLY
// euler_maruyama, special-cased to the identical arithmetic expression so the two are
// bit-for-bit identical (not merely close) rather than routed through Newton on a
// trivial linear residual. STABILITY MOTIVATION: for stiff linear mean reversion
// a(x) = -kappa(x - m) with kappa dt >> 1 (e.g. a fast-reverting short-rate or variance
// process on a coarse grid), explicit Euler-Maruyama's amplification factor
// |1 - kappa dt| exceeds 1 and the scheme oscillates/blows up; theta >= 1/2 keeps the
// implicit drift step stable regardless of kappa dt. Newton's converged == false
// (stagnation, singular Jacobian, iteration budget exhausted) is a HARD not_converged
// for the WHOLE path — an unconverged iterate is never accepted as a step. Returns
// domain_error if steps == 0, T is non-finite or <= 0, x0 is non-finite, `a`/`b` is
// empty, or theta is outside [0, 1] or non-finite.
[[nodiscard]] auto theta_euler(const std::function<double(double)>& a,
                               const std::function<double(double)>& a_prime,
                               const std::function<double(double)>& b, double x0, double T,
                               std::uint64_t steps, std::uint64_t seed, double theta)
    -> Result<SdePath>;

// theta_euler's drift-implicit, diffusion-explicit step PLUS jump_euler_maruyama's
// explicit compound-Poisson jump sum (jump marks and impulse applied to the PRE-STEP
// state X_n, exactly as in jump_euler_maruyama). Combines the stiff-drift stability of
// theta_euler with jump risk. theta == 0 and jumps.lambda == 0 together reduce this to
// euler_maruyama bit-for-bit (the same theta==0 special-casing as theta_euler, plus the
// same domain-separated, zero-jump-sum reasoning as jump_euler_maruyama). Domain-error
// conditions are the union of theta_euler's and jump_euler_maruyama's.
[[nodiscard]] auto jump_theta_euler(const std::function<double(double)>& a,
                                    const std::function<double(double)>& a_prime,
                                    const std::function<double(double)>& b, const JumpSpec& jumps,
                                    double x0, double T, std::uint64_t steps,
                                    std::uint64_t seed, double theta) -> Result<SdePath>;

// A terminal-distribution estimate carrying its own Monte Carlo statistical error, in
// the same spirit as nimblecas::pricing::McResult (nimblecas.pricing): `mean`/`variance` are the
// sample mean and unbiased (n-1) sample variance of X_T over `paths` seeded paths, and
// `std_error = sqrt(variance / paths)` is the standard error of the MEAN (not of a
// single draw). `paths` is echoed back for convenience.
struct EnsembleEstimate {
    double mean{0.0};
    double variance{0.0};
    double std_error{0.0};
    std::uint64_t paths{0};
};

// Simulate `paths` independent seeded jump_theta_euler paths (jump_theta_euler with the
// given `theta`/`jumps`; theta == 0 and jumps.lambda == 0 together recover plain
// euler_maruyama) and return their terminal values X_T. PARTITION-INDEPENDENCE: path p
// is seeded with splitmix64(seed ^ p) — EXACTLY simulate_terminal_scheme's contract —
// so X_T for path p is a pure function of (seed, p), independent of `paths` and of how
// 0..paths-1 is partitioned across workers. If ANY path's implicit solve fails to
// converge the WHOLE call returns not_converged (a partially-valid ensemble is never
// returned). Returns domain_error under the union of jump_theta_euler's conditions,
// plus paths == 0.
[[nodiscard]] auto simulate_terminal_jump(std::function<double(double)> a,
                                          std::function<double(double)> a_prime,
                                          std::function<double(double)> b, const JumpSpec& jumps,
                                          double x0, double T, std::uint64_t steps,
                                          std::uint64_t paths, std::uint64_t seed, double theta)
    -> Result<std::vector<double>>;

// { mean, variance, std_error, paths } of the terminal distribution X_T over `paths`
// seeded jump_theta_euler paths — the EnsembleEstimate counterpart of
// simulate_terminal_jump. Seeding/partition contract and domain-error conditions are
// exactly as for simulate_terminal_jump.
[[nodiscard]] auto terminal_estimate_jump(std::function<double(double)> a,
                                          std::function<double(double)> a_prime,
                                          std::function<double(double)> b, const JumpSpec& jumps,
                                          double x0, double T, std::uint64_t steps,
                                          std::uint64_t paths, std::uint64_t seed, double theta)
    -> Result<EnsembleEstimate>;

}  // namespace nimblecas
