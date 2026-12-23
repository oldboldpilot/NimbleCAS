// The implementation of nimblecas.sde.
// @author Olumuyiwa Oluwasanmi

module nimblecas.sde;

import std;
import nimblecas.core;
import nimblecas.rng;
import nimblecas.nlsolve;
import nimblecas.parallel;

namespace nimblecas {

namespace {

// One standard-normal draw Z ~ N(0, 1) for Brownian increment `index` of a path with stream
// key `key`, via the Box-Muller transform on two decorrelated counter draws (indices 2·index
// and 2·index+1). Keeping each Z a pure function of (key, index) is what makes a path
// reproducible and its increments partition-independent along the index axis. uniform_unit
// yields [0, 1); u1 == 0 would send log to −inf, so it is nudged to the smallest positive
// double before the logarithm (a negligible, deterministic perturbation).
[[nodiscard]] auto standard_normal(std::uint64_t key, std::uint64_t index) noexcept -> double {
    const double u1 = uniform_unit(counter_u64(key, 2 * index));
    const double u2 = uniform_unit(counter_u64(key, 2 * index + 1));
    const double safe = u1 > 0.0 ? u1 : std::numeric_limits<double>::min();
    const double radius = std::sqrt(-2.0 * std::log(safe));
    return radius * std::cos(2.0 * std::numbers::pi * u2);
}

// Advance one step of the chosen scheme from state `x` given the (already scaled) Brownian
// increment `dW` and step size `dt` (`sqrt_dt = √dt`). Split out so the path builder and any
// future adaptive driver share one definition of each update. `b_prime` is invoked ONLY by the
// Milstein branch, so an empty b_prime is fine for every other scheme.
[[nodiscard]] auto step_update(const std::function<double(double)>& a,
                               const std::function<double(double)>& b,
                               const std::function<double(double)>& b_prime, double x, double dt,
                               double sqrt_dt, double dW, Scheme scheme) -> double {
    switch (scheme) {
        case Scheme::euler_maruyama: {
            // X + a dt + b dW. Kept byte-identical to the original Euler-Maruyama expression.
            const double bx = b(x);
            return x + a(x) * dt + bx * dW;
        }
        case Scheme::milstein: {
            // Itô correction ½ b b' (dW² − dt): vanishes in mean but lifts the strong order to 1.
            const double bx = b(x);
            return x + a(x) * dt + bx * dW + 0.5 * bx * b_prime(x) * (dW * dW - dt);
        }
        case Scheme::stochastic_heun: {
            // Predictor-corrector trapezoid re-using dW in both stages ⇒ Stratonovich limit.
            const double a0 = a(x);
            const double b0 = b(x);
            const double x_pred = x + a0 * dt + b0 * dW;
            return x + 0.5 * (a0 + a(x_pred)) * dt + 0.5 * (b0 + b(x_pred)) * dW;
        }
        case Scheme::srk: {
            // Derivative-free Milstein (Platen): finite-difference of b along a √dt support point
            // replaces the analytic b'. Reduces to Euler-Maruyama when b ≡ 0 (correction is 0).
            const double a0 = a(x);
            const double b0 = b(x);
            const double y_hat = x + a0 * dt + b0 * sqrt_dt;
            return x + a0 * dt + b0 * dW + (b(y_hat) - b0) * (dW * dW - dt) / (2.0 * sqrt_dt);
        }
        case Scheme::tamed_euler: {
            // Cap the per-step drift increment at magnitude < 1 so superlinear drift cannot
            // overflow the step (|a dt|/(1+|a| dt) < 1); diffusion term is the plain Euler one.
            const double a0 = a(x);
            const double tamed_drift = a0 * dt / (1.0 + std::abs(a0) * dt);
            return x + tamed_drift + b(x) * dW;
        }
    }
    return x;  // unreachable; every Scheme value is handled above.
}

// Generate one full sample path with the chosen scheme. Preconditions (steps > 0, T > 0, the
// required std::functions non-empty) are checked by the public callers; this builder assumes
// them. The Brownian stream is one N(0,1) per step, identical across schemes for a fixed seed.
[[nodiscard]] auto simulate_path(const std::function<double(double)>& a,
                                 const std::function<double(double)>& b,
                                 const std::function<double(double)>& b_prime, double x0, double T,
                                 std::uint64_t steps, std::uint64_t seed, Scheme scheme) -> SdePath {
    const std::uint64_t key = splitmix64(seed);
    const double dt = T / static_cast<double>(steps);
    const double sqrt_dt = std::sqrt(dt);

    SdePath path;
    path.times.reserve(static_cast<std::size_t>(steps) + 1);
    path.values.reserve(static_cast<std::size_t>(steps) + 1);

    double x = x0;
    path.times.push_back(0.0);
    path.values.push_back(x);

    for (std::uint64_t n = 0; n < steps; ++n) {
        const double dW = sqrt_dt * standard_normal(key, n);
        x = step_update(a, b, b_prime, x, dt, sqrt_dt, dW, scheme);

        // Set the final grid time to T exactly; interior nodes are n·dt. This avoids the tiny
        // rounding drift of steps·(T/steps) accumulating into the reported end time.
        const std::uint64_t step_index = n + 1;
        path.times.push_back(step_index == steps ? T : static_cast<double>(step_index) * dt);
        path.values.push_back(x);
    }

    return path;
}

// { sample mean, unbiased (n−1) sample variance } of a non-empty terminal-value vector. Two-pass
// (mean, then summed squared deviations) for numerical stability over E[x²] − E[x]². Shared by
// terminal_moments and terminal_moments_scheme.
[[nodiscard]] auto compute_moments(const std::vector<double>& xs) noexcept
    -> std::pair<double, double> {
    double sum = 0.0;
    for (const double v : xs) {
        sum += v;
    }
    const double n = static_cast<double>(xs.size());
    const double mean = sum / n;

    double sq = 0.0;
    for (const double v : xs) {
        const double d = v - mean;
        sq += d * d;
    }
    const double variance = xs.size() >= 2 ? sq / (n - 1.0) : 0.0;
    return std::pair<double, double>{mean, variance};
}

// Shared input guard for the single-path integrators (railway domain check). `b_prime_ok`
// must already fold in any scheme-specific b' requirement.
[[nodiscard]] auto path_inputs_ok(bool has_a, bool has_b, double x0, double T,
                                  std::uint64_t steps) noexcept -> bool {
    return steps != 0 && std::isfinite(T) && T > 0.0 && std::isfinite(x0) && has_a && has_b;
}

// ---------------------------------------------------------------------------
// Jump-diffusion / theta-implicit internals. Domain-separated from the Brownian stream
// (see the export-block charter above): every jump-related draw is keyed off
// jump_key = counter_u64(key, kJumpDomain), a sub-key that never coincides with the
// Brownian counter indices 2n/2n+1 the Box-Muller draws above consume, so a variable
// jump count can never shift where the Brownian stream is read from.
// ---------------------------------------------------------------------------

// Domain-separation constants (xxHash's PRIME64_2 / PRIME64_4 — arbitrary well-mixed odd
// 64-bit constants, chosen only to be far from any realistic step index so `jump_key`
// and `mark_key_n` never collide with the small counters n/i they are combined with).
inline constexpr std::uint64_t kJumpDomain = 0xC2B2AE3D27D4EB4FULL;
inline constexpr std::uint64_t kMarkDomain = 0x165667B19E3779F9ULL;

// Inverse standard-normal CDF (quantile function) of a single uniform p in (0, 1):
// Acklam's rational approximation plus one Halley refinement against erfc, giving
// ~machine accuracy across the whole range. Self-contained (module-local) rather than
// reusing nimblecas.pricing::inverse_norm_cdf so nimblecas.sde keeps its existing
// core+rng(+nlsolve) dependency footprint. p is nudged away from the exact endpoint 0.0
// (uniform_unit CAN return exactly 0.0) to keep the tail branch finite.
[[nodiscard]] auto inv_norm_quantile(double p) noexcept -> double {
    static constexpr std::array<double, 6> a{
        -3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
        1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00};
    static constexpr std::array<double, 5> b{
        -5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
        6.680131188771972e+01, -1.328068155288572e+01};
    static constexpr std::array<double, 6> c{
        -7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
        -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00};
    static constexpr std::array<double, 4> d{
        7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
        3.754408661907416e+00};
    constexpr double p_low = 0.02425;
    constexpr double p_high = 1.0 - p_low;
    const double pc = p > 0.0 ? p : std::numeric_limits<double>::min();

    double x = 0.0;
    if (pc < p_low) {
        const double q = std::sqrt(-2.0 * std::log(pc));
        x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
    } else if (pc <= p_high) {
        const double q = pc - 0.5;
        const double r = q * q;
        x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
            (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0);
    } else {
        const double q = std::sqrt(-2.0 * std::log(1.0 - pc));
        x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
             ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
    }
    // Halley step: e = Phi(x) - p, u = e / phi(x); x -= u/(1 + x*u/2).
    const double phi = std::exp(-0.5 * x * x) / std::sqrt(2.0 * std::numbers::pi);
    const double Phi = 0.5 * std::erfc(-x / std::numbers::sqrt2);
    const double e = Phi - pc;
    const double u = e / phi;
    x -= u / (1.0 + 0.5 * x * u);
    return x;
}

// Poisson(lambda*dt) count for grid step `step`, drawn by CDF inversion on a SINGLE
// uniform from the jump sub-stream (`none` is e^{-lambda dt}): standard sequential-search inversion (Devroye),
// walking the Poisson pmf p_k = e^{-m} m^k / k! (m = lambda*dt) until the cumulative
// probability F_k passes the drawn uniform. Hard-capped at k_max = 4096 terms: this is
// a deterministic, DOCUMENTED cap (not a silent truncation) that only a wildly
// unrealistic lambda*dt (already rejected above 700 by the caller's domain check)
// could approach — for lambda*dt <= 700 the true count is astronomically unlikely to
// reach 4096 (a Poisson(700) count has essentially zero mass past ~900), so the cap is
// a safety valve, not an operating regime.
[[nodiscard]] auto poisson_count(std::uint64_t jump_key, std::uint64_t step,
                                 double lambda_dt, double none) noexcept -> std::uint64_t {
    constexpr std::uint64_t k_max = 4096;
    const double u = uniform_unit(counter_u64(jump_key, step));
    double pmf = none;
    double cdf = pmf;
    std::uint64_t k = 0;
    while (u > cdf && k < k_max) {
        ++k;
        pmf *= lambda_dt / static_cast<double>(k);
        cdf += pmf;
    }
    return k;
}

// Shared domain guard for the jump-consuming schemes: JumpSpec is a public aggregate a
// caller may build by hand (not only via merton_jumps), so every consumer re-validates
// it rather than trusting a factory was used. `dt` is the step size (T / steps),
// already known finite/positive by the caller's path_inputs_ok check.
[[nodiscard]] auto jump_inputs_ok(const JumpSpec& jumps, double dt) noexcept -> bool {
    if (!std::isfinite(jumps.lambda) || jumps.lambda < 0.0) {
        return false;
    }
    if (jumps.lambda * dt > 700.0) {  // e^{-lambda dt} underflows to 0.0 past this point
        return false;
    }
    if (jumps.lambda > 0.0 && (!jumps.size_quantile || !jumps.impulse)) {
        return false;
    }
    return true;
}

[[nodiscard]] auto theta_ok(double theta) noexcept -> bool {
    return std::isfinite(theta) && theta >= 0.0 && theta <= 1.0;
}

// One theta-implicit drift step (diffusion explicit), shared by theta_euler and
// jump_theta_euler: solves xi = X_n + (theta a(xi) + (1-theta) a(X_n)) dt + b(X_n) dW_n
// for xi via nlsolve::newton_scalar, with the explicit Euler value as the
// initial guess. theta == 0.0 is special-cased to step_update's PLAIN Euler-Maruyama
// expression (not routed through Newton on a trivial linear residual), so theta_euler
// and jump_theta_euler are BIT-FOR-BIT identical to euler_maruyama when theta == 0.0 —
// required for the reproducibility charter, not just numerically close. A Newton
// converged == false (stagnation / singular Jacobian / iteration budget exhausted) maps
// to not_converged — the caller must never accept the unconverged iterate as a step.
[[nodiscard]] auto solve_theta_step(const std::function<double(double)>& a,
                                    const std::function<double(double)>& a_prime,
                                    const std::function<double(double)>& b, double x, double dt,
                                    double sqrt_dt, double dW, double theta) -> Result<double> {
    if (theta == 0.0) {
        return step_update(a, b, /*b_prime=*/{}, x, dt, sqrt_dt, dW, Scheme::euler_maruyama);
    }
    const double a_x = a(x);
    const double b_dW = b(x) * dW;
    const double xi0 = x + a_x * dt + b_dW;  // explicit Euler predictor (initial guess)

    const auto residual = [&](double xi) { return xi - x - (theta * a(xi) + (1.0 - theta) * a_x) * dt - b_dW; };
    const auto slope = [&](double xi) { return 1.0 - theta * a_prime(xi) * dt; };
    // By reference: a function object of its own size would be allocated for every step.
    const auto solved = nlsolve::newton_scalar(std::ref(residual),
                                               a_prime ? std::function<double(double)>{std::ref(slope)} : std::function<double(double)>{}, xi0);
    return solved.and_then([](const nlsolve::ScalarResult& r) {
        return r.converged ? Result<double>{r.x} : make_error<double>(MathError::not_converged);
    });
}

// Shared walk of theta_euler / jump_euler_maruyama / jump_theta_euler, and of the ensemble, which keeps
// only the ends. visit(n, x) gets the state after each step n = 1 .. steps; the result is the last state:
// theta-implicit drift + explicit diffusion (solve_theta_step) plus an OPTIONAL
// explicit compound-Poisson jump sum (skipped entirely when jumps.lambda == 0.0 — which
// also means theta_euler's internal call, JumpSpec{}, never touches the jump-domain
// stream and never requires non-empty size_quantile/impulse). Preconditions
// (path_inputs_ok, jump_inputs_ok, theta_ok) are checked by the public callers.
template <class Visit>
[[nodiscard]] auto walk_jump_theta(const std::function<double(double)>& a,
                                   const std::function<double(double)>& a_prime,
                                   const std::function<double(double)>& b, const JumpSpec& jumps,
                                   double x0, double T, std::uint64_t steps, std::uint64_t seed,
                                   double theta, Visit visit) -> Result<double> {
    const std::uint64_t key = splitmix64(seed);
    const double dt = T / static_cast<double>(steps);
    const double sqrt_dt = std::sqrt(dt);
    const double lambda_dt = jumps.lambda * dt;
    const bool has_jumps = jumps.lambda > 0.0;
    const double none = std::exp(-lambda_dt);
    const std::uint64_t jump_key = has_jumps ? counter_u64(key, kJumpDomain) : std::uint64_t{0};

    double x = x0;

    for (std::uint64_t n = 0; n < steps; ++n) {
        const double dW = sqrt_dt * standard_normal(key, n);
        auto stepped = solve_theta_step(a, a_prime, b, x, dt, sqrt_dt, dW, theta);
        if (!stepped) {
            return make_error<double>(stepped.error());
        }
        double x_new = *stepped;

        if (has_jumps) {
            const std::uint64_t k = poisson_count(jump_key, n, lambda_dt, none);
            if (k > 0) {
                const std::uint64_t mark_key_n = counter_u64(jump_key ^ kMarkDomain, n);
                double jump_sum = 0.0;
                for (std::uint64_t i = 0; i < k; ++i) {
                    const double u_mark = uniform_unit(counter_u64(mark_key_n, i));
                    const double J = jumps.size_quantile(u_mark);
                    jump_sum += jumps.impulse(x, J);  // impulse uses the PRE-STEP state X_n
                }
                x_new += jump_sum;
            }
        }

        x = x_new;
        visit(n + 1, x);
    }

    return x;
}

// The whole path of that walk.
[[nodiscard]] auto build_jump_theta_path(const std::function<double(double)>& a,
                                         const std::function<double(double)>& a_prime,
                                         const std::function<double(double)>& b,
                                         const JumpSpec& jumps, double x0, double T,
                                         std::uint64_t steps, std::uint64_t seed, double theta)
    -> Result<SdePath> {
    const double dt = T / static_cast<double>(steps);
    SdePath path;
    path.times.reserve(static_cast<std::size_t>(steps) + 1);
    path.values.reserve(static_cast<std::size_t>(steps) + 1);
    path.times.push_back(0.0);
    path.values.push_back(x0);
    return walk_jump_theta(a, a_prime, b, jumps, x0, T, steps, seed, theta,
                           [&](std::uint64_t n, double x) {
                               path.times.push_back(n == steps ? T : static_cast<double>(n) * dt);
                               path.values.push_back(x);
                           })
        .transform([&](double) { return std::move(path); });
}

}  // namespace

auto euler_maruyama(const std::function<double(double)>& a, const std::function<double(double)>& b,
                    double x0, double T, std::uint64_t steps, std::uint64_t seed)
    -> Result<SdePath> {
    if (steps == 0 || !std::isfinite(T) || T <= 0.0 || !std::isfinite(x0) || !a || !b) {
        return make_error<SdePath>(MathError::domain_error);  // NaN/inf T or x0 also rejected
    }
    return simulate_path(a, b, /*b_prime=*/{}, x0, T, steps, seed, Scheme::euler_maruyama);
}

auto weak_platen_rk2(const std::function<double(double)>& a, const std::function<double(double)>& b,
                     double x0, double T, std::uint64_t steps, std::uint64_t seed)
    -> Result<SdePath> {
    if (steps == 0 || !std::isfinite(T) || T <= 0.0 || !std::isfinite(x0) || !a || !b) {
        return make_error<SdePath>(MathError::domain_error);
    }
    const double dt = T / static_cast<double>(steps);
    const double sqrt_dt = std::sqrt(dt);
    const std::uint64_t key = splitmix64(seed);

    SdePath path;
    path.times.reserve(static_cast<std::size_t>(steps) + 1);
    path.values.reserve(static_cast<std::size_t>(steps) + 1);
    path.times.push_back(0.0);
    path.values.push_back(x0);

    double x = x0;
    for (std::uint64_t n = 0; n < steps; ++n) {
        const double z = standard_normal(key, n);
        const double dw = sqrt_dt * z;
        const double ax = a(x);
        const double bx = b(x);
        const double ups = x + ax * dt + bx * dw;
        const double u_plus = x + ax * dt + bx * sqrt_dt;
        const double u_minus = x + ax * dt - bx * sqrt_dt;
        const double b_plus = b(u_plus);
        const double b_minus = b(u_minus);
        x = x + 0.5 * (a(ups) + ax) * dt + 0.25 * (b_plus + b_minus + 2.0 * bx) * dw +
            0.25 * (b_plus - b_minus) * (dw * dw - dt) / sqrt_dt;
        const std::uint64_t step_index = n + 1;
        path.times.push_back(step_index == steps ? T : static_cast<double>(step_index) * dt);
        path.values.push_back(x);
    }
    return path;
}

auto milstein(const std::function<double(double)>& a, const std::function<double(double)>& b,
              const std::function<double(double)
    >& b_prime, double x0, double T, std::uint64_t steps,
              std::uint64_t seed) -> Result<SdePath> {
    if (steps == 0 || !std::isfinite(T) || T <= 0.0 || !std::isfinite(x0) || !a || !b ||
        !b_prime) {
        return make_error<SdePath>(MathError::domain_error);  // NaN/inf T or x0 also rejected
    }
    return simulate_path(a, b, b_prime, x0, T, steps, seed, Scheme::milstein);
}

auto simulate_terminal(const std::function<double(double)>& a,
                       const std::function<double(double)>& b,
                       const std::function<double(double)>& b_prime, double x0, double T,
                       std::uint64_t steps, std::uint64_t paths, std::uint64_t seed,
                       bool use_milstein) -> Result<std::vector<double>> {
    if (steps == 0 || !std::isfinite(T) || T <= 0.0 || !std::isfinite(x0) || paths == 0 || !a ||
        !b || (use_milstein && !b_prime)) {
        return make_error<std::vector<double>>(MathError::domain_error);  // NaN/inf also rejected
    }

    const Scheme scheme = use_milstein ? Scheme::milstein : Scheme::euler_maruyama;

    std::vector<double> terminals;
    terminals.reserve(static_cast<std::size_t>(paths));

    for (std::uint64_t p = 0; p < paths; ++p) {
        // Per-path-index seed: bijective mixing of (seed, p) gives independent, reproducible
        // paths that do not depend on the path count or scheduling order.
        const std::uint64_t path_seed = splitmix64(seed ^ p);
        const SdePath path = simulate_path(a, b, b_prime, x0, T, steps, path_seed, scheme);
        terminals.push_back(path.values.back());
    }

    return terminals;
}

auto terminal_moments(const std::function<double(double)>& a,
                      const std::function<double(double)>& b,
                      const std::function<double(double)>& b_prime, double x0, double T,
                      std::uint64_t steps, std::uint64_t paths, std::uint64_t seed,
                      bool use_milstein) -> Result<std::pair<double, double>> {
    return simulate_terminal(a, b, b_prime, x0, T, steps, paths, seed, use_milstein).transform(compute_moments);
}

// --- Additional single-path integrators (all derivative-free) ---

auto stochastic_heun(const std::function<double(double)>& a, const std::function<double(double)>& b,
                     double x0, double T, std::uint64_t steps, std::uint64_t seed)
    -> Result<SdePath> {
    if (!path_inputs_ok(static_cast<bool>(a), static_cast<bool>(b), x0, T, steps)) {
        return make_error<SdePath>(MathError::domain_error);  // NaN/inf T or x0 also rejected
    }
    return simulate_path(a, b, /*b_prime=*/{}, x0, T, steps, seed, Scheme::stochastic_heun);
}

auto srk(const std::function<double(double)>& a, const std::function<double(double)>& b, double x0,
         double T, std::uint64_t steps, std::uint64_t seed) -> Result<SdePath> {
    if (!path_inputs_ok(static_cast<bool>(a), static_cast<bool>(b), x0, T, steps)) {
        return make_error<SdePath>(MathError::domain_error);  // NaN/inf T or x0 also rejected
    }
    return simulate_path(a, b, /*b_prime=*/{}, x0, T, steps, seed, Scheme::srk);
}

auto tamed_euler(const std::function<double(double)>& a, const std::function<double(double)>& b,
                 double x0, double T, std::uint64_t steps, std::uint64_t seed) -> Result<SdePath> {
    if (!path_inputs_ok(static_cast<bool>(a), static_cast<bool>(b), x0, T, steps)) {
        return make_error<SdePath>(MathError::domain_error);  // NaN/inf T or x0 also rejected
    }
    return simulate_path(a, b, /*b_prime=*/{}, x0, T, steps, seed, Scheme::tamed_euler);
}

// --- Generic scheme-parameterised ensemble drivers ---

auto simulate_terminal_scheme(const std::function<double(double)>& a,
                              const std::function<double(double)>& b,
                              const std::function<double(double)>& b_prime, double x0, double T,
                              std::uint64_t steps, std::uint64_t paths, std::uint64_t seed,
                              Scheme scheme) -> Result<std::vector<double>> {
    // Only Milstein consumes b'; requesting it without one is a domain error, not a thrown
    // std::bad_function_call off the railway.
    const bool needs_b_prime = scheme == Scheme::milstein;
    if (!path_inputs_ok(static_cast<bool>(a), static_cast<bool>(b), x0, T, steps) || paths == 0 ||
        (needs_b_prime && !b_prime)) {
        return make_error<std::vector<double>>(MathError::domain_error);  // NaN/inf also rejected
    }

    std::vector<double> terminals;
    terminals.reserve(static_cast<std::size_t>(paths));

    for (std::uint64_t p = 0; p < paths; ++p) {
        // Same per-path-index seed as simulate_terminal: X_T for path p is a pure function of
        // (seed, p), independent of `paths` and of how 0..paths-1 is split across workers.
        const std::uint64_t path_seed = splitmix64(seed ^ p);
        const SdePath path = simulate_path(a, b, b_prime, x0, T, steps, path_seed, scheme);
        terminals.push_back(path.values.back());
    }

    return terminals;
}

auto terminal_moments_scheme(const std::function<double(double)>& a,
                             const std::function<double(double)>& b,
                             const std::function<double(double)>& b_prime, double x0, double T,
                             std::uint64_t steps, std::uint64_t paths, std::uint64_t seed,
                             Scheme scheme) -> Result<std::pair<double, double>> {
    return simulate_terminal_scheme(a, b, b_prime, x0, T, steps, paths, seed, scheme).transform(compute_moments);
}

// --- Jump-diffusion and drift-implicit (theta) additions ---

auto merton_jumps(double lambda, double mu_j, double sigma_j) -> Result<JumpSpec> {
    if (!std::isfinite(lambda) || lambda < 0.0 || !std::isfinite(mu_j) || !std::isfinite(sigma_j) ||
        sigma_j < 0.0) {
        return make_error<JumpSpec>(MathError::domain_error);
    }
    return JumpSpec{
        lambda,
        [mu_j, sigma_j](double u) -> double { return mu_j + sigma_j * inv_norm_quantile(u); },
        [](double x, double J) -> double { return x * std::expm1(J); }};
}

auto jump_euler_maruyama(const std::function<double(double)>& a,
                         const std::function<double(double)>& b, const JumpSpec& jumps, double x0,
                         double T, std::uint64_t steps, std::uint64_t seed) -> Result<SdePath> {
    if (!path_inputs_ok(static_cast<bool>(a), static_cast<bool>(b), x0, T, steps)) {
        return make_error<SdePath>(MathError::domain_error);  // NaN/inf T or x0 also rejected
    }
    const double dt = T / static_cast<double>(steps);
    if (!jump_inputs_ok(jumps, dt)) {
        return make_error<SdePath>(MathError::domain_error);
    }
    return build_jump_theta_path(a, /*a_prime=*/{}, b, jumps, x0, T, steps, seed, /*theta=*/0.0);
}

auto theta_euler(const std::function<double(double)>& a,
                 const std::function<double(double)>& a_prime,
                 const std::function<double(double)>& b, double x0, double T, std::uint64_t steps,
                 std::uint64_t seed, double theta) -> Result<SdePath> {
    if (!path_inputs_ok(static_cast<bool>(a), static_cast<bool>(b), x0, T, steps) ||
        !theta_ok(theta)) {
        return make_error<SdePath>(MathError::domain_error);  // NaN/inf T, x0, theta also rejected
    }
    return build_jump_theta_path(a, a_prime, b, JumpSpec{}, x0, T, steps, seed, theta);
}

auto jump_theta_euler(const std::function<double(double)>& a,
                      const std::function<double(double)>& a_prime,
                      const std::function<double(double)>& b, const JumpSpec& jumps, double x0,
                      double T, std::uint64_t steps, std::uint64_t seed, double theta)
    -> Result<SdePath> {
    if (!path_inputs_ok(static_cast<bool>(a), static_cast<bool>(b), x0, T, steps) ||
        !theta_ok(theta)) {
        return make_error<SdePath>(MathError::domain_error);
    }
    const double dt = T / static_cast<double>(steps);
    if (!jump_inputs_ok(jumps, dt)) {
        return make_error<SdePath>(MathError::domain_error);
    }
    return build_jump_theta_path(a, a_prime, b, jumps, x0, T, steps, seed, theta);
}

auto simulate_terminal_jump(std::function<double(double)> a, std::function<double(double)> a_prime,
                            std::function<double(double)> b, const JumpSpec& jumps, double x0,
                            double T, std::uint64_t steps, std::uint64_t paths,
                            std::uint64_t seed, double theta) -> Result<std::vector<double>> {
    if (!path_inputs_ok(static_cast<bool>(a), static_cast<bool>(b), x0, T, steps) || paths == 0 ||
        !theta_ok(theta)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    const double dt = T / static_cast<double>(steps);
    if (!jump_inputs_ok(jumps, dt)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }

    // Ensemble over paths in parallel via the fork-join layer (nimblecas.parallel).
    // Partition-independence — path p is a pure function of (seed, p) — makes the parallel
    // result BIT-IDENTICAL to the serial one: transform_index is order-preserving and each
    // path writes its own slot, so the returned vector (and every moment reduced from it) is
    // deterministic regardless of worker count. The callbacks a/b/a_prime and the jump spec
    // must be pure (the documented partition-independence contract) since they are invoked
    // concurrently for distinct path indices.
    auto per_path = parallel::transform_index(
        static_cast<std::size_t>(paths), [&](std::size_t p) -> Result<double> {
            const std::uint64_t path_seed = splitmix64(seed ^ static_cast<std::uint64_t>(p));
            return walk_jump_theta(a, a_prime, b, jumps, x0, T, steps, path_seed, theta,
                                   [](std::uint64_t, double) {});
        });

    std::vector<double> terminals;
    terminals.reserve(static_cast<std::size_t>(paths));
    for (auto& r : per_path) {
        if (!r) {
            // A single path's implicit solve failing to converge invalidates the whole
            // ensemble call — never silently drop a path or accept an unconverged step.
            // Deterministic: the lowest-index failing path is reported first.
            return make_error<std::vector<double>>(r.error());
        }
        terminals.push_back(*r);
    }
    return terminals;
}

auto terminal_estimate_jump(std::function<double(double)> a, std::function<double(double)> a_prime,
                            std::function<double(double)> b, const JumpSpec& jumps, double x0,
                            double T, std::uint64_t steps, std::uint64_t paths,
                            std::uint64_t seed, double theta) -> Result<EnsembleEstimate> {
    auto terminals = simulate_terminal_jump(std::move(a), std::move(a_prime), std::move(b), jumps,
                                            x0, T, steps, paths, seed, theta);
    if (!terminals) {
        return make_error<EnsembleEstimate>(terminals.error());
    }
    const auto [mean, variance] = compute_moments(*terminals);
    return EnsembleEstimate{mean, variance, std::sqrt(variance / static_cast<double>(paths)),
                            paths};
}

}  // namespace nimblecas
