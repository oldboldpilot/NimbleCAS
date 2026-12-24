// Implementation of nimblecas.exotics.
// @author Olumuyiwa Oluwasanmi

module nimblecas.exotics;

import std;
import nimblecas.core;
import nimblecas.pricing;
import nimblecas.quadrature;
import nimblecas.rng;
import nimblecas.statbase;

namespace nimblecas::exotics {
namespace {

using pricing::norm_cdf;

constexpr int kMaxLatticeSteps = 100'000;
constexpr int kMaxGrid = 20'000;
constexpr std::uint64_t kMaxGridCells = 200'000'000;
constexpr std::size_t kMaxBasketAssets = 256;
constexpr std::uint64_t kMaxPaths = 1'000'000'000;

// A single standard-normal draw as a pure function of a global index (partition-independent
// reproducibility), mirroring the counter-based construction in nimblecas.pricing. The
// public inverse_norm_cdf is used with the uniform clamped strictly inside (0,1) so it is
// always engaged; the fallback 0.0 is unreachable and only satisfies the type.
[[nodiscard]] auto normal_at(std::uint64_t key, std::uint64_t index) -> double {
    const double u = uniform_unit(counter_u64(key, index));
    const double uc = std::min(std::max(u, 1e-15), 1.0 - 1e-15);
    auto z = pricing::inverse_norm_cdf(uc);
    return z ? *z : 0.0;
}

// Black-Scholes call value as a bare number (used by the Geske critical-price root and the
// Margrabe/chooser reductions). Returns nullopt on a degenerate sub-problem.
[[nodiscard]] auto bs_call(double spot, double strike, double rate, double div, double vol,
                           double time) -> std::optional<double> {
    auto p = pricing::black_scholes_price(
        OptionSpec{}.with_spot(spot).with_strike(strike).with_rate(rate).with_dividend(div)
            .with_volatility(vol).with_expiry(time).with_type(OptionType::call));
    if (!p) { return std::nullopt; }
    return *p;
}

// Finite fields, and a spot, strike, volatility and time above 0.
[[nodiscard]] auto usable(const OptionSpec& s) -> bool {
    return std::ranges::all_of(std::array{s.spot, s.strike, s.rate, s.dividend_yield, s.volatility, s.time_to_expiry},
                               [](double v) { return std::isfinite(v); }) &&
           s.spot > 0.0 && s.strike > 0.0 && s.volatility > 0.0 && s.time_to_expiry > 0.0;
}
[[nodiscard]] auto usable_pair(double spot1, double spot2, double vol1, double vol2, double rho, double time) -> bool {
    return std::ranges::all_of(std::array{spot1, spot2, vol1, vol2, rho, time}, [](double v) { return std::isfinite(v); }) &&
           spot1 > 0.0 && spot2 > 0.0 && vol1 >= 0.0 && vol2 >= 0.0 && std::abs(rho) <= 1.0 && time > 0.0;
}
[[nodiscard]] auto finite_price(double v) -> Result<double> {
    return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::overflow);
}

// Thomas algorithm: solve a tridiagonal system for interior indices [1, n] (0 and n+1 are
// Dirichlet boundaries already folded into rhs). lower/diag/upper/rhs are indexed by node.
// Writes the solution into x[1..n]. Returns false on a zero pivot (should not occur for the
// diagonally-dominant BS operator, but guarded for honesty).
[[nodiscard]] auto thomas(std::span<const double> lower, std::span<const double> diag,
                          std::span<const double> upper, std::vector<double>& rhs,
                          std::vector<double>& x, std::size_t n) -> bool {
    std::vector<double> c_star(n + 2, 0.0);
    std::vector<double> d_star(n + 2, 0.0);
    if (std::abs(diag[1]) < 1e-300) { return false; }
    c_star[1] = upper[1] / diag[1];
    d_star[1] = rhs[1] / diag[1];
    for (std::size_t j = 2; j <= n; ++j) {
        const double m = diag[j] - lower[j] * c_star[j - 1];
        if (std::abs(m) < 1e-300) { return false; }
        c_star[j] = upper[j] / m;
        d_star[j] = (rhs[j] - lower[j] * d_star[j - 1]) / m;
    }
    x[n] = d_star[n];
    for (std::size_t j = n - 1; j >= 1; --j) {
        x[j] = d_star[j] - c_star[j] * x[j + 1];
        if (j == 1) { break; }
    }
    return true;
}

// The lattice from spec.spot. `later(t)` is the value at time t of the dividends still to be paid,
// which whoever exercises at t receives with the share.
[[nodiscard]] auto lattice_price(const OptionSpec& spec, int steps, Exercise exercise,
                                 const std::function<double(double)>& later) -> Result<double> {
    if (steps < 1 || steps > kMaxLatticeSteps || !usable(spec)) {
        return make_error<double>(MathError::domain_error);
    }
    const double dt = spec.time_to_expiry / static_cast<double>(steps);
    const double u = std::exp(spec.volatility * std::sqrt(dt));
    const double d = 1.0 / u;
    const double growth = std::exp((spec.rate - spec.dividend_yield) * dt);
    if (!std::isfinite(u) || !std::isfinite(growth)) {
        // An extreme vol*sqrt(dt) or carry overflows the up-factor / growth to +inf; a later
        // 0*inf in the backward step would fabricate a NaN price. Refuse on the railway.
        return make_error<double>(MathError::domain_error);
    }
    const double p = (growth - d) / (u - d);
    if (!(p >= 0.0 && p <= 1.0)) {
        // Too few steps for these parameters: a risk-neutral probability outside [0,1] would
        // otherwise produce a meaningless price. Report rather than mislead (Rule 32).
        return make_error<double>(MathError::not_converged);
    }
    const double disc = std::exp(-spec.rate * dt);
    const bool american = exercise == Exercise::american;

    // levels[steps + k] is the price after k more moves up than down.
    const std::size_t last = static_cast<std::size_t>(steps);
    std::vector<double> levels(2 * last + 1);
    for (std::size_t j = 0; j < levels.size(); ++j) {
        levels[j] = spec.spot * std::exp((static_cast<double>(j) - static_cast<double>(steps)) * spec.volatility * std::sqrt(dt));
    }
    if (!std::isfinite(levels.back())) {
        return make_error<double>(MathError::overflow);
    }
    // The prices of the nodes after a number of steps, from the lowest up.
    const auto prices = [&](std::size_t step) { return std::span<const double>{levels}.subspan(last - step) | std::views::stride(2); };
    std::vector<double> v;
    std::ranges::transform(prices(last), std::back_inserter(v), [&](double s) { return spec.payoff(s); });
    for (std::size_t step = last; step-- > 0;) {
        const double paid_later = american ? later(static_cast<double>(step) * dt) : 0.0;
        for (auto [value, higher, s] : std::views::zip(std::span{v}.first(step + 1), std::span{v}.subspan(1), prices(step))) {
            const double held = disc * (p * higher + (1.0 - p) * value);
            value = american ? std::max(held, spec.payoff(s + paid_later)) : held;
        }
    }
    return finite_price(v.front());
}

}  // namespace

auto crr_binomial(const OptionSpec& spec, int steps, Exercise exercise) -> Result<double> {
    return lattice_price(spec, steps, exercise, [](double) { return 0.0; });
}

auto crr_binomial_discrete_div(const OptionSpec& spec, int steps, Exercise exercise,
                               std::span<const CashDividend> dividends) -> Result<double> {
    const auto valid = [](const CashDividend& d) { return std::isfinite(d.time) && std::isfinite(d.amount) && d.time >= 0.0 && d.amount >= 0.0; };
    if (!usable(spec) || !std::ranges::all_of(dividends, valid)) {
        return make_error<double>(MathError::domain_error);
    }
    // The value at time t of the dividends from t to expiry; one that is due now is still to be had.
    const auto later = [&](double t) {
        return std::ranges::fold_left(dividends, 0.0, [&](double sum, const CashDividend& d) {
            const bool counts = d.time > 0.0 && d.time <= spec.time_to_expiry && d.time >= t * (1.0 - 1e-12);
            return counts ? sum + d.amount * std::exp(-spec.rate * (d.time - t)) : sum;
        });
    };
    const double escrowed_spot = spec.spot - later(0.0);
    if (!(escrowed_spot > 0.0)) {
        // Dividends escrow more than the whole spot: the approximation breaks down.
        return make_error<double>(MathError::domain_error);
    }
    // Grow the lattice from the reduced spot with the continuous yield removed (the discrete
    // cash dividends are already captured in the escrowed spot).
    return lattice_price(spec.with_spot(escrowed_spot).with_dividend(0.0), steps, exercise, later);
}

namespace {

// The value of 1 paid when the logarithm of the price, with drift nu a year, first moves by h, if
// that is within T: the integral of exp(-r t) over the density of that time. In v = 1/sqrt(t) the
// integrand is smooth and falls like exp(-(h v / vol)^2 / 2).
[[nodiscard]] auto cash_at_hit(double h, double nu, double vol, double r, double T) -> Result<double> {
    const auto density = [=](double v) {
        const double t = 1.0 / (v * v);
        const double z = (h - nu * t) / (vol * std::sqrt(t));
        return 2.0 * std::abs(h) / vol * std::exp(-r * t - 0.5 * z * z) / std::sqrt(2.0 * std::numbers::pi);
    };
    const double from = 1.0 / std::sqrt(T);
    return integrate_adaptive(density, from, std::numeric_limits<double>::infinity(),
                              {.breakpoints = {from + vol / std::abs(h), from + 4.0 * vol / std::abs(h)}})
        .transform([](const QuadratureResult& q) { return q.value; });
}

}  // namespace

auto barrier_analytic(const OptionSpec& spec, double barrier, Barrier side, bool knock_in,
                      double rebate) -> Result<double> {
    const double S = spec.spot;
    const double K = spec.strike;
    const double H = barrier;
    const double r = spec.rate;
    const double sig = spec.volatility;
    const double T = spec.time_to_expiry;
    if (!usable(spec) || !std::isfinite(H) || !(H > 0.0) || !std::isfinite(rebate)) {
        return make_error<double>(MathError::domain_error);
    }
    const bool down = side == Barrier::down;
    // Spot must sit on the live side of the barrier for the continuous formula to apply.
    if ((down && S <= H) || (!down && S >= H)) {
        return make_error<double>(MathError::domain_error);
    }
    const double b = r - spec.dividend_yield;                 // cost of carry
    const bool call = spec.type == OptionType::call;
    const double phi = call ? 1.0 : -1.0;
    const double eta = down ? 1.0 : -1.0;

    const double sqrtT = std::sqrt(T);
    const double sst = sig * sqrtT;
    const double mu = (b - 0.5 * sig * sig) / (sig * sig);
    const double lam2 = mu * mu + 2.0 * r / (sig * sig);
    const double lam = std::sqrt(std::max(lam2, 0.0));
    const double hs = H / S;

    const double x1 = std::log(S / K) / sst + (1.0 + mu) * sst;
    const double x2 = std::log(S / H) / sst + (1.0 + mu) * sst;
    const double y1 = std::log(H * H / (S * K)) / sst + (1.0 + mu) * sst;
    const double y2 = std::log(H / S) / sst + (1.0 + mu) * sst;
    const double z = std::log(H / S) / sst + lam * sst;

    const double dq = std::exp((b - r) * T);
    const double dr = std::exp(-r * T);
    const double p2mu = std::pow(hs, 2.0 * mu);
    const double p2mu2 = std::pow(hs, 2.0 * (mu + 1.0));

    const double A = phi * S * dq * norm_cdf(phi * x1) -
                     phi * K * dr * norm_cdf(phi * x1 - phi * sst);
    const double B = phi * S * dq * norm_cdf(phi * x2) -
                     phi * K * dr * norm_cdf(phi * x2 - phi * sst);
    const double C = phi * S * dq * p2mu2 * norm_cdf(eta * y1) -
                     phi * K * dr * p2mu * norm_cdf(eta * y1 - eta * sst);
    const double D = phi * S * dq * p2mu2 * norm_cdf(eta * y2) -
                     phi * K * dr * p2mu * norm_cdf(eta * y2 - eta * sst);
    const double E = rebate * dr *
                     (norm_cdf(eta * x2 - eta * sst) - p2mu * norm_cdf(eta * y2 - eta * sst));
    // At a very negative rate lam is imaginary, and the value of the cash comes from the integral.
    const double F = rebate == 0.0 || knock_in ? 0.0
                     : lam2 < 0.0 ? rebate * cash_at_hit(std::log(hs), b - 0.5 * sig * sig, sig, r, T).value_or(std::numeric_limits<double>::quiet_NaN())
                                  : rebate * (std::pow(hs, mu + lam) * norm_cdf(eta * z) +
                                       std::pow(hs, mu - lam) * norm_cdf(eta * z - 2.0 * eta * lam * sst));

    const bool kge = K >= H;  // strike at or above the barrier
    double value = 0.0;
    if (call && down && knock_in) {          // down-and-in call
        value = kge ? (C + E) : (A - B + D + E);
    } else if (call && !down && knock_in) {  // up-and-in call
        value = kge ? (A + E) : (B - C + D + E);
    } else if (call && down && !knock_in) {  // down-and-out call
        value = kge ? (A - C + F) : (B - D + F);
    } else if (call && !down && !knock_in) { // up-and-out call
        value = kge ? F : (A - B + C - D + F);
    } else if (!call && down && knock_in) {  // down-and-in put
        value = kge ? (B - C + D + E) : (A + E);
    } else if (!call && !down && knock_in) { // up-and-in put
        value = kge ? (A - B + D + E) : (C + E);
    } else if (!call && down && !knock_in) { // down-and-out put
        value = kge ? (A - B + C - D + F) : F;
    } else {                                 // up-and-out put
        value = kge ? (B - D + F) : (A - C + F);
    }
    // A barrier value is a non-negative discounted expectation; tiny negative round-off near
    // the knock boundary is clamped to zero (never a negative price).
    if (!std::isfinite(value)) {
        // Extreme parameters (e.g. a tiny vol with an up-barrier) overflow the (H/S)^(2mu)
        // power while a companion norm_cdf underflows to 0, yielding inf*0 = NaN. std::max
        // would pass a NaN straight through (NaN<0 is false), so refuse on the railway (Rule 32).
        return make_error<double>(MathError::overflow);
    }
    return rebate < 0.0 ? value : std::max(value, 0.0);
}

namespace {

// The closed form for the extremum m and a cost of carry b that is not 0.
[[nodiscard]] auto lookback_with_carry(const OptionSpec& spec, double m, double b) -> double {
    const double S = spec.spot;
    const double r = spec.rate;
    const double sig = spec.volatility;
    const double T = spec.time_to_expiry;
    const bool call = spec.type == OptionType::call;
    const double sqrtT = std::sqrt(T);
    const double sst = sig * sqrtT;
    const double dq = std::exp((b - r) * T);
    const double dr = std::exp(-r * T);
    const double coeff = sig * sig / (2.0 * b);
    const double power = -2.0 * b / (sig * sig);

    if (call) {
        const double a1 = (std::log(S / m) + (b + 0.5 * sig * sig) * T) / sst;
        const double a2 = a1 - sst;
        return S * dq * norm_cdf(a1) - m * dr * norm_cdf(a2) +
               S * dr * coeff *
                   (std::pow(S / m, power) * norm_cdf(-a1 + 2.0 * b * sqrtT / sig) -
                    std::exp(b * T) * norm_cdf(-a1));
    }
    const double b1 = (std::log(S / m) + (b + 0.5 * sig * sig) * T) / sst;
    const double b2 = b1 - sst;
    return m * dr * norm_cdf(-b2) - S * dq * norm_cdf(-b1) +
           S * dr * coeff *
               (-std::pow(S / m, power) * norm_cdf(b1 - 2.0 * b * sqrtT / sig) +
                std::exp(b * T) * norm_cdf(b1));
}

}  // namespace

auto lookback_price(const OptionSpec& spec, double running_extremum) -> Result<double> {
    const double m = running_extremum <= 0.0 ? spec.spot : running_extremum;  // 0: starts at the current spot
    const bool call = spec.type == OptionType::call;
    if (!usable(spec.with_strike(1.0)) || !std::isfinite(m) || (call ? m > spec.spot : m < spec.spot)) {
        return make_error<double>(MathError::domain_error);
    }
    const double b = spec.rate - spec.dividend_yield;
    const double sig = spec.volatility;
    const double T = spec.time_to_expiry;
    // The formula divides by b, though the value is smooth there. Near b = 0 the value is that of the
    // polynomial through the values at six b around 0, a fraction of the scale on which it changes.
    const double scale = std::min({sig / std::sqrt(T), 1.0 / T, sig * sig / (1.0 + std::abs(std::log(spec.spot / m)))});
    const double h = 0.004 * scale;
    double value = 0.0;
    if (std::abs(b) < h) {
        constexpr std::array nodes{-3.0, -2.0, -1.0, 1.0, 2.0, 3.0};
        for (const double node : nodes) {
            const double weight = std::ranges::fold_left(nodes, 1.0, [&](double w, double other) {
                return other == node ? w : w * (b / h - other) / (node - other);
            });
            value += weight * lookback_with_carry(spec, m, node * h);
        }
    } else {
        value = lookback_with_carry(spec, m, b);
    }
    // A small volatility with a large carry overflows the power of S/m.
    return finite_price(value).transform([](double v) { return std::max(v, 0.0); });
}

auto fd_pde_price(const OptionSpec& spec, int n_space, int n_time, Exercise exercise)
    -> Result<double> {
    if (n_space < 4 || n_space > kMaxGrid || n_time < 1 || n_time > kMaxGrid) {
        return make_error<double>(MathError::domain_error);
    }
    if (static_cast<std::uint64_t>(n_space) * static_cast<std::uint64_t>(n_time) > kMaxGridCells) {
        return make_error<double>(MathError::domain_error);
    }
    if (!usable(spec)) {
        return make_error<double>(MathError::domain_error);
    }
    const double r = spec.rate;
    const double q = spec.dividend_yield;
    const double sig = spec.volatility;
    const double T = spec.time_to_expiry;
    const bool call = spec.type == OptionType::call;
    const bool american = exercise == Exercise::american;

    const std::size_t M = static_cast<std::size_t>(n_space);
    const int N = n_time;
    // Domain wide enough that the far Dirichlet boundary contributes negligibly at spot.
    const double base = std::max(spec.spot, spec.strike);
    const double s_max = base * std::exp(5.0 * sig * std::sqrt(T));
    if (!std::isfinite(s_max) || s_max <= 0.0) {
        // A large vol*sqrt(T) overflows the grid ceiling to +inf; every S[j]/boundary would be
        // inf and the spot interpolation would yield inf*0 = NaN. Refuse on the railway.
        return make_error<double>(MathError::overflow);
    }
    const double dS = s_max / static_cast<double>(M);
    const double dt = T / static_cast<double>(N);

    std::vector<double> S(M + 1);
    std::vector<double> V(M + 1);
    std::vector<double> obstacle(M + 1);
    for (std::size_t j = 0; j <= M; ++j) {
        S[j] = static_cast<double>(j) * dS;
        V[j] = spec.payoff(S[j]);   // terminal condition
        obstacle[j] = V[j];         // intrinsic value (American early-exercise floor)
    }

    const std::size_t n = M - 1;  // number of interior unknowns (indices 1..M-1)
    std::vector<double> lower(M + 1, 0.0);
    std::vector<double> diag(M + 1, 0.0);
    std::vector<double> upper(M + 1, 0.0);
    std::vector<double> rhs(M + 1, 0.0);
    std::vector<double> x(M + 1, 0.0);

    const int rannacher = std::min(2, N);  // fully-implicit startup steps

    for (int step = 1; step <= N; ++step) {
        const double tau = static_cast<double>(step) * dt;  // time to maturity at new level
        const bool implicit = step <= rannacher;
        const double theta = implicit ? 1.0 : 0.5;  // implicitness weight

        // New Dirichlet boundaries at S=0 and S=S_max for this time level.
        double b0 = 0.0;
        double bM = 0.0;
        if (call) {
            const double held = s_max * std::exp(-q * tau) - spec.strike * std::exp(-r * tau);
            bM = std::max(american ? std::max(s_max - spec.strike, held) : held, 0.0);
        } else {
            // With a negative rate the strike is worth more later: then nobody exercises.
            const double held = spec.strike * std::exp(-r * tau);
            b0 = american ? std::max(spec.strike, held) : held;
        }

        for (std::size_t j = 1; j <= n; ++j) {
            const double jj = static_cast<double>(j);
            const double sig2j2 = sig * sig * jj * jj;
            const double muj = (r - q) * jj;
            const double aj = 0.5 * theta * dt * (sig2j2 - muj);
            const double bj = -theta * dt * (sig2j2 + r);
            const double cj = 0.5 * theta * dt * (sig2j2 + muj);
            lower[j] = -aj;
            diag[j] = 1.0 - bj;
            upper[j] = -cj;
            // Explicit part (weight 1 - theta) of Crank-Nicolson on the previous level.
            const double ae = 0.5 * (1.0 - theta) * dt * (sig2j2 - muj);
            const double be = -(1.0 - theta) * dt * (sig2j2 + r);
            const double ce = 0.5 * (1.0 - theta) * dt * (sig2j2 + muj);
            rhs[j] = ae * V[j - 1] + (1.0 + be) * V[j] + ce * V[j + 1];
        }

        if (american) {
            // Projected SOR against the intrinsic obstacle. The boundaries stay explicit in
            // x (not folded into rhs), so each sweep reads x[0]/x[M] directly.
            x[0] = b0;
            x[M] = bM;
            for (std::size_t j = 1; j <= n; ++j) { x[j] = std::max(V[j], obstacle[j]); }
            constexpr double omega = 1.5;
            constexpr int max_iter = 10'000;
            bool converged = false;
            for (int it = 0; it < max_iter; ++it) {
                double err = 0.0;
                for (std::size_t j = 1; j <= n; ++j) {
                    const double gs =
                        (rhs[j] - lower[j] * x[j - 1] - upper[j] * x[j + 1]) / diag[j];
                    double xn = x[j] + omega * (gs - x[j]);
                    xn = std::max(xn, obstacle[j]);
                    err = std::max(err, std::abs(xn - x[j]));
                    x[j] = xn;
                }
                if (err < 1e-10 * spec.strike) { converged = true; break; }
            }
            if (!converged) { return make_error<double>(MathError::not_converged); }
        } else {
            // Fold the Dirichlet boundaries into the first/last interior equations, then
            // solve the tridiagonal system directly.
            rhs[1] -= lower[1] * b0;
            rhs[n] -= upper[n] * bM;
            if (!thomas(lower, diag, upper, rhs, x, n)) {
                return make_error<double>(MathError::not_converged);
            }
            x[0] = b0;
            x[M] = bM;
        }
        for (std::size_t j = 0; j <= M; ++j) { V[j] = x[j]; }
    }

    // Linear interpolation of the solution at the requested spot.
    const double pos = spec.spot / dS;
    auto jlo = static_cast<std::size_t>(std::floor(pos));
    if (jlo >= M) { jlo = M - 1; }
    const double frac = pos - static_cast<double>(jlo);
    return finite_price(V[jlo] * (1.0 - frac) + V[jlo + 1] * frac);
}

auto margrabe_exchange(double spot1, double spot2, double div1, double div2, double vol1,
                       double vol2, double rho, double time) -> Result<double> {
    if (!usable_pair(spot1, spot2, vol1, vol2, rho, time) || !std::isfinite(div1) || !std::isfinite(div2)) {
        return make_error<double>(MathError::domain_error);
    }
    const double var = vol1 * vol1 + vol2 * vol2 - 2.0 * rho * vol1 * vol2;
    const double sig = std::sqrt(std::max(var, 0.0));
    const double d1disc = spot1 * std::exp(-div1 * time);
    const double d2disc = spot2 * std::exp(-div2 * time);
    if (sig <= 0.0) {
        // Degenerate (perfectly correlated equal vols, or zero vols): discounted intrinsic.
        return finite_price(std::max(d1disc - d2disc, 0.0));
    }
    const double sst = sig * std::sqrt(time);
    const double d1 = (std::log(spot1 / spot2) + (div2 - div1) * time) / sst + 0.5 * sst;
    const double d2 = d1 - sst;
    return finite_price(std::max(d1disc * norm_cdf(d1) - d2disc * norm_cdf(d2), 0.0));
}

auto kirk_spread(double spot1, double spot2, double strike, double rate, double div1,
                 double div2, double vol1, double vol2, double rho, double time)
    -> Result<double> {
    if (!usable_pair(spot1, spot2, vol1, vol2, rho, time) || !std::isfinite(strike) || !std::isfinite(rate) ||
        !std::isfinite(div1) || !std::isfinite(div2)) {
        return make_error<double>(MathError::domain_error);
    }
    const double f1 = spot1 * std::exp((rate - div1) * time);
    const double f2 = spot2 * std::exp((rate - div2) * time);
    const double denom = f2 + strike;
    if (denom <= 0.0) { return make_error<double>(MathError::domain_error); }
    const double w = f2 / denom;
    const double var = vol1 * vol1 - 2.0 * rho * vol1 * vol2 * w + vol2 * vol2 * w * w;
    const double sig = std::sqrt(std::max(var, 0.0));
    const double disc = std::exp(-rate * time);
    if (sig <= 0.0) {
        return finite_price(disc * std::max(f1 - denom, 0.0));
    }
    const double sst = sig * std::sqrt(time);
    const double d1 = (std::log(f1 / denom) + 0.5 * sig * sig * time) / sst;
    const double d2 = d1 - sst;
    return finite_price(disc * (f1 * norm_cdf(d1) - denom * norm_cdf(d2))).transform([](double v) { return std::max(v, 0.0); });
}

namespace {

// P(X > h, Y > k) by the method of Drezner and Wesolowsky with the end terms of Genz (2004): the
// density integrated over the angle asin(r), and near |r| = 1 the distance from the case |r| = 1.
[[nodiscard]] auto upper_orthant(double h, double k, double r, const GaussRule& rule) -> double {
    constexpr double two_pi = 2.0 * std::numbers::pi;
    double hk = h * k;
    double sum = 0.0;
    if (std::abs(r) < 0.925) {
        const double hs = (h * h + k * k) / 2.0;
        const double angle = std::asin(r) / 2.0;
        for (std::size_t i = 0; i < rule.nodes.size(); ++i) {
            const double sn = std::sin(angle * (1.0 + rule.nodes[i]));
            sum += rule.weights[i] * std::exp((sn * hk - hs) / (1.0 - sn * sn));
        }
        return sum * angle / two_pi + norm_cdf(-h) * norm_cdf(-k);
    }
    if (r < 0.0) {
        k = -k;
        hk = -hk;
    }
    if (std::abs(r) < 1.0) {
        const double as = (1.0 - r) * (1.0 + r);
        const double a = std::sqrt(as);
        const double bs = (h - k) * (h - k);
        const double c = (4.0 - hk) / 8.0;
        const double d = (12.0 - hk) / 16.0;
        sum = a * std::exp(-(bs / as + hk) / 2.0) * (1.0 - c * (bs - as) * (1.0 - d * bs / 5.0) / 3.0 + c * d * as * as / 5.0);
        const double b = std::sqrt(bs);
        if (hk > -100.0) {
            sum -= std::exp(-hk / 2.0) * std::sqrt(two_pi) * norm_cdf(-b / a) * b * (1.0 - c * bs * (1.0 - d * bs / 5.0) / 3.0);
        }
        for (std::size_t i = 0; i < rule.nodes.size(); ++i) {
            const double x = a / 2.0 * (1.0 + rule.nodes[i]);
            const double xs = x * x;
            const double rs = std::sqrt(1.0 - xs);
            const double exponent = -(bs / xs + hk) / 2.0;
            if (exponent > -100.0) {
                sum += a / 2.0 * rule.weights[i] * std::exp(exponent) *
                       (std::exp(-hk * (1.0 - rs) / (2.0 * (1.0 + rs))) / rs - (1.0 + c * xs * (1.0 + d * xs)));
            }
        }
        sum = -sum / two_pi;
    }
    if (r > 0.0) {
        return sum + norm_cdf(-std::max(h, k));
    }
    return (k > h ? norm_cdf(k) - norm_cdf(h) : 0.0) - sum;
}

}  // namespace

auto bivariate_normal_cdf(double a, double b, double rho) -> double {
    if (std::isnan(a) || std::isnan(b) || !(std::abs(rho) <= 1.0)) { return std::numeric_limits<double>::quiet_NaN(); }
    if (std::isinf(a) || std::isinf(b)) {
        return std::min(a, b) < 0.0 && std::isinf(std::min(a, b)) ? 0.0 : norm_cdf(std::min(a, b));
    }
    static const Result<GaussRule> rule = gauss_legendre(20);
    return rule.transform([&](const GaussRule& g) { return std::clamp(upper_orthant(-a, -b, rho, g), 0.0, 1.0); })
        .value_or(std::numeric_limits<double>::quiet_NaN());
}

auto geske_compound(const OptionSpec& spec, double strike1, double strike2, double t1)
    -> Result<double> {
    const double S = spec.spot;
    const double r = spec.rate;
    const double qd = spec.dividend_yield;
    const double sig = spec.volatility;
    const double T2 = spec.time_to_expiry;
    if (!usable(spec.with_strike(strike2)) || !std::isfinite(strike1) || strike1 < 0.0 || !(t1 > 0.0 && t1 < T2)) {
        return make_error<double>(MathError::domain_error);
    }
    // The inner (underlying) call struck at strike2, expiring at T2.
    auto inner = bs_call(S, strike2, r, qd, sig, T2);
    if (!inner) { return make_error<double>(MathError::domain_error); }
    if (strike1 == 0.0) {
        // A zero-premium option to acquire the call is just the call itself.
        return *inner;
    }
    // Critical spot S* at t1 where the (T2 - t1)-maturity call is worth exactly strike1.
    const double tau = T2 - t1;
    const auto call_at = [&](double s) -> double {
        auto c = bs_call(s, strike2, r, qd, sig, tau);
        return c ? *c : std::numeric_limits<double>::quiet_NaN();
    };
    double lo = 1e-8;
    double hi = std::max(S, strike2) * 100.0;
    double flo = call_at(lo) - strike1;
    const double fhi = call_at(hi) - strike1;
    if (!std::isfinite(flo) || !std::isfinite(fhi) || (flo > 0.0) == (fhi > 0.0)) {
        // The call value is monotone in spot from 0 to unbounded, so a sign change must
        // exist; failing to bracket it means the sub-problem is degenerate.
        return make_error<double>(MathError::not_converged);
    }
    // Bisection: the call value is monotone in spot, so 200 halvings of a bracketed sign
    // change drive the interval below any tolerance — the midpoint is the critical spot.
    double s_star = 0.5 * (lo + hi);
    for (int i = 0; i < 200; ++i) {
        s_star = 0.5 * (lo + hi);
        const double fm = call_at(s_star) - strike1;
        if (!std::isfinite(fm)) { return make_error<double>(MathError::not_converged); }
        if (s_star <= lo || s_star >= hi) { break; }  // nothing between them
        if ((fm > 0.0) == (flo > 0.0)) { lo = s_star; flo = fm; } else { hi = s_star; }
    }

    const double sqrt_t1 = std::sqrt(t1);
    const double sqrt_T2 = std::sqrt(T2);
    const double a1 = (std::log(S / s_star) + (r - qd + 0.5 * sig * sig) * t1) / (sig * sqrt_t1);
    const double a2 = a1 - sig * sqrt_t1;
    const double b1 = (std::log(S / strike2) + (r - qd + 0.5 * sig * sig) * T2) / (sig * sqrt_T2);
    const double b2 = b1 - sig * sqrt_T2;
    const double corr = std::sqrt(t1 / T2);

    const double value = S * std::exp(-qd * T2) * bivariate_normal_cdf(a1, b1, corr) -
                         strike2 * std::exp(-r * T2) * bivariate_normal_cdf(a2, b2, corr) -
                         strike1 * std::exp(-r * t1) * norm_cdf(a2);
    return finite_price(value).transform([](double v) { return std::max(v, 0.0); });
}

auto chooser_price(const OptionSpec& spec, double t1) -> Result<double> {
    const double S = spec.spot;
    const double K = spec.strike;
    const double r = spec.rate;
    const double qd = spec.dividend_yield;
    const double sig = spec.volatility;
    const double T2 = spec.time_to_expiry;
    if (!usable(spec) || !(t1 > 0.0 && t1 <= T2)) {
        return make_error<double>(MathError::domain_error);
    }
    const double sqrtT2 = std::sqrt(T2);
    const double sqrt_t1 = std::sqrt(t1);
    const double d1 = (std::log(S / K) + (r - qd + 0.5 * sig * sig) * T2) / (sig * sqrtT2);
    const double d2 = d1 - sig * sqrtT2;
    const double y1 = (std::log(S / K) + (r - qd) * T2 + 0.5 * sig * sig * t1) / (sig * sqrt_t1);
    const double y2 = y1 - sig * sqrt_t1;
    const double value = S * std::exp(-qd * T2) * norm_cdf(d1) -
                         K * std::exp(-r * T2) * norm_cdf(d2) -
                         S * std::exp(-qd * T2) * norm_cdf(-y1) +
                         K * std::exp(-r * T2) * norm_cdf(-y2);
    return finite_price(value).transform([](double v) { return std::max(v, 0.0); });
}

namespace {

// The mean of the discounted payoff over pairs of paths, one with the opposite draws of the other.
[[nodiscard]] auto simulate_basket(std::span<const BasketAsset> assets, const RealMatrix& lower, double strike, double rate, double time,
                                   OptionType type, std::uint64_t paths, std::uint64_t seed) -> Result<McResult> {
    const std::size_t nn = assets.size();
    const double sqrtT = std::sqrt(time);
    const double disc = std::exp(-rate * time);
    const std::uint64_t key = splitmix64(seed);

    std::vector<double> zc(nn);   // correlated normals for the +z leg
    std::vector<double> zraw(nn); // independent draws
    double sum = 0.0;
    double sum_sq = 0.0;
    for (std::uint64_t p = 0; p < paths; ++p) {
        for (std::size_t i = 0; i < nn; ++i) {
            zraw[i] = normal_at(key, p * static_cast<std::uint64_t>(nn) + static_cast<std::uint64_t>(i));
        }
        // Antithetic pair: use +zraw and -zraw through the same Cholesky factor.
        double payoff_pair = 0.0;
        for (int sign_idx = 0; sign_idx < 2; ++sign_idx) {
            const double s = sign_idx == 0 ? 1.0 : -1.0;
            for (std::size_t i = 0; i < nn; ++i) {
                double acc = 0.0;
                for (const auto [entry, z] : std::views::zip(lower.row(i).first(i + 1), zraw)) { acc += entry * (s * z); }
                zc[i] = acc;
            }
            double basket = 0.0;
            for (std::size_t i = 0; i < nn; ++i) {
                const auto& a = assets[i];
                const double st = a.spot * std::exp((rate - a.dividend_yield -
                                                     0.5 * a.volatility * a.volatility) * time +
                                                    a.volatility * sqrtT * zc[i]);
                basket += a.weight * st;
            }
            const double intrinsic = type == OptionType::call ? std::max(basket - strike, 0.0)
                                                              : std::max(strike - basket, 0.0);
            payoff_pair += 0.5 * intrinsic * disc;
        }
        sum += payoff_pair;
        sum_sq += payoff_pair * payoff_pair;
    }
    const double np = static_cast<double>(paths);
    const double mean = sum / np;
    const double variance = std::max((sum_sq - np * mean * mean) / std::max(np - 1.0, 1.0), 0.0);
    if (!std::isfinite(mean) || !std::isfinite(variance)) { return make_error<McResult>(MathError::overflow); }
    return McResult{mean, std::sqrt(variance / np), paths};
}

}  // namespace

auto basket_mc(std::span<const BasketAsset> assets, std::span<const double> correlation,
               double strike, double rate, double time, OptionType type,
               std::uint64_t paths, std::uint64_t seed) -> Result<McResult> {
    const std::size_t nn = assets.size();
    if (nn == 0 || nn > kMaxBasketAssets) { return make_error<McResult>(MathError::domain_error); }
    if (correlation.size() != nn * nn) { return make_error<McResult>(MathError::domain_error); }
    if (paths == 0 || paths > kMaxPaths ||
        paths > kMaxPaths / static_cast<std::uint64_t>(nn)) {
        return make_error<McResult>(MathError::domain_error);
    }
    if (!std::isfinite(time) || time <= 0.0 || !std::isfinite(strike) || !std::isfinite(rate)) {
        return make_error<McResult>(MathError::domain_error);
    }
    for (const auto& a : assets) {
        if (!std::isfinite(a.spot) || !std::isfinite(a.volatility) ||
            !std::isfinite(a.dividend_yield) || !std::isfinite(a.weight) ||
            a.spot <= 0.0 || a.volatility < 0.0) {
            return make_error<McResult>(MathError::domain_error);
        }
    }
    std::vector<std::vector<double>> rows;
    for (std::size_t i = 0; i < nn; ++i) {
        rows.emplace_back(std::from_range, correlation.subspan(i * nn, nn));
    }
    // A symmetric matrix with ones on the diagonal; the factorization finds whether it is definite.
    const auto factor = RealMatrix::from_rows(rows)
        .and_then([&](const RealMatrix& m) -> Result<RealMatrix> {
            for (std::size_t i = 0; i < nn; ++i) {
                for (std::size_t j = 0; j <= i; ++j) {
                    if (std::abs(m.at(i, j) - m.at(j, i)) > 1e-12 || (i == j && std::abs(m.at(i, i) - 1.0) > 1e-12)) {
                        return make_error<RealMatrix>(MathError::domain_error);
                    }
                }
            }
            return spd_cholesky(m);
        });
    return factor.and_then([&](const RealMatrix& lower) { return simulate_basket(assets, lower, strike, rate, time, type, paths, seed); });
}

}  // namespace nimblecas::exotics
