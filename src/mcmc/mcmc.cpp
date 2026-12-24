// The implementation of nimblecas.mcmc.
// @author Olumuyiwa Oluwasanmi

module nimblecas.mcmc;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.rng;
import nimblecas.statbase;

namespace nimblecas {
namespace {

constexpr std::uint64_t max_steps = std::uint64_t{1} << 26U;

[[nodiscard]] auto finite_values(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

}  // namespace

auto metropolis_hastings(const std::function<double(double)>& log_density, double x0, double step,
                         std::uint64_t samples, std::uint64_t burn_in, std::uint64_t seed)
    -> Result<McmcResult> {
    if (!(step > 0.0) || !std::isfinite(step) || !std::isfinite(x0) || !log_density ||
        samples == 0) {
        return make_error<McmcResult>(MathError::domain_error);
    }
    // burn_in + samples must not wrap: otherwise `total` would be tiny and both the loop
    // count and the documented `proposed == burn_in + samples` invariant would be violated.
    if (burn_in > std::numeric_limits<std::uint64_t>::max() - samples) {
        return make_error<McmcResult>(MathError::overflow);
    }

    if (burn_in + samples > max_steps) {
        return make_error<McmcResult>(MathError::not_implemented);
    }

    auto rng = Rng::seeded(seed);

    double x = x0;
    double current_log = log_density(x);

    McmcResult result{};
    result.chain.reserve(static_cast<std::size_t>(samples));
    result.accepted = 0;
    result.proposed = 0;

    const std::uint64_t total = burn_in + samples;
    for (std::uint64_t i = 0; i < total; ++i) {
        // Symmetric uniform proposal: x' = x + step · (2U − 1), U ~ Uniform[0, 1).
        const double u = rng.next_unit();
        const double proposal = x + step * (2.0 * u - 1.0);
        const double proposal_log = log_density(proposal);

        // Accept with probability min(1, exp(Δlog)), Δlog = log p(x') − log p(x), tested as
        // log(V) <= Δlog with V ~ Uniform[0, 1). The IEEE edge cases are decided EXPLICITLY
        // rather than left to the raw `log(V) <= Δ` compare, because next_unit() can return
        // exactly 0.0 (→ log(V) = −inf), which would otherwise make `−inf <= −inf` wrongly
        // accept a proposal into a zero-support (Δ = −inf) region:
        //   * Δ is NaN (only from −inf − −inf, i.e. both densities −inf): reject, hold place.
        //   * Δ >= 0 (uphill or equal, includes current −inf & finite proposal → Δ = +inf):
        //     always accept — lets a chain started outside the support walk back in.
        //   * Δ == −inf (proposal into zero support from a finite point): always reject.
        //   * otherwise Δ is finite-negative: accept iff log(V) <= Δ.
        const double v = rng.next_unit();
        const double delta = proposal_log - current_log;
        bool accept = false;
        if (std::isnan(delta)) {
            accept = false;
        } else if (delta >= 0.0) {
            accept = true;
        } else if (delta == -std::numeric_limits<double>::infinity()) {
            accept = false;
        } else {
            accept = std::log(v) <= delta;
        }
        if (accept) {
            x = proposal;
            current_log = proposal_log;
            ++result.accepted;
        }
        ++result.proposed;

        if (i >= burn_in) {
            result.chain.push_back(x);
        }
    }

    return result;
}

auto run_parallel_chains(const std::function<double(double)>& log_density, double x0, double step,
                         std::uint64_t samples_per_chain, std::uint64_t burn_in,
                         std::uint64_t seed, std::uint64_t chains)
    -> Result<std::vector<McmcResult>> {
    if (chains == 0) {
        return make_error<std::vector<McmcResult>>(MathError::domain_error);
    }

    // The first test keeps the sum inside 64 bits.
    if (samples_per_chain > max_steps || burn_in > max_steps ||
        chains > max_steps / std::max<std::uint64_t>(samples_per_chain + burn_in, 1)) {
        return make_error<std::vector<McmcResult>>(MathError::not_implemented);
    }

    return try_transform(std::views::iota(std::uint64_t{0}, chains), [&](std::uint64_t c) {
        // Per-chain-index seed: bijective mixing of (seed, c) gives independent, reproducible
        // streams that do not depend on the chain count or scheduling order.
        const std::uint64_t chain_seed = splitmix64(seed ^ c);
        return metropolis_hastings(log_density, x0, step, samples_per_chain, burn_in, chain_seed);
    });
}

// What nimblecas.statbase computes.
auto chain_mean(std::span<const double> chain) -> Result<double> { return real_mean(chain); }
auto chain_variance(std::span<const double> chain) -> Result<double> { return real_variance(chain, 0); }

}  // namespace nimblecas
