// The estimates of nimblecas.montecarlo that nimblecas.statbase computes.
// @author Olumuyiwa Oluwasanmi

module nimblecas.montecarlo;

import std;
import nimblecas.core;
import nimblecas.rng;
import nimblecas.parallel;
import nimblecas.statbase;

namespace nimblecas {

namespace {

// Written as quotient + remainder test rather than (samples + block - 1) / block, which wraps
// for samples within a block of UINT64_MAX.
auto block_count(std::uint64_t samples) -> std::uint64_t {
    return samples / montecarlo_block + (samples % montecarlo_block != 0 ? 1U : 0U);
}

// Blocks handed to transform_index per round. The parallel entry points walk the blocks in
// rounds of this many, so their memory is bounded by the round, not by `samples` -- the serial
// entry points allocate nothing, and a huge sample count must not make the parallel ones throw
// out of the no-throw railway from a vector allocation. Adding each round's partials in order
// to one running total is the same sequence of additions as adding all partials in order.
inline constexpr std::uint64_t kBlocksPerRound = 4096;

// Sum of f over the samples of block `blk`, in index order. Shared by both entry points, so
// the per-block partials (and hence the final sum) cannot differ between them.
auto integrate_block(const std::function<double(double)>& f, std::uint64_t key, double a,
                     double width, std::uint64_t samples, std::uint64_t blk) -> double {
    const std::uint64_t begin = blk * montecarlo_block;
    // samples - begin cannot wrap (begin < samples); begin + montecarlo_block could.
    const std::uint64_t end = begin + std::min(samples - begin, montecarlo_block);
    double sum = 0.0;
    for (std::uint64_t i = begin; i < end; ++i) {
        const double x = a + uniform_unit(counter_u64(key, i)) * width;
        sum += f(x);
    }
    return sum;
}

// Darts of block `blk` landing inside the unit quarter circle. Two decorrelated counter
// draws per sample (indices 2i and 2i+1) keep x and y independent and every draw a pure
// function of the sample index.
auto pi_block(std::uint64_t key, std::uint64_t samples, std::uint64_t blk) -> std::uint64_t {
    const std::uint64_t begin = blk * montecarlo_block;
    const std::uint64_t end = begin + std::min(samples - begin, montecarlo_block);
    std::uint64_t hits = 0;
    for (std::uint64_t i = begin; i < end; ++i) {
        const double x = uniform_unit(counter_u64(key, 2 * i));
        const double y = uniform_unit(counter_u64(key, 2 * i + 1));
        if (x * x + y * y < 1.0) {
            ++hits;
        }
    }
    return hits;
}

// Runs `block_fn` over every block and adds the partials, in block order, to `total`. Serial
// when `parallel` is false; otherwise rounds of kBlocksPerRound blocks go through
// transform_index (grain 1: a block is 65536 samples, coarse enough to be its own task). Either
// way the additions into `total` happen in the same order, which is the bit-identity guarantee.
template <typename T, typename BlockFn>
auto sum_blocks(std::uint64_t samples, bool parallel, T total, BlockFn block_fn) -> T {
    const std::uint64_t blocks = block_count(samples);
    if (!parallel) {
        for (std::uint64_t blk = 0; blk < blocks; ++blk) {
            total += block_fn(blk);
        }
        return total;
    }
    for (std::uint64_t first = 0; first < blocks; first += kBlocksPerRound) {
        const std::uint64_t round = std::min(blocks - first, kBlocksPerRound);
        const auto partials = parallel::transform_index(
            static_cast<std::size_t>(round),
            [&](std::size_t k) { return block_fn(first + k); }, std::size_t{1});
        for (const T p : partials) {
            total += p;
        }
    }
    return total;
}

auto integrate_impl(const std::function<double(double)>& f, double a, double b,
                    std::uint64_t samples, std::uint64_t seed, bool parallel) -> Result<double> {
    // isfinite rejects NaN as well as ±inf: a NaN bound compares false both ways and would
    // otherwise slip past `b < a` to a NaN "estimate". An empty f would throw
    // bad_function_call out of the railway on the first sample.
    if (!f || !std::isfinite(a) || !std::isfinite(b) || b < a || samples == 0) {
        return make_error<double>(MathError::domain_error);
    }
    if (samples > kMaxMontecarloSamples) {
        return make_error<double>(MathError::not_implemented);
    }
    const double width = b - a;
    if (!std::isfinite(width)) {  // e.g. [-1e308, 1e308]; same verdict as rng::uniform_double
        return make_error<double>(MathError::overflow);
    }
    const std::uint64_t key = splitmix64(seed);
    const double sum = sum_blocks(samples, parallel, 0.0, [&](std::uint64_t blk) {
        return integrate_block(f, key, a, width, samples, blk);
    });
    const double result = width * (sum / static_cast<double>(samples));
    if (!std::isfinite(result)) {  // a huge width times a huge f, e.g. [-1e300, 0] and f(x) = x
        return make_error<double>(MathError::overflow);
    }
    return result;
}

auto estimate_pi_impl(std::uint64_t samples, std::uint64_t seed, bool parallel)
    -> Result<double> {
    if (samples == 0) {
        return make_error<double>(MathError::domain_error);
    }
    if (samples > kMaxMontecarloSamples) {
        return make_error<double>(MathError::not_implemented);
    }
    const std::uint64_t key = splitmix64(seed);
    const std::uint64_t hits = sum_blocks(samples, parallel, std::uint64_t{0},
                                          [&](std::uint64_t blk) { return pi_block(key, samples, blk); });
    return 4.0 * static_cast<double>(hits) / static_cast<double>(samples);
}

}  // namespace

auto integrate(const std::function<double(double)>& f, double a, double b, std::uint64_t samples,
               std::uint64_t seed) -> Result<double> {
    return integrate_impl(f, a, b, samples, seed, /*parallel=*/false);
}

auto integrate_parallel(const std::function<double(double)>& f, double a, double b,
                        std::uint64_t samples, std::uint64_t seed) -> Result<double> {
    return integrate_impl(f, a, b, samples, seed, /*parallel=*/true);
}

auto estimate_pi(std::uint64_t samples, std::uint64_t seed) -> Result<double> {
    return estimate_pi_impl(samples, seed, /*parallel=*/false);
}

auto estimate_pi_parallel(std::uint64_t samples, std::uint64_t seed) -> Result<double> {
    return estimate_pi_impl(samples, seed, /*parallel=*/true);
}

auto rejection_sample(const std::function<double(double)>& pdf, double a, double b, double m_bound,
                      std::uint64_t want, std::uint64_t seed, std::uint64_t max_trials)
    -> Result<std::vector<double>> {
    // Negated comparison on m_bound so a NaN ceiling fails it, as NaN bounds fail isfinite.
    if (!pdf || !std::isfinite(a) || !std::isfinite(b) || b < a || !(m_bound > 0.0) ||
        !std::isfinite(m_bound) || want == 0 || max_trials == 0) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    // An infinite max_trials would be an unbounded loop whenever the acceptance rate is not
    // exactly 1; the actual work is bounded by max_trials (not want, which the trial budget
    // alone may leave far short of), so only max_trials is capped.
    if (max_trials > kMaxMontecarloSamples) {
        return make_error<std::vector<double>>(MathError::not_implemented);
    }
    const double width = b - a;
    if (!std::isfinite(width)) {
        return make_error<std::vector<double>>(MathError::overflow);
    }

    auto rng = Rng::seeded(seed);

    std::vector<double> accepted;
    // At most min(want, max_trials) samples can ever be accepted, but both may be huge, and a
    // reserve() of that size would throw bad_alloc/length_error out of the railway before a
    // single trial ran. Reserve at most 2^20 up front and let push_back grow past it; only a
    // run that really accepts that many samples needs the memory.
    accepted.reserve(static_cast<std::size_t>(
        std::min({want, max_trials, std::uint64_t{1} << 20U})));

    // Hard cap on proposals: the loop makes at most `max_trials` iterations and also exits
    // early once `want` samples are collected — so it always terminates.
    for (std::uint64_t trial = 0; trial < max_trials && accepted.size() < want; ++trial) {
        const double x = a + rng.next_unit() * width;   // proposal ~ Uniform[a, b)
        const double u = rng.next_unit();               // acceptance draw ~ Uniform[0, 1)
        if (u * m_bound <= pdf(x)) {
            accepted.push_back(x);
        }
    }

    return accepted;
}

}  // namespace nimblecas

namespace nimblecas {

auto sample_mean(std::span<const double> data) -> Result<double> { return real_mean(data); }
auto sample_variance(std::span<const double> data, bool sample) -> Result<double> { return real_variance(data, sample ? 1 : 0); }

}  // namespace nimblecas
