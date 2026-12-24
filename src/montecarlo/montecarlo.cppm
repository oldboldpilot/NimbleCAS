// NimbleCAS Monte Carlo integration & rejection sampling (ROADMAP 7.8).
// @author Olumuyiwa Oluwasanmi
//
// Deterministic (seeded) Monte Carlo primitives built on the parallelisable RNG
// substrate (nimblecas.rng). Two integration/sampling estimators are expressed over the
// STATELESS counter core `counter_u64(key, i)`, so sample i is a pure function of its
// index. Both are evaluated over a FIXED block decomposition of 0..N-1 (block partials
// combined in index order), which is what lets `integrate_parallel` / `estimate_pi_parallel`
// run the blocks on the `parallel` runtime and still return the serial result bit-for-bit,
// at any thread count. `rejection_sample` instead consumes a stateful
// `Rng::seeded` trial stream and is hard-capped at `max_trials` proposals so it can never
// loop forever. There is no time/entropy seeding anywhere: equal seeds reproduce equal
// results. All failure is reported on the railway (Result<T> / MathError), never by
// throwing.

export module nimblecas.montecarlo;

import std;
import nimblecas.core;

export namespace nimblecas {

// Monte Carlo estimate of the definite integral ∫_a^b f(x) dx = (b − a) · mean(f(U)),
// with U drawn uniformly on [a, b]. Returns domain_error if `f` is empty, b < a, either bound
// is not finite, or samples == 0 (b == a is allowed and integrates to 0); overflow if the
// finite bounds are so far apart that b − a is not finite; not_implemented if samples exceeds
// kMaxMontecarloSamples (2^40: the work grows linearly with it, with no way to refine the
// estimate further without more samples, and a run past this is no longer a sensible ask).
//
// REPRODUCIBILITY: a key is derived from `seed` via splitmix64, then sample i uses
// x_i = a + uniform_unit(counter_u64(key, i)) · (b − a). Every sample is a pure function
// of its index i alone (no running state). Floating-point addition is NOT associative, so
// the grouping of the sum is fixed rather than left to the scheduler: 0..samples-1 is cut
// into blocks of `montecarlo_block` samples, each block is summed in index order, and the
// block partials are added in block order. The serial and parallel entry points share that
// grouping, so they agree bit-for-bit.
[[nodiscard]] auto integrate(const std::function<double(double)>& f, double a, double b,
                             std::uint64_t samples, std::uint64_t seed) -> Result<double>;

// Samples per block of the fixed decomposition shared by the serial and parallel
// estimators. Part of the RESULT, not a tuning knob: changing it changes `integrate`'s
// low-order bits (never `estimate_pi`'s, whose integer hit count is grouping-free).
// The most samples a single call takes before refusing: the cost is linear in this, with no
// shortcut, so a caller asking for more is asking for unbounded work.
inline constexpr std::uint64_t kMaxMontecarloSamples = std::uint64_t{1} << 40U;

inline constexpr std::uint64_t montecarlo_block = std::uint64_t{1} << 16U;

// `integrate`, with the blocks evaluated concurrently on the `parallel` runtime (TBB on
// Linux/macOS, the standard library on Windows). Returns exactly what `integrate` returns for the same
// arguments — bit-identical, independent of thread count and scheduling — and the same
// domain errors. PRECONDITIONS: `f` is invoked concurrently from several threads, so it must
// be safe to call concurrently (a pure function is; one mutating captured state is not). And
// the caller's floating-point environment must be the default one: the rounding mode and the
// flush-to-zero/denormals-are-zero flags are per thread, pool threads do not inherit the
// caller's, so a caller that changed them would see blocks rounded two different ways.
[[nodiscard]] auto integrate_parallel(const std::function<double(double)>& f, double a,
                                      double b, std::uint64_t samples, std::uint64_t seed)
    -> Result<double>;

// Classic dart estimate of π: draw (x, y) in [0, 1)² from two decorrelated counter draws
// per sample — counter_u64(key, 2i) and counter_u64(key, 2i+1) — count the darts with
// x² + y² < 1 (inside the unit quarter circle), and return 4 · hits / samples. Like
// `integrate`, each sample is a pure function of its index, so the estimate is
// partition-independent. Returns domain_error if samples == 0; not_implemented above
// kMaxMontecarloSamples (sample i
// reads counters 2i and 2i+1, which would wrap and replay earlier darts beyond that).
[[nodiscard]] auto estimate_pi(std::uint64_t samples, std::uint64_t seed) -> Result<double>;

// `estimate_pi`, with the blocks counted concurrently. The hit count is an integer, so any
// grouping gives the same total: bit-identical to `estimate_pi` at any thread count.
[[nodiscard]] auto estimate_pi_parallel(std::uint64_t samples, std::uint64_t seed)
    -> Result<double>;

// Draw up to `want` samples on [a, b] with density proportional to `pdf` using rejection
// sampling against a uniform proposal with ceiling `m_bound`: a candidate x ~ Uniform[a,b]
// is accepted when U · m_bound ≤ pdf(x) for a fresh U ~ Uniform[0,1). `pdf` need NOT be
// normalised — only its shape and the ceiling m_bound (an upper bound on pdf over [a, b])
// matter. A stateful Rng::seeded(seed) supplies the trial stream.
//
// TERMINATION GUARANTEE: the routine issues at most `max_trials` proposals and stops as
// soon as either `want` samples are accepted or the trial budget is exhausted, returning
// however many were accepted (possibly fewer than `want`, possibly empty). It therefore
// always terminates and can never spin forever, even for a pathological pdf/m_bound. The
// returned vector holds only accepted x values, each in [a, b]. Returns domain_error if
// `pdf` is empty, b < a, a bound is not finite, m_bound is not a finite positive number (≤ 0,
// NaN or infinite), want == 0, or max_trials == 0; overflow if b − a is not finite;
// not_implemented if `max_trials` exceeds kMaxMontecarloSamples (so the guaranteed
// termination above is also a bounded one; `want` alone is harmless since the loop
// still costs at most max_trials proposals).
[[nodiscard]] auto rejection_sample(const std::function<double(double)>& pdf, double a, double b,
                                    double m_bound, std::uint64_t want, std::uint64_t seed,
                                    std::uint64_t max_trials) -> Result<std::vector<double>>;

// The mean and the variance of a sample: real_mean and real_variance of nimblecas.statbase. The variance is the
// unbiased one, for at least 2 points, or with sample == false that of a population. domain_error for too few points
// and for a value that is not finite; overflow for a result out of range.
[[nodiscard]] auto sample_mean(std::span<const double> data) -> Result<double>;
[[nodiscard]] auto sample_variance(std::span<const double> data, bool sample = true)
    -> Result<double>;

}  // namespace nimblecas
