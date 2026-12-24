// NimbleCAS parallelisable RNG (ROADMAP 7.8 dependency).
// @author Olumuyiwa Oluwasanmi
//
// A deterministic, reproducible, counter-based random-number substrate for Monte
// Carlo, MCMC and rejection sampling (ROADMAP 7.8). The design is *stateless at its
// core*: the primitive `counter_u64(key, counter)` maps an index to a well-distributed
// 64-bit value with no hidden state, so N workers can each own a disjoint slice of the
// counter space and the concatenation of their outputs is bit-identical to a single
// worker walking the whole range. That is the property that makes the generator
// parallelisable: the produced stream depends only on (key, counter), never on the
// number of threads or how the work was partitioned. The stateful `Rng` class is a thin
// sequential convenience built on top of the counter core, and `Rng::split` performs
// JAX-style tree splitting so a parallel decomposition can deterministically hand each
// subtask its own independent stream. There is no global mutable state and no time /
// entropy seeding — identical seeds always reproduce identical results.

export module nimblecas.rng;

import std;
import nimblecas.core;

export namespace nimblecas {

// SplitMix64 finalizer: a pure, invertible bit-mixing function that turns a sequentially
// incremented state into a well-distributed 64-bit value. Used both directly (to expand
// a seed into a key) and as a mixing primitive inside the counter core. Pure — no error
// channel. Here with its body, because hash tables and filters call it in their inner loops and
// at compile time.
[[nodiscard]] constexpr auto splitmix64(std::uint64_t x) noexcept -> std::uint64_t {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27U)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31U);
}

// The parallelisable primitive. Deterministically maps (key, counter) -> a
// well-distributed 64-bit value via a Threefry-2x64 keyed bijection (20 rounds), so
// adjacent counters decorrelate fully.
//
// PARALLELISM CONTRACT: this function is stateless and referentially transparent. For a
// fixed key, the sequence counter_u64(key, 0), counter_u64(key, 1), ... is fully defined
// by the index alone. Therefore any partition of the index range 0..N-1 into disjoint
// sub-ranges, evaluated on independent threads and concatenated in index order, yields
// exactly the same sequence as a single-threaded evaluation. Parallel decompositions are
// thus reproducible regardless of thread count or scheduling.
[[nodiscard]] auto counter_u64(std::uint64_t key, std::uint64_t counter) noexcept
    -> std::uint64_t;

// Batched counter core: fills out[i] = counter_u64(key, base_counter + i) for every i in
// [0, out.size()). BIT-IDENTICAL to calling counter_u64 in a loop — it preserves the same
// parallelism and reproducibility contract — but processes eight Threefry-2x64 blocks per
// step through an AVX-512F path when the running CPU supports it, transparently falling back
// to the scalar core otherwise. The dispatch is purely a performance detail: the produced
// values never depend on the ISA, the thread count, or how a range was partitioned. This is
// the hot path for the Monte Carlo engines, whose profile is dominated by RNG self-time.
auto counter_u64_batch(std::uint64_t key, std::uint64_t base_counter,
                       std::span<std::uint64_t> out) noexcept -> void;

// ---------------------------------------------------------------------------
// Distributions as free functions over a raw 64-bit draw (`bits`). These are pure
// transforms of an already-generated value, so they compose with either the counter
// core or the stateful Rng.
// ---------------------------------------------------------------------------

// Maps a 64-bit draw to a double in [0, 1) using the top 53 bits over 2^53, matching the
// 53-bit mantissa of an IEEE-754 double so every representable value in the range is
// reachable and the result is never exactly 1.0.
[[nodiscard]] auto uniform_unit(std::uint64_t bits) noexcept -> double;

// Maps a 64-bit draw to a double in [lo, hi). Returns domain_error if hi < lo, and
// overflow if the width hi - lo is not finite (e.g. lo = -1e308, hi = 1e308) — that guard
// keeps a non-finite width from producing a silent NaN outside the railway.
[[nodiscard]] auto uniform_double(std::uint64_t bits, double lo, double hi) -> Result<double>;

// Maps a 64-bit draw to an integer in the inclusive range [lo, hi] via modulo reduction.
// Returns domain_error if hi < lo. The modulo introduces the classic small bias of
// bits % width: the worst-case relative bias is range_size / 2^64, which is negligible for
// the small ranges typical of Monte Carlo work but grows for very wide ranges (a width near
// 2^63 can make some outcomes ~2x as likely). For unbiased draws over a huge range, reject
// sampling on top of counter_u64 is the intended pattern.
[[nodiscard]] auto uniform_int(std::uint64_t bits, std::int64_t lo, std::int64_t hi)
    -> Result<std::int64_t>;

// ---------------------------------------------------------------------------
// Sequential convenience generator built ON TOP of the counter core. Holds {key,
// counter}; every draw is counter_u64(key, counter++). Copyable and trivially cheap.
// ---------------------------------------------------------------------------
class Rng {
public:
    // Constructs a generator whose stream is counter_u64(seeded-key, 0), (…,1), ….
    // The key is derived from `seed` via splitmix64 so nearby seeds still produce
    // well-separated streams. Fully deterministic: equal seeds => equal streams.
    [[nodiscard]] static auto seeded(std::uint64_t seed) noexcept -> Rng;

    // Next raw 64-bit draw; advances the internal counter.
    [[nodiscard]] auto next_u64() noexcept -> std::uint64_t;

    // Fills `out` with the next out.size() raw draws and advances the counter by that many —
    // equivalent to calling next_u64() out.size() times, but routed through counter_u64_batch
    // (AVX-512 when available). The stream is unchanged bit-for-bit, so a batched fill and a
    // scalar loop are freely interchangeable.
    auto fill_u64(std::span<std::uint64_t> out) noexcept -> void;

    // Returns an independent child stream whose key is derived from (this key, index)
    // through the counter core. Distinct indices yield independent streams, and children
    // are independent of the parent — JAX-style tree splitting that lets a parallel
    // decomposition deterministically assign each subtask its own generator. Does not
    // advance this generator.
    [[nodiscard]] auto split(std::uint64_t index) const noexcept -> Rng;

    // Distribution methods: each consumes one raw draw from this stream.
    [[nodiscard]] auto next_unit() noexcept -> double;
    [[nodiscard]] auto next_double(double lo, double hi) -> Result<double>;
    [[nodiscard]] auto next_int(std::int64_t lo, std::int64_t hi) -> Result<std::int64_t>;

    // Observers (useful for reproducibility checks and checkpointing).
    [[nodiscard]] constexpr auto key() const noexcept -> std::uint64_t { return key_; }
    [[nodiscard]] constexpr auto counter() const noexcept -> std::uint64_t { return counter_; }

private:
    constexpr Rng(std::uint64_t key, std::uint64_t counter) noexcept
        : key_(key), counter_(counter) {}

    std::uint64_t key_{};
    std::uint64_t counter_{};
};

}  // namespace nimblecas
