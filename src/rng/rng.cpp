// Implementation of nimblecas.rng.
// @author Olumuyiwa Oluwasanmi

module nimblecas.rng;

import std;
import nimblecas.core;

namespace nimblecas {

namespace {

// Left rotation. Every rotation amount used by the Threefry schedule is in (0, 64), so
// the shift-count precondition of the (64 - r) shift is always satisfied.
[[nodiscard]] constexpr auto rotl64(std::uint64_t x, unsigned r) noexcept -> std::uint64_t {
    return (x << r) | (x >> (64U - r));
}

// Domain-separation constant (fractional golden ratio) that keeps split-derived keys off
// the counter positions a stream draws from during normal generation.
inline constexpr std::uint64_t split_domain = 0x9E3779B97F4A7C15ULL;

// The Threefry-2x64-20 rotation schedule (shared by the scalar and vector cores).
inline constexpr std::array<unsigned, 8> threefry_rot{16U, 42U, 12U, 31U, 16U, 32U, 24U, 21U};

// The Threefry-2x64 key schedule: {k0, k1, k2} with k2 = parity ^ k0 ^ k1. Computed once per
// key and shared by the scalar and vector cores so both derive keys identically.
struct ThreefryKeys {
    std::uint64_t k[3];
};

[[nodiscard]] auto threefry_keys(std::uint64_t key) noexcept -> ThreefryKeys {
    constexpr std::uint64_t parity = 0x1BD11BDAA9FC1A22ULL;
    const std::uint64_t k0 = key;
    const std::uint64_t k1 = splitmix64(key);
    return ThreefryKeys{{k0, k1, parity ^ k0 ^ k1}};
}

#if defined(__x86_64__)
// AVX-512 vector core: eight Threefry-2x64-20 blocks per outer step, one counter per lane.
// Marked with an AVX-512F target attribute so the enclosing translation unit need NOT be
// compiled with -mavx512f (the project default is -march=x86-64-v3, i.e. AVX2); this function
// is reached only after __builtin_cpu_supports("avx512f") confirms the ISA at run time. Every
// operation is a per-lane mod-2^64 add / xor / rotate — identical semantics to the scalar
// core — so each lane's output equals counter_u64(key, block_base + lane) bit-for-bit.
using Words8 = std::uint64_t __attribute__((vector_size(64)));

[[gnu::target("avx512f")]] auto counter_u64_batch_avx512(
    const ThreefryKeys& kk, std::uint64_t base, std::span<std::uint64_t> out) noexcept -> void {
    constexpr Words8 lane_id{0, 1, 2, 3, 4, 5, 6, 7};
    for (std::size_t b = 0; b < out.size() / 8U; ++b) {
        const std::uint64_t first = base + b * 8U;
        Words8 x0 = first + lane_id + kk.k[0];
        Words8 x1 = kk.k[1] + Words8{};
        for (unsigned r = 0; r < 20U; ++r) {
            const std::uint64_t turn = threefry_rot[r % 8U];
            x0 += x1;
            x1 = __builtin_elementwise_fshl(x1, x1, turn + Words8{});  // rotates left
            x1 ^= x0;
            if ((r + 1U) % 4U == 0U) {
                const unsigned s = (r + 1U) / 4U;  // key-injection index 1..5
                x0 += kk.k[s % 3U];
                x1 += kk.k[(s + 1U) % 3U] + s;  // wraps by design
            }
        }
        std::ranges::copy(__builtin_bit_cast(std::array<std::uint64_t, 8>, x0 ^ x1),
                          out.subspan(b * 8ULL).first<8>().begin());
    }
}
#endif

}  // namespace

auto counter_u64(std::uint64_t key, std::uint64_t counter) noexcept -> std::uint64_t {
    // Threefry-2x64-20: a keyed bijection over a 128-bit block. We only expose a single
    // 64-bit key, so the second key word is derived by splitmix64 (decorrelating the two
    // words), and the second input word is fixed at 0 — the counter alone indexes the
    // stream. Threefry is a bijection on the full 128-bit block; we return the 64-bit fold
    // x0 ^ x1, which is NOT injective (outputs collide at the birthday rate, ~2^32 draws) —
    // fine for a Monte Carlo substrate, but do not rely on it for collision-free unique IDs.
    // The 20-round schedule gives strong avalanche so adjacent counters look independent.
    constexpr std::uint64_t parity = 0x1BD11BDAA9FC1A22ULL;
    const std::uint64_t k0 = key;
    const std::uint64_t k1 = splitmix64(key);
    const std::uint64_t k2 = parity ^ k0 ^ k1;
    const std::array<std::uint64_t, 3> ks{k0, k1, k2};

    std::uint64_t x0 = counter + k0;
    std::uint64_t x1 = k1;  // second input word is 0, so x1 starts at 0 + k1

    constexpr std::array<unsigned, 8> rot{16U, 42U, 12U, 31U, 16U, 32U, 24U, 21U};
    for (unsigned r = 0; r < 20U; ++r) {
        x0 += x1;
        x1 = rotl64(x1, rot[r % 8U]);
        x1 ^= x0;
        if ((r + 1U) % 4U == 0U) {
            const unsigned s = (r + 1U) / 4U;  // key-injection index 1..5
            x0 += ks[s % 3U];
            x1 += ks[(s + 1U) % 3U] + s;
        }
    }
    return x0 ^ x1;
}

auto counter_u64_batch(std::uint64_t key, std::uint64_t base_counter,
                       std::span<std::uint64_t> out) noexcept -> void {
    const ThreefryKeys kk = threefry_keys(key);
    std::size_t done = 0;
#if defined(__x86_64__)
    // Vector core handles whole 8-block groups; __builtin_cpu_supports gates the ISA at run
    // time so a non-AVX-512 host silently uses the scalar loop below with identical output.
    if (out.size() >= 8U && __builtin_cpu_supports("avx512f")) {
        done = out.size() / 8U * 8U;
        counter_u64_batch_avx512(kk, base_counter, out.first(done));
    }
#endif
    // Scalar tail (and the whole range when AVX-512 is unavailable). Bit-identical by design.
    for (std::size_t i = done; i < out.size(); ++i) {
        out[i] = counter_u64(key, base_counter + static_cast<std::uint64_t>(i));
    }
}

auto uniform_unit(std::uint64_t bits) noexcept -> double {
    // Top 53 bits scaled by 2^-53 gives a uniform double in [0, 1).
    constexpr double scale = 1.0 / 9007199254740992.0;  // 1 / 2^53
    return static_cast<double>(bits >> 11U) * scale;
}

auto uniform_double(std::uint64_t bits, double lo, double hi) -> Result<double> {
    if (hi < lo) {
        return make_error<double>(MathError::domain_error);
    }
    const double width = hi - lo;
    if (!std::isfinite(width)) {
        // An infinite/NaN width (e.g. lo = -1e308, hi = 1e308) would make 0 * inf = NaN and
        // leak a bad value through has_value(). Reject it on the railway instead.
        return make_error<double>(MathError::overflow);
    }
    // In a range of a few steps of a double the sum can round up to hi, which is not in it.
    const double value = lo + uniform_unit(bits) * width;
    return value < hi || lo == hi ? value : std::nextafter(hi, lo);
}

auto uniform_int(std::uint64_t bits, std::int64_t lo, std::int64_t hi) -> Result<std::int64_t> {
    if (hi < lo) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    // Number of steps between lo and hi (unsigned difference is exact even across the
    // signed range, e.g. lo<0<hi). The inclusive range size is span + 1.
    const std::uint64_t span =
        static_cast<std::uint64_t>(hi) - static_cast<std::uint64_t>(lo);
    if (span == std::numeric_limits<std::uint64_t>::max()) {
        // Full 64-bit range [INT64_MIN, INT64_MAX]: every draw is already in range.
        return static_cast<std::int64_t>(bits);
    }
    const std::uint64_t width = span + 1U;
    const std::uint64_t offset = bits % width;
    // Reconstruct via unsigned arithmetic to avoid signed-overflow UB; the value is
    // guaranteed to land in [lo, hi] because offset <= span.
    return static_cast<std::int64_t>(static_cast<std::uint64_t>(lo) + offset);
}

// --- Rng ---

auto Rng::seeded(std::uint64_t seed) noexcept -> Rng {
    return Rng{splitmix64(seed), 0};
}

auto Rng::next_u64() noexcept -> std::uint64_t {
    return counter_u64(key_, counter_++);
}

auto Rng::fill_u64(std::span<std::uint64_t> out) noexcept -> void {
    // Draws out.size() values from the current counter position and advances by that many, so
    // the post-fill stream is identical to out.size() successive next_u64() calls.
    counter_u64_batch(key_, counter_, out);
    counter_ += out.size();
}

auto Rng::split(std::uint64_t index) const noexcept -> Rng {
    const std::uint64_t child_key = counter_u64(key_, split_domain ^ index);
    return Rng{child_key, 0};
}

auto Rng::next_unit() noexcept -> double {
    return uniform_unit(next_u64());
}

auto Rng::next_double(double lo, double hi) -> Result<double> {
    return uniform_double(next_u64(), lo, hi);
}

auto Rng::next_int(std::int64_t lo, std::int64_t hi) -> Result<std::int64_t> {
    return uniform_int(next_u64(), lo, hi);
}

}  // namespace nimblecas
