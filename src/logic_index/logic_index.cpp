// Implementation of nimblecas.logic_index.
// @author Olumuyiwa Oluwasanmi

module nimblecas.logic_index;

import std;
import nimblecas.core;
import nimblecas.logic;
import nimblecas.parallel;

namespace nimblecas::logic_index {

namespace {

// A 64-bit FNV-1a over the discriminating text of a principal functor. Any deterministic hash
// would do; FNV-1a is chosen because it is exact, dependency-free and identical on every host,
// which matters because the GPU mirror has to compute the same keys.
constexpr std::uint64_t fnv_offset = 1469598103934665603ULL;
constexpr std::uint64_t fnv_prime = 1099511628211ULL;

[[nodiscard]] auto fnv1a(std::string_view s, std::uint64_t seed) noexcept -> std::uint64_t {
    std::uint64_t h = seed;
    for (const char c : s) {
        h ^= static_cast<std::uint64_t>(static_cast<unsigned char>(c));
        h *= fnv_prime;
    }
    return h;
}

// 0 is reserved for "unknown", so a hash that lands on it is nudged. Losing one value out of
// 2^64 costs nothing; letting a real key collide with the wildcard would make the filter admit
// every clause for that key, which is slow but still correct — the nudge keeps it fast.
[[nodiscard]] auto non_zero(std::uint64_t h) noexcept -> std::uint64_t {
    return h == 0U ? 1U : h;
}

// The scalar probe. THIS DEFINES THE ANSWER; the vector paths are checked against it.
auto probe_row_scalar(std::span<const std::uint64_t> clause_keys, std::uint64_t goal_key,
                      std::span<std::uint64_t> row) noexcept -> void {
    const std::size_t nc = clause_keys.size();
    for (std::size_t w = 0; w < row.size(); ++w) {
        std::uint64_t bits = 0;
        const std::size_t base = w * 64U;
        const std::size_t lanes = std::min<std::size_t>(64U, nc - base);
        for (std::size_t i = 0; i < lanes; ++i) {
            const std::uint64_t ck = clause_keys[base + i];
            const bool candidate = goal_key == 0U || ck == 0U || ck == goal_key;
            bits |= static_cast<std::uint64_t>(candidate) << i;
        }
        row[w] = bits;
    }
}

#if defined(__x86_64__) || defined(__i386__)

using Keys4 = std::uint64_t __attribute__((vector_size(32)));
using Doubles4 = double __attribute__((vector_size(32)));  // the operand type of the sign mask
using Keys8 = std::uint64_t __attribute__((vector_size(64)));
using Bits8 = bool __attribute__((ext_vector_type(8)));

// Keys as one vector. A bit_cast of their values compiles to the unaligned load. They go by iterator,
// which is not checked: with a check in every step a probe takes 1.4 times as long. The loops stop
// while a whole vector is left.
[[gnu::target("avx2"), gnu::always_inline]] inline auto load_keys4(
    std::span<const std::uint64_t> keys, std::size_t first) noexcept -> Keys4 {
    std::array<std::uint64_t, 4> lanes;
    std::copy_n(keys.begin() + static_cast<std::ptrdiff_t>(first), 4, lanes.begin());
    return __builtin_bit_cast(Keys4, lanes);
}
[[gnu::target("avx512f"), gnu::always_inline]] inline auto load_keys8(
    std::span<const std::uint64_t> keys, std::size_t first) noexcept -> Keys8 {
    std::array<std::uint64_t, 8> lanes;
    std::copy_n(keys.begin() + static_cast<std::ptrdiff_t>(first), 8, lanes.begin());
    return __builtin_bit_cast(Keys8, lanes);
}

// AVX2 compares four 64-bit keys at a time. A comparison yields an all-ones lane per equal pair,
// and its sign bits are the four bits of the scalar path's layout.
[[gnu::target("avx2")]] auto probe_row_avx2(std::span<const std::uint64_t> clause_keys,
                                            std::uint64_t goal_key,
                                            std::span<std::uint64_t> row) noexcept -> void {
    const std::size_t nc = clause_keys.size();
    for (std::size_t w = 0; w < row.size(); ++w) {
        std::uint64_t bits = 0;
        const std::size_t base = w * 64U;
        const std::size_t lanes = std::min<std::size_t>(64U, nc - base);
        std::size_t i = 0;
        for (; i + 4U <= lanes; i += 4U) {
            const Keys4 vc = load_keys4(clause_keys, base + i);
            const auto any = (vc == goal_key) | (vc == 0U);
            const auto m =
                static_cast<std::uint64_t>(__builtin_ia32_movmskpd256(__builtin_bit_cast(Doubles4, any)));
            bits |= m << i;
        }
        for (; i < lanes; ++i) {
            const std::uint64_t ck = clause_keys[base + i];
            bits |= static_cast<std::uint64_t>(ck == 0U || ck == goal_key) << i;
        }
        // An unknown goal key admits every clause; applying it here rather than inside the lane
        // loop keeps the hot path branch-free.
        if (goal_key == 0U) {
            bits = lanes == 64U ? ~std::uint64_t{0}
                                : ((std::uint64_t{1} << lanes) - std::uint64_t{1});
        }
        row[w] = bits;
    }
}

// AVX-512 compares eight at a time and yields the bitmask directly in a mask register, which is
// the natural shape for this problem — no sign-bit extraction step at all.
[[gnu::target("avx512f,avx512dq")]] auto probe_row_avx512(
    std::span<const std::uint64_t> clause_keys, std::uint64_t goal_key,
    std::span<std::uint64_t> row) noexcept -> void {
    const std::size_t nc = clause_keys.size();
    for (std::size_t w = 0; w < row.size(); ++w) {
        std::uint64_t bits = 0;
        const std::size_t base = w * 64U;
        const std::size_t lanes = std::min<std::size_t>(64U, nc - base);
        std::size_t i = 0;
        for (; i + 8U <= lanes; i += 8U) {
            const Keys8 vc = load_keys8(clause_keys, base + i);
            const auto m = static_cast<std::uint64_t>(
                __builtin_bit_cast(std::uint8_t, __builtin_convertvector((vc == goal_key) | (vc == 0U), Bits8)));
            bits |= m << i;
        }
        for (; i < lanes; ++i) {
            const std::uint64_t ck = clause_keys[base + i];
            bits |= static_cast<std::uint64_t>(ck == 0U || ck == goal_key) << i;
        }
        if (goal_key == 0U) {
            bits = lanes == 64U ? ~std::uint64_t{0}
                                : ((std::uint64_t{1} << lanes) - std::uint64_t{1});
        }
        row[w] = bits;
    }
}

#endif  // x86

[[nodiscard]] auto host_has_avx2() noexcept -> bool {
#if defined(__x86_64__) || defined(__i386__)
    return __builtin_cpu_supports("avx2") != 0;
#else
    return false;
#endif
}

[[nodiscard]] auto host_has_avx512() noexcept -> bool {
#if defined(__x86_64__) || defined(__i386__)
    return __builtin_cpu_supports("avx512f") != 0 && __builtin_cpu_supports("avx512dq") != 0;
#else
    return false;
#endif
}

auto probe_row_dispatch(ProbeIsa isa, std::span<const std::uint64_t> clause_keys,
                        std::uint64_t goal_key, std::span<std::uint64_t> row) noexcept -> void {
#if defined(__x86_64__) || defined(__i386__)
    if (isa == ProbeIsa::avx512) {
        probe_row_avx512(clause_keys, goal_key, row);
        return;
    }
    if (isa == ProbeIsa::avx2) {
        probe_row_avx2(clause_keys, goal_key, row);
        return;
    }
#else
    (void)isa;
#endif
    probe_row_scalar(clause_keys, goal_key, row);
}

[[nodiscard]] auto run_probe(ProbeIsa isa, std::span<const std::uint64_t> clause_keys,
                             std::span<const std::uint64_t> goal_keys,
                             std::span<std::uint64_t> out_words) -> Result<void> {
    const std::size_t words = probe_row_words(clause_keys.size());
    if (out_words.size() != goal_keys.size() * words) {
        return make_error<void>(MathError::domain_error);
    }
    if (goal_keys.empty() || clause_keys.empty()) {
        return {};
    }
    // One task per goal row. Rows never touch each other's words, so there is no sharing to
    // synchronise and the result cannot depend on how the work was split.
    const auto rows = parallel::transform_index(
        goal_keys.size(),
        [&](std::size_t g) -> int {
            probe_row_dispatch(isa, clause_keys, goal_keys[g],
                               out_words.subspan(g * words, words));
            return 0;
        },
        1);
    (void)rows;
    return {};
}

}  // namespace

auto detect_probe_isa() noexcept -> ProbeIsa {
    if (host_has_avx512()) {
        return ProbeIsa::avx512;
    }
    if (host_has_avx2()) {
        return ProbeIsa::avx2;
    }
    return ProbeIsa::scalar;
}

auto first_arg_key(const Term& t) -> std::uint64_t {
    if (is_var(t)) {
        return 0U;  // an unbound argument discriminates nothing
    }
    if (is_atom(t)) {
        return non_zero(fnv1a(atom_of(t).name, fnv_offset ^ 0x61ULL));
    }
    if (is_int(t)) {
        // Integers are hashed from their VALUE, not their text, so the integer 1 and the atom
        // '1' get different keys — confusing them would let the filter drop a real candidate.
        const auto v = static_cast<std::uint64_t>(int_of(t).value);
        std::uint64_t h = fnv_offset ^ 0x69ULL;
        for (std::size_t i = 0; i < 8U; ++i) {
            h ^= (v >> (i * 8U)) & 0xFFULL;
            h *= fnv_prime;
        }
        return non_zero(h);
    }
    const CompoundNode& c = compound_of(t);
    // Functor AND arity: `f(a)` and `f(a,b)` cannot unify, so they must not share a key.
    std::uint64_t h = fnv1a(c.functor, fnv_offset ^ 0x63ULL);
    h ^= c.args.size();
    h *= fnv_prime;
    return non_zero(h);
}

auto clause_index_keys(const Program& program) -> std::vector<std::uint64_t> {
    std::vector<std::uint64_t> keys;
    keys.reserve(program.size());
    for (const Clause& c : program) {
        // A 0-arity head has no first argument to discriminate on, so it is a wildcard.
        keys.push_back(is_compound(c.head) ? first_arg_key(compound_of(c.head).args.front()) : 0U);
    }
    return keys;
}

auto index_probe_batch(std::span<const std::uint64_t> clause_keys,
                       std::span<const std::uint64_t> goal_keys,
                       std::span<std::uint64_t> out_words) -> Result<void> {
    return run_probe(detect_probe_isa(), clause_keys, goal_keys, out_words);
}

auto index_probe_batch_with(ProbeIsa isa, std::span<const std::uint64_t> clause_keys,
                            std::span<const std::uint64_t> goal_keys,
                            std::span<std::uint64_t> out_words) -> Result<void> {
    // Refusing a path this host cannot execute is the honest answer: silently running the
    // scalar path while the caller believes it measured AVX-512 would make every number it
    // reports a lie.
    if (isa == ProbeIsa::avx512 && !host_has_avx512()) {
        return make_error<void>(MathError::domain_error);
    }
    if (isa == ProbeIsa::avx2 && !host_has_avx2()) {
        return make_error<void>(MathError::domain_error);
    }
    return run_probe(isa, clause_keys, goal_keys, out_words);
}

auto decode_candidates(std::span<const std::uint64_t> row, std::size_t clause_count)
    -> std::vector<std::size_t> {
    std::vector<std::size_t> out;
    for (std::size_t w = 0; w < row.size(); ++w) {
        std::uint64_t bits = row[w];
        while (bits != 0U) {
            const auto lane = static_cast<std::size_t>(std::countr_zero(bits));
            const std::size_t index = w * 64U + lane;
            if (index < clause_count) {
                out.push_back(index);
            }
            bits &= bits - 1U;  // clear the lowest set bit
        }
    }
    return out;
}

}  // namespace nimblecas::logic_index
