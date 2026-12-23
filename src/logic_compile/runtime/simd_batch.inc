// Checked int64 arithmetic over arrays, for the C++ that nimblecas.logic_compile emits.
// @author Olumuyiwa Oluwasanmi
//
// Included after `import std;`. It needs no header and no library.
//
// For each lane i, out[i] = a[i] OP b[i], and ok[i] is 1 when that value is representable in int64 and
// 0 when it is not. A lane whose ok is 0 holds an unspecified value that must not be read.
// Every function returns false, and writes nothing, when the spans differ in length. The outputs must
// not overlap the inputs.
//
// The lanes are vector values of the compiler (vector_size), so one source serves AVX-512, AVX2 and the
// plain build; the tail and the plain path use the lane functions, which define the result.

// Which path a call took, so that a benchmark can say what it measured.
enum class nc_isa : unsigned char { scalar = 0, avx2 = 1, avx512 = 2 };

using nc_in = std::span<const std::int64_t>;
using nc_out = std::span<std::int64_t>;
using nc_flags = std::span<unsigned char>;

namespace {

template <std::size_t W>
using nc_ints [[gnu::vector_size(W * sizeof(std::int64_t))]] = std::int64_t;
template <std::size_t W>
using nc_words [[gnu::vector_size(W * sizeof(std::uint64_t))]] = std::uint64_t;
template <std::size_t W>
using nc_bytes [[gnu::vector_size(W)]] = unsigned char;

template <std::size_t W, typename T>
using nc_block = std::array<T, W>;

struct nc_lane {
    std::int64_t value;
    bool ok;
};

// Two's complement addition overflows exactly when the operands share a sign that the sum does not have.
struct nc_op_add {
    [[nodiscard]] static auto lane(std::int64_t a, std::int64_t b) noexcept -> nc_lane {
        std::int64_t out = 0;
        const bool overflow = __builtin_add_overflow(a, b, &out);
        return {out, !overflow};
    }
    template <std::size_t W>
    [[gnu::always_inline]] static auto block(const nc_block<W, std::int64_t>& a,
                                             const nc_block<W, std::int64_t>& b,
                                             nc_block<W, std::int64_t>& out,
                                             nc_block<W, unsigned char>& ok) noexcept -> void {
        const auto x = __builtin_bit_cast(nc_words<W>, a);
        const auto y = __builtin_bit_cast(nc_words<W>, b);
        const nc_words<W> sum = x + y;
        const nc_words<W> bad = (~(x ^ y) & (x ^ sum)) >> 63;
        out = __builtin_bit_cast(nc_block<W, std::int64_t>, sum);
        ok = __builtin_bit_cast(nc_block<W, unsigned char>, __builtin_convertvector(bad ^ 1, nc_bytes<W>));
    }
};

// A difference overflows exactly when the operands differ in sign and the difference has not the sign of a.
struct nc_op_sub {
    [[nodiscard]] static auto lane(std::int64_t a, std::int64_t b) noexcept -> nc_lane {
        std::int64_t out = 0;
        const bool overflow = __builtin_sub_overflow(a, b, &out);
        return {out, !overflow};
    }
    template <std::size_t W>
    [[gnu::always_inline]] static auto block(const nc_block<W, std::int64_t>& a,
                                             const nc_block<W, std::int64_t>& b,
                                             nc_block<W, std::int64_t>& out,
                                             nc_block<W, unsigned char>& ok) noexcept -> void {
        const auto x = __builtin_bit_cast(nc_words<W>, a);
        const auto y = __builtin_bit_cast(nc_words<W>, b);
        const nc_words<W> difference = x - y;
        const nc_words<W> bad = ((x ^ y) & (x ^ difference)) >> 63;
        out = __builtin_bit_cast(nc_block<W, std::int64_t>, difference);
        ok = __builtin_bit_cast(nc_block<W, unsigned char>, __builtin_convertvector(bad ^ 1, nc_bytes<W>));
    }
};

struct nc_op_mul {
    [[nodiscard]] static auto lane(std::int64_t a, std::int64_t b) noexcept -> nc_lane {
        std::int64_t out = 0;
        const bool overflow = __builtin_mul_overflow(a, b, &out);
        return {out, !overflow};
    }
    // Factors in [-2^31, 2^31) cannot overflow. A block with another factor is done lane by lane.
    template <std::size_t W>
    [[gnu::always_inline]] static auto block(const nc_block<W, std::int64_t>& a,
                                             const nc_block<W, std::int64_t>& b,
                                             nc_block<W, std::int64_t>& out,
                                             nc_block<W, unsigned char>& ok) noexcept -> void {
        constexpr std::uint64_t half = std::uint64_t{1} << 31;
        const auto x = __builtin_bit_cast(nc_words<W>, a);
        const auto y = __builtin_bit_cast(nc_words<W>, b);
        const nc_words<W> wide = ((x + half) | (y + half)) >> 32;
        if (__builtin_reduce_or(wide) == 0) {
            // The shifts tell the compiler that 32-bit factors suffice.
            const nc_ints<W> p = __builtin_bit_cast(nc_ints<W>, x << 32) >> 32;
            const nc_ints<W> q = __builtin_bit_cast(nc_ints<W>, y << 32) >> 32;
            out = __builtin_bit_cast(nc_block<W, std::int64_t>, p * q);
            ok.fill(1);
            return;
        }
        for (std::size_t i = 0; i < W; ++i) {
            const nc_lane r = lane(a[i], b[i]);
            out[i] = r.value;
            ok[i] = r.ok ? 1 : 0;
        }
    }
};

// Truncating division. It fails for a zero divisor and for INT64_MIN / -1.
struct nc_op_quot {
    [[nodiscard]] static auto lane(std::int64_t a, std::int64_t b) noexcept -> nc_lane {
        if (b == 0 || (a == std::numeric_limits<std::int64_t>::min() && b == -1)) {
            return {0, false};
        }
        return {a / b, true};
    }
    // x86 has no vector division of 64-bit integers.
    template <std::size_t W>
    [[gnu::always_inline]] static auto block(const nc_block<W, std::int64_t>& a,
                                             const nc_block<W, std::int64_t>& b,
                                             nc_block<W, std::int64_t>& out,
                                             nc_block<W, unsigned char>& ok) noexcept -> void {
        for (std::size_t i = 0; i < W; ++i) {
            const nc_lane r = lane(a[i], b[i]);
            out[i] = r.value;
            ok[i] = r.ok ? 1 : 0;
        }
    }
};

template <typename Relation>
struct nc_op_cmp {
    [[nodiscard]] static auto lane(std::int64_t a, std::int64_t b) noexcept -> unsigned char {
        return Relation{}(a, b) ? 1 : 0;
    }
    template <std::size_t W>
    [[gnu::always_inline]] static auto block(const nc_block<W, std::int64_t>& a,
                                             const nc_block<W, std::int64_t>& b,
                                             nc_block<W, unsigned char>& out) noexcept -> void {
        const auto x = __builtin_bit_cast(nc_ints<W>, a);
        const auto y = __builtin_bit_cast(nc_ints<W>, b);
        nc_ints<W> holds;
        if constexpr (std::is_same_v<Relation, std::less<>>) {
            holds = x < y;
        } else if constexpr (std::is_same_v<Relation, std::less_equal<>>) {
            holds = x <= y;
        } else {
            holds = x == y;
        }
        out = __builtin_bit_cast(nc_block<W, unsigned char>, __builtin_convertvector(holds & 1, nc_bytes<W>));
    }
};

template <std::size_t W, typename T>
[[nodiscard, gnu::always_inline]] inline auto nc_load(std::span<const T> from, std::size_t at) noexcept
    -> nc_block<W, T> {
    nc_block<W, T> block;
    std::ranges::copy(from.subspan(at, W), block.begin());
    return block;
}

template <std::size_t W, typename T>
[[gnu::always_inline]] inline auto nc_store(const nc_block<W, T>& block, std::span<T> to,
                                            std::size_t at) noexcept -> void {
    std::ranges::copy(block, to.subspan(at, W).begin());
}

// W lanes at a time and then the rest one by one; W = 0 is the plain path.
template <std::size_t W, typename Op>
[[gnu::always_inline]] inline auto nc_run(nc_in a, nc_in b, nc_out out, nc_flags ok) noexcept -> void {
    std::size_t i = 0;
    if constexpr (W > 0) {
        for (; a.size() - i >= W; i += W) {
            nc_block<W, std::int64_t> value;
            nc_block<W, unsigned char> flag;
            Op::template block<W>(nc_load<W>(a, i), nc_load<W>(b, i), value, flag);
            nc_store<W>(value, out, i);
            nc_store<W>(flag, ok, i);
        }
    }
    for (; i < a.size(); ++i) {
        const nc_lane r = Op::lane(a[i], b[i]);
        out[i] = r.value;
        ok[i] = r.ok ? 1 : 0;
    }
}

template <std::size_t W, typename Op>
[[gnu::always_inline]] inline auto nc_run(nc_in a, nc_in b, nc_flags out) noexcept -> void {
    std::size_t i = 0;
    if constexpr (W > 0) {
        for (; a.size() - i >= W; i += W) {
            nc_block<W, unsigned char> flag;
            Op::template block<W>(nc_load<W>(a, i), nc_load<W>(b, i), flag);
            nc_store<W>(flag, out, i);
        }
    }
    for (; i < a.size(); ++i) {
        out[i] = Op::lane(a[i], b[i]);
    }
}

#if defined(__x86_64__) || defined(__i386__)
template <typename Op, typename... Spans>
[[gnu::target("avx2")]] auto nc_run_avx2(Spans... spans) noexcept -> void {
    nc_run<4, Op>(spans...);
}

template <typename Op, typename... Spans>
[[gnu::target("avx512f,avx512dq")]] auto nc_run_avx512(Spans... spans) noexcept -> void {
    nc_run<8, Op>(spans...);
}

// CPUID is read here and not through __builtin_cpu_supports, whose symbol comes from an archive of clang
// that the user of the generated file may not link. The operating system must also preserve the wide
// registers, which XGETBV reports: without that an AVX-512 instruction faults on a CPU that has it.
struct nc_features {
    bool avx2 = false;
    bool avx512 = false;
};

struct nc_registers {
    unsigned a = 0;
    unsigned b = 0;
    unsigned c = 0;
    unsigned d = 0;
};

[[nodiscard]] inline auto nc_cpuid(unsigned leaf) noexcept -> nc_registers {
    nc_registers r;
    __asm__ volatile("cpuid" : "=a"(r.a), "=b"(r.b), "=c"(r.c), "=d"(r.d) : "a"(leaf), "c"(0));
    return r;
}

[[nodiscard]] inline auto nc_read_features() noexcept -> nc_features {
    if (nc_cpuid(0).a < 7) {
        return {};
    }
    constexpr unsigned osxsave_and_avx = (1U << 27) | (1U << 28);
    if ((nc_cpuid(1).c & osxsave_and_avx) != osxsave_and_avx) {
        return {};
    }
    unsigned state = 0;
    unsigned upper = 0;
    __asm__ volatile("xgetbv" : "=a"(state), "=d"(upper) : "c"(0));
    const unsigned b = nc_cpuid(7).b;
    constexpr unsigned ymm = 0x6;
    constexpr unsigned zmm = 0xE6;
    constexpr unsigned avx512f_and_dq = (1U << 16) | (1U << 17);
    const bool avx2 = (state & ymm) == ymm && (b & (1U << 5)) != 0;
    return {avx2, avx2 && (state & zmm) == zmm && (b & avx512f_and_dq) == avx512f_and_dq};
}
#endif

[[nodiscard]] inline auto nc_can_run(nc_isa isa) noexcept -> bool {
#if defined(__x86_64__) || defined(__i386__)
    static const nc_features features = nc_read_features();
    switch (isa) {
        case nc_isa::avx512: return features.avx512;
        case nc_isa::avx2: return features.avx2;
        case nc_isa::scalar: return true;
    }
    return false;
#else
    return isa == nc_isa::scalar;
#endif
}

template <typename Op, typename... Spans>
[[nodiscard]] auto nc_dispatch(nc_isa isa, nc_in a, Spans... others) noexcept -> bool {
    if (!nc_can_run(isa) || !((others.size() == a.size()) && ...)) {
        return false;
    }
#if defined(__x86_64__) || defined(__i386__)
    if (isa == nc_isa::avx512) {
        nc_run_avx512<Op>(a, others...);
        return true;
    }
    if (isa == nc_isa::avx2) {
        nc_run_avx2<Op>(a, others...);
        return true;
    }
#endif
    nc_run<0, Op>(a, others...);
    return true;
}

}  // namespace

// The widest path that this processor and operating system can run.
[[nodiscard]] inline auto nc_detect_isa() noexcept -> nc_isa {
    if (nc_can_run(nc_isa::avx512)) {
        return nc_isa::avx512;
    }
    return nc_can_run(nc_isa::avx2) ? nc_isa::avx2 : nc_isa::scalar;
}

// On a path of the caller's choice. A path that this machine cannot run is refused (false), never replaced
// by a narrower one, so that a test of a path or a measurement is one of that path.
[[nodiscard]] inline auto nc_add_batch_with(nc_isa isa, nc_in a, nc_in b, nc_out out, nc_flags ok) noexcept -> bool {
    return nc_dispatch<nc_op_add>(isa, a, b, out, ok);
}
[[nodiscard]] inline auto nc_sub_batch_with(nc_isa isa, nc_in a, nc_in b, nc_out out, nc_flags ok) noexcept -> bool {
    return nc_dispatch<nc_op_sub>(isa, a, b, out, ok);
}
[[nodiscard]] inline auto nc_mul_batch_with(nc_isa isa, nc_in a, nc_in b, nc_out out, nc_flags ok) noexcept -> bool {
    return nc_dispatch<nc_op_mul>(isa, a, b, out, ok);
}
[[nodiscard]] inline auto nc_quot_batch_with(nc_isa isa, nc_in a, nc_in b, nc_out out, nc_flags ok) noexcept -> bool {
    return nc_dispatch<nc_op_quot>(isa, a, b, out, ok);
}
// out[i] is 1 when the relation holds and 0 otherwise. A comparison cannot fail.
[[nodiscard]] inline auto nc_cmp_lt_batch_with(nc_isa isa, nc_in a, nc_in b, nc_flags out) noexcept -> bool {
    return nc_dispatch<nc_op_cmp<std::less<>>>(isa, a, b, out);
}
[[nodiscard]] inline auto nc_cmp_le_batch_with(nc_isa isa, nc_in a, nc_in b, nc_flags out) noexcept -> bool {
    return nc_dispatch<nc_op_cmp<std::less_equal<>>>(isa, a, b, out);
}
[[nodiscard]] inline auto nc_cmp_eq_batch_with(nc_isa isa, nc_in a, nc_in b, nc_flags out) noexcept -> bool {
    return nc_dispatch<nc_op_cmp<std::equal_to<>>>(isa, a, b, out);
}

// On the widest path of this machine.
[[nodiscard]] inline auto nc_add_batch(nc_in a, nc_in b, nc_out out, nc_flags ok) noexcept -> bool {
    return nc_add_batch_with(nc_detect_isa(), a, b, out, ok);
}
[[nodiscard]] inline auto nc_sub_batch(nc_in a, nc_in b, nc_out out, nc_flags ok) noexcept -> bool {
    return nc_sub_batch_with(nc_detect_isa(), a, b, out, ok);
}
[[nodiscard]] inline auto nc_mul_batch(nc_in a, nc_in b, nc_out out, nc_flags ok) noexcept -> bool {
    return nc_mul_batch_with(nc_detect_isa(), a, b, out, ok);
}
[[nodiscard]] inline auto nc_quot_batch(nc_in a, nc_in b, nc_out out, nc_flags ok) noexcept -> bool {
    return nc_quot_batch_with(nc_detect_isa(), a, b, out, ok);
}
[[nodiscard]] inline auto nc_cmp_lt_batch(nc_in a, nc_in b, nc_flags out) noexcept -> bool {
    return nc_cmp_lt_batch_with(nc_detect_isa(), a, b, out);
}
[[nodiscard]] inline auto nc_cmp_le_batch(nc_in a, nc_in b, nc_flags out) noexcept -> bool {
    return nc_cmp_le_batch_with(nc_detect_isa(), a, b, out);
}
[[nodiscard]] inline auto nc_cmp_eq_batch(nc_in a, nc_in b, nc_flags out) noexcept -> bool {
    return nc_cmp_eq_batch_with(nc_detect_isa(), a, b, out);
}
