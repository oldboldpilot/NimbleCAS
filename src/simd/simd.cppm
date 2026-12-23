// NimbleCAS multi-register SIMD engine with runtime dynamic dispatch (ROADMAP 4,
// Code Policy Rule 29).
// @author Olumuyiwa Oluwasanmi
//
// Elementwise float32 array kernels are dispatched at process startup to the best
// instruction set the CPU supports, waterfalling AVX-512 -> AVX2 -> scalar. The
// canonical build targets x86-64-v3 (AVX2+FMA) as its baseline, so AVX2 is the
// practical floor and the scalar path is the portable correctness fallback; AVX-512
// is engaged per-function via [[gnu::target(...)]] so the binary stays runnable on
// machines without it (Rule 50).
//
// All kernels are strictly elementwise (out[i] = f(a[i], b[i], ...)), so every ISA
// path produces bit-identical results regardless of vector width (Rule 55). Reductions
// whose result depends on summation order are deliberately excluded here.
//
// PORTABILITY (e.g. wasm32 under Emscripten): the vectors are clang's own vector types, so no
// header of intrinsics is needed, but __builtin_cpu_supports and the target attributes are
// x86-specific. The AVX/AVX2/AVX-512 code paths and the cpu-supports probe are therefore compiled
// only on __x86_64__/__i386__; every other target (wasm32, ARM, ...) uses ONLY the scalar
// path, which is exact and the documented portable fallback.

export module nimblecas.simd;

import std;

export namespace nimblecas::simd {

enum class Isa : std::uint8_t { scalar, avx, avx2, avx512 };

[[nodiscard]] constexpr auto to_string_view(Isa isa) noexcept -> std::string_view {
    switch (isa) {
        case Isa::scalar: return "scalar";
        case Isa::avx:    return "avx";
        case Isa::avx2:   return "avx2";
        case Isa::avx512: return "avx512";
    }
    return "unknown";
}

// The ISA selected for this process (highest supported).
[[nodiscard]] auto active_isa() noexcept -> Isa;

// out = a + b   (out may alias a or b)
auto add(std::span<const float> a, std::span<const float> b, std::span<float> out) noexcept
    -> void;

// out = a * b
auto mul(std::span<const float> a, std::span<const float> b, std::span<float> out) noexcept
    -> void;

// out = a * scale + b   (fused multiply-add)
auto axpy(float scale, std::span<const float> a, std::span<const float> b,
          std::span<float> out) noexcept -> void;

// acc = acc * x + c   (elementwise fused multiply-add, c broadcast). One Horner step
// for evaluating a polynomial at many points at once.
auto horner_step(std::span<float> acc, std::span<const float> x, float c) noexcept -> void;

// out[i] = exp(x[i]) in DOUBLE precision. A deterministic (≈1 ulp) exponential: Cody-Waite
// range reduction to |r| <= ln2/2, a degree-13 Horner polynomial, and scaling by 2^k. Every ISA path
// (AVX-512, scalar) is bit-identical (the scalar fallback uses std::fma to match the vector FMA —
// Rule 55), so results are reproducible across hosts.
// Accurate to 1 ulp vs libm (validated in simd_tests). The hot path for batch Black-Scholes /
// Monte-Carlo GBM exponentials.
//
// Every x has a result: infinity where exp(x) is above the largest double, a subnormal number or
// zero where it is small, and NaN for NaN.
auto exp_into(std::span<const double> x, std::span<double> out) noexcept -> void;

// log(x) for a single DOUBLE — the scalar reference AND public scalar entry, bit-identical to the
// per-lane result of log_into (Rule 55). A deterministic (≈1 ulp) natural log: bit-manipulation
// mantissa/exponent split, an atanh series on s = (m-1)/(m+1), then e*ln2 recombination via std::fma.
//
// DOMAIN (honesty boundary): defined for finite, positive, NORMAL x. The reduction reads the raw
// exponent/mantissa fields, so x <= 0, subnormal, inf or NaN are OUT OF CONTRACT (unspecified value,
// not a diagnosed error). Callers must guard first — the Monte-Carlo tail uses it on p in (1e-15, 1).
[[nodiscard]] auto log_one(double x) noexcept -> double;

// out[i] = log(x[i]) in DOUBLE precision, dynamically dispatched (AVX-512 -> scalar). Every ISA path
// is bit-identical to log_one applied per element, so results are reproducible across hosts. Same
// positive-normal domain as log_one. The hot path for the Monte-Carlo inverse-normal tail (the ~5 %
// of draws that need a log) and any batch logarithm.
auto log_into(std::span<const double> x, std::span<double> out) noexcept -> void;

}  // namespace nimblecas::simd

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas::simd {
namespace {

// --- exp(double) constants: Cody-Waite ln2 split + degree-13 Taylor (1/n!) on |r| <= ln2/2 ---
inline constexpr double kLog2e = 1.4426950408889634;
inline constexpr double kLn2Hi = 6.93145751953125e-1;          // ln2 = kLn2Hi + kLn2Lo, split so
inline constexpr double kLn2Lo = 1.42860682030941723212e-6;    // k*kLn2Hi is exact in double.
// Beyond these the exponential is zero or infinite; within them k fits the exponents below.
inline constexpr double kExpLowest = -746.0;
inline constexpr double kExpHighest = 710.0;
inline constexpr double kExpC13 = 1.0 / 6227020800.0;
inline constexpr double kExpC12 = 1.0 / 479001600.0;
inline constexpr double kExpC11 = 1.0 / 39916800.0;
inline constexpr double kExpC10 = 1.0 / 3628800.0;
inline constexpr double kExpC9 = 1.0 / 362880.0;
inline constexpr double kExpC8 = 1.0 / 40320.0;
inline constexpr double kExpC7 = 1.0 / 5040.0;
inline constexpr double kExpC6 = 1.0 / 720.0;
inline constexpr double kExpC5 = 1.0 / 120.0;
inline constexpr double kExpC4 = 1.0 / 24.0;
inline constexpr double kExpC3 = 1.0 / 6.0;
inline constexpr double kExpC2 = 0.5;

// Scalar exp(double): the correctness reference AND the portable fallback. Bit-identical to the
// AVX-512 path — same constants, same std::fma order, one rounding in the scaling (Rule 55).
[[nodiscard]] auto exp_one(double argument) noexcept -> double {
    if (std::isnan(argument)) {
        return argument;
    }
    const double x = std::clamp(argument, kExpLowest, kExpHighest);
    const double k = std::nearbyint(x * kLog2e);
    double r = std::fma(-k, kLn2Hi, x);
    r = std::fma(-k, kLn2Lo, r);
    double p = kExpC13;
    p = std::fma(p, r, kExpC12);
    p = std::fma(p, r, kExpC11);
    p = std::fma(p, r, kExpC10);
    p = std::fma(p, r, kExpC9);
    p = std::fma(p, r, kExpC8);
    p = std::fma(p, r, kExpC7);
    p = std::fma(p, r, kExpC6);
    p = std::fma(p, r, kExpC5);
    p = std::fma(p, r, kExpC4);
    p = std::fma(p, r, kExpC3);
    p = std::fma(p, r, kExpC2);
    p = std::fma(p, r, 1.0);
    p = std::fma(p, r, 1.0);
    const auto ki = static_cast<std::int64_t>(k);
    const auto power_of_two = [](std::int64_t e) { return std::bit_cast<double>(static_cast<std::uint64_t>(e + 1023) << 52U); };
    const std::int64_t half = ki >> 1;
    return p * power_of_two(half) * power_of_two(ki - half);
}
auto exp_d_scalar(std::span<const double> in, std::span<double> out) noexcept -> void {
    for (std::size_t i = 0; i < out.size(); ++i) {
        out[i] = exp_one(in[i]);
    }
}

// --- log(double) constants: reuse the exp ln2 split (kLn2Hi/kLn2Lo) + atanh series 1 + z/3 +
// z^2/5 + ... on z = s^2, s = (m-1)/(m+1), with the mantissa centred in [sqrt2/2, sqrt2). ---
inline constexpr double kSqrt2 = 1.4142135623730951;
inline constexpr double kLogC1 = 1.0 / 3.0;
inline constexpr double kLogC2 = 1.0 / 5.0;
inline constexpr double kLogC3 = 1.0 / 7.0;
inline constexpr double kLogC4 = 1.0 / 9.0;
inline constexpr double kLogC5 = 1.0 / 11.0;
inline constexpr double kLogC6 = 1.0 / 13.0;
inline constexpr double kLogC7 = 1.0 / 15.0;
inline constexpr double kLogC8 = 1.0 / 17.0;

// Scalar log(double): the correctness reference AND the portable fallback. Bit-identical to the
// AVX-512 path — same field extraction, same sqrt2 centring, same std::fma order (Rule 55).
[[nodiscard]] auto log_scalar_one(double x) noexcept -> double {
    const std::uint64_t bits = std::bit_cast<std::uint64_t>(x);
    double e = static_cast<double>(static_cast<std::int64_t>((bits >> 52U) & 0x7FFU) - 1023);
    double m = std::bit_cast<double>((bits & 0x000fffffffffffffULL) | 0x3ff0000000000000ULL);
    if (m > kSqrt2) {  // centre the mantissa in [sqrt2/2, sqrt2) so the atanh argument stays small
        m *= 0.5;
        e += 1.0;
    }
    const double s = (m - 1.0) / (m + 1.0);
    const double z = s * s;
    double poly = kLogC8;
    poly = std::fma(poly, z, kLogC7);
    poly = std::fma(poly, z, kLogC6);
    poly = std::fma(poly, z, kLogC5);
    poly = std::fma(poly, z, kLogC4);
    poly = std::fma(poly, z, kLogC3);
    poly = std::fma(poly, z, kLogC2);
    poly = std::fma(poly, z, kLogC1);
    poly = std::fma(poly, z, 1.0);
    const double log_m = (s + s) * poly;  // 2*s exactly (add, no rounding)
    double res = std::fma(e, kLn2Lo, log_m);
    res = std::fma(e, kLn2Hi, res);
    return res;
}
auto log_d_scalar(std::span<const double> in, std::span<double> out) noexcept -> void {
    for (std::size_t i = 0; i < out.size(); ++i) {
        out[i] = log_scalar_one(in[i]);
    }
}

// --- scalar reference paths (also the portable fallback) ---
// Every kernel below takes spans of ONE common length; the public entry points cut them.
using In = std::span<const float>;
using Out = std::span<float>;

auto add_scalar(In a, In b, Out out) noexcept -> void {
    for (std::size_t i = 0; i < out.size(); ++i) {
        out[i] = a[i] + b[i];
    }
}
auto mul_scalar(In a, In b, Out out) noexcept -> void {
    for (std::size_t i = 0; i < out.size(); ++i) {
        out[i] = a[i] * b[i];
    }
}
auto axpy_scalar(float s, In a, In b, Out out) noexcept -> void {
    for (std::size_t i = 0; i < out.size(); ++i) {
        // std::fma (single rounding) so this is bit-identical to the fused vector
        // paths — the whole point of keeping every ISA path elementwise (Rule 55).
        out[i] = std::fma(a[i], s, b[i]);
    }
}
auto horner_scalar(Out acc, In x, float c) noexcept -> void {
    for (std::size_t i = 0; i < acc.size(); ++i) {
        acc[i] = std::fma(acc[i], x[i], c);
    }
}

#if defined(__x86_64__) || defined(__i386__)
using Floats8 = float __attribute__((vector_size(32)));
using Floats16 = float __attribute__((vector_size(64)));
using Doubles8 = double __attribute__((vector_size(64)));
using Longs8 = std::int64_t __attribute__((vector_size(64)));

// Unaligned loads and stores of one vector that starts at element i of a span. The copy through an
// array compiles to the one instruction. They go by iterator, which is not checked: add and mul
// would take 1.7 times as long with a check in every step. The public functions cut all spans to
// one length, and each loop stops while a whole vector is left.
[[nodiscard, gnu::always_inline]] inline auto at(auto s, std::size_t i) noexcept {
    return s.begin() + static_cast<std::ptrdiff_t>(i);
}
[[nodiscard]] inline auto load8(In s, std::size_t i) noexcept -> Floats8 {
    std::array<float, 8> lanes;
    std::copy_n(at(s, i), 8, lanes.begin());
    return __builtin_bit_cast(Floats8, lanes);
}
inline auto store8(Out s, std::size_t i, Floats8 v) noexcept -> void {
    std::ranges::copy(__builtin_bit_cast(std::array<float, 8>, v), at(s, i));
}
[[gnu::target("avx512f"), gnu::always_inline]] inline auto load16(In s, std::size_t i) noexcept
    -> Floats16 {
    std::array<float, 16> lanes;
    std::copy_n(at(s, i), 16, lanes.begin());
    return __builtin_bit_cast(Floats16, lanes);
}
[[gnu::target("avx512f"), gnu::always_inline]] inline auto store16(Out s, std::size_t i,
                                                                  Floats16 v) noexcept -> void {
    std::ranges::copy(__builtin_bit_cast(std::array<float, 16>, v), at(s, i));
}
[[gnu::target("avx512f"), gnu::always_inline]] inline auto load8d(std::span<const double> s,
                                                                 std::size_t i) noexcept
    -> Doubles8 {
    std::array<double, 8> lanes;
    std::ranges::copy(s.subspan(i).first<8>(), lanes.begin());
    return __builtin_bit_cast(Doubles8, lanes);
}
[[gnu::target("avx512f"), gnu::always_inline]] inline auto store8d(std::span<double> s,
                                                                  std::size_t i,
                                                                  Doubles8 v) noexcept -> void {
    std::ranges::copy(__builtin_bit_cast(std::array<double, 8>, v), s.subspan(i).first<8>().begin());
}

// --- 256-bit AVX paths (add/mul need only AVX, shared by the AVX and AVX2 tiers) ---
auto add_avx256(In a, In b, Out out) noexcept -> void {
    const std::size_t n = out.size();
    std::size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        store8(out, i, load8(a, i) + load8(b, i));
    }
    add_scalar(a.subspan(i), b.subspan(i), out.subspan(i));
}
auto mul_avx256(In a, In b, Out out) noexcept -> void {
    const std::size_t n = out.size();
    std::size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        store8(out, i, load8(a, i) * load8(b, i));
    }
    mul_scalar(a.subspan(i), b.subspan(i), out.subspan(i));
}
// AVX tier (no FMA): keep axpy on std::fma so it stays bit-identical to the fused
// vector tiers (Rule 55). add/mul above are already 256-bit-vectorised here.
auto axpy_avx(float s, In a, In b, Out out) noexcept -> void {
    axpy_scalar(s, a, b, out);
}
auto horner_avx(Out acc, In x, float c) noexcept -> void {
    horner_scalar(acc, x, c);  // no FMA on this tier -> std::fma keeps it bit-identical
}
// AVX2 tier: FMA is available, so axpy vectorises with a single-rounding fmadd.
auto axpy_avx2(float s, In a, In b, Out out) noexcept -> void {
    const std::size_t n = out.size();
    const Floats8 vs = s - Floats8{};
    std::size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        store8(out, i, __builtin_elementwise_fma(load8(a, i), vs, load8(b, i)));
    }
    axpy_scalar(s, a.subspan(i), b.subspan(i), out.subspan(i));
}
auto horner_avx2(Out acc, In x, float c) noexcept -> void {
    const std::size_t n = acc.size();
    const Floats8 vc = c - Floats8{};
    std::size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        store8(acc, i, __builtin_elementwise_fma(load8(acc, i), load8(x, i), vc));
    }
    horner_scalar(acc.subspan(i), x.subspan(i), c);
}

// --- AVX-512 paths (opt-in per-function so the binary stays portable, Rule 50) ---
[[gnu::target("avx512f")]] auto add_avx512(In a, In b, Out out) noexcept -> void {
    const std::size_t n = out.size();
    std::size_t i = 0;
    for (; i + 16 <= n; i += 16) {
        store16(out, i, load16(a, i) + load16(b, i));
    }
    add_avx256(a.subspan(i), b.subspan(i), out.subspan(i));
}
[[gnu::target("avx512f")]] auto mul_avx512(In a, In b, Out out) noexcept -> void {
    const std::size_t n = out.size();
    std::size_t i = 0;
    for (; i + 16 <= n; i += 16) {
        store16(out, i, load16(a, i) * load16(b, i));
    }
    mul_avx256(a.subspan(i), b.subspan(i), out.subspan(i));
}
[[gnu::target("avx512f")]] auto axpy_avx512(float s, In a, In b, Out out) noexcept -> void {
    const std::size_t n = out.size();
    const Floats16 vs = s - Floats16{};
    std::size_t i = 0;
    for (; i + 16 <= n; i += 16) {
        store16(out, i, __builtin_elementwise_fma(load16(a, i), vs, load16(b, i)));
    }
    axpy_avx2(s, a.subspan(i), b.subspan(i), out.subspan(i));
}
[[gnu::target("avx512f")]] auto horner_avx512(Out acc, In x, float c) noexcept -> void {
    const std::size_t n = acc.size();
    const Floats16 vc = c - Floats16{};
    std::size_t i = 0;
    for (; i + 16 <= n; i += 16) {
        store16(acc, i, __builtin_elementwise_fma(load16(acc, i), load16(x, i), vc));
    }
    horner_avx2(acc.subspan(i), x.subspan(i), c);
}
// The same value in every lane. `x - 0` keeps the sign of a zero, which `x + 0` does not.
[[gnu::target("avx512f"), gnu::always_inline]] inline auto all8(double x) noexcept -> Doubles8 {
    return x - Doubles8{};
}
// AVX-512 exp(double), 8 lanes. Bit-identical to exp_one: the reduction (round to nearest even),
// the FMA order and the scaling by 2^k all match the scalar path.
// The tail falls through to the scalar reference.
[[gnu::target("avx512f,avx512dq")]] auto exp_d_avx512(std::span<const double> in,
                                                      std::span<double> out) noexcept -> void {
    const std::size_t n = out.size();
    std::size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        Doubles8 x = load8d(in, i);  // a NaN passes through everything below
        x = x < kExpLowest ? all8(kExpLowest) : x;
        x = x > kExpHighest ? all8(kExpHighest) : x;
        const Doubles8 k = __builtin_elementwise_roundeven(x * kLog2e);
        Doubles8 r = __builtin_elementwise_fma(-k, all8(kLn2Hi), x);
        r = __builtin_elementwise_fma(-k, all8(kLn2Lo), r);
        Doubles8 p = all8(kExpC13);
        p = __builtin_elementwise_fma(p, r, all8(kExpC12));
        p = __builtin_elementwise_fma(p, r, all8(kExpC11));
        p = __builtin_elementwise_fma(p, r, all8(kExpC10));
        p = __builtin_elementwise_fma(p, r, all8(kExpC9));
        p = __builtin_elementwise_fma(p, r, all8(kExpC8));
        p = __builtin_elementwise_fma(p, r, all8(kExpC7));
        p = __builtin_elementwise_fma(p, r, all8(kExpC6));
        p = __builtin_elementwise_fma(p, r, all8(kExpC5));
        p = __builtin_elementwise_fma(p, r, all8(kExpC4));
        p = __builtin_elementwise_fma(p, r, all8(kExpC3));
        p = __builtin_elementwise_fma(p, r, all8(kExpC2));
        p = __builtin_elementwise_fma(p, r, all8(1.0));
        p = __builtin_elementwise_fma(p, r, all8(1.0));
        // p 2^k, rounded once, also where the result is subnormal or infinite.
        store8d(out, i, __builtin_ia32_scalefpd512_mask(p, k, p, 0xFF, 4));  // in every lane, rounding as usual
    }
    exp_d_scalar(in.subspan(i), out.subspan(i));
}
// AVX-512 log(double), 8 lanes. Bit-identical to log_scalar_one: the same bit-field split, the same
// sqrt2 mantissa centring (via a compare-mask), the same FMA order. Needs AVX512DQ for
// the conversion from int64; the tail falls through to the scalar reference.
[[gnu::target("avx512f,avx512dq")]] auto log_d_avx512(std::span<const double> in,
                                                      std::span<double> out) noexcept -> void {
    const std::size_t n = out.size();
    std::size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        const Longs8 b = __builtin_bit_cast(Longs8, load8d(in, i));
        Doubles8 e = __builtin_convertvector(((b >> 52) & 0x7ff) - 1023, Doubles8);
        Doubles8 m = __builtin_bit_cast(Doubles8, (b & 0x000fffffffffffffLL) | 0x3ff0000000000000LL);
        const Longs8 above = m > kSqrt2;
        m = above ? m * 0.5 : m;
        e = above ? e + 1.0 : e;
        const Doubles8 s = (m - 1.0) / (m + 1.0);
        const Doubles8 z = s * s;
        Doubles8 poly = all8(kLogC8);
        poly = __builtin_elementwise_fma(poly, z, all8(kLogC7));
        poly = __builtin_elementwise_fma(poly, z, all8(kLogC6));
        poly = __builtin_elementwise_fma(poly, z, all8(kLogC5));
        poly = __builtin_elementwise_fma(poly, z, all8(kLogC4));
        poly = __builtin_elementwise_fma(poly, z, all8(kLogC3));
        poly = __builtin_elementwise_fma(poly, z, all8(kLogC2));
        poly = __builtin_elementwise_fma(poly, z, all8(kLogC1));
        poly = __builtin_elementwise_fma(poly, z, all8(1.0));
        const Doubles8 log_m = (s + s) * poly;
        Doubles8 res = __builtin_elementwise_fma(e, all8(kLn2Lo), log_m);
        res = __builtin_elementwise_fma(e, all8(kLn2Hi), res);
        store8d(out, i, res);
    }
    log_d_scalar(in.subspan(i), out.subspan(i));
}
#endif  // __x86_64__ || __i386__

// Runtime CPU capability query, evaluated once. Waterfalls
// AVX-512 -> AVX2(+FMA) -> AVX -> scalar. Off x86 there is no such ISA to waterfall
// through, so this always reports scalar (see the portability note at the top of file).
[[nodiscard]] auto detect_isa() noexcept -> Isa {
#if defined(__x86_64__) || defined(__i386__)
    if (__builtin_cpu_supports("avx512f") != 0) {
        return Isa::avx512;
    }
    if (__builtin_cpu_supports("avx2") != 0 && __builtin_cpu_supports("fma") != 0) {
        return Isa::avx2;
    }
    if (__builtin_cpu_supports("avx") != 0) {
        return Isa::avx;
    }
#endif
    return Isa::scalar;
}

// Resolved once at static-init time. Each public call below branches on it once for the whole
// array, never per element.
const Isa g_isa = detect_isa();

#if defined(__x86_64__) || defined(__i386__)
// exp/log need AVX512DQ (conversions between double and int64); an AVX512F-only part (e.g.
// KNL) takes the bit-identical scalar transcendentals while the float kernels stay vectorised.
const bool g_wide_transcendentals =
    g_isa == Isa::avx512 && __builtin_cpu_supports("avx512dq") != 0;
#endif

// Smallest common length across the three spans, so a caller mismatch can never
// read/write out of bounds.
[[nodiscard]] auto common_size(std::size_t a, std::size_t b, std::size_t c) noexcept
    -> std::size_t {
    return std::min({a, b, c});
}

}  // namespace

auto active_isa() noexcept -> Isa { return g_isa; }

auto add(std::span<const float> a, std::span<const float> b, std::span<float> out) noexcept
    -> void {
    const std::size_t n = common_size(a.size(), b.size(), out.size());
#if defined(__x86_64__) || defined(__i386__)
    switch (g_isa) {
        case Isa::avx512: return add_avx512(a.first(n), b.first(n), out.first(n));
        case Isa::avx2: return add_avx256(a.first(n), b.first(n), out.first(n));
        case Isa::avx: return add_avx256(a.first(n), b.first(n), out.first(n));
        case Isa::scalar: break;
    }
#endif
    add_scalar(a.first(n), b.first(n), out.first(n));
}

auto mul(std::span<const float> a, std::span<const float> b, std::span<float> out) noexcept
    -> void {
    const std::size_t n = common_size(a.size(), b.size(), out.size());
#if defined(__x86_64__) || defined(__i386__)
    switch (g_isa) {
        case Isa::avx512: return mul_avx512(a.first(n), b.first(n), out.first(n));
        case Isa::avx2: return mul_avx256(a.first(n), b.first(n), out.first(n));
        case Isa::avx: return mul_avx256(a.first(n), b.first(n), out.first(n));
        case Isa::scalar: break;
    }
#endif
    mul_scalar(a.first(n), b.first(n), out.first(n));
}

auto axpy(float scale, std::span<const float> a, std::span<const float> b,
          std::span<float> out) noexcept -> void {
    const std::size_t n = common_size(a.size(), b.size(), out.size());
#if defined(__x86_64__) || defined(__i386__)
    switch (g_isa) {
        case Isa::avx512: return axpy_avx512(scale, a.first(n), b.first(n), out.first(n));
        case Isa::avx2: return axpy_avx2(scale, a.first(n), b.first(n), out.first(n));
        case Isa::avx: return axpy_avx(scale, a.first(n), b.first(n), out.first(n));
        case Isa::scalar: break;
    }
#endif
    axpy_scalar(scale, a.first(n), b.first(n), out.first(n));
}

auto horner_step(std::span<float> acc, std::span<const float> x, float c) noexcept -> void {
    const std::size_t n = std::min(acc.size(), x.size());
#if defined(__x86_64__) || defined(__i386__)
    switch (g_isa) {
        case Isa::avx512: return horner_avx512(acc.first(n), x.first(n), c);
        case Isa::avx2: return horner_avx2(acc.first(n), x.first(n), c);
        case Isa::avx: return horner_avx(acc.first(n), x.first(n), c);
        case Isa::scalar: break;
    }
#endif
    horner_scalar(acc.first(n), x.first(n), c);
}

auto exp_into(std::span<const double> x, std::span<double> out) noexcept -> void {
    const std::size_t n = std::min(x.size(), out.size());
#if defined(__x86_64__) || defined(__i386__)
    if (g_wide_transcendentals) {
        return exp_d_avx512(x.first(n), out.first(n));
    }
#endif
    exp_d_scalar(x.first(n), out.first(n));
}

auto log_one(double x) noexcept -> double { return log_scalar_one(x); }

auto log_into(std::span<const double> x, std::span<double> out) noexcept -> void {
    const std::size_t n = std::min(x.size(), out.size());
#if defined(__x86_64__) || defined(__i386__)
    if (g_wide_transcendentals) {
        return log_d_avx512(x.first(n), out.first(n));
    }
#endif
    log_d_scalar(x.first(n), out.first(n));
}

}  // namespace nimblecas::simd
