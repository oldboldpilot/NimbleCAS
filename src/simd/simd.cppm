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
// PORTABILITY (e.g. wasm32 under Emscripten): <immintrin.h> and __builtin_cpu_supports
// are x86-specific. Emscripten's <immintrin.h> is a compiling-but-empty stub (it declares
// none of the __m256/__m512 types or _mm*_ intrinsics), so unconditionally including it and
// calling into it, as this file used to, silently made every non-x86 build of this module
// fail. The AVX/AVX2/AVX-512 code paths and the cpu-supports probe are therefore compiled
// only on __x86_64__/__i386__; every other target (wasm32, ARM, ...) uses ONLY the scalar
// path, which is both exact and already the documented "portable correctness fallback" --
// there is no hardware SIMD ISA to waterfall to there, so scalar-only is the honest answer,
// not a degraded one.

module;
#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#endif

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
// range reduction to |r| <= ln2/2 then a degree-13 Horner polynomial, scaled by 2^k via
// exponent construction. Every ISA path (AVX-512, scalar) is bit-identical (the scalar fallback
// uses std::fma to match the vector FMA — Rule 55), so results are reproducible across hosts.
// Accurate to 1 ulp vs libm (validated in simd_tests). The hot path for batch Black-Scholes /
// Monte-Carlo GBM exponentials.
//
// DOMAIN (honesty boundary): defined for finite x with |x| <~ 700 — the whole representable
// exp range, which comfortably contains every finance exponential (bounded drift + vol*sqrt(T)*z).
// The 2^k step is a raw exponent construction, so inputs that would overflow (x >~ 709) or
// underflow (x <~ -745) double are OUT OF CONTRACT: they return an unspecified value, not a
// saturated inf/0. Callers outside that range must guard or clamp first.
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
// AVX-512 path — same constants, same std::fma order, same 2^k exponent construction (Rule 55).
[[nodiscard]] auto exp_one(double x) noexcept -> double {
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
    const double pow2 =
        std::bit_cast<double>(static_cast<std::uint64_t>(ki + 1023) << 52U);
    return p * pow2;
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
        // std::fma (single rounding) so this is bit-identical to the vector _mm*_fmadd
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
// Unaligned loads and stores of one vector that starts at element i of a span.
[[nodiscard]] inline auto load8(In s, std::size_t i) noexcept -> __m256 {
    return _mm256_loadu_ps(s.subspan(i).data());
}
inline auto store8(Out s, std::size_t i, __m256 v) noexcept -> void {
    _mm256_storeu_ps(s.subspan(i).data(), v);
}
[[gnu::target("avx512f"), gnu::always_inline]] inline auto load16(In s, std::size_t i) noexcept
    -> __m512 {
    return _mm512_loadu_ps(s.subspan(i).data());
}
[[gnu::target("avx512f"), gnu::always_inline]] inline auto store16(Out s, std::size_t i,
                                                                  __m512 v) noexcept -> void {
    _mm512_storeu_ps(s.subspan(i).data(), v);
}
[[gnu::target("avx512f"), gnu::always_inline]] inline auto load8d(std::span<const double> s,
                                                                 std::size_t i) noexcept
    -> __m512d {
    return _mm512_loadu_pd(s.subspan(i).data());
}
[[gnu::target("avx512f"), gnu::always_inline]] inline auto store8d(std::span<double> s,
                                                                  std::size_t i,
                                                                  __m512d v) noexcept -> void {
    _mm512_storeu_pd(s.subspan(i).data(), v);
}

// --- 256-bit AVX paths (add/mul need only AVX, shared by the AVX and AVX2 tiers) ---
auto add_avx256(In a, In b, Out out) noexcept -> void {
    const std::size_t n = out.size();
    std::size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        store8(out, i, _mm256_add_ps(load8(a, i), load8(b, i)));
    }
    add_scalar(a.subspan(i), b.subspan(i), out.subspan(i));
}
auto mul_avx256(In a, In b, Out out) noexcept -> void {
    const std::size_t n = out.size();
    std::size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        store8(out, i, _mm256_mul_ps(load8(a, i), load8(b, i)));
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
    const __m256 vs = _mm256_set1_ps(s);
    std::size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        store8(out, i, _mm256_fmadd_ps(load8(a, i), vs, load8(b, i)));
    }
    axpy_scalar(s, a.subspan(i), b.subspan(i), out.subspan(i));
}
auto horner_avx2(Out acc, In x, float c) noexcept -> void {
    const std::size_t n = acc.size();
    const __m256 vc = _mm256_set1_ps(c);
    std::size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        store8(acc, i, _mm256_fmadd_ps(load8(acc, i), load8(x, i), vc));
    }
    horner_scalar(acc.subspan(i), x.subspan(i), c);
}

// --- AVX-512 paths (opt-in per-function so the binary stays portable, Rule 50) ---
[[gnu::target("avx512f")]] auto add_avx512(In a, In b, Out out) noexcept -> void {
    const std::size_t n = out.size();
    std::size_t i = 0;
    for (; i + 16 <= n; i += 16) {
        store16(out, i, _mm512_add_ps(load16(a, i), load16(b, i)));
    }
    add_avx256(a.subspan(i), b.subspan(i), out.subspan(i));
}
[[gnu::target("avx512f")]] auto mul_avx512(In a, In b, Out out) noexcept -> void {
    const std::size_t n = out.size();
    std::size_t i = 0;
    for (; i + 16 <= n; i += 16) {
        store16(out, i, _mm512_mul_ps(load16(a, i), load16(b, i)));
    }
    mul_avx256(a.subspan(i), b.subspan(i), out.subspan(i));
}
[[gnu::target("avx512f")]] auto axpy_avx512(float s, In a, In b, Out out) noexcept -> void {
    const std::size_t n = out.size();
    const __m512 vs = _mm512_set1_ps(s);
    std::size_t i = 0;
    for (; i + 16 <= n; i += 16) {
        store16(out, i, _mm512_fmadd_ps(load16(a, i), vs, load16(b, i)));
    }
    axpy_avx2(s, a.subspan(i), b.subspan(i), out.subspan(i));
}
[[gnu::target("avx512f")]] auto horner_avx512(Out acc, In x, float c) noexcept -> void {
    const std::size_t n = acc.size();
    const __m512 vc = _mm512_set1_ps(c);
    std::size_t i = 0;
    for (; i + 16 <= n; i += 16) {
        store16(acc, i, _mm512_fmadd_ps(load16(acc, i), load16(x, i), vc));
    }
    horner_avx2(acc.subspan(i), x.subspan(i), c);
}
// AVX-512 exp(double), 8 lanes. Bit-identical to exp_one: the reduction (roundscale = round to
// nearest even), the FMA order, and the 2^k exponent construction all match the scalar path.
// Needs AVX512DQ for _mm512_cvtpd_epi64; the tail falls through to the scalar reference.
[[gnu::target("avx512f,avx512dq")]] auto exp_d_avx512(std::span<const double> in,
                                                      std::span<double> out) noexcept -> void {
    const std::size_t n = out.size();
    const __m512d log2e = _mm512_set1_pd(kLog2e);
    const __m512d ln2hi = _mm512_set1_pd(kLn2Hi);
    const __m512d ln2lo = _mm512_set1_pd(kLn2Lo);
    const __m512d one = _mm512_set1_pd(1.0);
    std::size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        const __m512d x = load8d(in, i);
        const __m512d k = _mm512_roundscale_pd(_mm512_mul_pd(x, log2e),
                                               _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
        __m512d r = _mm512_fnmadd_pd(k, ln2hi, x);
        r = _mm512_fnmadd_pd(k, ln2lo, r);
        __m512d p = _mm512_set1_pd(kExpC13);
        p = _mm512_fmadd_pd(p, r, _mm512_set1_pd(kExpC12));
        p = _mm512_fmadd_pd(p, r, _mm512_set1_pd(kExpC11));
        p = _mm512_fmadd_pd(p, r, _mm512_set1_pd(kExpC10));
        p = _mm512_fmadd_pd(p, r, _mm512_set1_pd(kExpC9));
        p = _mm512_fmadd_pd(p, r, _mm512_set1_pd(kExpC8));
        p = _mm512_fmadd_pd(p, r, _mm512_set1_pd(kExpC7));
        p = _mm512_fmadd_pd(p, r, _mm512_set1_pd(kExpC6));
        p = _mm512_fmadd_pd(p, r, _mm512_set1_pd(kExpC5));
        p = _mm512_fmadd_pd(p, r, _mm512_set1_pd(kExpC4));
        p = _mm512_fmadd_pd(p, r, _mm512_set1_pd(kExpC3));
        p = _mm512_fmadd_pd(p, r, _mm512_set1_pd(kExpC2));
        p = _mm512_fmadd_pd(p, r, one);
        p = _mm512_fmadd_pd(p, r, one);
        __m512i ki = _mm512_cvtpd_epi64(k);
        ki = _mm512_add_epi64(ki, _mm512_set1_epi64(1023));
        ki = _mm512_slli_epi64(ki, 52);
        store8d(out, i, _mm512_mul_pd(p, _mm512_castsi512_pd(ki)));
    }
    exp_d_scalar(in.subspan(i), out.subspan(i));
}
// AVX-512 log(double), 8 lanes. Bit-identical to log_scalar_one: the same bit-field split, the same
// sqrt2 mantissa centring (via a compare-mask), the same FMA order. Needs AVX512DQ for
// _mm512_cvtepi64_pd; the tail falls through to the scalar reference.
[[gnu::target("avx512f,avx512dq")]] auto log_d_avx512(std::span<const double> in,
                                                      std::span<double> out) noexcept -> void {
    const std::size_t n = out.size();
    const __m512i expmask = _mm512_set1_epi64(0x7ff);
    const __m512i mantmask = _mm512_set1_epi64(0x000fffffffffffffLL);
    const __m512i mantbias = _mm512_set1_epi64(0x3ff0000000000000LL);
    const __m512i bias = _mm512_set1_epi64(1023);
    const __m512d one = _mm512_set1_pd(1.0);
    const __m512d half = _mm512_set1_pd(0.5);
    const __m512d sqrt2 = _mm512_set1_pd(kSqrt2);
    const __m512d ln2hi = _mm512_set1_pd(kLn2Hi);
    const __m512d ln2lo = _mm512_set1_pd(kLn2Lo);
    std::size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        const __m512i b = _mm512_castpd_si512(load8d(in, i));
        const __m512i ei = _mm512_sub_epi64(_mm512_and_si512(_mm512_srli_epi64(b, 52), expmask), bias);
        __m512d e = _mm512_cvtepi64_pd(ei);
        __m512d m = _mm512_castsi512_pd(_mm512_or_si512(_mm512_and_si512(b, mantmask), mantbias));
        const __mmask8 k = _mm512_cmp_pd_mask(m, sqrt2, _CMP_GT_OQ);
        m = _mm512_mask_mul_pd(m, k, m, half);     // m *= 0.5 where m > sqrt2
        e = _mm512_mask_add_pd(e, k, e, one);      // e += 1 there
        const __m512d s = _mm512_div_pd(_mm512_sub_pd(m, one), _mm512_add_pd(m, one));
        const __m512d z = _mm512_mul_pd(s, s);
        __m512d poly = _mm512_set1_pd(kLogC8);
        poly = _mm512_fmadd_pd(poly, z, _mm512_set1_pd(kLogC7));
        poly = _mm512_fmadd_pd(poly, z, _mm512_set1_pd(kLogC6));
        poly = _mm512_fmadd_pd(poly, z, _mm512_set1_pd(kLogC5));
        poly = _mm512_fmadd_pd(poly, z, _mm512_set1_pd(kLogC4));
        poly = _mm512_fmadd_pd(poly, z, _mm512_set1_pd(kLogC3));
        poly = _mm512_fmadd_pd(poly, z, _mm512_set1_pd(kLogC2));
        poly = _mm512_fmadd_pd(poly, z, _mm512_set1_pd(kLogC1));
        poly = _mm512_fmadd_pd(poly, z, one);
        const __m512d log_m = _mm512_mul_pd(_mm512_add_pd(s, s), poly);
        __m512d res = _mm512_fmadd_pd(e, ln2lo, log_m);
        res = _mm512_fmadd_pd(e, ln2hi, res);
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
// exp/log need AVX512DQ (_mm512_cvtpd_epi64 / _mm512_cvtepi64_pd); an AVX512F-only part (e.g.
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
