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
// Within 1 unit in the last place of the exact value (simd_fuzz compares with 512 bits). The hot path for batch Black-Scholes /
// Monte-Carlo GBM exponentials.
//
// Every x has a result: infinity where exp(x) is above the largest double, a subnormal number or
// zero where it is small, and NaN for NaN.
auto exp_into(std::span<const double> x, std::span<double> out) noexcept -> void;

// log(x) for a single DOUBLE, with the bits of a lane of log_into (Rule 55), within 1 unit in the last
// place of the exact value. -infinity for 0, infinity for infinity, NaN for a negative number or NaN.
[[nodiscard]] auto log_one(double x) noexcept -> double;

// out[i] = log_one(x[i]), 8 at a time with AVX-512, with the same bits. The hot path for the tail of the
// Monte Carlo inverse normal (the ~5 % of draws that need a logarithm).
auto log_into(std::span<const double> x, std::span<double> out) noexcept -> void;

}  // namespace nimblecas::simd
