// NimbleCAS double-double extended-precision floating point (~106-bit; SIMD-batched).
// @author Olumuyiwa Oluwasanmi
//
// A DoubleDouble represents a real number as an unevaluated sum hi + lo of two IEEE-754
// binary64 doubles held under the invariant |lo| <= 0.5 * ulp(hi). Because hi already
// carries 53 significand bits and lo carries the next ~53, the pair models roughly a
// 106-bit significand — about 31-32 decimal digits — at a small multiple of double cost.
//
// HONESTY (read this before reaching for it):
//   * This is ~106-bit, it is NOT IEEE binary128 / "quad". There is no native 128-bit
//     hardware float on x86, so double-double + error-free transforms (EFTs) is the fast,
//     honest route. The exponent range is still binary64's (~1e+/-308), only the
//     significand is extended.
//   * It is still FLOATING POINT, hence still inexact: rounding happens, results are
//     faithful approximations, not exact. When you need EXACT arithmetic (no rounding at
//     all) use the rational / big-integer path instead — nimblecas::Rational (module
//     nimblecas.ratpoly) is closed under +,-,*,/ with zero rounding, and the exact
//     complex/rational layers build on it. Double-double is for "more precision, still
//     fast", not for "provably exact".
//   * two_prod needs a fused multiply-add to recover the product error in one rounding.
//     std::fma is correctly rounded everywhere (in software if the CPU lacks FMA), so
//     the code is correct on any target; when hardware FMA is absent we instead take
//     Dekker's splitting TwoProduct so we never pay for a slow software std::fma. Both
//     recover the SAME exact error, so results are bit-identical either way.
//   * SIMD (AVX/AVX2/AVX-512) accelerates BATCHES: it runs the EFTs of many array
//     elements in parallel. It does NOT make a single scalar op "128-bit" — one add is
//     one add. The batched kernels below (dd_sum / dd_dot / dd_poly_eval) are where the
//     vectorisation pays off.
//
// The batched kernels use a fixed 4-lane (256-bit) reduction layout so their result is
// reproducible across machines and bit-identical whether the scalar or the SIMD path
// runs (see doubledouble_tests.cpp). Runtime CPU-feature detection is reused from
// nimblecas.simd (Code Policy Rules 29/50/55); AVX-512 hosts simply run the 256-bit
// kernel to keep that 4-lane layout, trading a little width for exact reproducibility.
//
// References for the EFTs used here:
//   Knuth,  TAOCP vol. 2, Thm. B (§4.2.2)            — TwoSum.
//   Dekker, Numer. Math. 18 (1971), 224-242          — quick-TwoSum and split TwoProduct.
//   Shewchuk, Discrete & Comp. Geom. 18 (1997)       — adaptive EFT expansions.
//   Hida/Li/Bailey, "Library for Double-Double and Quad-Double Arithmetic" (2000)
//                                                    — the dd add/mul/div/sqrt algorithms.

export module nimblecas.doubledouble;

import std;
import nimblecas.core;
import nimblecas.simd;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// DoubleDouble — a real number as the unevaluated sum hi + lo (~106-bit).
// ---------------------------------------------------------------------------
// Kept an aggregate (no user-declared constructors, public members) so it can be
// brace-initialised as {hi, lo} and lives happily in std::array / SIMD spill buffers.
// The invariant |lo| <= 0.5*ulp(hi) is maintained by every operation below, which makes
// (hi, lo) a canonical, order-preserving pair: numeric ordering equals lexicographic
// ordering on (hi, lo), so the defaulted <=> / == are the correct numeric comparisons.
struct DoubleDouble {
    double hi{};
    double lo{};

    // The double d as the exact double-double d + 0.
    [[nodiscard]] static constexpr auto from_double(double d) noexcept -> DoubleDouble {
        return {d, 0.0};
    }

    // Nearest double (the leading component). Loses the extra ~53 bits carried in lo.
    [[nodiscard]] constexpr auto to_double() const noexcept -> double { return hi; }

    [[nodiscard]] constexpr auto is_zero() const noexcept -> bool {
        return hi == 0.0 && lo == 0.0;
    }
    // The additive inverse -(hi + lo); never rounds, so it cannot fail.
    [[nodiscard]] constexpr auto negate() const noexcept -> DoubleDouble { return {-hi, -lo}; }

    // Field operations. Add/subtract/multiply cannot fail (no domain, no zero divisor),
    // so they are plain values; divide/sqrt are railway-typed (Rule 32).
    [[nodiscard]] auto add(const DoubleDouble& o) const noexcept -> DoubleDouble;
    [[nodiscard]] auto subtract(const DoubleDouble& o) const noexcept -> DoubleDouble;
    [[nodiscard]] auto multiply(const DoubleDouble& o) const noexcept -> DoubleDouble;
    // Fails with division_by_zero when o is exactly zero, domain_error for a NaN or infinite
    // operand, and overflow when the quotient or a step towards it leaves the range of a double.
    [[nodiscard]] auto divide(const DoubleDouble& o) const -> Result<DoubleDouble>;
    // Fails with domain_error for a negative, NaN or infinite operand (zero maps to zero).
    [[nodiscard]] auto sqrt() const -> Result<DoubleDouble>;

    // Decimal string with enough significant digits to expose the extra precision, e.g.
    // to_string() of the double-double 1/3 shows ~31 threes, not double's ~16. `precision`,
    // the number of digits, is brought into [1, 100].
    [[nodiscard]] auto to_string(int precision = 31) const -> std::string;

    // Structural == and lexicographic <=> coincide with numeric equality/ordering because
    // the (hi, lo) representation is canonical under the invariant. NaN parts make <=>
    // yield std::partial_ordering::unordered, matching IEEE semantics.
    [[nodiscard]] constexpr auto operator==(const DoubleDouble& o) const noexcept -> bool {
        return hi == o.hi && lo == o.lo;
    }
    [[nodiscard]] constexpr auto operator<=>(const DoubleDouble& o) const noexcept
        -> std::partial_ordering {
        if (const auto c = hi <=> o.hi; c != 0) {
            return c;
        }
        return lo <=> o.lo;
    }
};

// ---------------------------------------------------------------------------
// Error-free transforms (EFTs) — the primitives everything else is built from.
// ---------------------------------------------------------------------------
// Each returns {s, e} where s is the rounded result and e is the EXACT rounding error,
// so the pair reconstructs the true value with no loss: a op b == s + e exactly (for
// representable, non-overflowing inputs). The returned pair already satisfies the
// DoubleDouble invariant |e| <= 0.5*ulp(s).

// Knuth's TwoSum (TAOCP vol. 2, Thm. B): a + b == s + e exactly, for any finite a, b.
[[nodiscard]] auto two_sum(double a, double b) noexcept -> DoubleDouble;

// Dekker's quick-TwoSum (1971): a + b == s + e exactly, but ONLY valid when
// |a| >= |b| (or a == 0). Cheaper than two_sum (3 flops vs 6); used internally after a
// renormalising add where the magnitude order is already known.
[[nodiscard]] auto quick_two_sum(double a, double b) noexcept -> DoubleDouble;

// TwoProduct: a * b == p + e exactly. Uses a single fused multiply-add to capture the
// product error (std::fma when hardware FMA is present) and falls back to Dekker's
// splitting TwoProduct when it is not — both yield the identical exact e.
[[nodiscard]] auto two_prod(double a, double b) noexcept -> DoubleDouble;

// ---------------------------------------------------------------------------
// SIMD-batched reductions — the vectorisation payoff.
// ---------------------------------------------------------------------------
// Each has a scalar reference (the *_scalar overload) AND a runtime-dispatched path that
// vectorises the EFTs across a fixed 4-lane layout. The two paths are bit-for-bit
// identical (asserted in the tests), and the dispatched path is chosen by reusing
// nimblecas.simd's CPU-feature detection, falling back to the scalar reference when the
// baseline (AVX2+FMA) is unavailable — so every result is correct and reproducible
// everywhere.

// Compensated summation of x to a double-double (recovers the bits a naive double sum
// drops; e.g. {1e16, 1, -1e16} sums to 1, not 0).
[[nodiscard]] auto dd_sum(std::span<const double> x) noexcept -> DoubleDouble;
[[nodiscard]] auto dd_sum_scalar(std::span<const double> x) noexcept -> DoubleDouble;

// Compensated dot product sum_i a[i]*b[i] to a double-double (each product is exact via
// two_prod). Uses min(a.size(), b.size()) elements.
[[nodiscard]] auto dd_dot(std::span<const double> a, std::span<const double> b) noexcept
    -> DoubleDouble;
[[nodiscard]] auto dd_dot_scalar(std::span<const double> a, std::span<const double> b) noexcept
    -> DoubleDouble;

// Compensated polynomial evaluation P(x) = sum_i coeffs[i] * x^i (coeffs[i] is the
// coefficient of x^i). Uses a 4-way interleaved Horner scheme: four strided sub-Horners
// run in parallel over y = x^4, then are recombined — accurate and vectorisable, unlike a
// single sequential Horner. (To evaluate one polynomial at MANY points at once, see
// nimblecas.simd::horner_step.)
[[nodiscard]] auto dd_poly_eval(std::span<const double> coeffs, double x) noexcept
    -> DoubleDouble;
[[nodiscard]] auto dd_poly_eval_scalar(std::span<const double> coeffs, double x) noexcept
    -> DoubleDouble;

// Which path the dispatched batched kernels are using on this host ("scalar" or a
// description of the SIMD backend), for diagnostics/tests.
[[nodiscard]] auto batched_backend() noexcept -> std::string_view;

}  // namespace nimblecas
