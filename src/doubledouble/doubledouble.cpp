// Implementation of nimblecas.doubledouble.
// @author Olumuyiwa Oluwasanmi

module nimblecas.doubledouble;

import std;
import nimblecas.core;
import nimblecas.simd;

namespace nimblecas {
namespace {

// True when the CPU has hardware FMA; selects the two_prod strategy (see two_prod).
#if !defined(__EMSCRIPTEN__) && (defined(__x86_64__) || defined(_M_X64))
const bool g_has_fma = (__builtin_cpu_supports("fma") != 0);
#elif defined(__ARM_FEATURE_FMA)
const bool g_has_fma = true;  // part of the AArch64 baseline
#else
const bool g_has_fma = false;
#endif

// The batched kernels vectorise only on the AVX2+FMA baseline (or better); AVX-512 hosts
// still run the 256-bit kernel to preserve the reproducible 4-lane layout. Plain-AVX and
// scalar hosts take the scalar reference. Detection is reused from nimblecas.simd.
[[nodiscard]] auto use_simd() noexcept -> bool {
    const auto isa = simd::active_isa();
    return isa == simd::Isa::avx2 || isa == simd::Isa::avx512;
}

// --- scalar error-free transforms ------------------------------------------

// Dekker's splitting TwoProduct (1971): the FMA-free product error. Veltkamp-splits each
// operand into two 26/27-bit halves whose sub-products are all exactly representable, so
// the assembled e equals a*b - fl(a*b) exactly. (Caveat: SPLIT*a overflows for |a| very
// near DBL_MAX; the FMA path is used on essentially all modern x86 and has no such split.)
[[nodiscard]] auto two_prod_dekker(double a, double b) noexcept -> DoubleDouble {
    constexpr double kSplit = 134217729.0;  // 2^27 + 1
    const double ca = kSplit * a;
    const double a_hi = ca - (ca - a);
    const double a_lo = a - a_hi;
    const double cb = kSplit * b;
    const double b_hi = cb - (cb - b);
    const double b_lo = b - b_hi;
    const double p = a * b;
    const double e = ((a_hi * b_hi - p) + a_hi * b_lo + a_lo * b_hi) + a_lo * b_lo;
    return {p, e};
}

// --- double-double core arithmetic (Hida/Li/Bailey algorithms) -------------
// These helpers are written so each scalar op has a lane-for-lane SIMD twin below with
// the IDENTICAL sequence of IEEE roundings — that is what makes the scalar and SIMD
// batched paths bit-for-bit equal. In particular every product is materialised into a
// named temporary before any following add, so an aggressive -ffp-contract cannot fuse a
// mul+add into an FMA in one path but not the other.

// dd + double.
[[nodiscard]] auto add_dd_d(DoubleDouble a, double b) noexcept -> DoubleDouble {
    const DoubleDouble s = two_sum(a.hi, b);
    const double s2 = s.lo + a.lo;
    return quick_two_sum(s.hi, s2);
}

// dd + dd (the accurate "ieee_add").
[[nodiscard]] auto add_dd_dd(DoubleDouble a, DoubleDouble b) noexcept -> DoubleDouble {
    const DoubleDouble s = two_sum(a.hi, b.hi);
    const DoubleDouble t = two_sum(a.lo, b.lo);
    const double s2 = s.lo + t.hi;
    const DoubleDouble s1 = quick_two_sum(s.hi, s2);
    const double s2b = s1.lo + t.lo;
    return quick_two_sum(s1.hi, s2b);
}

// dd - dd.
[[nodiscard]] auto sub_dd_dd(DoubleDouble a, DoubleDouble b) noexcept -> DoubleDouble {
    return add_dd_dd(a, b.negate());
}

// dd - double (used by the decimal-digit extraction in to_string).
[[nodiscard]] auto sub_dd_d(DoubleDouble a, double b) noexcept -> DoubleDouble {
    return add_dd_d(a, -b);
}

// dd * dd. The a.lo*b.lo cross term is below the ~106-bit resolution and dropped.
[[nodiscard]] auto mul_dd_dd(DoubleDouble a, DoubleDouble b) noexcept -> DoubleDouble {
    const DoubleDouble p = two_prod(a.hi, b.hi);
    const double t1 = a.hi * b.lo;
    const double t2 = a.lo * b.hi;
    const double cross = t1 + t2;
    const double p2 = p.lo + cross;
    return quick_two_sum(p.hi, p2);
}

// dd * double.
[[nodiscard]] auto mul_dd_d(DoubleDouble a, double b) noexcept -> DoubleDouble {
    const DoubleDouble p = two_prod(a.hi, b);
    const double t = a.lo * b;
    const double p2 = p.lo + t;
    return quick_two_sum(p.hi, p2);
}

// dd / dd, assuming b != 0 (the public divide() guards the zero case). Three long-division
// correction steps give a faithful ~106-bit quotient (Hida/Li/Bailey).
[[nodiscard]] auto div_dd_dd(DoubleDouble a, DoubleDouble b) noexcept -> DoubleDouble {
    const double q1 = a.hi / b.hi;
    DoubleDouble r = sub_dd_dd(a, mul_dd_d(b, q1));
    const double q2 = r.hi / b.hi;
    r = sub_dd_dd(r, mul_dd_d(b, q2));
    const double q3 = r.hi / b.hi;
    const DoubleDouble q = quick_two_sum(q1, q2);
    return add_dd_d(q, q3);
}

// Combine the four reduction lanes in a fixed order (shared by the scalar and SIMD paths
// so the horizontal step is also bit-identical).
[[nodiscard]] auto combine4(const std::array<DoubleDouble, 4>& lane) noexcept -> DoubleDouble {
    const DoubleDouble t01 = add_dd_dd(lane[0], lane[1]);
    const DoubleDouble t23 = add_dd_dd(lane[2], lane[3]);
    return add_dd_dd(t01, t23);
}

// --- vector (256-bit, 4-lane) error-free transforms ------------------------
// One Doubles4 holds four lanes of hi (or lo). Each helper mirrors its scalar twin above
// op-for-op, so lane j of the vector result equals the scalar result on lane j's data
// bit-for-bit. Compiled at the AVX2+FMA baseline (like nimblecas.simd's AVX2 kernels), so
// no per-function target attribute is needed; two_prod_v relies on a fused multiply-add.
#if !defined(__EMSCRIPTEN__) && (defined(__x86_64__) || defined(_M_X64))
using Doubles4 = double __attribute__((vector_size(32)));

struct V2 {
    Doubles4 hi{};
    Doubles4 lo{};
};

[[nodiscard]] auto two_sum_v(Doubles4 a, Doubles4 b) noexcept -> V2 {
    const Doubles4 s = a + b;
    const Doubles4 bb = s - a;
    return {s, (a - (s - bb)) + (b - bb)};
}

[[nodiscard]] auto quick_two_sum_v(Doubles4 a, Doubles4 b) noexcept -> V2 {
    const Doubles4 s = a + b;
    return {s, b - (s - a)};
}

[[nodiscard]] auto two_prod_v(Doubles4 a, Doubles4 b) noexcept -> V2 {
    const Doubles4 p = a * b;
    return {p, __builtin_elementwise_fma(a, b, -p)};  // as std::fma(a, b, -p)
}

[[nodiscard]] auto add_dd_d_v(V2 a, Doubles4 b) noexcept -> V2 {
    const V2 s = two_sum_v(a.hi, b);
    return quick_two_sum_v(s.hi, s.lo + a.lo);
}

[[nodiscard]] auto add_dd_dd_v(V2 a, V2 b) noexcept -> V2 {
    const V2 s = two_sum_v(a.hi, b.hi);
    const V2 t = two_sum_v(a.lo, b.lo);
    const V2 s1 = quick_two_sum_v(s.hi, s.lo + t.hi);
    return quick_two_sum_v(s1.hi, s1.lo + t.lo);
}

[[nodiscard]] auto mul_dd_dd_v(V2 a, V2 b) noexcept -> V2 {
    const V2 p = two_prod_v(a.hi, b.hi);
    // In two statements: a product and a sum in one expression may be fused, which the scalar twin
    // does not do.
    const Doubles4 first = a.hi * b.lo;
    const Doubles4 second = a.lo * b.hi;
    return quick_two_sum_v(p.hi, p.lo + (first + second));
}
#endif

// --- batched kernels: scalar reference + SIMD twin -------------------------
// Canonical 4-lane layout (LANES == 4): element i accrues into lane (i % 4) across blocks
// of 4, lanes are combined in the fixed combine4 order, then the ragged tail is folded in
// sequentially. Both paths implement exactly this, so they agree bit-for-bit and the
// result is independent of which host runs it.
constexpr std::size_t kLanes = 4;

#if !defined(__EMSCRIPTEN__) && (defined(__x86_64__) || defined(_M_X64))
// Unaligned load of the four doubles that start at s[i].
[[nodiscard]] inline auto load4(std::span<const double> s, std::size_t i) noexcept -> Doubles4 {
    std::array<double, kLanes> lanes;
    std::ranges::copy(s.subspan(i).first<kLanes>(), lanes.begin());
    return __builtin_bit_cast(Doubles4, lanes);
}

// The four (hi, lo) lanes of an accumulator as values.
[[nodiscard]] inline auto lanes_of(const V2& v) noexcept -> std::array<DoubleDouble, kLanes> {
    const auto hi = __builtin_bit_cast(std::array<double, kLanes>, v.hi);
    const auto lo = __builtin_bit_cast(std::array<double, kLanes>, v.lo);
    return {{{hi[0], lo[0]}, {hi[1], lo[1]}, {hi[2], lo[2]}, {hi[3], lo[3]}}};
}
#endif

[[nodiscard]] auto dd_sum_scalar_impl(std::span<const double> x) noexcept -> DoubleDouble {
    const std::size_t n = x.size();
    std::array<DoubleDouble, kLanes> lane{};
    std::size_t i = 0;
    for (; i + kLanes <= n; i += kLanes) {
        const auto block = x.subspan(i, kLanes);
        for (std::size_t r = 0; r < kLanes; ++r) {
            lane[r] = add_dd_d(lane[r], block[r]);
        }
    }
    DoubleDouble acc = combine4(lane);
    for (; i < n; ++i) {
        acc = add_dd_d(acc, x[i]);
    }
    return acc;
}

#if !defined(__EMSCRIPTEN__) && (defined(__x86_64__) || defined(_M_X64))
[[nodiscard]] auto dd_sum_simd_impl(std::span<const double> x) noexcept -> DoubleDouble {
    const std::size_t n = x.size();
    V2 acc;
    std::size_t i = 0;
    for (; i + kLanes <= n; i += kLanes) {
        acc = add_dd_d_v(acc, load4(x, i));
    }
    DoubleDouble acc_s = combine4(lanes_of(acc));
    for (; i < n; ++i) {
        acc_s = add_dd_d(acc_s, x[i]);
    }
    return acc_s;
}
#else
[[nodiscard]] auto dd_sum_simd_impl(std::span<const double> x) noexcept -> DoubleDouble {
    return dd_sum_scalar_impl(x);
}
#endif

[[nodiscard]] auto dd_dot_scalar_impl(std::span<const double> a, std::span<const double> b) noexcept
    -> DoubleDouble {
    const std::size_t n = a.size();
    std::array<DoubleDouble, kLanes> lane{};
    std::size_t i = 0;
    for (; i + kLanes <= n; i += kLanes) {
        const auto block_a = a.subspan(i, kLanes);
        const auto block_b = b.subspan(i, kLanes);
        for (std::size_t r = 0; r < kLanes; ++r) {
            const DoubleDouble p = two_prod(block_a[r], block_b[r]);
            lane[r] = add_dd_dd(lane[r], p);
        }
    }
    DoubleDouble acc = combine4(lane);
    for (; i < n; ++i) {
        acc = add_dd_dd(acc, two_prod(a[i], b[i]));
    }
    return acc;
}

#if !defined(__EMSCRIPTEN__) && (defined(__x86_64__) || defined(_M_X64))
[[nodiscard]] auto dd_dot_simd_impl(std::span<const double> a, std::span<const double> b) noexcept
    -> DoubleDouble {
    const std::size_t n = a.size();
    V2 acc;
    std::size_t i = 0;
    for (; i + kLanes <= n; i += kLanes) {
        const V2 p = two_prod_v(load4(a, i), load4(b, i));
        acc = add_dd_dd_v(acc, p);
    }
    DoubleDouble acc_s = combine4(lanes_of(acc));
    for (; i < n; ++i) {
        acc_s = add_dd_dd(acc_s, two_prod(a[i], b[i]));
    }
    return acc_s;
}
#else
[[nodiscard]] auto dd_dot_simd_impl(std::span<const double> a, std::span<const double> b) noexcept
    -> DoubleDouble {
    return dd_dot_scalar_impl(a, b);
}
#endif

// Horizontal recombine of the four strided sub-Horners: P = ((L3*x + L2)*x + L1)*x + L0.
[[nodiscard]] auto poly_combine(const std::array<DoubleDouble, 4>& lane, double x) noexcept -> DoubleDouble {
    DoubleDouble r = lane[3];
    r = add_dd_dd(mul_dd_d(r, x), lane[2]);
    r = add_dd_dd(mul_dd_d(r, x), lane[1]);
    r = add_dd_dd(mul_dd_d(r, x), lane[0]);
    return r;
}

[[nodiscard]] auto dd_poly_scalar_impl(std::span<const double> c, double x) noexcept -> DoubleDouble {
    const std::size_t n = c.size();
    if (n == 0) {
        return {0.0, 0.0};
    }
    const DoubleDouble x2 = two_prod(x, x);      // x^2 (exact)
    const DoubleDouble y = mul_dd_dd(x2, x2);    // y = x^4 = x^kLanes
    std::array<DoubleDouble, kLanes> lane{};
    const std::ptrdiff_t blocks = static_cast<std::ptrdiff_t>((n + kLanes - 1) / kLanes);
    for (std::ptrdiff_t k = blocks - 1; k >= 0; --k) {
        for (std::size_t r = 0; r < kLanes; ++r) {
            const std::size_t idx = static_cast<std::size_t>(k) * kLanes + r;
            const double cc = (idx < n) ? c[idx] : 0.0;  // zero-pad the top block
            lane[r] = add_dd_d(mul_dd_dd(lane[r], y), cc);
        }
    }
    return poly_combine(lane, x);
}

#if !defined(__EMSCRIPTEN__) && (defined(__x86_64__) || defined(_M_X64))
[[nodiscard]] auto dd_poly_simd_impl(std::span<const double> c, double x) noexcept -> DoubleDouble {
    const std::size_t n = c.size();
    if (n == 0) {
        return {0.0, 0.0};
    }
    const DoubleDouble x2 = two_prod(x, x);
    const DoubleDouble y = mul_dd_dd(x2, x2);
    const V2 yv{y.hi - Doubles4{}, y.lo - Doubles4{}};
    V2 acc;

    const std::ptrdiff_t blocks = static_cast<std::ptrdiff_t>((n + kLanes - 1) / kLanes);
    std::ptrdiff_t k = blocks - 1;
    const std::size_t rem = n % kLanes;
    if (rem != 0) {
        // Top block is partial: build it with explicit zero-padding rather than reading
        // past the array, then run the same fused step as a full block.
        std::array<double, kLanes> blk{};
        for (std::size_t r = 0; r < kLanes; ++r) {
            const std::size_t idx = static_cast<std::size_t>(k) * kLanes + r;
            blk[r] = (idx < n) ? c[idx] : 0.0;
        }
        acc = add_dd_d_v(mul_dd_dd_v(acc, yv), load4(blk, 0));
        --k;
    }
    for (; k >= 0; --k) {
        const Doubles4 bvec = load4(c, static_cast<std::size_t>(k) * kLanes);
        acc = add_dd_d_v(mul_dd_dd_v(acc, yv), bvec);
    }

    return poly_combine(lanes_of(acc), x);
}
#else
[[nodiscard]] auto dd_poly_simd_impl(std::span<const double> c, double x) noexcept -> DoubleDouble {
    return dd_poly_scalar_impl(c, x);
}
#endif

// --- decimal string helpers ------------------------------------------------

// 10^n as a double-double (binary exponentiation; negative powers via one exact-ish
// reciprocal). Used to scale a value into [1, 10) for digit extraction in to_string.
[[nodiscard]] auto pow10_dd(int n) noexcept -> DoubleDouble {
    const bool neg = n < 0;
    unsigned m = neg ? static_cast<unsigned>(-static_cast<long>(n)) : static_cast<unsigned>(n);
    DoubleDouble result = DoubleDouble::from_double(1.0);
    DoubleDouble base = DoubleDouble::from_double(10.0);
    while (m > 0) {
        if ((m & 1u) != 0u) {
            result = mul_dd_dd(result, base);
        }
        m >>= 1U;
        if (m > 0) {
            base = mul_dd_dd(base, base);
        }
    }
    if (neg) {
        result = div_dd_dd(DoubleDouble::from_double(1.0), result);  // result != 0
    }
    return result;
}

}  // namespace

// --- exported error-free transforms ----------------------------------------

auto two_sum(double a, double b) noexcept -> DoubleDouble {
    const double s = a + b;
    const double bb = s - a;
    const double e = (a - (s - bb)) + (b - bb);
    return {s, e};
}

auto quick_two_sum(double a, double b) noexcept -> DoubleDouble {
    const double s = a + b;
    const double e = b - (s - a);
    return {s, e};
}

auto two_prod(double a, double b) noexcept -> DoubleDouble {
    const double p = a * b;
    if (g_has_fma) {
        return {p, std::fma(a, b, -p)};  // correctly-rounded fused product error
    }
    return two_prod_dekker(a, b);  // identical exact error, no software std::fma
}

// --- DoubleDouble field operations -----------------------------------------

auto DoubleDouble::add(const DoubleDouble& o) const noexcept -> DoubleDouble {
    return add_dd_dd(*this, o);
}

auto DoubleDouble::subtract(const DoubleDouble& o) const noexcept -> DoubleDouble {
    return sub_dd_dd(*this, o);
}

auto DoubleDouble::multiply(const DoubleDouble& o) const noexcept -> DoubleDouble {
    return mul_dd_dd(*this, o);
}

auto DoubleDouble::divide(const DoubleDouble& o) const -> Result<DoubleDouble> {
    if (o.is_zero()) {
        return make_error<DoubleDouble>(MathError::division_by_zero);
    }
    if (!std::isfinite(hi) || !std::isfinite(lo) || !std::isfinite(o.hi) || !std::isfinite(o.lo)) {
        return make_error<DoubleDouble>(MathError::domain_error);
    }
    const DoubleDouble q = div_dd_dd(*this, o);
    if (!std::isfinite(q.hi) || !std::isfinite(q.lo)) {
        return make_error<DoubleDouble>(MathError::overflow);
    }
    return q;
}

auto DoubleDouble::sqrt() const -> Result<DoubleDouble> {
    // Negative (sign fixed by hi, or by lo when hi is +0): the real square root is
    // undefined — that belongs to the complex layer, not here.
    if (!std::isfinite(hi) || !std::isfinite(lo) || hi < 0.0 || (hi == 0.0 && lo < 0.0)) {
        return make_error<DoubleDouble>(MathError::domain_error);
    }
    if (hi == 0.0) {
        return DoubleDouble{0.0, 0.0};  // lo == 0 here by the invariant
    }
    // Taken near 1 and scaled back, by an even power of two so that both are exact: the square
    // of the approximate root of the largest double is no double.
    int exponent = 0;
    static_cast<void>(std::frexp(hi, &exponent));
    const int half = exponent / 2;
    const DoubleDouble v{std::ldexp(hi, -2 * half), std::ldexp(lo, -2 * half)};
    // One Newton step on 1/sqrt in double-double (Hida/Li/Bailey): with x ~ 1/sqrt(a) and
    // ax ~ sqrt(a), the correction (a - ax^2) * (x/2) lifts the result to ~106 bits.
    const double x = 1.0 / std::sqrt(v.hi);
    const double ax = v.hi * x;
    const DoubleDouble axsq = two_prod(ax, ax);
    const DoubleDouble diff = sub_dd_dd(v, axsq);
    const double corr = diff.hi * (x * 0.5);
    const DoubleDouble root = two_sum(ax, corr);
    return DoubleDouble{std::ldexp(root.hi, half), std::ldexp(root.lo, half)};
}

auto DoubleDouble::to_string(int precision) const -> std::string {
    if (!std::isfinite(hi)) {
        if (std::isnan(hi)) {
            return "nan";
        }
        return hi < 0.0 ? "-inf" : "inf";
    }
    if (is_zero()) {
        return "0";
    }
    precision = std::clamp(precision, 1, 100);
    const bool neg = (hi < 0.0) || (hi == 0.0 && lo < 0.0);
    const DoubleDouble a = neg ? negate() : *this;  // work with |value|

    // Bring |value| into [1, 10): mantissa = a * 10^(-e), e = floor(log10 a).
    int e = static_cast<int>(std::floor(std::log10(a.hi)));
    // In two halves: 10^324, which the smallest doubles need, is itself no double.
    const auto scaled = [&a](int by) {
        return mul_dd_dd(mul_dd_dd(a, pow10_dd(by / 2)), pow10_dd(by - by / 2));
    };
    DoubleDouble m = scaled(-e);
    // The low part decides when the high part stands exactly on 1 or 10.
    if (m.hi > 10.0 || (m.hi == 10.0 && m.lo >= 0.0)) {
        e += 1;
        m = scaled(-e);
    } else if (m.hi < 1.0 || (m.hi == 1.0 && m.lo < 0.0)) {
        e -= 1;
        m = scaled(-e);
    }

    // Extract precision+1 digits (the extra one drives round-to-nearest of the last kept).
    std::vector<int> d(static_cast<std::size_t>(precision) + 1, 0);
    DoubleDouble r = m;
    for (std::size_t i = 0; i <= static_cast<std::size_t>(precision); ++i) {
        int dig = static_cast<int>(std::floor(r.hi));
        if (r.hi == std::floor(r.hi) && r.lo < 0.0) {
            --dig;  // just below a whole number
        }
        dig = std::clamp(dig, 0, 9);
        d[i] = dig;
        r = mul_dd_d(sub_dd_d(r, static_cast<double>(dig)), 10.0);
    }
    if (d[static_cast<std::size_t>(precision)] >= 5) {  // round up, propagating carry
        std::ptrdiff_t i = precision - 1;
        for (; i >= 0; --i) {
            if (++d[static_cast<std::size_t>(i)] < 10) {
                break;
            }
            d[static_cast<std::size_t>(i)] = 0;
        }
        if (i < 0) {  // carry rippled past the leading digit: 9.99.. -> 10.0.., shift
            for (std::ptrdiff_t j = precision - 1; j > 0; --j) {
                d[static_cast<std::size_t>(j)] = d[static_cast<std::size_t>(j) - 1];
            }
            d[0] = 1;
            e += 1;
        }
    }

    std::string out;
    if (neg) {
        out.push_back('-');
    }
    out.push_back(static_cast<char>('0' + d[0]));
    out.push_back('.');
    for (int i = 1; i < precision; ++i) {
        out.push_back(static_cast<char>('0' + d[static_cast<std::size_t>(i)]));
    }
    out.push_back('e');
    out.push_back(e >= 0 ? '+' : '-');
    out += std::format("{:02}", e < 0 ? -e : e);
    return out;
}

// --- exported batched kernels ----------------------------------------------

auto dd_sum_scalar(std::span<const double> x) noexcept -> DoubleDouble {
    return dd_sum_scalar_impl(x);
}

auto dd_sum(std::span<const double> x) noexcept -> DoubleDouble {
    return use_simd() ? dd_sum_simd_impl(x) : dd_sum_scalar_impl(x);
}

auto dd_dot_scalar(std::span<const double> a, std::span<const double> b) noexcept
    -> DoubleDouble {
    const std::size_t n = std::min(a.size(), b.size());
    return dd_dot_scalar_impl(a.first(n), b.first(n));
}

auto dd_dot(std::span<const double> a, std::span<const double> b) noexcept -> DoubleDouble {
    const std::size_t n = std::min(a.size(), b.size());
    return use_simd() ? dd_dot_simd_impl(a.first(n), b.first(n))
                      : dd_dot_scalar_impl(a.first(n), b.first(n));
}

auto dd_poly_eval_scalar(std::span<const double> coeffs, double x) noexcept -> DoubleDouble {
    return dd_poly_scalar_impl(coeffs, x);
}

auto dd_poly_eval(std::span<const double> coeffs, double x) noexcept -> DoubleDouble {
    return use_simd() ? dd_poly_simd_impl(coeffs, x) : dd_poly_scalar_impl(coeffs, x);
}

auto batched_backend() noexcept -> std::string_view {
    return use_simd() ? "simd(256-bit AVX2+FMA, 4-lane)" : "scalar";
}

}  // namespace nimblecas
