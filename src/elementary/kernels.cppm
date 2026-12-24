// The real functions of nimblecas.elementary as sums of two doubles. The bounds next to them are for full effort.
// @author Olumuyiwa Oluwasanmi
//
// The arguments are reduced with tables, as in the functions of P. T. P. Tang and of CORE-MATH (A. Sibidanov, P. Zimmermann and
// others), so that the series are short; their first terms are computed as pairs and the others as doubles. The bounds are next
// to the functions. They hold for the arguments that the callers let through: 0, or a size between 2^-300 and 2^300.

module nimblecas.elementary:kernels;

import std;
import :pairs;
import :tables;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::elementary::kernel {

// v 2^m
template <Effort E, class T>
struct Scaled {
    Pair<E, T> v;
    T m;
};

// a + b for |a| >= |b|, or a = 0. The error is below 2^-105 |a|.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto larger_first(Pair<E, T> a, Pair<E, T> b) -> Pair<E, T> {
    const Pair<E, T> s = ordered_sum<E>(a.h, b.h);
    const T low = a.l + b.l;
    if constexpr (E == Effort::quick) {
        return {s.h, s.l + low};
    }
    return ordered_sum<E>(s.h, s.l + low);
}
// x^2 / 2
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto half_square(Pair<E, T> x) -> Pair<E, T> {
    const Pair<E, T> p = product<E>(x.h, x.h * 0.5);
    return ordered_sum<E>(p.h, fused(x.h, x.l, p.l));
}

// --- exp --------------------------------------------------------------------------

// x = (m + coarse / 64 + fine / 4096) ln 2 + r with |r| < 2^-13.5, for |x| < 2^13. The error of r is below 2^-98.
template <Effort E, class T>
struct Octaves {
    Pair<E, T> root;  // 2^(coarse / 64 + fine / 4096)
    Pair<E, T> r;
    T m;
};
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto fraction_of_octave(T shifted) -> Pair<E, T> {
    const Integers<T> k = bits_of(shifted);
    return pairs_at<E>(kRoots, (k >> 6) & 63) * pairs_at<E>(kFineRoots, k & 63);
}
template <class T>
[[nodiscard, gnu::always_inline]] inline auto whole_octaves(T shifted) -> T {
    const Integers<T> low = bits_of(shifted) & 4095;
    const T rest = from_bits<T>(low | 0x4330000000000000LL) - 0x1p52;
    return ((shifted - kShift) - rest) * 0x1p-12;
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto octaves(Pair<E, T> x) -> Octaves<E, T> {
    const T shifted = fused(x.h, all_equal<T>(kStepsPerLn2), all_equal<T>(kShift));
    const T k = shifted - kShift;
    const T high = fused(-k, all_equal<T>(kLn2Step[0]), x.h);  // exact
    const Pair<E, T> p = product<E>(k, all_equal<T>(kLn2Step[1]));
    const Pair<E, T> r = sum<E>(high, -p.h);
    const T low = x.l - p.l;
    return {fraction_of_octave<E>(shifted), ordered_sum<E>(r.h, r.l + low), whole_octaves(shifted)};
}
// The same with r as a double, whose error is relative.
template <class T>
struct Rest {
    T shifted;
    T r;
};
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto rest_of_octaves(Pair<E, T> x) -> Rest<T> {
    const T shifted = fused(x.h, all_equal<T>(kStepsPerLn2), all_equal<T>(kShift));
    const T k = shifted - kShift;
    const T high = fused(-k, all_equal<T>(kLn2Step[0]), x.h);  // exact
    return {shifted, fused(-k, all_equal<T>(kLn2Step[1]), high) + x.l};
}
// The odd and the even part of e^r - 1 for |r| < 2^-13.5: errors below 2^-95 |r| and 2^-95 r^2.
template <Effort E, class T>
struct Halves {
    Pair<E, T> odd;
    Pair<E, T> even;
};
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto exponential_series(Pair<E, T> r) -> Halves<E, T> {
    const Pair<E, T> half = half_square(r);
    const T square = r.h * r.h;
    const T cubic = r.h * square;
    const T odd = cubic * fused(square, all_equal<T>(1.0 / 120.0), all_equal<T>(1.0 / 6.0));
    const T even = square * square * fused(square, all_equal<T>(1.0 / 720.0), all_equal<T>(1.0 / 24.0));
    return {ordered_sum<E>(r.h, r.l + odd), ordered_sum<E>(half.h, half.l + even)};
}
// e^x for |x| < 2^13: a relative error below 2^-94.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto exponential(Pair<E, T> x) -> Scaled<E, T> {
    if constexpr (E == Effort::quick) {
        // e^r - 1 as a double: 2^-13.5 of the result, and an error of 2^-66.
        const Rest<T> o = rest_of_octaves(x);
        const Pair<E, T> root = fraction_of_octave<E>(o.shifted);
        const T series = fused(o.r, fused(o.r, all_equal<T>(1.0 / 24.0), all_equal<T>(1.0 / 6.0)), all_equal<T>(0.5));
        const T p = fused(series, o.r * o.r, o.r);
        return {{root.h, fused(root.h, p, root.l)}, whole_octaves(o.shifted)};
    }
    const Octaves<E, T> o = octaves(x);
    const Halves<E, T> s = exponential_series(o.r);
    return {larger_first(o.root, o.root * larger_first(s.odd, s.even)), o.m};
}
// e^x - 1: a relative error below 2^-90. The result is v 2^m.
// The first products as pairs and the rest as doubles.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto quick_exponential_less_one(Pair<E, T> x) -> Scaled<E, T> {
    const Octaves<E, T> o = octaves(x);
    const T one = power_of_two(within(-o.m, -1000.0, 1000.0));
    const Pair<E, T> gap = sum<E>(o.root.h, -one);
    const Pair<E, T> first = product<E>(o.root.h, o.r.h);
    const Pair<E, T> s = ordered_sum<E>(gap.h, first.h);
    const T square = o.r.h * o.r.h;
    // The result can be as small as r, so that a term counts that is 2^-74.
    const T series = square * fused(o.r.h, fused(o.r.h, fused(o.r.h, all_equal<T>(1.0 / 120.0), all_equal<T>(1.0 / 24.0)), all_equal<T>(1.0 / 6.0)), all_equal<T>(0.5));
    const T second = first.l + fused(o.root.h, o.r.l + series, o.root.l * o.r.h);
    const T rest = (s.l + (gap.l + o.root.l)) + second;
    return {{s.h, rest}, o.m};
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto exponential_less_one(Pair<E, T> x) -> Scaled<E, T> {
    if constexpr (E == Effort::quick) {
        return quick_exponential_less_one(x);
    }
    const Octaves<E, T> o = octaves(x);
    const Halves<E, T> s = exponential_series(o.r);
    const T one = power_of_two(within(-o.m, -1000.0, 1000.0));
    return {(o.root + -one) + o.root * larger_first(s.odd, s.even), o.m};
}

// 2 sinh(x) and 2 cosh(x) as v 2^m, for 0 <= x < 2^13: relative errors below 2^-92.
template <Effort E, class T>
struct Hyperbolic {
    Pair<E, T> sinh;
    Pair<E, T> cosh;
    T m;
};
// With the first term of sinh(r) as a pair and the others as doubles.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto quick_hyperbolic(Pair<E, T> x) -> Hyperbolic<E, T> {
    const Octaves<E, T> o = octaves(x);
    const T shifted = fused(x.h, all_equal<T>(kStepsPerLn2), all_equal<T>(kShift));
    const T opposite = kShift - (shifted - kShift);
    const T down = whole_octaves(opposite) - o.m;
    const Pair<E, T> small = times(fraction_of_octave<E>(opposite), power_of_two(within(down, -1000.0, 0.0)));
    const Pair<E, T> both = ordered_sum<E>(o.root.h, small.h);
    const Pair<E, T> between = ordered_sum<E>(o.root.h, -small.h);
    const T both_low = both.l + (o.root.l + small.l);
    const T between_low = between.l + (o.root.l - small.l);
    const T square = o.r.h * o.r.h;
    const T versine = square * fused(square, all_equal<T>(1.0 / 24.0), all_equal<T>(0.5));
    const T cubic = square * o.r.h * fused(square, all_equal<T>(1.0 / 120.0), all_equal<T>(1.0 / 6.0));
    const Pair<E, T> first = product<E>(both.h, o.r.h);
    const Pair<E, T> s = ordered_sum<E>(between.h, first.h);
    const T s_low = first.l + fused(both.h, o.r.l + cubic, both_low * o.r.h);
    const T s_rest = (s.l + between_low) + fused(between.h, versine, s_low);
    const T c_rest = both_low + fused(both.h, versine, between.h * (o.r.h + cubic));
    return {{s.h, s_rest}, {both.h, c_rest}, o.m};
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto hyperbolic(Pair<E, T> x) -> Hyperbolic<E, T> {
    if constexpr (E == Effort::quick) {
        return quick_hyperbolic(x);
    }
    const T shifted = fused(x.h, all_equal<T>(kStepsPerLn2), all_equal<T>(kShift));
    const T opposite = kShift - (shifted - kShift);
    const Octaves<E, T> o = octaves(x);
    const Halves<E, T> s = exponential_series(o.r);
    const T down = whole_octaves(opposite) - o.m;
    const Pair<E, T> small = times(fraction_of_octave<E>(opposite), power_of_two(within(down, -1000.0, 0.0)));
    const Pair<E, T> both = larger_first(o.root, small);
    const Pair<E, T> between = o.root + -small;
    return {(between + between * s.even) + both * s.odd, larger_first(larger_first(both, both * s.even), between * s.odd), o.m};
}

// --- sin and cos ------------------------------------------------------------------

template <Effort E, class T>
struct Circular {
    Pair<E, T> sin;
    Pair<E, T> cos;
};
// x = k pi / 256 + r with |r| < 2^-7.3; the low bits of `k` are those of the integer.
template <Effort E, class T>
struct Turned {
    Pair<E, T> r;
    Integers<T> k;
};
// For |x| < 2^20. The relative error of r is below 2^-81, because no such x is nearer than 2^-60 to a multiple of pi / 2.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto turned(Pair<E, T> x) -> Turned<E, T> {
    const T shifted = fused(x.h, all_equal<T>(kStepsPerPi), all_equal<T>(kShift));
    const T k = shifted - kShift;
    const T high = fused(-k, all_equal<T>(kPiStep[0]), x.h);  // exact
    const Pair<E, T> p = product<E>(k, all_equal<T>(kPiStep[1]));
    const Pair<E, T> r = sum<E>(high, -p.h);
    const T low = fused(-k, all_equal<T>(kPiStep[2]), -p.l) + x.l;
    return {ordered_sum<E>(r.h, r.l + low), bits_of(shifted)};
}
// The same for pi x with |x| <= 2: r is 0 when x is a multiple of 1/256.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto turned_by_pi(T x) -> Turned<E, T> {
    const T shifted = fused(x, all_equal<T>(256.0), all_equal<T>(kShift));
    const T rest = fused(shifted - kShift, all_equal<T>(-0x1p-8), x);  // exact
    return {constant<E, T>(kPi) * rest, bits_of(shifted)};
}
// For the others with one argument: x (2/pi) / 4 modulo 1 in 256 bits, after Payne and Hanek.
template <Effort E>
[[nodiscard]] inline auto turned_far(double x) -> Turned<E, double> {
    using Wide = unsigned _BitInt(128);
    const auto bits = std::bit_cast<std::uint64_t>(x);
    const std::uint64_t m = (bits & 0xF'FFFF'FFFF'FFFFULL) | 1ULL << 52U;
    const auto exponent = static_cast<int>(bits >> 52U & 0x7FFU) - 1075;
    // |x| = m 2^exponent. The bits of 2/pi above 2^-(exponent - 2) give whole turns.
    const int first = exponent - 2 + 64;
    const int word = first / 64;
    const int shift = first % 64;
    const auto whole_word = [](int i) { return kTwoOverPi[static_cast<std::size_t>(i)]; };
    const auto taken = [&](int i) { return static_cast<std::uint64_t>(((static_cast<Wide>(whole_word(i)) << 64U | whole_word(i + 1)) << static_cast<unsigned>(shift)) >> 64U); };
    const Wide p3 = static_cast<Wide>(m) * taken(word + 3);
    const Wide p2 = static_cast<Wide>(m) * taken(word + 2) + (p3 >> 64U);
    const Wide p1 = static_cast<Wide>(m) * taken(word + 1) + (p2 >> 64U);
    const std::uint64_t top = m * taken(word) + static_cast<std::uint64_t>(p1 >> 64U);
    const std::uint64_t k = (top + (1ULL << 54U)) >> 55U;
    const auto rest = static_cast<std::int64_t>(top - (k << 55U));
    const auto next = static_cast<std::uint64_t>(p1);
    // The rest in pieces that are exact as doubles, from the largest on.
    const Pair<E, double> a = ordered_sum<E>(static_cast<double>(rest >> 10) * 0x1p-54, static_cast<double>(rest & 1023) * 0x1p-64);
    const Pair<E, double> b = ordered_sum<E>(static_cast<double>(next >> 32U) * 0x1p-96, static_cast<double>(next & 0xFFFF'FFFFULL) * 0x1p-128);
    const Pair<E, double> c = {static_cast<double>(static_cast<std::uint64_t>(p2)) * 0x1p-192, 0.0};
    const Pair<E, double> r = times(constant<E, double>(kPi), 2.0) * ((a + b) + c);
    const auto turns = static_cast<std::int64_t>(k);
    return x < 0.0 ? Turned<E, double>{-r, -turns} : Turned<E, double>{r, turns};
}
// Relative errors below 2^-80, those of sin near its zeros too.
// k pi / 256 more, of which `v` has the steps below a quarter turn: a quarter turn makes (cos, -sin) of (sin, cos).
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto in_quadrant(Circular<E, T> v, Integers<T> k) -> Circular<E, T> {
    const Integers<T> quarter = k >> 7;
    const T sign_of_sin = from_bits<T>((quarter & 2) << 62);
    const T sign_of_cos = from_bits<T>(((quarter + 1) & 2) << 62);
    const auto odd = (quarter & 1) != 0;
    return {signed_as(choose(odd, v.cos, v.sin), sign_of_sin), signed_as(choose(odd, v.sin, v.cos), sign_of_cos)};
}
// The first products as pairs and the rest as doubles: a relative error below 2^-66.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto quick_circular(Turned<E, T> t) -> Circular<E, T> {
    const T r = t.r.h;
    const T square = r * r;
    const T versine = square * fused(square, fused(square, all_equal<T>(1.0 / 720.0), all_equal<T>(-1.0 / 24.0)), all_equal<T>(0.5));
    const T cubic = square * r * fused(square, fused(square, all_equal<T>(-1.0 / 5040.0), all_equal<T>(1.0 / 120.0)), all_equal<T>(-1.0 / 6.0));
    const T low = t.r.l + cubic;
    const Integers<T> j = t.k & 127;
    const Pair<E, T> s = pairs_at<E>(kSines, j);
    const Pair<E, T> c = pairs_at<E>(kSines, 128 - j);
    const Pair<E, T> up = product<E>(c.h, r);
    const Pair<E, T> down = product<E>(s.h, r);
    const Pair<E, T> sine = ordered_sum<E>(s.h, up.h);
    const Pair<E, T> cosine = ordered_sum<E>(c.h, -down.h);
    const T s_first = fused(c.h, low, c.l * r);
    const T c_first = fused(s.h, low, s.l * r);
    const T s_rest = (sine.l + (s.l + up.l)) + fused(-s.h, versine, s_first);
    const T c_rest = (cosine.l + (c.l - down.l)) - fused(c.h, versine, c_first);
    return in_quadrant(Circular<E, T>{{sine.h, s_rest}, {cosine.h, c_rest}}, t.k);
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto circular(Turned<E, T> t) -> Circular<E, T> {
    if constexpr (E == Effort::quick) {
        return quick_circular(t);
    }
    const Pair<E, T> half = half_square(t.r);
    const Pair<E, T> cubic = (half * t.r) * constant<E, T>(kThird);
    const T square = t.r.h * t.r.h;
    const T fourth = square * square;
    const T fifth = fourth * t.r.h * fused(square, fused(square, all_equal<T>(1.0 / 362880.0), all_equal<T>(-1.0 / 5040.0)), all_equal<T>(1.0 / 120.0));
    const T even = fourth * fused(square, fused(square, all_equal<T>(-1.0 / 40320.0), all_equal<T>(1.0 / 720.0)), all_equal<T>(-1.0 / 24.0));
    const Pair<E, T> first = larger_first(t.r, -cubic);
    const Pair<E, T> sine = ordered_sum<E>(first.h, first.l + fifth);     // sin r
    const Pair<E, T> versine = ordered_sum<E>(half.h, half.l + even);     // 1 - cos r
    const Integers<T> j = t.k & 127;
    const Pair<E, T> s = pairs_at<E>(kSines, j);
    const Pair<E, T> c = pairs_at<E>(kSines, 128 - j);
    const Pair<E, T> sin = (s - s * versine) + c * sine;
    const Pair<E, T> cos = (c - c * versine) - s * sine;
    return in_quadrant(Circular<E, T>{sin, cos}, t.k);
}

// --- log --------------------------------------------------------------------------

// log(1 + z) for |z| < 2^-7.9: a relative error below 2^-76.5, from the terms after the third.
// log(1 + z) - z as a double, for |z| < 2^-7.9: an error below 2^-54 z^2.
template <class T>
[[nodiscard, gnu::always_inline]] inline auto logarithm_tail(T z) -> T {
    T series = fused(z, all_equal<T>(-1.0 / 8.0), all_equal<T>(1.0 / 7.0));
    series = fused(series, z, all_equal<T>(-1.0 / 6.0));
    series = fused(series, z, all_equal<T>(1.0 / 5.0));
    series = fused(series, z, all_equal<T>(-1.0 / 4.0));
    series = fused(series, z, all_equal<T>(1.0 / 3.0));
    series = fused(series, z, all_equal<T>(-1.0 / 2.0));
    return series * (z * z);
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto logarithm_near_one(Pair<E, T> z) -> Pair<E, T> {
    if constexpr (E == Effort::quick) {
        return {z.h, z.l + logarithm_tail(z.h)};
    }
    const Pair<E, T> half = half_square(z);
    const Pair<E, T> cubic = (half * z) * times(constant<E, T>(kThird), all_equal<T>(2.0));
    const T square = z.h * z.h;
    const T fourth = square * square;
    T series = fused(z.h, all_equal<T>(1.0 / 11.0), all_equal<T>(-1.0 / 10.0));
    series = fused(series, z.h, all_equal<T>(1.0 / 9.0));
    series = fused(series, z.h, all_equal<T>(-1.0 / 8.0));
    series = fused(series, z.h, all_equal<T>(1.0 / 7.0));
    series = fused(series, z.h, all_equal<T>(-1.0 / 6.0));
    series = fused(series, z.h, all_equal<T>(1.0 / 5.0));
    series = fused(series, z.h, all_equal<T>(-1.0 / 4.0));
    const Pair<E, T> first = larger_first(larger_first(z, -half), cubic);
    return ordered_sum<E>(first.h, fused(series, fourth, first.l));
}
// log(x 2^n) for x between 2^-1000 and 2^1000: an absolute error below 2^-84 and a relative one below 2^-76.5.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto logarithm(Pair<E, T> argument, T n) -> Pair<E, T> {
    const Pair<E, T> x = normal(argument);
    const Integers<T> bits = bits_of(x.h);
    const Integers<T> i = (bits >> 44) & 255;
    const auto upper = i >= 106;  // the mantissa is above sqrt(2)
    const T exponent = from_bits<T>(((bits >> 52) & 2047) | 0x4330000000000000LL) - (0x1p52 + 1023.0);
    const T power = upper ? exponent + 1.0 : exponent;
    const Pair<E, T> m = times(x, power_of_two(-power));
    const T c = numbers_at(kReciprocals, i);
    const Pair<E, T> p = product<E>(c, m.h);
    const Pair<E, T> z = ordered_sum<E>(p.h - 1.0, fused(c, m.l, p.l));  // the difference is exact
    const T octave = power + n;
    if constexpr (E == Effort::quick) {
        const Pair<E, T> part = pairs_at<E>(kLogarithms, i);
        const Pair<E, T> octaves = product<E>(octave, all_equal<T>(kLn2[0]));
        const Pair<E, T> first = ordered_sum<E>(octaves.h, part.h);
        const Pair<E, T> second = ordered_sum<E>(first.h, z.h);
        const T low = first.l + (octaves.l + fused(octave, all_equal<T>(kLn2[1]), part.l));
        const T rest = (second.l + low) + (z.l + logarithm_tail(z.h));
        return {second.h, rest};
    }
    const Pair<E, T> base = constant<E, T>(kLn2) * octave + pairs_at<E>(kLogarithms, i);
    return base + logarithm_near_one(z);
}
// log(1 + t) for t > -1 + 2^-60: a relative error below 2^-76.5.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto logarithm_of_one_and(Pair<E, T> argument) -> Pair<E, T> {
    const Pair<E, T> t = normal(argument);
    const auto large = size_of(t.h) >= 0x1p-9;
    const Pair<E, T> far = logarithm(t + all_equal<T>(1.0), T{});
    return every(large) ? far : choose(large, far, logarithm_near_one(t));
}

// --- atan2 ------------------------------------------------------------------------

// atan(u) for |u| < 2^-6.9: a relative error below 2^-85.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto small_angle(Pair<E, T> u) -> Pair<E, T> {
    if constexpr (E == Effort::quick) {
        const T square = u.h * u.h;
        const T series = fused(square, fused(square, fused(square, all_equal<T>(1.0 / 9.0), all_equal<T>(-1.0 / 7.0)), all_equal<T>(1.0 / 5.0)), all_equal<T>(-1.0 / 3.0));
        return {u.h, fused(series, square * u.h, u.l)};
    }
    const Pair<E, T> cubic = (square(u) * u) * constant<E, T>(kThird);
    const T s = u.h * u.h;
    T series = fused(s, all_equal<T>(1.0 / 13.0), all_equal<T>(-1.0 / 11.0));
    series = fused(series, s, all_equal<T>(1.0 / 9.0));
    series = fused(series, s, all_equal<T>(-1.0 / 7.0));
    series = fused(series, s, all_equal<T>(1.0 / 5.0));
    const Pair<E, T> first = larger_first(u, -cubic);
    const T fifth = s * s * u.h;
    return ordered_sum<E>(first.h, fused(series, fifth, first.l));
}
// The angle whose size is `acute`, or that less than pi / 2, or the rest to pi of that, with the sign of `side`.
template <Effort E, class T, class M>
[[nodiscard, gnu::always_inline]] inline auto in_half_plane(Pair<E, T> acute, M steep, M left, T side) -> Pair<E, T> {
    const Pair<E, T> right = times(constant<E, T>(kPi), all_equal<T>(0.5));
    const Pair<E, T> upper = choose(steep, larger_first(right, -acute), acute);
    return signed_as(choose(left, larger_first(constant<E, T>(kPi), -upper), upper), side);
}
// The angle of (x, y), in (-pi, pi], with the signs of zeros as in C: a relative error below 2^-80.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto angle(Pair<E, T> y, Pair<E, T> x) -> Pair<E, T> {
    const Pair<E, T> up = magnitude(normal(y));
    const Pair<E, T> along = magnitude(normal(x));
    const auto steep = up.h > along.h;
    const Pair<E, T> small = choose(steep, along, up);
    const Pair<E, T> chosen = choose(steep, up, along);
    const Pair<E, T> large = choose(chosen.h == 0.0, whole<E, T>(1.0), chosen);
    const T shifted = fused(small.h / large.h, all_equal<T>(64.0), all_equal<T>(kShift));
    const T c = (shifted - kShift) * 0x1p-6;
    // atan(a / b) = atan(c) + atan((a - b c) / (b + a c))
    if constexpr (E == Effort::quick) {
        // The difference of the high parts is exact, since b c is 0 or near a.
        const Pair<E, T> p = product<E>(large.h, c);
        const T over = small.h - p.h;
        const T over_low = fused(-large.l, c, small.l - p.l);
        const T under = fused(small.h, c, large.h);
        const T under_low = fused(small.h, c, large.h - under) + fused(small.l, c, large.l);
        const T inverse = 1.0 / under;
        const T q = over * inverse;
        const T rest = fused(-q, under, over) + fused(-q, under_low, over_low);
        const Pair<E, T> steps = pairs_at<E>(kAngles, bits_of(shifted) & 127);
        const Pair<E, T> arc = small_angle(Pair<E, T>{q, rest * inverse});
        const Pair<E, T> first = ordered_sum<E>(steps.h, arc.h);
        return in_half_plane(Pair<E, T>{first.h, first.l + (steps.l + arc.l)}, steep, bits_of(x.h) < 0, y.h);
    }
    const Pair<E, T> u = (small - large * c) / (large + small * c);
    const Pair<E, T> acute = pairs_at<E>(kAngles, bits_of(shifted) & 127) + small_angle(u);
    return in_half_plane(acute, steep, bits_of(x.h) < 0, y.h);
}

// --- Sums of squares --------------------------------------------------------------

// The absolute error of x^2 + y^2 - c below, for sizes up to 2.
inline constexpr double kSquaresError = 0x1p-154;
// x^2 + y^2 - c, for 0 <= y <= x <= 2 and 0 <= c <= 2; all products are exact.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto squares_less(T x, T y, T c) -> Pair<E, T> {
    const Pair<E, T> a = product<E>(x, x);
    const Pair<E, T> b = product<E>(y, y);
    const Pair<E, T> first = sum<E>(a.h, -c);
    const Pair<E, T> second = sum<E>(first.h, b.h);
    const Pair<E, T> carried = sum<E>(first.l, second.l);
    const Pair<E, T> low = sum<E>(a.l, b.l);
    return (carried + second.h) + low;
}

// The absolute error of a logarithm or an angle, or of a product with one: relative while it is small.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto absolute_error(T v) -> T {
    const T size = size_of(v);
    if constexpr (E == Effort::quick) {
        const T near = size * 0x1p-60;
        return (near < 0x1p-67 ? near : all_equal<T>(0x1p-67)) + size * 0x1p-63;
    } else {
        const T near = size * 0x1p-76;
        return (near < 0x1p-83 ? near : all_equal<T>(0x1p-83)) + size * 0x1p-88;
    }
}

// --- Rounding ---------------------------------------------------------------------

// A part of a result: v 2^m with an absolute error of v below e.
template <Effort E, class T>
struct Part {
    Pair<E, T> v;
    T m;
    T e;
};
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto part(Pair<E, T> v, T m, double relative_error) -> Part<E, T> { return {v, m, size_of(v.h) * relative_error}; }

// The nearest double, and whether that is certain: both ends of the interval round to it, and it is a normal number or an
// infinity. A 0 without an error is an exact 0.
template <class T>
struct Decision {
    T value;
    decltype(T{} == T{}) sure;
};
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto decision(Part<E, T> p) -> Decision<T> {
    const T below = p.v.h + (p.v.l - p.e);
    const T above = p.v.h + (p.v.l + p.e);
    const T m = within(p.m, -2000.0, 2000.0);
    const T half = (fused(m, all_equal<T>(0.5), all_equal<T>(kShift))) - kShift;
    const T value = below * power_of_two(half) * power_of_two(m - half);
    const auto zero = p.v.h == 0.0 && p.v.l == 0.0 && p.e == 0.0;
    const auto sure = below == above && size_of(value) >= 0x1p-1022 && size_of(p.v.h) >= 0x1p-900;
    return {zero ? p.v.h : value, zero || sure};
}

// The same for one argument, with results of any size.
[[nodiscard]] inline auto settled(Part<Effort::full, double> p) -> std::optional<double> {
    const Decision<double> d = decision(p);
    if (d.sure) {
        return d.value;
    }
    const double size = size_of(p.v.h);
    if (!(size >= 0x1p-900 && size <= 0x1p900)) {
        return std::nullopt;
    }
    const double exponent = static_cast<double>(static_cast<std::int64_t>(bits_of(size) >> 52) - 1023) + p.m;
    if (exponent < -1076.0) {
        return signed_as(0.0, p.v.h);
    }
    if (exponent >= -1022.0) {
        return std::nullopt;
    }
    // A subnormal number is a multiple of 2^-1074: |v| < 2^52 `unit` is rounded to a multiple of `unit`, the last bit of `above`.
    const double unit = power_of_two(-1074.0 - p.m);
    const double above = unit * 0x1p52;
    const Pair<Effort::full, double> v = magnitude(p.v);
    const Pair<Effort::full, double> s = sum<Effort::full>(above, v.h);
    const double rest = s.l + v.l;
    const double error = p.e + unit * 0x1p-50;
    const double low = s.h + (rest - error);
    const double high = s.h + (rest + error);
    return low == high ? std::optional{signed_as((low - above) / unit * 0x1p-1074, p.v.h)} : std::nullopt;
}

}  // namespace nimblecas::elementary::kernel
