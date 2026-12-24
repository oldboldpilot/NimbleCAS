// The complex functions of nimblecas.elementary in terms of the real ones, without a difference of close numbers.
// @author Olumuyiwa Oluwasanmi
//
// Sources: W. Kahan, Branch Cuts for Complex Elementary Functions (1987), for the cuts and the signs of zeros; T. E. Hull,
// T. F. Fairgrieve and P. T. P. Tang (1994, 1997) for the logarithm and for the inverse circular functions. Because the real
// functions come as sums of two doubles, most of the special regions of these papers are not needed.

module nimblecas.elementary:formulas;

import std;
import nimblecas.big_elementary;
import :pairs;
import :tables;
import :kernels;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::elementary::kernel {

using F = ElementaryFunction;

// The relative error of a part that is a product and quotient of a few kernels, or a sum of such with one sign.
template <Effort E>
inline constexpr double kPartError = E == Effort::quick ? 0x1.8p-63 : 0x1p-76;
// Beyond this size of its exponent e^x is infinite or 0, with every factor that a double can be.
inline constexpr double kMostGrowth = 1500.0;

template <Effort E, class T>
struct Values {
    Part<E, T> re;
    Part<E, T> im;
};
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto values(Pair<E, T> re, Pair<E, T> im, T m_re, T m_im) -> Values<E, T> { return {part<E>(re, m_re, kPartError<E>), part<E>(im, m_im, kPartError<E>)}; }
// Logarithms and angles, whose errors are absolute.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto measured(Pair<E, T> v) -> Part<E, T> { return {v, T{}, absolute_error<E>(v.h)}; }
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto measured(Pair<E, T> re, Pair<E, T> im) -> Values<E, T> { return {measured(re), measured(im)}; }
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto single(T v) -> Pair<E, T> { return {v, T{}}; }

template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto circular_of(T x) -> Circular<E, T> {
    Turned<E, T> t = turned(single<E>(x));
    if constexpr (std::same_as<T, double>) {
        if (size_of(x) >= 0x1p20) {
            t = turned_far<E>(x);
        }
    }
    const Circular<E, T> c = circular(t);
    return {choose(x == 0.0, single<E>(x), c.sin), c.cos};
}
// 2 sinh(x) with its sign, 2 cosh(x), and the exponent.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto hyperbolic_of(Pair<E, T> x) -> Hyperbolic<E, T> {
    const Hyperbolic<E, T> h = hyperbolic(magnitude(x));
    return {signed_as(h.sinh, x.h), h.cosh, h.m};
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto hyperbolic_of(T x) -> Hyperbolic<E, T> { return hyperbolic_of<E>(single<E>(within(x, -kMostGrowth, kMostGrowth))); }

// --- exp, log and roots -----------------------------------------------------------

template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto exponential_at(T x, T y) -> Values<E, T> {
    const Scaled<E, T> e = exponential(single<E>(within(x, -kMostGrowth, kMostGrowth)));
    const Circular<E, T> c = circular_of<E>(y);
    return values(e.v * c.cos, e.v * c.sin, e.m, e.m);
}
// e^x cos y - 1 = (e^x - 1) cos y - 2 sin(y / 2)^2
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto exponential_less_one_at(T x, T y) -> Values<E, T> {
    // Below -100 the real part is -1 with less than 2^-140.
    const Pair<E, T> bounded = single<E>(within(x, -100.0, kMostGrowth));
    const Scaled<E, T> less = exponential_less_one(bounded);
    const Scaled<E, T> e = exponential(single<E>(within(x, -kMostGrowth, kMostGrowth)));
    const Circular<E, T> c = circular_of<E>(y);
    const Circular<E, T> half = circular_of<E>(y * 0.5);
    const Pair<E, T> first = choose(x == 0.0, bounded, less.v) * c.cos;
    const Pair<E, T> second = times(square(half.sin), power_of_two(within(1.0 - less.m, -1000.0, 1000.0)));
    const auto real = second.h == 0.0;
    const Pair<E, T> re = choose(real, first, first - second);
    const T error = (size_of(first.h) + second.h) * kPartError<E>;
    return {{re, less.m, error}, part<E>(e.v * c.sin, e.m, kPartError<E>)};
}
// log |z| with a bound of its error that is not only relative; infinite at 0.
template <Effort E, class T>
struct Bounded {
    Pair<E, T> v;
    T e;
};
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto log_modulus(T x, T y) -> Bounded<E, T> {
    const T a = size_of(x);
    const T b = size_of(y);
    const auto steep = b > a;
    const T large = steep ? b : a;
    const T small = steep ? a : b;
    if constexpr (E == Effort::quick) {
        // Away from |z| = 1 the logarithm of |z|^2 is good enough.
        const Pair<E, T> norm = larger_first(product<E>(large, large), product<E>(small, small));
        if (every(size_of(norm.h - 1.0) >= 0x1p-6)) [[likely]] {
            const Pair<E, T> log = times(logarithm(norm, T{}), all_equal<T>(0.5));
            return {log, norm.h == 0.0 ? all_equal<T>(std::numeric_limits<double>::infinity()) : absolute_error<E>(log.h)};
        }
    }
    // Near |z| = 1 by log(1 + t) with t = |z|^2 - 1.
    const auto near = large >= 0.5 && large <= 2.0;
    const Pair<E, T> t = squares_less<E>(large, small, near ? all_equal<T>(1.0) : T{});
    const Pair<E, T> whole_square = choose(near, t + all_equal<T>(1.0), t);
    const auto direct = !(near && size_of(t.h) < 0x1p-9);
    const Pair<E, T> far = logarithm(whole_square, T{});
    const Pair<E, T> twice = every(direct) ? far : choose(direct, far, logarithm_near_one(t));
    const Pair<E, T> log = times(twice, all_equal<T>(0.5));
    const T error = absolute_error<E>(log.h) + (near ? all_equal<T>(4.0 * kSquaresError) : T{});
    return {log, t.h == 0.0 ? all_equal<T>(std::numeric_limits<double>::infinity()) : error};
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto logarithm_at(T x, T y) -> Values<E, T> {
    const Bounded<E, T> log = log_modulus<E>(x, y);
    return {{log.v, T{}, log.e}, measured(angle(single<E>(y), single<E>(x)))};
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto logarithm_of_one_and_at(T x, T y) -> Values<E, T> {
    // t = |1 + z|^2 - 1 = 2x + x^2 + y^2, or |1 + z|^2 itself near the zero of that and far away.
    const Pair<E, T> shifted = sum<E>(all_equal<T>(1.0), x);
    const Pair<E, T> t = squares_less<E>(x, y, x * -2.0);
    const T scale = size_of(x) * 2.0 + (x * x + y * y);
    const auto near = scale <= 40.0 && t.h > -0.75;
    const Pair<E, T> whole_square = choose(near, t + all_equal<T>(1.0), square(shifted) + product<E>(y, y));
    const auto direct = !(near && size_of(t.h) < 0x1p-9);
    const Pair<E, T> far = logarithm(whole_square, T{});
    const Pair<E, T> twice = every(direct) ? far : choose(direct, far, logarithm_near_one(t));
    const Pair<E, T> log = times(twice, all_equal<T>(0.5));
    const auto zero = x == 0.0 && y == 0.0;
    const T error = absolute_error<E>(log.h) + (near ? scale * (4.0 * kSquaresError) : T{});
    const T bound = whole_square.h == 0.0 || t.h == 0.0 ? all_equal<T>(std::numeric_limits<double>::infinity()) : error;
    return {{choose(zero, single<E>(x), log), T{}, zero ? T{} : bound}, measured(angle(single<E>(y), shifted))};
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto square_root_at(T x, T y) -> Values<E, T> {
    const Pair<E, T> modulus = root(product<E>(x, x) + product<E>(y, y));
    const Pair<E, T> larger = root(times(modulus + size_of(x), all_equal<T>(0.5)));
    const Pair<E, T> smaller = times(single<E>(size_of(y)), all_equal<T>(0.5)) / larger;
    const auto left = x < 0.0;
    const auto zero = larger.h == 0.0;
    const Pair<E, T> im = signed_as(choose(left, larger, smaller), y);
    return values(choose(left, smaller, larger), choose(zero, single<E>(y), im), T{}, T{});
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto cube_root_at(T x, T y) -> Values<E, T> {
    const Pair<E, T> third = constant<E, T>(kThird);
    const Bounded<E, T> log = log_modulus<E>(x, y);
    const Scaled<E, T> size = exponential(log.v * third);
    const Circular<E, T> c = circular(turned(angle(single<E>(y), single<E>(x)) * third));
    Values<E, T> v = values(size.v * c.cos, size.v * c.sin, size.m, size.m);
    const auto real = y == 0.0 && x > 0.0;
    v.re.e = v.re.e + size_of(v.re.v.h) * log.e;
    v.im = {choose(real, single<E>(y), v.im.v), v.im.m, real ? T{} : v.im.e + size_of(v.im.v.h) * log.e};
    return v;
}

// --- Circular and hyperbolic functions --------------------------------------------

// The factors for the function of z, or of iz, whose parts are then exchanged.
template <Effort E, class T>
struct Factors {
    Circular<E, T> c;
    Hyperbolic<E, T> h;  // twice the values
};
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto factors(T circular_part, T other) -> Factors<E, T> { return {circular_of<E>(circular_part), hyperbolic_of<E>(other)}; }
// sin z = s ch + i c sh; sinh z = c sh + i s ch.
template <F f, Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto entire(Factors<E, T> p) -> Values<E, T> {
    const T m = p.h.m - 1.0;
    if constexpr (f == F::sin) {
        return values(p.c.sin * p.h.cosh, p.c.cos * p.h.sinh, m, m);
    } else if constexpr (f == F::cos) {
        return values(p.c.cos * p.h.cosh, -(p.c.sin * p.h.sinh), m, m);
    } else if constexpr (f == F::sinh) {
        return values(p.c.cos * p.h.sinh, p.c.sin * p.h.cosh, m, m);
    } else {
        return values(p.c.cos * p.h.cosh, p.c.sin * p.h.sinh, m, m);
    }
}
// The functions with a denominator cos^2 + sinh^2 or sin^2 + sinh^2, which is `under` 2^(2m - 2).
template <F f, Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto fraction(Factors<E, T> p) -> Values<E, T> {
    constexpr bool kSine = f == F::cot || f == F::csc || f == F::coth || f == F::csch;
    const T down = 2.0 - 2.0 * p.h.m;
    const T middle = 1.0 - p.h.m;
    const Pair<E, T> under = times(square(kSine ? p.c.sin : p.c.cos), power_of_two(within(down, -1000.0, 2.0))) + square(p.h.sinh);
    if constexpr (f == F::tan || f == F::cot || f == F::tanh || f == F::coth) {
        const Pair<E, T> first = p.c.sin * p.c.cos / under;
        const Pair<E, T> second = p.h.sinh * p.h.cosh / under;
        if constexpr (f == F::tan) {
            return values(first, second, down, T{});
        } else if constexpr (f == F::cot) {
            return values(first, -second, down, T{});
        } else if constexpr (f == F::tanh) {
            return values(second, first, T{}, down);
        } else {
            return values(second, -first, T{}, down);
        }
    } else if constexpr (f == F::sec) {
        return values(p.c.cos * p.h.cosh / under, p.c.sin * p.h.sinh / under, middle, middle);
    } else if constexpr (f == F::csc) {
        return values(p.c.sin * p.h.cosh / under, -(p.c.cos * p.h.sinh / under), middle, middle);
    } else if constexpr (f == F::sech) {
        return values(p.c.cos * p.h.cosh / under, -(p.c.sin * p.h.sinh / under), middle, middle);
    } else {
        return values(p.c.cos * p.h.sinh / under, -(p.c.sin * p.h.cosh / under), middle, middle);
    }
}
// For |x| < 2^50. The zeros are exact, with the signs that big_elementary has.
template <F f, Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto of_multiple(T x, T y) -> Values<E, T> {
    const T turns = fused(x, all_equal<T>(0.5), all_equal<T>(kShift)) - kShift;
    const Circular<E, T> c = circular(turned_by_pi<E>(fused(turns, all_equal<T>(-2.0), x)));
    const Pair<E, T> zero = single<E>(signed_as(T{}, x));
    const Circular<E, T> exact{choose(c.sin.h == 0.0, zero, c.sin), choose(c.cos.h == 0.0, Pair<E, T>{T{}, T{}}, c.cos)};
    const Factors<E, T> p{exact, hyperbolic_of<E>(constant<E, T>(kPi) * within(y, -kMostGrowth, kMostGrowth))};
    if constexpr (f == F::sin_pi) {
        return entire<F::sin, E>(p);
    } else {
        return entire<F::cos, E>(p);
    }
}

// --- Inverse functions ------------------------------------------------------------

// log(((1 + x)^2 + y^2) / ((1 - x)^2 + y^2)) / 4, which is the real part of atanh(z) and of acoth(z).
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto quarter_log_ratio(T x, T y) -> Pair<E, T> {
    const Pair<E, T> gap = sum<E>(all_equal<T>(1.0), -size_of(x));
    const Pair<E, T> under = square(gap) + product<E>(y, y);
    const Pair<E, T> ratio = single<E>(size_of(x) * 4.0) / under;
    return signed_as(times(logarithm_of_one_and(ratio), all_equal<T>(0.25)), x);
}
template <F f, Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto area_tangent(T x, T y) -> Values<E, T> {
    constexpr bool kCircular = f == F::atan || f == F::acot;
    constexpr bool kReciprocal = f == F::acoth || f == F::acot;
    const Pair<E, T> beyond = squares_less<E>(x, y, all_equal<T>(1.0));  // |z|^2 - 1
    const Pair<E, T> along = kReciprocal ? beyond : -beyond;
    const T half = all_equal<T>(0.5);
    if constexpr (kCircular) {
        const Pair<E, T> log = quarter_log_ratio<E>(y, x);
        return measured(times(angle(single<E>(x * 2.0), along), half), kReciprocal ? -log : log);
    } else {
        const T side = kReciprocal ? -y : y;
        return measured(quarter_log_ratio<E>(x, y), times(angle(single<E>(side * 2.0), along), half));
    }
}

// u + i v = |Re w| + i |Im w| with 1 + u and 1 - u, whose relative errors are small near the branch point too, and numbers with
// the signs of the parts of w. w is z or 1/z, with exchanged parts for the hyperbolic functions.
template <Effort E, class T>
struct Corner {
    Pair<E, T> u;
    Pair<E, T> v;
    Pair<E, T> above;
    Pair<E, T> below;
    T sign_u;
    T sign_v;
};
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto direct(T first, T second) -> Corner<E, T> {
    const T u = size_of(first);
    const T one = all_equal<T>(1.0);
    return {single<E>(u), single<E>(size_of(second)), sum<E>(one, u), sum<E>(one, -u), first, second};
}
// The parts of 1/z = (x - i y) / |z|^2, where `second` has the minus.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto reciprocal(T first, T second) -> Corner<E, T> {
    const T size = size_of(first);
    const Pair<E, T> norm = product<E>(first, first) + product<E>(second, second);
    return {single<E>(size) / norm, single<E>(size_of(second)) / norm, (norm + size) / norm, squares_less<E>(first, second, size) / norm, first, second};
}
// With A = (|w + 1| + |w - 1|) / 2: C = sqrt((A - u) (A + u)) for the angles atan2(u, C) and atan2(C, u), and
// log(A + sqrt(A^2 - 1)).
template <Effort E, class T>
struct Inverse {
    Pair<E, T> root;
    Pair<E, T> logarithm;
};
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto inverse_parts(const Corner<E, T>& w) -> Inverse<E, T> {
    const Pair<E, T> v2 = square(w.v);
    const Pair<E, T> far = root(square(w.above) + v2);
    const Pair<E, T> near = root(square(w.below) + v2);
    // (hypot(v, b) - b) / 2 for b = 1 + u, 1 - u and u - 1: a sum, or v^2 / (2 (hypot(v, b) + b)).
    const auto inside = w.below.h >= 0.0;
    const Pair<E, T> larger = near + magnitude(w.below);
    const auto corner = larger.h == 0.0;  // w = 1
    const Pair<E, T> small = choose(corner, Pair<E, T>{T{}, T{}}, v2 / choose(corner, whole<E, T>(1.0), larger));
    const Pair<E, T> outer = v2 / (far + w.above);
    const T half = all_equal<T>(0.5);
    const Pair<E, T> beyond_one = times(outer + choose(inside, small, larger), half);  // A - 1
    const Pair<E, T> beyond_u = times(outer + choose(inside, larger, small), half);    // A - u
    const Pair<E, T> upper = beyond_one + w.above;                                     // A + u
    return {root(beyond_u * upper), logarithm_of_one_and(beyond_one + root(beyond_one * (beyond_one + all_equal<T>(2.0))))};
}
template <F f, Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto inverse_at(T x, T y) -> Values<E, T> {
    constexpr bool kReciprocal = f == F::acsc || f == F::asec || f == F::acsch || f == F::asech;
    constexpr bool kExchanged = f == F::asinh || f == F::acsch;
    const T first = kExchanged ? y : x;
    const T second = kExchanged ? x : y;
    const Corner<E, T> w = kReciprocal ? reciprocal<E>(first, second) : direct<E>(first, second);
    const Inverse<E, T> p = inverse_parts(w);
    // The sign of Im z changes in 1/z.
    const T y_sign = kReciprocal ? -y : y;
    if constexpr (f == F::asin || f == F::acsc) {
        return measured(signed_as(angle(w.u, p.root), x), signed_as(p.logarithm, y_sign));
    } else if constexpr (f == F::asinh || f == F::acsch) {
        return measured(signed_as(p.logarithm, x), signed_as(angle(w.u, p.root), y_sign));
    } else if constexpr (f == F::acos || f == F::asec) {
        return measured(angle(p.root, signed_as(w.u, x)), signed_as(p.logarithm, -y_sign));
    } else {
        return measured(p.logarithm, signed_as(angle(p.root, signed_as(w.u, x)), y_sign));
    }
}

// --- By name ----------------------------------------------------------------------

template <F f, Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto evaluate(T x, T y) -> Values<E, T> {
    if constexpr (f == F::exp) {
        return exponential_at<E>(x, y);
    } else if constexpr (f == F::expm1) {
        return exponential_less_one_at<E>(x, y);
    } else if constexpr (f == F::log) {
        return logarithm_at<E>(x, y);
    } else if constexpr (f == F::log1p) {
        return logarithm_of_one_and_at<E>(x, y);
    } else if constexpr (f == F::sqrt) {
        return square_root_at<E>(x, y);
    } else if constexpr (f == F::cbrt) {
        return cube_root_at<E>(x, y);
    } else if constexpr (f == F::sin || f == F::cos) {
        return entire<f, E>(factors<E>(x, y));
    } else if constexpr (f == F::sinh || f == F::cosh) {
        return entire<f, E>(factors<E>(y, x));
    } else if constexpr (f == F::tan || f == F::cot || f == F::sec || f == F::csc) {
        return fraction<f, E>(factors<E>(x, y));
    } else if constexpr (f == F::tanh || f == F::coth || f == F::sech || f == F::csch) {
        return fraction<f, E>(factors<E>(y, x));
    } else if constexpr (f == F::sin_pi || f == F::cos_pi) {
        return of_multiple<f, E>(x, y);
    } else if constexpr (f == F::atan || f == F::acot || f == F::atanh || f == F::acoth) {
        return area_tangent<f, E>(x, y);
    } else {
        return inverse_at<f, E>(x, y);
    }
}
// Whether the bounds hold for v: it is 0 or neither tiny nor huge.
template <class T>
[[nodiscard, gnu::always_inline]] inline auto in_reach(T v) { return v == 0.0 || (size_of(v) >= 0x1p-300 && size_of(v) <= 0x1p300); }
// The same for a part of the argument of f. The parts of 1/z must have squares.
template <F f, class T>
[[nodiscard, gnu::always_inline]] inline auto in_reach_of(T v) {
    constexpr bool kReciprocal = f == F::acsc || f == F::asec || f == F::acsch || f == F::asech;
    constexpr double kHigh = kReciprocal ? 0x1p130 : 0x1p300;
    return v == 0.0 || (size_of(v) >= 1.0 / kHigh && size_of(v) <= kHigh);
}

}  // namespace nimblecas::elementary::kernel
