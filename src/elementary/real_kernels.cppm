// The real functions of nimblecas.elementary: for each a kernel, and the arguments for which its bound holds.
// @author Olumuyiwa Oluwasanmi

module nimblecas.elementary:real_kernels;

import std;
import nimblecas.big_elementary;
import :pairs;
import :tables;
import :kernels;
import :formulas;
import :dispatch;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::elementary::kernel {

inline constexpr double kRightAngle = 0x1.921fb54442d18p+0;

// What holds for most functions: all finite arguments are in the domain and in the range of the kernel, and infinite ones give NaN.
struct Usual {
    static constexpr double kTiny = 0.0;  // for |x| below it, f(x) rounds to x
    // The kernel for many arguments holds for kLeast <= x <= kMost with |x| >= max(kTiny, kSmallest).
    static constexpr double kLeast = -std::numeric_limits<double>::max();
    static constexpr double kMost = std::numeric_limits<double>::max();
    static constexpr double kSmallest = 0.0;
    [[nodiscard]] static auto defined(double) -> bool { return true; }
    [[nodiscard]] static auto in_range(double) -> bool { return true; }
    [[nodiscard]] static auto beyond(double) -> std::optional<double> { return std::nullopt; }  // the value outside the range, if it is known
    [[nodiscard]] static auto at_infinity(double x) -> double { return x - x; }
};
template <F f>
struct Real;

template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto bounded(T x) -> Pair<E, T> { return single<E>(within(x, -kMostGrowth, kMostGrowth)); }

template <>
struct Real<F::exp> : Usual {
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> {
        const Scaled<E, T> e = exponential(bounded<E>(x));
        return part<E>(e.v, e.m, kPartError<E>);
    }
    [[nodiscard]] static auto at_infinity(double x) -> double { return x < 0.0 ? 0.0 : x; }
};
template <>
struct Real<F::expm1> : Usual {
    static constexpr double kTiny = 0x1p-54;
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> {
        const Scaled<E, T> e = exponential_less_one(single<E>(within(x, -100.0, kMostGrowth)));
        return part<E>(e.v, e.m, kPartError<E>);
    }
    [[nodiscard]] static auto at_infinity(double x) -> double { return x < 0.0 ? -1.0 : x; }
};
template <>
struct Real<F::log> : Usual {
    static constexpr double kLeast = 0x1p-1000;
    static constexpr double kMost = 0x1p1000;
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> { return measured(logarithm(single<E>(x), T{})); }
    [[nodiscard]] static auto defined(double x) -> bool { return x >= 0.0; }
    [[nodiscard]] static auto in_range(double x) -> bool { return x >= 0x1p-1000 && x <= 0x1p1000; }
    [[nodiscard]] static auto beyond(double x) -> std::optional<double> { return x == 0.0 ? std::optional{-kInfinite} : std::nullopt; }
    [[nodiscard]] static auto at_infinity(double x) -> double { return x < 0.0 ? kUndefined : x; }
};
template <>
struct Real<F::log1p> : Usual {
    static constexpr double kLeast = -0x1.fffffffffffffp-1;
    static constexpr double kMost = 0x1p1000;
    static constexpr double kTiny = 0x1p-54;
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> { return measured(logarithm_of_one_and(single<E>(x))); }
    [[nodiscard]] static auto defined(double x) -> bool { return x >= -1.0; }
    [[nodiscard]] static auto in_range(double x) -> bool { return x > -1.0 && x <= 0x1p1000; }
    [[nodiscard]] static auto beyond(double x) -> std::optional<double> { return x == -1.0 ? std::optional{-kInfinite} : std::nullopt; }
    [[nodiscard]] static auto at_infinity(double x) -> double { return x < 0.0 ? kUndefined : x; }
};
template <>
struct Real<F::cbrt> : Usual {
    static constexpr double kLeast = -0x1p1000;
    static constexpr double kMost = 0x1p1000;
    static constexpr double kSmallest = 0x1p-1000;
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> {
        const Scaled<E, T> e = exponential(normal(logarithm(single<E>(size_of(x)), T{}) * constant<E, T>(kThird)));
        return part<E>(signed_as(e.v, x), e.m, kPartError<E>);
    }
    [[nodiscard]] static auto in_range(double x) -> bool { return size_of(x) >= 0x1p-1000 && size_of(x) <= 0x1p1000; }
    [[nodiscard]] static auto beyond(double x) -> std::optional<double> { return x == 0.0 ? std::optional{x} : std::nullopt; }
    [[nodiscard]] static auto at_infinity(double x) -> double { return x; }
};

template <>
struct Real<F::sin> : Usual {
    static constexpr double kTiny = 0x1p-27;
    static constexpr double kLeast = -0x1.fffffp+19;
    static constexpr double kMost = 0x1.fffffp+19;
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> { return part<E>(circular_of<E>(x).sin, T{}, kPartError<E>); }
};
template <>
struct Real<F::cos> : Usual {
    static constexpr double kLeast = -0x1.fffffp+19;
    static constexpr double kMost = 0x1.fffffp+19;
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> { return part<E>(circular_of<E>(x).cos, T{}, kPartError<E>); }
};
template <>
struct Real<F::tan> : Usual {
    static constexpr double kTiny = 0x1p-27;
    static constexpr double kLeast = -0x1.fffffp+19;
    static constexpr double kMost = 0x1.fffffp+19;
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> {
        const Circular<E, T> c = circular_of<E>(x);
        return part<E>(c.sin / c.cos, T{}, kPartError<E>);
    }
};
template <>
struct Real<F::sinh> : Usual {
    static constexpr double kTiny = 0x1p-27;
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> {
        const Hyperbolic<E, T> h = hyperbolic_of<E>(x);
        return part<E>(h.sinh, h.m - 1.0, kPartError<E>);
    }
    [[nodiscard]] static auto at_infinity(double x) -> double { return x; }
};
template <>
struct Real<F::cosh> : Usual {
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> {
        const Hyperbolic<E, T> h = hyperbolic_of<E>(x);
        return part<E>(h.cosh, h.m - 1.0, kPartError<E>);
    }
    [[nodiscard]] static auto at_infinity(double x) -> double { return size_of(x); }
};
template <>
struct Real<F::tanh> : Usual {
    static constexpr double kTiny = 0x1p-27;
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> {
        const Hyperbolic<E, T> h = hyperbolic_of<E>(x);
        return part<E>(h.sinh / h.cosh, T{}, kPartError<E>);
    }
    [[nodiscard]] static auto at_infinity(double x) -> double { return undefined(x) ? x : signed_as(1.0, x); }
};

// sqrt(1 - x^2)
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto other_leg(T x) -> Pair<E, T> {
    const T one = all_equal<T>(1.0);
    return root(sum<E>(one, -x) * sum<E>(one, x));
}
template <>
struct Real<F::asin> : Usual {
    static constexpr double kLeast = -1.0;
    static constexpr double kMost = 1.0;
    static constexpr double kTiny = 0x1p-27;
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> { return measured(angle(single<E>(x), other_leg<E>(x))); }
    [[nodiscard]] static auto defined(double x) -> bool { return size_of(x) <= 1.0; }
};
template <>
struct Real<F::acos> : Usual {
    static constexpr double kLeast = -1.0;
    static constexpr double kMost = 1.0;
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> { return measured(angle(other_leg<E>(x), single<E>(x))); }
    [[nodiscard]] static auto defined(double x) -> bool { return size_of(x) <= 1.0; }
};
template <>
struct Real<F::atan> : Usual {
    static constexpr double kLeast = -0x1p300;
    static constexpr double kMost = 0x1p300;
    static constexpr double kTiny = 0x1p-27;
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> { return measured(angle(single<E>(x), whole<E, T>(1.0))); }
    [[nodiscard]] static auto in_range(double x) -> bool { return size_of(x) <= 0x1p300; }
    [[nodiscard]] static auto beyond(double x) -> std::optional<double> { return signed_as(kRightAngle, x); }
    [[nodiscard]] static auto at_infinity(double x) -> double { return undefined(x) ? x : signed_as(kRightAngle, x); }
};
template <>
struct Real<F::asinh> : Usual {
    static constexpr double kLeast = -0x1p300;
    static constexpr double kMost = 0x1p300;
    static constexpr double kTiny = 0x1p-27;
    // log(x + sqrt(x^2 + 1)) = log(1 + x + x^2 / (1 + sqrt(x^2 + 1)))
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> {
        const T u = size_of(x);
        const T one = all_equal<T>(1.0);
        const Pair<E, T> square = product<E>(u, u);
        const Pair<E, T> t = square / (root(square + one) + one) + u;
        return measured(signed_as(logarithm_of_one_and(t), x));
    }
    [[nodiscard]] static auto in_range(double x) -> bool { return size_of(x) <= 0x1p300; }
    [[nodiscard]] static auto at_infinity(double x) -> double { return x; }
};
template <>
struct Real<F::acosh> : Usual {
    static constexpr double kLeast = 1.0;
    static constexpr double kMost = 0x1p300;
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> {
        const Pair<E, T> t = sum<E>(x, all_equal<T>(-1.0));
        return measured(logarithm_of_one_and(t + root(t * (t + all_equal<T>(2.0)))));
    }
    [[nodiscard]] static auto defined(double x) -> bool { return x >= 1.0; }
    [[nodiscard]] static auto in_range(double x) -> bool { return x <= 0x1p300; }
    [[nodiscard]] static auto at_infinity(double x) -> double { return x < 0.0 ? kUndefined : x; }
};
template <>
struct Real<F::atanh> : Usual {
    static constexpr double kLeast = -0x1.fffffffffffffp-1;
    static constexpr double kMost = 0x1.fffffffffffffp-1;
    static constexpr double kTiny = 0x1p-27;
    // log((1 + x) / (1 - x)) / 2 = log(1 + 2x / (1 - x)) / 2
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> {
        const T u = size_of(x);
        const Pair<E, T> t = single<E>(u + u) / sum<E>(all_equal<T>(1.0), -u);
        const Pair<E, T> log = logarithm_of_one_and(t);
        return {signed_as(log, x), all_equal<T>(-1.0), absolute_error<E>(log.h)};
    }
    [[nodiscard]] static auto defined(double x) -> bool { return size_of(x) <= 1.0; }
    [[nodiscard]] static auto in_range(double x) -> bool { return size_of(x) < 1.0; }
    [[nodiscard]] static auto beyond(double x) -> std::optional<double> { return signed_as(kInfinite, x); }
};

template <F f, Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto circular_of_multiple(T x) -> Pair<E, T> {
    const T turns = fused(x, all_equal<T>(0.5), all_equal<T>(kShift)) - kShift;
    const Circular<E, T> c = circular(turned_by_pi<E>(fused(turns, all_equal<T>(-2.0), x)));
    const Pair<E, T> v = f == F::sin_pi ? c.sin : c.cos;
    return choose(v.h == 0.0, single<E>(f == F::sin_pi ? signed_as(T{}, x) : T{}), v);
}
template <>
struct Real<F::sin_pi> : Usual {
    static constexpr double kLeast = -0x1p49;
    static constexpr double kMost = 0x1p49;
    static constexpr double kSmallest = 0x1p-300;
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> { return part<E>(circular_of_multiple<F::sin_pi, E>(x), T{}, kPartError<E>); }
    [[nodiscard]] static auto in_range(double x) -> bool { return x == 0.0 || size_of(x) >= 0x1p-300; }
};
template <>
struct Real<F::cos_pi> : Usual {
    static constexpr double kLeast = -0x1p49;
    static constexpr double kMost = 0x1p49;
    template <Effort E, class T>
    [[nodiscard, gnu::always_inline]] static auto at(T x) -> Part<E, T> { return part<E>(circular_of_multiple<F::cos_pi, E>(x), T{}, kPartError<E>); }
};

template <F f, class T>
[[nodiscard, gnu::always_inline]] inline auto fits(T x) { return x >= Real<f>::kLeast && x <= Real<f>::kMost && size_of(x) >= __builtin_fmax(Real<f>::kTiny, Real<f>::kSmallest); }

// --- Functions of two arguments ---------------------------------------------------

// sqrt(x^2 + y^2) 2^m for sizes between 2^-300 and 2^300, or 0.
struct Hypotenuse {
    template <Effort E>
    [[nodiscard, gnu::always_inline]] static auto at(double x, double y, double m) -> Part<E, double> { return part<E>(root(product<E>(x, x) + product<E>(y, y)), m, kPartError<E>); }
};
struct AngleOf {
    template <Effort E>
    [[nodiscard, gnu::always_inline]] static auto at(double y, double x) -> Part<E, double> { return measured(angle(single<E>(y), single<E>(x))); }
};
// x^y for x > 0.
struct Power {
    template <Effort E>
    [[nodiscard, gnu::always_inline]] static auto at(double x, double y) -> Part<E, double> {
        const Pair<E, double> log = logarithm(single<E>(x), 0.0);
        const Pair<E, double> exponent = normal(log * y);
        const auto beyond = size_of(exponent.h) > kMostGrowth;
        const Scaled<E, double> e = exponential(choose(beyond, bounded<E>(exponent.h), exponent));
        const double error = size_of(y) * absolute_error<E>(log.h);
        return {e.v, e.m, e.v.h * (kPartError<E> + (beyond ? 0.0 : error))};
    }
};

}  // namespace nimblecas::elementary::kernel
