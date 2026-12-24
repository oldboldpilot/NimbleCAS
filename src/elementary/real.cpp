// Implementation of nimblecas.elementary: the real functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.elementary;

import std;
import nimblecas.core;
import nimblecas.big_elementary;
import :pairs;
import :tables;
import :kernels;
import :real_kernels;
import :dispatch;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::elementary {
namespace {

using namespace kernel;

// The correctly rounded value from more bits.
[[nodiscard]] auto more_bits(ElementaryFunction f, double x) -> double {
    // The cube root of a negative number is the real one here, and not the principal one.
    const double argument = f == F::cbrt ? size_of(x) : x;
    const double v = rounded_elementary(f, {argument, 0.0}).transform([](const RoundedValue& r) { return r.value.real(); }).value_or(kUndefined);
    return f == F::cbrt ? signed_as(v, x) : v;
}
template <ElementaryFunction f>
[[nodiscard, gnu::always_inline]] inline auto of(double x) -> double {
    if (!finite(x) || !Real<f>::defined(x)) [[unlikely]] {
        return finite(x) ? kUndefined : Real<f>::at_infinity(x);
    }
    // f(x) = x (1 + ..) with less than half a unit.
    if (Real<f>::kTiny > 0.0 && size_of(x) < Real<f>::kTiny) {
        return x;
    }
    if (!Real<f>::in_range(x)) [[unlikely]] {
        return Real<f>::beyond(x).or_else([x] { return std::optional<double>{more_bits(f, x)}; }).value_or(kUndefined);
    }
    return rounded<Real<f>>([x] { return more_bits(f, x); }, x);
}

}  // namespace

auto exp(double x) -> double { return of<F::exp>(x); }
auto expm1(double x) -> double { return of<F::expm1>(x); }
auto log(double x) -> double { return of<F::log>(x); }
auto log1p(double x) -> double { return of<F::log1p>(x); }
auto cbrt(double x) -> double { return of<F::cbrt>(x); }
auto sin(double x) -> double { return of<F::sin>(x); }
auto cos(double x) -> double { return of<F::cos>(x); }
auto tan(double x) -> double { return of<F::tan>(x); }
auto sinh(double x) -> double { return of<F::sinh>(x); }
auto cosh(double x) -> double { return of<F::cosh>(x); }
auto tanh(double x) -> double { return of<F::tanh>(x); }
auto asin(double x) -> double { return of<F::asin>(x); }
auto acos(double x) -> double { return of<F::acos>(x); }
auto atan(double x) -> double { return of<F::atan>(x); }
auto asinh(double x) -> double { return of<F::asinh>(x); }
auto acosh(double x) -> double { return of<F::acosh>(x); }
auto atanh(double x) -> double { return of<F::atanh>(x); }
// The period is taken off exactly, with the sign of x.
auto sin_pi(double x) -> double { return of<F::sin_pi>(size_of(x) < 0x1p50 ? x : std::fmod(x, 2.0)); }
auto cos_pi(double x) -> double { return of<F::cos_pi>(size_of(x) < 0x1p50 ? x : std::fmod(x, 2.0)); }

namespace {
struct Two {
    Decision<double> first;
    Decision<double> second;
};
struct BothCircular {
    template <Effort E>
    [[nodiscard, gnu::always_inline]] static auto at(double x) -> Two {
        const Circular<E, double> c = circular_of<E>(x);
        return {decision(part<E>(c.sin, 0.0, kPartError<E>)), decision(part<E>(c.cos, 0.0, kPartError<E>))};
    }
};
struct BothHyperbolic {
    template <Effort E>
    [[nodiscard, gnu::always_inline]] static auto at(double x) -> Two {
        const Hyperbolic<E, double> h = hyperbolic_of<E>(x);
        return {decision(part<E>(h.sinh, h.m - 1.0, kPartError<E>)), decision(part<E>(h.cosh, h.m - 1.0, kPartError<E>))};
    }
};
}  // namespace
auto sincos(double x) -> SineCosine {
    if (in_reach(x)) [[likely]] {
        const Two v = run<BothCircular, Effort::quick>(x);
        if (v.first.sure && v.second.sure) [[likely]] {
            return {v.first.value, v.second.value};
        }
    }
    return {sin(x), cos(x)};
}
auto sinhcosh(double x) -> HyperbolicPair {
    if (in_reach(x)) [[likely]] {
        const Two v = run<BothHyperbolic, Effort::quick>(x);
        if (v.first.sure && v.second.sure) [[likely]] {
            return {v.first.value, v.second.value};
        }
    }
    return {sinh(x), cosh(x)};
}

auto hypot(double x, double y) -> double {
    if (!finite(x) || !finite(y)) [[unlikely]] {
        return size_of(x) == kInfinite || size_of(y) == kInfinite ? kInfinite : kUndefined;
    }
    const double large = size_of(x) > size_of(y) ? size_of(x) : size_of(y);
    // With a power of two that brings the larger one near 1. What the smaller one loses is far below the bound.
    const double shift = large > 0x1p300 ? 600.0 : large < 0x1p-300 && large != 0.0 ? -700.0 : 0.0;
    const double scale = power_of_two(-shift);
    return rounded<Hypotenuse>([x, y] { return rounded_modulus({x, y}).transform([](const RoundedValue& r) { return r.value.real(); }).value_or(kUndefined); }, x * scale, y * scale, shift);
}
auto atan2(double y, double x) -> double {
    if (undefined(x) || undefined(y)) [[unlikely]] {
        return kUndefined;
    }
    // The angle of an infinite point is that of its corner.
    const bool far = !finite(x) || !finite(y);
    const double up = far ? signed_as(finite(y) ? 0.0 : 1.0, y) : y;
    const double along = far ? signed_as(finite(x) ? 0.0 : 1.0, x) : x;
    if (up == 0.0 && along == 0.0) {
        return negative(along) ? signed_as(0x1.921fb54442d18p+1, up) : up;
    }
    const auto more = [up, along] { return rounded_elementary(F::log, {along, up}).transform([](const RoundedValue& r) { return r.value.imag(); }).value_or(kUndefined); };
    return in_reach(up) && in_reach(along) ? rounded<AngleOf>(more, up, along) : more();
}

namespace {
// x^y where one of them is 0, infinite or NaN, in the cases of C99.
[[nodiscard]] auto power_at_the_ends(double x, double y, bool odd) -> double {
    if (y == 0.0 || x == 1.0) {
        return 1.0;
    }
    if (undefined(x) || undefined(y)) {
        return kUndefined;
    }
    if (!finite(y)) {
        const double size = size_of(x);
        return size == 1.0 ? 1.0 : (size > 1.0) == (y > 0.0) ? kInfinite : 0.0;
    }
    const bool grows = (x == 0.0) != (y > 0.0);
    return signed_as(grows ? kInfinite : 0.0, odd ? x : 1.0);
}
}  // namespace
auto pow(double x, double y) -> double {
    const bool ends = x == 0.0 || y == 0.0 || x == 1.0 || !finite(x) || !finite(y);
    double sign = 1.0;
    if (ends || x < 0.0) {
        const bool odd = finite(y) && size_of(std::fmod(y, 2.0)) == 1.0;
        if (ends) {
            return power_at_the_ends(x, y, odd);
        }
        if (std::trunc(y) != y) {
            return kUndefined;
        }
        sign = odd ? -1.0 : 1.0;
    }
    const double size = size_of(x);
    // A huge exponent gives an infinity or 0, and 2^70 does so too.
    const double exponent = within(y, -0x1p70, 0x1p70);
    const auto more = [size, exponent] { return rounded_power({size, 0.0}, {exponent, 0.0}).transform([](const RoundedValue& r) { return r.value.real(); }).value_or(kUndefined); };
    return sign * (size >= 0x1p-1000 && size <= 0x1p1000 ? rounded<Power>(more, size, exponent) : more());
}

}  // namespace nimblecas::elementary
