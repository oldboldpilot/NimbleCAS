// Implementation of nimblecas.elementary: the complex functions, with infinities, poles and results that need more bits.
// @author Olumuyiwa Oluwasanmi

module nimblecas.elementary;

import std;
import nimblecas.core;
import nimblecas.big_elementary;
import :pairs;
import :tables;
import :kernels;
import :formulas;
import :dispatch;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::elementary {
namespace {

using namespace kernel;

constexpr double kTurn = 0x1.921fb54442d18p+1;  // pi

// --- Infinite and undefined arguments: C99, Annex G ---------------------------------

// v times an infinity, where an exact 0 stays 0.
[[nodiscard]] auto endless(double v) -> double { return v == 0.0 ? v : v * kInfinite; }

// sinh(x + i y) and cosh(x + i y) from s = sin y and c = cos y, which are NaN for infinite y.
[[nodiscard]] auto sinh_at_infinity(double x, double s, double c) -> Complex {
    if (finite(x)) {
        return {x == 0.0 ? x : kUndefined, kUndefined};
    }
    if (undefined(x)) {
        return {x, s == 0.0 ? s : kUndefined};
    }
    return {undefined(c) ? x : signed_as(1.0, x) * endless(c), endless(s)};
}
[[nodiscard]] auto cosh_at_infinity(double x, double s, double c) -> Complex {
    const double zero = signed_as(0.0, x) * signed_as(1.0, s);
    if (finite(x) || undefined(x)) {
        return {kUndefined, x == 0.0 || s == 0.0 ? zero : kUndefined};
    }
    return {undefined(c) ? kInfinite : endless(c), s == 0.0 ? zero : signed_as(1.0, x) * endless(s)};
}
[[nodiscard]] auto tanh_at_infinity(double x, double y) -> Complex {
    if (finite(x)) {
        return {x == 0.0 ? x : kUndefined, kUndefined};
    }
    if (undefined(x)) {
        return {x, y == 0.0 ? y : kUndefined};
    }
    // The imaginary part has the sign of sin(2 y).
    return {signed_as(1.0, x), signed_as(0.0, finite(y) ? sin(y) * cos(y) : y)};
}
[[nodiscard]] auto exp_at_infinity(double x, double y) -> Complex {
    if (x == -kInfinite) {
        return finite(y) ? Complex{0.0 * cos(y), 0.0 * sin(y)} : Complex{0.0, signed_as(0.0, y)};
    }
    if (x == kInfinite) {
        return finite(y) ? Complex{endless(cos(y)), endless(sin(y))} : Complex{x, kUndefined};
    }
    return {kUndefined, undefined(x) && y == 0.0 ? y : kUndefined};
}
[[nodiscard]] auto log_at_infinity(double x, double y) -> Complex { return {hypot(x, y), atan2(y, x)}; }
[[nodiscard]] auto sqrt_at_infinity(double x, double y) -> Complex {
    if (size_of(y) == kInfinite) {
        return {kInfinite, y};
    }
    if (x == kInfinite) {
        return {x, undefined(y) ? y : signed_as(0.0, y)};
    }
    return x == -kInfinite ? Complex{undefined(y) ? y : 0.0, signed_as(kInfinite, y)} : Complex{kUndefined, kUndefined};
}
[[nodiscard]] auto cbrt_at_infinity(double x, double y) -> Complex {
    const double angle = atan2(y, x) / 3.0;
    return size_of(x) == kInfinite || size_of(y) == kInfinite ? Complex{endless(cos(angle)), endless(sin(angle))} : Complex{kUndefined, kUndefined};
}
[[nodiscard]] auto asinh_at_infinity(double x, double y) -> Complex {
    if (size_of(x) == kInfinite) {
        return {x, undefined(y) ? y : signed_as(atan2(size_of(y), kInfinite), y)};
    }
    if (size_of(y) == kInfinite) {
        return {undefined(x) ? kInfinite : signed_as(kInfinite, x), undefined(x) ? x : signed_as(kTurn / 2.0, y)};
    }
    return {kUndefined, undefined(x) && y == 0.0 ? y : kUndefined};
}
[[nodiscard]] auto acos_at_infinity(double x, double y) -> Complex {
    const double opposite = signed_as(kInfinite, -y);
    if (size_of(x) == kInfinite || size_of(y) == kInfinite) {
        return {undefined(x) || undefined(y) ? kUndefined : atan2(size_of(y), x), opposite};
    }
    return {x == 0.0 ? kTurn / 2.0 : kUndefined, kUndefined};
}
[[nodiscard]] auto atanh_at_infinity(double x, double y) -> Complex {
    if (size_of(y) == kInfinite || (size_of(x) == kInfinite && !undefined(y))) {
        return {signed_as(0.0, x), signed_as(kTurn / 2.0, y)};
    }
    return {size_of(x) == kInfinite || x == 0.0 ? signed_as(0.0, x) : kUndefined, kUndefined};
}
// f(z) = -i g(i z)
template <class Function>
[[nodiscard]] auto turned_back(Function g, double x, double y) -> Complex {
    const Complex w = g(-y, x);
    return {w.imag(), -w.real()};
}

// 1/z with the signs of zeros that it has far away, which the quotient of Annex G does not keep.
[[nodiscard]] auto reciprocal_of(double x, double y) -> Complex {
    const bool far = (size_of(x) == kInfinite || size_of(y) == kInfinite) && !undefined(x) && !undefined(y);
    return far ? Complex{signed_as(0.0, x), signed_as(0.0, -y)} : quotient({1.0, 0.0}, {x, y});
}

[[nodiscard]] auto at_infinity(F f, double x, double y) -> Complex {
    const double s = finite(y) ? sin(y) : signed_as(kUndefined, y);
    const double c = finite(y) ? cos(y) : kUndefined;
    const Complex reciprocal = reciprocal_of(x, y);
    switch (f) {
        case F::exp: return exp_at_infinity(x, y);
        case F::expm1: return exp_at_infinity(x, y) - 1.0;
        case F::log: return log_at_infinity(x, y);
        case F::log1p: return log_at_infinity(1.0 + x, y);
        case F::sqrt: return sqrt_at_infinity(x, y);
        case F::cbrt: return cbrt_at_infinity(x, y);
        case F::sinh: return sinh_at_infinity(x, s, c);
        case F::cosh: return cosh_at_infinity(x, s, c);
        case F::tanh: return tanh_at_infinity(x, y);
        case F::sin: return turned_back([](double a, double b) { return sinh(Complex{a, b}); }, x, y);
        case F::cos: return cosh(Complex{-y, x});
        case F::tan: return turned_back([](double a, double b) { return tanh(Complex{a, b}); }, x, y);
        case F::coth: return quotient({1.0, 0.0}, tanh(Complex{x, y}));
        case F::cot: return quotient({1.0, 0.0}, tan(Complex{x, y}));
        case F::sech: return quotient({1.0, 0.0}, cosh(Complex{x, y}));
        case F::csch: return quotient({1.0, 0.0}, sinh(Complex{x, y}));
        case F::sec: return quotient({1.0, 0.0}, cos(Complex{x, y}));
        case F::csc: return quotient({1.0, 0.0}, sin(Complex{x, y}));
        case F::asinh: return asinh_at_infinity(x, y);
        case F::acos: return acos_at_infinity(x, y);
        case F::acosh: {
            const Complex w = acos_at_infinity(x, y);
            return {size_of(w.imag()), signed_as(w.real(), y)};
        }
        case F::atanh: return atanh_at_infinity(x, y);
        case F::asin: return turned_back([](double a, double b) { return asinh_at_infinity(a, b); }, x, y);
        case F::atan: return turned_back([](double a, double b) { return atanh_at_infinity(a, b); }, x, y);
        case F::sin_pi: {
            // With the turns taken off, pi x keeps the signs of sin and cos.
            const double reduced = finite(x) ? std::fmod(x, 2.0) : x;
            const Complex w = sinh_at_infinity(-y, finite(x) ? sin_pi(reduced) : kUndefined, finite(x) ? cos_pi(reduced) : kUndefined);
            return {w.imag(), -w.real()};
        }
        case F::cos_pi: {
            const double reduced = finite(x) ? std::fmod(x, 2.0) : x;
            return cosh_at_infinity(-y, finite(x) ? sin_pi(reduced) : kUndefined, finite(x) ? cos_pi(reduced) : kUndefined);
        }
        case F::acot: return atan(reciprocal);
        case F::asec: return acos(reciprocal);
        case F::acsc: return asin(reciprocal);
        case F::acoth: return atanh(reciprocal);
        case F::asech: return acosh(reciprocal);
        case F::acsch: return asinh(reciprocal);
    }
    return {kUndefined, kUndefined};
}

// --- One value --------------------------------------------------------------------

struct Two {
    Decision<double> re;
    Decision<double> im;
};
template <F f>
struct Undecided {
    template <Effort E>
    [[nodiscard, gnu::always_inline]] static auto at(double x, double y) -> Values<E, double> { return evaluate<f, E>(x, y); }
};
template <F f>
struct Both {
    template <Effort E>
    [[nodiscard, gnu::always_inline]] static auto at(double x, double y) -> Two {
        const Values<E, double> v = evaluate<f, E>(x, y);
        return {decision(v.re), decision(v.im)};
    }
};

// At the points where no finite value exists.
[[nodiscard]] auto at_pole(F f, double x, double y) -> Complex {
    switch (f) {
        case F::log:
        case F::log1p: return {-kInfinite, f == F::log ? atan2(y, x) : y};
        case F::atanh: return {signed_as(kInfinite, x), y};
        case F::acoth: return {signed_as(kInfinite, x), -y};
        case F::atan: return {x, signed_as(kInfinite, y)};
        case F::acot: return {x, signed_as(kInfinite, -y)};
        case F::cot:
        case F::csc:
        case F::coth:
        case F::csch: return {signed_as(kInfinite, x), -y};
        default: return at_infinity(f, x, y);  // the inverse functions of 1/z at 0
    }
}
// Correctly rounded with more bits.
[[nodiscard]] auto more_bits(F f, double x, double y) -> Complex {
    return rounded_elementary(f, {x, y}).transform([](const RoundedValue& r) { return r.value; }).or_else([&](MathError) -> Result<Complex> { return at_pole(f, x, y); }).value_or(Complex{kUndefined, kUndefined});
}
template <F f>
[[nodiscard, gnu::noinline]] auto undecided(double x, double y) -> Complex {
    const Two full = run<Both<f>, Effort::full>(x, y);
    if (full.re.sure && full.im.sure) {
        return {full.re.value, full.im.value};
    }
    const Values<Effort::full, double> v = plain<Undecided<f>, Effort::full>(x, y);
    const auto re = settled(v.re);
    const auto im = settled(v.im);
    return re && im ? Complex{*re, *im} : more_bits(f, x, y);
}

constexpr auto grows_with_x(F f) -> bool { return f == F::exp || f == F::expm1 || (f >= F::sinh && f <= F::csch); }
constexpr auto grows_with_y(F f) -> bool { return (f >= F::sin && f <= F::csc) || f == F::sin_pi || f == F::cos_pi; }
// f(z) = z (1 + O(z^2)) in each part.
constexpr auto is_like_z(F f) -> bool { return f == F::sin || f == F::tan || f == F::sinh || f == F::tanh || f == F::asin || f == F::atan || f == F::asinh || f == F::atanh; }
constexpr auto is_of_multiple(F f) -> bool { return f == F::sin_pi || f == F::cos_pi; }

template <F f>
[[nodiscard]] auto common(double x, double y) -> Complex;
// Infinite, tiny and huge arguments.
template <F f>
[[nodiscard, gnu::noinline]] auto rare(double x, double y) -> Complex {
    if (!finite(x) || !finite(y)) {
        return at_infinity(f, x, y);
    }
    if (is_like_z(f) && size_of(x) < 0x1p-28 && size_of(y) < 0x1p-28) {
        return {x, y};
    }
    // Beyond 1500 the exponential is infinite or 0 for every other part.
    const double a = is_of_multiple(f) ? std::fmod(x, 2.0) : grows_with_x(f) ? within(x, -kMostGrowth, kMostGrowth) : x;
    const double b = grows_with_y(f) ? within(y, -kMostGrowth, kMostGrowth) : y;
    return (a != x || b != y) && in_reach_of<f>(a) && in_reach_of<f>(b) ? common<f>(a, b) : more_bits(f, a, b);
}
template <F f>
auto common(double x, double y) -> Complex {
    if (!in_reach_of<f>(x) || !in_reach_of<f>(y) || (is_of_multiple(f) && size_of(x) >= 0x1p50)) [[unlikely]] {
        return rare<f>(x, y);
    }
    const Two v = run<Both<f>, Effort::quick>(x, y);
    if (v.re.sure && v.im.sure) [[likely]] {
        return {v.re.value, v.im.value};
    }
    return undecided<f>(x, y);
}

}  // namespace

auto exp(Complex z) -> Complex { return common<F::exp>(z.real(), z.imag()); }
auto expm1(Complex z) -> Complex { return common<F::expm1>(z.real(), z.imag()); }
auto log(Complex z) -> Complex { return common<F::log>(z.real(), z.imag()); }
auto log1p(Complex z) -> Complex { return common<F::log1p>(z.real(), z.imag()); }
auto sqrt(Complex z) -> Complex { return common<F::sqrt>(z.real(), z.imag()); }
auto cbrt(Complex z) -> Complex { return common<F::cbrt>(z.real(), z.imag()); }
auto sin(Complex z) -> Complex { return common<F::sin>(z.real(), z.imag()); }
auto cos(Complex z) -> Complex { return common<F::cos>(z.real(), z.imag()); }
auto tan(Complex z) -> Complex { return common<F::tan>(z.real(), z.imag()); }
auto cot(Complex z) -> Complex { return common<F::cot>(z.real(), z.imag()); }
auto sec(Complex z) -> Complex { return common<F::sec>(z.real(), z.imag()); }
auto csc(Complex z) -> Complex { return common<F::csc>(z.real(), z.imag()); }
auto sinh(Complex z) -> Complex { return common<F::sinh>(z.real(), z.imag()); }
auto cosh(Complex z) -> Complex { return common<F::cosh>(z.real(), z.imag()); }
auto tanh(Complex z) -> Complex { return common<F::tanh>(z.real(), z.imag()); }
auto coth(Complex z) -> Complex { return common<F::coth>(z.real(), z.imag()); }
auto sech(Complex z) -> Complex { return common<F::sech>(z.real(), z.imag()); }
auto csch(Complex z) -> Complex { return common<F::csch>(z.real(), z.imag()); }
auto asin(Complex z) -> Complex { return common<F::asin>(z.real(), z.imag()); }
auto acos(Complex z) -> Complex { return common<F::acos>(z.real(), z.imag()); }
auto atan(Complex z) -> Complex { return common<F::atan>(z.real(), z.imag()); }
auto acot(Complex z) -> Complex { return common<F::acot>(z.real(), z.imag()); }
auto asec(Complex z) -> Complex { return common<F::asec>(z.real(), z.imag()); }
auto acsc(Complex z) -> Complex { return common<F::acsc>(z.real(), z.imag()); }
auto asinh(Complex z) -> Complex { return common<F::asinh>(z.real(), z.imag()); }
auto acosh(Complex z) -> Complex { return common<F::acosh>(z.real(), z.imag()); }
auto atanh(Complex z) -> Complex { return common<F::atanh>(z.real(), z.imag()); }
auto acoth(Complex z) -> Complex { return common<F::acoth>(z.real(), z.imag()); }
auto asech(Complex z) -> Complex { return common<F::asech>(z.real(), z.imag()); }
auto acsch(Complex z) -> Complex { return common<F::acsch>(z.real(), z.imag()); }
auto sin_pi(Complex z) -> Complex { return common<F::sin_pi>(z.real(), z.imag()); }
auto cos_pi(Complex z) -> Complex { return common<F::cos_pi>(z.real(), z.imag()); }

auto apply(ElementaryFunction f, Complex z) -> Complex {
    switch (f) {
        case F::exp: return exp(z);
        case F::expm1: return expm1(z);
        case F::log: return log(z);
        case F::log1p: return log1p(z);
        case F::sqrt: return sqrt(z);
        case F::cbrt: return cbrt(z);
        case F::sin: return sin(z);
        case F::cos: return cos(z);
        case F::tan: return tan(z);
        case F::cot: return cot(z);
        case F::sec: return sec(z);
        case F::csc: return csc(z);
        case F::sinh: return sinh(z);
        case F::cosh: return cosh(z);
        case F::tanh: return tanh(z);
        case F::coth: return coth(z);
        case F::sech: return sech(z);
        case F::csch: return csch(z);
        case F::asin: return asin(z);
        case F::acos: return acos(z);
        case F::atan: return atan(z);
        case F::acot: return acot(z);
        case F::asec: return asec(z);
        case F::acsc: return acsc(z);
        case F::asinh: return asinh(z);
        case F::acosh: return acosh(z);
        case F::atanh: return atanh(z);
        case F::acoth: return acoth(z);
        case F::asech: return asech(z);
        case F::acsch: return acsch(z);
        case F::sin_pi: return sin_pi(z);
        case F::cos_pi: return cos_pi(z);
    }
    return {kUndefined, kUndefined};
}

// --- Powers, modulus and argument ---------------------------------------------------

namespace {

// exp(w log z), with the errors of log |z| and of the angle multiplied by w.
struct ComplexPower {
    template <Effort E>
    [[nodiscard, gnu::always_inline]] static auto parts(double x, double y, double u, double v) -> Values<E, double> {
        const Bounded<E, double> log = log_modulus<E>(x, y);
        const Pair<E, double> theta = angle(single<E>(y), single<E>(x));
        const bool real = v == 0.0;
        const Pair<E, double> growth = normal(choose(real, log.v * u, log.v * u - theta * v));
        const Pair<E, double> turn = normal(choose(real, theta * u, theta * u + log.v * v));
        const double log_error = (log.e > 1.0 ? log.e : absolute_error<E>(log.v.h) + 4.0 * kSquaresError);
        const double angle_error = absolute_error<E>(theta.h);
        const auto beyond = size_of(growth.h) > kMostGrowth;
        const double growth_error = beyond ? 0.0 : size_of(u) * log_error + size_of(v) * angle_error;
        // An angle that is exactly 0 stays exact.
        const double turn_error = turn.h == 0.0 && (theta.h == 0.0 || u == 0.0) && (log.v.h == 0.0 || v == 0.0) ? 0.0 : size_of(u) * angle_error + size_of(v) * log_error;
        if (!(size_of(turn.h) < 0x1p20)) {
            return {{turn, 0.0, kInfinite}, {turn, 0.0, kInfinite}};
        }
        const Scaled<E, double> e = exponential(choose(beyond, bounded_growth<E>(growth.h), growth));
        const Circular<E, double> c = circular(turned(turn));
        const auto one = [&](Pair<E, double> factor, Pair<E, double> other) {
            const Pair<E, double> p = e.v * factor;
            return Part<E, double>{p, e.m, size_of(p.h) * (kPartError<E> + growth_error) + e.v.h * size_of(other.h) * turn_error};
        };
        return {one(c.cos, c.sin), one(choose(turn.h == 0.0, turn, c.sin), c.cos)};
    }
    template <Effort E>
    [[nodiscard, gnu::always_inline]] static auto bounded_growth(double g) -> Pair<E, double> { return single<E>(within(g, -kMostGrowth, kMostGrowth)); }
    template <Effort E>
    [[nodiscard, gnu::always_inline]] static auto at(double x, double y, double u, double v) -> Two {
        const Values<E, double> p = parts<E>(x, y, u, v);
        return {decision(p.re), decision(p.im)};
    }
};
// z^n for 1 <= n <= 64 by products. A part that is 0 on an axis is exact.
struct WholePower {
    template <Effort E>
    [[nodiscard, gnu::always_inline]] static auto at(double x, double y, int n) -> Values<E, double> {
        const Pair<E, double> a = single<E>(x);
        const Pair<E, double> b = single<E>(y);
        Pair<E, double> re = a;
        Pair<E, double> im = b;
        for (int bit = std::bit_width(static_cast<unsigned>(n)) - 2; bit >= 0; --bit) {
            const Pair<E, double> square_re = re * re - im * im;
            const Pair<E, double> half = re * im;
            re = square_re;
            im = half + half;
            if ((n >> bit & 1) != 0) {
                const Pair<E, double> next = re * a - im * b;
                im = re * b + im * a;
                re = next;
            }
        }
        const double error = (size_of(re.h) + size_of(im.h)) * 0x1p-92;
        const bool axis = x == 0.0 || y == 0.0;
        return {{re, 0.0, axis && re.h == 0.0 ? 0.0 : error}, {im, 0.0, axis && im.h == 0.0 ? 0.0 : error}};
    }
};
[[nodiscard]] auto more_bits_of_power(Complex z, Complex w) -> Complex {
    return rounded_power(z, w).transform([](const RoundedValue& r) { return r.value; }).value_or(Complex{kUndefined, kUndefined});
}

}  // namespace

auto pow(Complex z, Complex w) -> Complex {
    const double x = z.real();
    const double y = z.imag();
    const double u = w.real();
    const double v = w.imag();
    if (u == 0.0 && v == 0.0) {
        return {1.0, 0.0};
    }
    if (x == 0.0 && y == 0.0) {
        return u > 0.0 ? Complex{0.0, 0.0} : u < 0.0 ? Complex{kInfinite, kUndefined} : Complex{kUndefined, kUndefined};
    }
    if (!finite(x) || !finite(y) || !finite(u) || !finite(v)) [[unlikely]] {
        const Complex l = log(z);
        return exp(product(w, l));
    }
    if (v == 0.0 && size_of(u) <= 64.0 && std::trunc(u) == u && size_of(x) < 0x1p15 && size_of(y) < 0x1p15 && size_of(x) + size_of(y) > 0x1p-14) {
        const auto p = run<WholePower, Effort::full>(x, y, static_cast<int>(size_of(u)));
        const Pair<Effort::full, double> norm = square(p.re.v) + square(p.im.v);
        const double error = p.re.e + p.im.e;
        const bool down = u < 0.0;
        // The reciprocal has the relative error of the power, in each part next to that of the other.
        const auto part_of = [&](const Part<Effort::full, double>& part, double sign) { return down ? Part<Effort::full, double>{part.v * sign / norm, 0.0, part.e == 0.0 && part.v.h == 0.0 ? 0.0 : 4.0 * error / norm.h} : part; };
        if (down && !(norm.h >= 0x1p-800 && norm.h <= 0x1p800)) {
            return more_bits_of_power(z, w);
        }
        const auto re = settled(part_of(p.re, 1.0));
        const auto im = settled(part_of(p.im, -1.0));
        return re && im ? Complex{*re, *im} : more_bits_of_power(z, w);
    }
    if (in_reach(x) && in_reach(y) && in_reach(u) && in_reach(v)) {
        const Two quick = run<ComplexPower, Effort::quick>(x, y, u, v);
        const Two p = quick.re.sure && quick.im.sure ? quick : run<ComplexPower, Effort::full>(x, y, u, v);
        if (p.re.sure && p.im.sure) [[likely]] {
            return {p.re.value, p.im.value};
        }
    }
    return more_bits_of_power(z, w);
}
auto pow(Complex z, double w) -> Complex { return pow(z, Complex{w, 0.0}); }
auto pow(Complex z, int n) -> Complex { return pow(z, Complex{static_cast<double>(n), 0.0}); }

auto abs(Complex z) -> double { return hypot(z.real(), z.imag()); }
auto arg(Complex z) -> double { return atan2(z.imag(), z.real()); }
namespace {
struct LogModulus {
    template <Effort E>
    [[nodiscard, gnu::always_inline]] static auto at(double x, double y) -> Part<E, double> {
        const Bounded<E, double> log = log_modulus<E>(x, y);
        return {log.v, 0.0, log.e};
    }
};
// The parts of r e^(i angle), rounded from sums of two doubles.
struct Polar {
    template <Effort E>
    [[nodiscard, gnu::always_inline]] static auto at(double r, double angle) -> Two {
        const Circular<E, double> c = circular_of<E>(angle);
        return {decision(part<E>(c.cos * r, 0.0, kPartError<E>)), decision(part<E>(c.sin * r, 0.0, kPartError<E>))};
    }
};
}  // namespace
auto log_abs(Complex z) -> double {
    const double x = z.real();
    const double y = z.imag();
    return in_reach(x) && in_reach(y) && (x != 0.0 || y != 0.0) ? rounded<LogModulus>([z] { return log(z).real(); }, x, y) : log(z).real();
}
auto polar(double r, double angle) -> Complex {
    if (!finite(angle) || !in_reach(r) || !in_reach(angle)) [[unlikely]] {
        return {r * cos(angle), r * sin(angle)};
    }
    const Two v = run<Polar, Effort::full>(r, angle);
    return {v.re.value, v.im.value};
}
auto exp_i(double x) -> Complex {
    const SineCosine v = sincos(x);
    return {v.cos, v.sin};
}

// --- Arithmetic -------------------------------------------------------------------

namespace {
// 1 for an infinity and 0 otherwise, with the sign of v.
[[nodiscard]] auto corner(double v) -> double { return signed_as(size_of(v) == kInfinite ? 1.0 : 0.0, v); }
[[nodiscard]] auto infinite(Complex z) -> bool { return size_of(z.real()) == kInfinite || size_of(z.imag()) == kInfinite; }
[[nodiscard]] auto both_finite(Complex z) -> bool { return finite(z.real()) && finite(z.imag()); }
[[nodiscard]] auto boxed(Complex z) -> Complex { return {corner(z.real()), corner(z.imag())}; }
[[nodiscard]] auto without_undefined(Complex z) -> Complex { return {undefined(z.real()) ? signed_as(0.0, z.real()) : z.real(), undefined(z.imag()) ? signed_as(0.0, z.imag()) : z.imag()}; }
[[nodiscard]] auto plain_product(Complex a, Complex b) -> Complex { return {detail::difference_of_products(a.real(), b.real(), a.imag(), b.imag()), detail::difference_of_products(a.real(), b.imag(), -a.imag(), b.real())}; }
// The binary exponent of the larger part.
[[nodiscard]] auto exponent_of(Complex z) -> double {
    const double large = size_of(z.real()) > size_of(z.imag()) ? size_of(z.real()) : size_of(z.imag());
    const bool small = large < 0x1p-1000;
    return static_cast<double>((bits_of(small ? large * 0x1p100 : large) >> 52) - 1023) - (small ? 100.0 : 0.0);
}
[[nodiscard]] auto scaled(double v, double n) -> double {
    const double half = std::trunc(n * 0.5);
    return v * power_of_two(half) * power_of_two(n - half);
}
}  // namespace

auto detail::product_far(Complex a, Complex b) -> Complex {
    if (both_finite(a) && both_finite(b)) {
        return rounded_product(a, b).value;
    }
    if (!infinite(a) && !infinite(b)) {
        return {kUndefined, kUndefined};
    }
    const Complex p = infinite(a) ? boxed(a) : without_undefined(a);
    const Complex q = infinite(b) ? boxed(b) : without_undefined(b);
    const double re = p.real() * q.real() - p.imag() * q.imag();
    const double im = p.real() * q.imag() + p.imag() * q.real();
    return {kInfinite * re, kInfinite * im};
}
auto detail::quotient_far(Complex a, Complex b) -> Complex {
    const Complex conjugate{b.real(), -b.imag()};
    if (b.real() == 0.0 && b.imag() == 0.0) {
        const double endless = signed_as(kInfinite, b.real());
        return {endless * a.real(), endless * a.imag()};
    }
    if (!both_finite(a) || !both_finite(b)) {
        if (infinite(a) && both_finite(b)) {
            return product_far(a, {b.real(), -b.imag()});
        }
        if (both_finite(a) && infinite(b)) {
            const Complex zero = plain_product(a, boxed(conjugate));
            return {0.0 * zero.real(), 0.0 * zero.imag()};
        }
        return {kUndefined, kUndefined};
    }
    if (a.real() == 0.0 && a.imag() == 0.0) {
        return plain_product(a, {signed_as(1.0, b.real()), signed_as(b.imag() == 0.0 ? 0.0 : 1.0, -b.imag())});
    }
    const double ea = exponent_of(a);
    const double eb = exponent_of(b);
    const Complex p{scaled(a.real(), -ea), scaled(a.imag(), -ea)};
    const Complex q{scaled(b.real(), -eb), scaled(b.imag(), -eb)};
    const auto lost = [](double v, double given) { return given != 0.0 && size_of(v) < 0x1p-450; };
    if (ea - eb < -500.0 || lost(p.real(), a.real()) || lost(p.imag(), a.imag()) || lost(q.real(), b.real()) || lost(q.imag(), b.imag())) {
        return rounded_quotient(a, b).transform([](const RoundedValue& r) { return r.value; }).value_or(Complex{kUndefined, kUndefined});
    }
    const Complex ratio = quotient(p, q);
    return {scaled(ratio.real(), ea - eb), scaled(ratio.imag(), ea - eb)};
}

auto sum_of_products(std::span<const Complex> a, std::span<const Complex> b) -> Result<Complex> {
    if (a.size() != b.size()) {
        return make_error<Complex>(MathError::domain_error);
    }
    Pair<Effort::full, double> re{0.0, 0.0};
    Pair<Effort::full, double> im{0.0, 0.0};
    // The scalar product of Ogita, Rump and Oishi (2005).
    const auto add = [](Pair<Effort::full, double>& total, double x, double y) {
        const Pair<Effort::full, double> p = product<Effort::full>(x, y);
        const Pair<Effort::full, double> s = sum<Effort::full>(total.h, p.h);
        const double low = s.l + p.l;
        total = {s.h, total.l + low};
    };
    for (const auto& [z, w] : std::views::zip(a, b)) {
        add(re, z.real(), w.real());
        add(re, -z.imag(), w.imag());
        add(im, z.real(), w.imag());
        add(im, z.imag(), w.real());
    }
    return Complex{re.h + re.l, im.h + im.l};
}

}  // namespace nimblecas::elementary
