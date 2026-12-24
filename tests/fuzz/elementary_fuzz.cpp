// Fuzz tests for nimblecas.elementary (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference has 512 bits, other formulas and other numbers (nimblecas.wide_elementary). Rounded to double it has to be the
// same number. The signs of zeros follow from the symmetries of the functions.

import std;
import nimblecas.core;
import nimblecas.big_elementary;
import nimblecas.elementary;
import nimblecas.widefloat;
import nimblecas.wide_elementary;
import nimblecas.fuzz;

using namespace nimblecas;
using F = ElementaryFunction;
using elementary::Complex;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto same(double a, double b) -> bool { return std::isnan(a) ? std::isnan(b) : a == b && std::signbit(a) == std::signbit(b); }
auto same(Complex a, Complex b) -> bool { return same(a.real(), b.real()) && same(a.imag(), b.imag()); }
auto show(Complex z) -> std::string { return std::format("({:a}, {:a})", z.real(), z.imag()); }
auto show(double v) -> std::string { return std::format("{:a}", v); }

// Each function by its own name.
auto named(F f, Complex z) -> Complex {
    switch (f) {
        case F::exp: return elementary::exp(z);
        case F::expm1: return elementary::expm1(z);
        case F::log: return elementary::log(z);
        case F::log1p: return elementary::log1p(z);
        case F::sqrt: return elementary::sqrt(z);
        case F::cbrt: return elementary::cbrt(z);
        case F::sin: return elementary::sin(z);
        case F::cos: return elementary::cos(z);
        case F::tan: return elementary::tan(z);
        case F::cot: return elementary::cot(z);
        case F::sec: return elementary::sec(z);
        case F::csc: return elementary::csc(z);
        case F::sinh: return elementary::sinh(z);
        case F::cosh: return elementary::cosh(z);
        case F::tanh: return elementary::tanh(z);
        case F::coth: return elementary::coth(z);
        case F::sech: return elementary::sech(z);
        case F::csch: return elementary::csch(z);
        case F::asin: return elementary::asin(z);
        case F::acos: return elementary::acos(z);
        case F::atan: return elementary::atan(z);
        case F::acot: return elementary::acot(z);
        case F::asec: return elementary::asec(z);
        case F::acsc: return elementary::acsc(z);
        case F::asinh: return elementary::asinh(z);
        case F::acosh: return elementary::acosh(z);
        case F::atanh: return elementary::atanh(z);
        case F::acoth: return elementary::acoth(z);
        case F::asech: return elementary::asech(z);
        case F::acsch: return elementary::acsch(z);
        case F::sin_pi: return elementary::sin_pi(z);
        case F::cos_pi: return elementary::cos_pi(z);
    }
    return {};
}
auto named(F f, double x) -> std::optional<double> {
    switch (f) {
        case F::exp: return elementary::exp(x);
        case F::expm1: return elementary::expm1(x);
        case F::log: return elementary::log(x);
        case F::log1p: return elementary::log1p(x);
        case F::cbrt: return elementary::cbrt(x);
        case F::sin: return elementary::sin(x);
        case F::cos: return elementary::cos(x);
        case F::tan: return elementary::tan(x);
        case F::sinh: return elementary::sinh(x);
        case F::cosh: return elementary::cosh(x);
        case F::tanh: return elementary::tanh(x);
        case F::asin: return elementary::asin(x);
        case F::acos: return elementary::acos(x);
        case F::atan: return elementary::atan(x);
        case F::asinh: return elementary::asinh(x);
        case F::acosh: return elementary::acosh(x);
        case F::atanh: return elementary::atanh(x);
        case F::sin_pi: return elementary::sin_pi(x);
        case F::cos_pi: return elementary::cos_pi(x);
        default: return std::nullopt;
    }
}

// The error in units of the last place of the exact value.
auto units(double got, const WideReal& want) -> double {
    const WideReal difference = (WideReal{got} - want).abs();
    return difference.scaled(53 - want.exponent()).to_double();
}

constexpr auto even(F f) -> bool { return f == F::cos || f == F::sec || f == F::cosh || f == F::sech || f == F::cos_pi; }
constexpr auto odd(F f) -> bool { return !even(f) && !(f >= F::exp && f <= F::cbrt) && f != F::acos && f != F::asec && f != F::acosh && f != F::asech; }

// f(z) against 512 bits, by its name and through apply, and f(conj z) = conj f(z), f(-z) = -f(z) or f(z) with the signs of zeros.
auto complex_function(F f) {
    return [f](Complex drawn) -> fuzz::Verdict {
        const Complex z{drawn.real() + 0.0, drawn.imag() + 0.0};  // a WideReal has no -0
        const Complex v = named(f, z);
        const auto w = wide_elementary(f, WideComplex{z});
        if (!same(elementary::apply(f, z), v)) {
            return "apply gives another value";
        }
        if (!w || !w->defined()) {
            return fuzz::skip();  // a pole
        }
        // On an axis, where the cuts are, the reference takes either side; the symmetries below and the test of the cuts tell them apart.
        const bool axis = f >= F::asin && f <= F::acsch && (z.real() == 0.0 || z.imag() == 0.0);
        const bool right = axis ? is_rounded({std::abs(v.real()), std::abs(v.imag())}, {w->re.abs(), w->im.abs()}) : is_rounded(v, *w);
        if (!right) {
            return std::format("{} is not {} {}", show(v), show(w->re.to_double()), show(w->im.to_double()));
        }
        if (!same(named(f, std::conj(z)), std::conj(v))) {
            return std::format("not the conjugate of {}", show(v));
        }
        return holds((!even(f) || same(named(f, -z), v)) && (!odd(f) || same(named(f, -z), -v)), std::format("neither odd nor even: {}", show(v)));
    };
}
// Real functions against 512 bits, and the complex function on the axis.
auto real_function(F f) {
    return [f](double x) -> fuzz::Verdict {
        const double v = named(f, x).value_or(0.0);
        const bool inside = f == F::asin || f == F::acos || f == F::atanh ? std::abs(x) <= 1.0 : f == F::acosh ? x >= 1.0 : f == F::log1p ? x >= -1.0 : f == F::log ? x >= 0.0 : true;
        if (!inside) {
            return holds(std::isnan(v), "a value outside the domain");
        }
        // The real cube root of a negative number is not the principal one.
        const double argument = f == F::cbrt ? std::abs(x) : x;
        const auto w = wide_elementary(f, WideComplex{argument});
        if (!w || !w->defined()) {
            return holds(std::isinf(v), "finite at a pole");
        }
        const double given = f == F::cbrt ? std::copysign(1.0, x) * v : v;
        if (!is_rounded({given, 0.0}, {w->re, WideReal{}})) {
            return std::format("{} is not {}", show(v), show(w->re.to_double()));
        }
        return holds(same(given, elementary::apply(f, {argument, 0.0}).real()), "not the complex function on the axis");
    };
}

// Every length and every place in a block, with special arguments among the others: the bits of one argument at a time.
auto many_complex(std::int64_t which, const std::vector<Complex>& z) -> fuzz::Verdict {
    const F f = static_cast<F>(which);
    std::vector<Complex> w(z.size());
    const auto done = elementary::apply_into(f, z, w);
    return holds(done == z.size() && std::ranges::equal(z, w, [f](Complex a, Complex b) { return same(elementary::apply(f, a), b); }), std::format("{}: other bits", to_string_view(f)));
}
auto many_real(std::int64_t which, const std::vector<double>& x) -> fuzz::Verdict {
    const F f = static_cast<F>(which);
    std::vector<double> y(x.size());
    const auto done = elementary::apply_into(f, x, y);
    if (!named(f, 1.0)) {
        return holds(done == std::unexpected(MathError::not_implemented), "accepted");
    }
    return holds(done == x.size() && std::ranges::equal(x, y, [f](double a, double b) { return same(named(f, a).value_or(0.0), b); }), std::format("{}: other bits", to_string_view(f)));
}
// Any pair of doubles: the same value again, and nothing undefined for finite arguments except at 0, a pole of some.
auto anything(std::int64_t which, Complex z) -> fuzz::Verdict {
    const F f = static_cast<F>(which);
    const Complex v = elementary::apply(f, z);
    const bool finite = std::isfinite(z.real()) && std::isfinite(z.imag()) && z != Complex{};
    return holds(same(v, elementary::apply(f, z)) && (!finite || (!std::isnan(v.real()) && !std::isnan(v.imag()))), show(v));
}
auto pairs(double x) -> fuzz::Verdict {
    const auto [s, c] = elementary::sincos(x);
    const auto [sh, ch] = elementary::sinhcosh(x);
    return holds(same(s, elementary::sin(x)) && same(c, elementary::cos(x)) && same(elementary::exp_i(x), {c, s}) && same(sh, elementary::sinh(x)) && same(ch, elementary::cosh(x)), "a pair differs from its members");
}

auto powers(Complex drawn, Complex w, bool whole) -> fuzz::Verdict {
    const Complex z{drawn.real() + 0.0, drawn.imag() + 0.0};
    const Complex a = whole ? Complex{std::round(w.real()), 0.0} : w;
    if (z == Complex{} || a == Complex{}) {
        return fuzz::skip();
    }
    const auto n = static_cast<int>(a.real());
    const Complex v = elementary::pow(z, a);
    if (whole && (!same(v, elementary::pow(z, n)) || !same(v, elementary::pow(z, a.real())))) {
        return "the exponent as an integer gives another value";
    }
    const WideComplex want = whole ? wide_power(z, n) : wide_pow(z, a);
    return holds(!want.defined() || is_rounded(v, want), std::format("{} is not {} {}", show(v), show(want.re.to_double()), show(want.im.to_double())));
}
auto real_powers(double x, double y) -> fuzz::Verdict {
    const double v = elementary::pow(x, y);
    return x > 0.0 ? holds(v == wide_pow(WideReal{x}, WideReal{y}).to_double(), show(v)) : fuzz::skip();
}
auto polar_parts(Complex z) -> fuzz::Verdict {
    if (z == Complex{}) {
        return fuzz::skip();
    }
    const WideComplex w{z};
    const double r = elementary::abs(z);
    const double angle = elementary::arg(z);
    if (r != wide_abs(w).to_double() || !same(r, elementary::hypot(z.real(), z.imag())) || (z.imag() != 0.0 && angle != wide_atan2(w.im, w.re).to_double())) {
        return "|z| or arg z";
    }
    if (!same(angle, elementary::atan2(z.imag(), z.real())) || elementary::log_abs(z) != elementary::log(z).real()) {
        return "atan2 or log |z|";
    }
    const Complex back = elementary::polar(r, angle);
    const WideSinCos t = wide_sincos(angle);
    const auto near = [r](double got, const WideReal& want) { return got == 0.0 || units(got, want * r) <= 0.501; };
    return holds(near(back.real(), t.cos) && near(back.imag(), t.sin), std::format("polar gives {}", show(back)));
}
auto arithmetic(Complex a, Complex b) -> fuzz::Verdict {
    const WideComplex x{a};
    const WideComplex y{b};
    // A result below 2^-960 may have lost bits; an exact 0 must be one.
    const auto within = [](double got, const WideReal& want, double limit) { return want.is_zero() ? got == 0.0 : want.exponent() < -959 || units(got, want) <= limit || (std::isinf(got) && want.exponent() > 1023); };
    const auto both = [&](Complex got, const WideComplex& want, double limit) { return within(got.real(), want.re, limit) && within(got.imag(), want.im, limit); };
    if (!both(elementary::product(a, b), x * y, 1.5) || !both(elementary::square(a), x * x, 1.5)) {
        return std::format("product {} or square {}", show(elementary::product(a, b)), show(elementary::square(a)));
    }
    if (!within(elementary::norm(a), x.norm(), 1.0)) {
        return "norm";
    }
    return holds(b == Complex{} || both(elementary::quotient(a, b), x / y, 4.0), std::format("quotient {}", show(elementary::quotient(a, b))));
}
auto sums(const std::vector<Complex>& a, const std::vector<Complex>& b) -> fuzz::Verdict {
    const std::size_t n = std::min(a.size(), b.size());
    const auto first = std::span<const Complex>{a}.first(n);
    const auto second = std::span<const Complex>{b}.first(n);
    if (a.size() != b.size() && elementary::sum_of_products(a, b) != std::unexpected(MathError::domain_error)) {
        return "different lengths";
    }
    WideComplex sum;
    WideReal size;
    std::ranges::for_each(std::views::zip(first, second), [&](const auto& p) {
        const auto& [x, y] = p;
        sum += WideComplex{x} * WideComplex{y};
        size += wide_abs(WideComplex{x}) * wide_abs(WideComplex{y});
    });
    return elementary::sum_of_products(first, second).transform([&](Complex v) {
        const auto near = [&](double got, const WideReal& want) { return (WideReal{got} - want).abs() <= want.abs().scaled(-52) + size.scaled(-90); };
        return holds(near(v.real(), sum.re) && near(v.imag(), sum.im), show(v));
    }).value_or(fuzz::Verdict{"refused"});
}

}  // namespace

auto main() -> int {
    const auto parts = fuzz::mixed(fuzz::reals(-4.0, 4.0), fuzz::magnitudes(-16.0, 2.0, true), 0.4);
    const auto points = fuzz::complex_of(parts, parts);
    const auto small = fuzz::complex_of(fuzz::reals(-9.0, 9.0), fuzz::reals(-9.0, 9.0));
    const auto wild = fuzz::complex_of(fuzz::magnitudes(-60.0, 60.0, true), fuzz::magnitudes(-60.0, 60.0, true));
    const auto any = fuzz::any_real();
    const auto functions = fuzz::integers(0, static_cast<std::int64_t>(kElementaryFunctions) - 1);
    return fuzz::Suite("fuzz: nimblecas.elementary", 600)
        .law("exp", complex_function(F::exp), points)
        .law("expm1", complex_function(F::expm1), points)
        .law("log", complex_function(F::log), points)
        .law("log1p", complex_function(F::log1p), points)
        .law("sqrt", complex_function(F::sqrt), points)
        .law("cbrt", complex_function(F::cbrt), points)
        .law("sin", complex_function(F::sin), points)
        .law("cos", complex_function(F::cos), points)
        .law("tan", complex_function(F::tan), points)
        .law("cot", complex_function(F::cot), points)
        .law("sec", complex_function(F::sec), points)
        .law("csc", complex_function(F::csc), points)
        .law("sinh", complex_function(F::sinh), points)
        .law("cosh", complex_function(F::cosh), points)
        .law("tanh", complex_function(F::tanh), points)
        .law("coth", complex_function(F::coth), points)
        .law("sech", complex_function(F::sech), points)
        .law("csch", complex_function(F::csch), points)
        .law("asin", complex_function(F::asin), points)
        .law("acos", complex_function(F::acos), points)
        .law("atan", complex_function(F::atan), points)
        .law("acot", complex_function(F::acot), points)
        .law("asec", complex_function(F::asec), points)
        .law("acsc", complex_function(F::acsc), points)
        .law("asinh", complex_function(F::asinh), points)
        .law("acosh", complex_function(F::acosh), points)
        .law("atanh", complex_function(F::atanh), points)
        .law("acoth", complex_function(F::acoth), points)
        .law("asech", complex_function(F::asech), points)
        .law("acsch", complex_function(F::acsch), points)
        .law("sin_pi", complex_function(F::sin_pi), points)
        .law("cos_pi", complex_function(F::cos_pi), points)
        .law("exp_real", real_function(F::exp), parts)
        .law("expm1_real", real_function(F::expm1), parts)
        .law("log_real", real_function(F::log), parts)
        .law("log1p_real", real_function(F::log1p), parts)
        .law("cbrt_real", real_function(F::cbrt), parts)
        .law("sin_real", real_function(F::sin), parts)
        .law("cos_real", real_function(F::cos), parts)
        .law("tan_real", real_function(F::tan), parts)
        .law("sinh_real", real_function(F::sinh), parts)
        .law("cosh_real", real_function(F::cosh), parts)
        .law("tanh_real", real_function(F::tanh), parts)
        .law("asin_real", real_function(F::asin), parts)
        .law("acos_real", real_function(F::acos), parts)
        .law("atan_real", real_function(F::atan), parts)
        .law("asinh_real", real_function(F::asinh), parts)
        .law("acosh_real", real_function(F::acosh), parts)
        .law("atanh_real", real_function(F::atanh), parts)
        .law("sin_pi_real", real_function(F::sin_pi), parts)
        .law("cos_pi_real", real_function(F::cos_pi), parts)
        .law("apply", anything, functions, fuzz::complex_of(any, any))
        .law("apply_into", many_complex, functions, fuzz::vectors_of(fuzz::mixed(points, fuzz::complex_of(any, any), 0.1), 0, 40))
        .law("apply_into_real", many_real, functions, fuzz::vectors_of(fuzz::mixed(parts, any, 0.1), 0, 40))
        .law("sincos", pairs, fuzz::mixed(parts, any, 0.2))
        .law("sinhcosh", pairs, fuzz::mixed(parts, any, 0.2))
        .law("exp_i", pairs, parts)
        .law("pow", powers, points, small, fuzz::Arbitrary<bool>::make())
        .law("pow_real", real_powers, fuzz::magnitudes(-3.0, 3.0), fuzz::reals(-200.0, 200.0))
        .law("abs", polar_parts, points)
        .law("arg", polar_parts, points)
        .law("hypot", polar_parts, wild)
        .law("atan2", polar_parts, wild)
        .law("log_abs", polar_parts, points)
        .law("polar", polar_parts, points)
        .law("product", arithmetic, points, points)
        .law("square", arithmetic, points, points)
        .law("norm", arithmetic, wild, wild)
        .law("quotient", arithmetic, wild, wild)
        .law("sum_of_products", sums, fuzz::vectors_of(points, 0, 12), fuzz::vectors_of(points, 0, 12))
        .excluded("product_far", "the part of product for overflows and infinities, which the law of product calls")
        .excluded("quotient_far", "the part of quotient for huge, tiny and infinite numbers, which the law of quotient calls")
        .excluded("difference_of_products", "each part of a product is one")
        .run();
}
