// Fuzz tests for nimblecas.big_elementary (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The values are compared with nimblecas.widefloat: exp, log, sqrt, sin and cos directly, their quotients, and the inverse
// functions by going back. The signs of zeros are compared with those of the values beside the point.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.big_elementary;
import nimblecas.widefloat;
import nimblecas.wide_elementary;
import nimblecas.fuzz;

using namespace nimblecas;
using F = ElementaryFunction;
using Complex = std::complex<double>;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto function_of(std::int64_t i) -> F { return static_cast<F>(i); }
auto same(double a, double b) -> bool { return a == b && std::signbit(a) == std::signbit(b); }
auto same(Complex a, Complex b) -> bool { return same(a.real(), b.real()) && same(a.imag(), b.imag()); }
auto show(Complex z) -> std::string { return std::format("({:a}, {:a})", z.real(), z.imag()); }

// The function of which f is the inverse.
auto inverse_of(F f) -> std::optional<F> {
    constexpr std::array kInverses{F::sin, F::cos, F::tan, F::cot, F::sec, F::csc, F::sinh, F::cosh, F::tanh, F::coth, F::sech, F::csch};
    const auto i = static_cast<std::size_t>(f) - static_cast<std::size_t>(F::asin);
    return f >= F::asin && f <= F::acsch ? std::optional{kInverses[i]} : std::nullopt;
}

auto wide(const BigFloat& v) -> WideReal { return WideReal::parse(v.mantissa().to_string()).scaled(v.exponent()); }
auto wide(const BigComplex& z) -> WideComplex { return {wide(z.re), wide(z.im)}; }
auto big(F f, const BigComplex& z, std::int64_t prec) -> Result<BigComplex> { return big_elementary(f, z, prec); }

// The double nearest to the value of widefloat, which has 400 more bits than a rounding can need in practice.
auto agrees_with_widefloat(std::int64_t which, Complex drawn) -> fuzz::Verdict {
    const Complex z{drawn.real() + 0.0, drawn.imag() + 0.0};  // a WideReal has no -0
    const F f = function_of(which);
    const auto w = wide_elementary(f, z);
    if (!w) {
        return fuzz::skip();
    }
    const auto r = rounded_elementary(f, z);
    if (z == Complex{} && (f == F::acot || f == F::acoth)) {
        return holds(r.has_value(), "acot(0) = pi / 2 has a value, which the reference with 1/0 has not");
    }
    if (!r || !w->defined()) {
        return holds(!r && !w->defined(), std::format("{}: one refuses", to_string_view(f)));
    }
    // On an axis, where the cuts are, the reference takes either side; the laws of the signs tell them apart.
    const bool axis = f >= F::asin && f <= F::acsch && (z.real() == 0.0 || z.imag() == 0.0);
    const auto right = [&](Complex v) { return axis ? is_rounded({std::abs(v.real()), std::abs(v.imag())}, {w->re.abs(), w->im.abs()}) : is_rounded(v, *w); };
    return r.transform([&](const RoundedValue& v) { return holds(right(v.value), std::format("{}: {}", to_string_view(f), show(v.value))); }).value_or(fuzz::skip());
}

// g(f(z)) = z for the inverse functions. The error of f(z) grows by g, less than 2^60 for these z.
auto inverts(std::int64_t which, Complex z) -> fuzz::Verdict {
    const auto g = inverse_of(function_of(which));
    if (!g) {
        return fuzz::skip();
    }
    constexpr std::int64_t kBits = 330;
    return to_big_complex(z, 53)
        .and_then([&](const BigComplex& b) { return big(function_of(which), b, kBits); })
        .transform([&](const BigComplex& w) {
            const auto again = wide_elementary(*g, wide(w)).value_or(WideComplex{});
            const WideReal size = wide_abs(WideComplex{z});
            return holds(again.defined() && wide_abs(again - WideComplex{z}) <= (size + 1.0).scaled(-200), std::format("{} does not go back", to_string_view(function_of(which))));
        })
        .value_or(fuzz::skip());
}

// f(conj z) = conj f(z), with the signs of zeros; f(-z) = -f(z) or f(z) for the odd and the even functions.
auto parity(F f) -> int {
    constexpr std::array kOdd{F::sin, F::tan, F::cot, F::csc, F::sinh, F::tanh, F::coth, F::csch, F::asin, F::atan, F::acot, F::acsc, F::asinh, F::atanh, F::acoth, F::acsch, F::sin_pi};
    constexpr std::array kEven{F::cos, F::sec, F::cosh, F::sech};
    return std::ranges::contains(kOdd, f) ? -1 : std::ranges::contains(kEven, f) ? 1 : 0;
}
auto symmetries(std::int64_t which, Complex z) -> fuzz::Verdict {
    const F f = function_of(which);
    const auto given = rounded_elementary(f, z);
    const auto mirrored = rounded_elementary(f, std::conj(z));
    const auto opposite = rounded_elementary(f, -z);
    if (!given || !mirrored) {
        return holds(!given && !mirrored, "a pole on one side only");
    }
    const Complex v = given.transform([](const RoundedValue& r) { return r.value; }).value_or(Complex{});
    const auto is = [](const Result<RoundedValue>& r, Complex w) { return r.transform([w](const RoundedValue& u) { return same(u.value, w); }).value_or(false); };
    if (!is(mirrored, std::conj(v))) {
        return std::format("{}: not the conjugate of {}", to_string_view(f), show(v));
    }
    return holds(parity(f) == 0 || is(opposite, parity(f) < 0 ? -v : v), std::format("{}: neither odd nor even at {}", to_string_view(f), show(v)));
}

// A part that is exactly 0 has the sign that it has when the parts of z that are 0 are given a small size.
auto zeros_have_the_sign_beside(std::int64_t which, double x, bool on_axis, bool negative_zero) -> fuzz::Verdict {
    const F f = function_of(which);
    const double zero = negative_zero ? -0.0 : 0.0;
    const double small = negative_zero ? -1e-200 : 1e-200;
    const auto at = [&](double v) { return rounded_elementary(f, on_axis ? Complex{x, v} : Complex{v, x}); };
    return zip_results(at(zero), at(small)).transform([&](const auto& both) {
        const Complex v = std::get<0>(both).value;
        const Complex beside = std::get<1>(both).value;
        const auto fits = [](double a, double b) { return a != 0.0 || b == 0.0 || std::signbit(a) == std::signbit(b); };
        return holds(fits(v.real(), beside.real()) && fits(v.imag(), beside.imag()), std::format("{}: {} but {} beside", to_string_view(f), show(v), show(beside)));
    }).value_or(fuzz::skip());
}

// Fewer bits are the rounding of more bits.
auto precisions_agree(std::int64_t which, Complex z, std::int64_t prec) -> fuzz::Verdict {
    const F f = function_of(which);
    const auto fewer = to_big_complex(z, 53).and_then([&](const BigComplex& b) { return big(f, b, prec); });
    const auto more = to_big_complex(z, 53).and_then([&](const BigComplex& b) { return big(f, b, 2 * prec + 90); });
    if (!fewer || !more) {
        return holds(!fewer && !more, "one precision is refused");
    }
    return zip_results(fewer, more).transform([&](const auto& both) {
        const auto& [a, b] = both;
        return holds(b.re.with_precision(prec) == a.re && b.im.with_precision(prec) == a.im, std::format("{} to {} bits", to_string_view(f), prec));
    }).value_or(fuzz::skip());
}

// Powers: with a whole exponent as products, and with any exponent by the logarithm of widefloat.
auto powers(Complex z, std::int64_t n) -> fuzz::Verdict {
    const auto r = rounded_power(z, {static_cast<double>(n), 0.0});
    const WideComplex w = wide_power(z, n);
    if (!r || !w.defined()) {
        return holds(!r && !w.defined(), "one refuses");
    }
    // A half is rounded alike by both: they have the exact number then.
    return r.transform([&](const RoundedValue& v) { return holds(v.value.real() == w.re.to_double() && v.value.imag() == w.im.to_double(), show(v.value)); }).value_or(fuzz::skip());
}
auto any_powers(Complex drawn, Complex a) -> fuzz::Verdict {
    const Complex z{drawn.real() + 0.0, drawn.imag() + 0.0};  // a WideReal has no -0
    const WideComplex w = wide_pow(z, a);
    const auto tiny = [](const WideReal& v) { return v.exponent() < -400; };
    if (a.imag() == 0.0 && a.real() == std::round(a.real())) {
        return fuzz::skip();  // exact ties are for `powers`
    }
    if (!w.defined() || (z == Complex{} && a.real() <= 0.0) || tiny(w.re) || tiny(w.im)) {
        return fuzz::skip();  // near an exact 0 widefloat has no digits
    }
    return rounded_power(z, a).transform([&](const RoundedValue& v) { return holds(v.value.real() == w.re.to_double() && v.value.imag() == w.im.to_double(), show(v.value)); }).value_or(fuzz::Verdict{"refused"});
}

// A part of z^w that is 0 has the sign that it has beside the axis, for whole and other exponents.
auto power_zeros(double x, double w, bool on_axis, bool negative_zero, bool whole) -> fuzz::Verdict {
    const double exponent = whole ? std::round(w) : w;
    if (x == 0.0 || exponent == 0.0) {
        return fuzz::skip();
    }
    const auto at = [&](double v) { return rounded_power(on_axis ? Complex{x, v} : Complex{v, x}, {exponent, 0.0}); };
    return zip_results(at(negative_zero ? -0.0 : 0.0), at(negative_zero ? -1e-150 : 1e-150)).transform([&](const auto& both) {
        const Complex v = std::get<0>(both).value;
        const Complex beside = std::get<1>(both).value;
        const auto fits = [](double a, double b) { return a != 0.0 || b == 0.0 || std::signbit(a) == std::signbit(b); };
        return holds(fits(v.real(), beside.real()) && fits(v.imag(), beside.imag()), std::format("{} but {} beside", show(v), show(beside)));
    }).value_or(fuzz::skip());
}

auto modulus(Complex z) -> fuzz::Verdict {
    const WideReal w = wide_abs(WideComplex{z});
    return rounded_modulus(z).transform([&](const RoundedValue& v) { return holds(v.value.real() == w.to_double() && same(v.value.imag(), 0.0), show(v.value)); }).value_or(fuzz::Verdict{"refused"});
}

auto products(Complex a, Complex b) -> fuzz::Verdict {
    const WideComplex exact = WideComplex{a} * WideComplex{b};
    const Complex p = rounded_product(a, b).value;
    if (p.real() != exact.re.to_double() || p.imag() != exact.im.to_double()) {
        return std::format("product {}", show(p));
    }
    const auto q = rounded_quotient(a, b);
    if (b == Complex{}) {
        return holds(q == std::unexpected(MathError::domain_error), "divided by 0");
    }
    const WideComplex ratio = WideComplex{a} / WideComplex{b};
    return q.transform([&](const RoundedValue& v) { return holds(v.value.real() == ratio.re.to_double() && v.value.imag() == ratio.im.to_double(), std::format("quotient {}", show(v.value))); }).value_or(fuzz::Verdict{"refused"});
}

auto converts(Complex z, std::int64_t prec) -> fuzz::Verdict {
    const auto r = to_big_complex(z, prec);
    if (prec < 1 || !std::isfinite(z.real()) || !std::isfinite(z.imag())) {
        return holds(r == std::unexpected(MathError::domain_error), "accepted a bad argument");
    }
    return r.transform([&](const BigComplex& v) { return holds(prec < 53 || (v.re.to_double() == z.real() && v.im.to_double() == z.imag()), "not exact"); }).value_or(fuzz::Verdict{"refused"});
}

// z^w to `prec` bits is the rounding of exp(w log z) with 300 more bits, computed from the parts.
auto big_powers(Complex z, Complex w, std::int64_t prec) -> fuzz::Verdict {
    if (z == Complex{} || w == Complex{}) {
        return fuzz::skip();
    }
    const std::int64_t more = prec + 300;
    const auto rounded = [prec](const Result<BigFloat>& v, const BigFloat& given) { return v.and_then([&](const BigFloat& x) { return x.with_precision(prec); }) == given; };
    return zip_results(to_big_complex(z, 53), to_big_complex(w, 53)).and_then([&](const auto& both) {
        const auto& [a, b] = both;
        return zip_results(big_power(a, b, prec), big(F::log, a, more)).and_then([&](const auto& given) {
            const auto& [power, log] = given;
            const auto product = [more](const BigFloat& p, const BigFloat& q) { return p.multiply(q, more).value_or(p); };
            const auto exponent = zip_results(product(b.re, log.re).subtract(product(b.im, log.im), more), product(b.re, log.im).add(product(b.im, log.re), more));
            return exponent.and_then([&](const auto& e) { return big(F::exp, {std::get<0>(e), std::get<1>(e)}, more); }).transform([&](const BigComplex& e) {
                // A part that is exactly 0 comes back as a tiny number.
                const auto fits = [&](const BigFloat& p, const BigFloat& q, const BigFloat& other) { return rounded(q, p) || (p.is_zero() && std::abs(q.to_double()) <= std::ldexp(std::abs(other.to_double()), -150)); };
                return holds(fits(power.re, e.re, e.im) && fits(power.im, e.im, e.re), "exp(w log z)");
            });
        });
    }).value_or(fuzz::skip());
}
// |z| and arg z are what log z says, and |z|^2 = x^2 + y^2 to twice the bits.
auto modulus_and_argument(Complex z, std::int64_t prec) -> fuzz::Verdict {
    if (z == Complex{}) {
        return fuzz::skip();
    }
    return to_big_complex(z, 53).and_then([&](const BigComplex& b) {
        return zip_results(big_modulus(b, prec), big_argument(b, prec), big(F::log, b, prec), b.re.multiply(b.re, 4000).and_then([&](const BigFloat& s) { return b.im.multiply(b.im, 4000).and_then([&](const BigFloat& t) { return s.add(t, 4000); }); }).and_then([prec](const BigFloat& n) { return n.sqrt(prec); }));
    }).transform([](const auto& v) {
        const auto& [size, angle, log, root] = v;
        return holds(size == root && angle == log.im, "|z| or arg z");
    }).value_or(fuzz::Verdict{"refused"});
}

auto value(std::int64_t which, Complex z) -> Result<Complex> { return rounded_elementary(function_of(which), z).transform([](const RoundedValue& r) { return Complex{std::clamp(r.value.real(), -1e308, 1e308), std::clamp(r.value.imag(), -1e308, 1e308)}; }); }

}  // namespace

auto main() -> int {
    const auto functions = fuzz::integers(0, static_cast<std::int64_t>(kElementaryFunctions) - 1);
    const auto parts = fuzz::mixed(fuzz::reals(-4.0, 4.0), fuzz::magnitudes(-20.0, 2.0, true), 0.4);
    const auto points = fuzz::complex_of(parts, parts);
    // Sums of products within the 512 bits of widefloat.
    const auto large = fuzz::magnitudes(-40.0, 40.0, true);
    const auto wild = fuzz::complex_of(large, large);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    return fuzz::Suite("fuzz: nimblecas.big_elementary", 2000)
        .function("to_string_view", [](std::int64_t i) { return to_string_view(function_of(i)); }, fuzz::integers(0, 255))
        .law("to_big_complex", converts, any, fuzz::integers(-2, 80))
        .function("rounded_elementary", value, functions, any)
        .law("rounded_elementary_agrees_with_widefloat", agrees_with_widefloat, functions, points)
        .law("big_elementary_inverts", inverts, functions, points)
        .law("rounded_elementary_symmetries", symmetries, functions, points)
        .law("rounded_elementary_zeros_have_the_sign_beside", zeros_have_the_sign_beside, functions, parts, fuzz::Arbitrary<bool>::make(), fuzz::Arbitrary<bool>::make())
        .law("big_elementary_precisions_agree", precisions_agree, functions, points, fuzz::integers(2, 300))
        .law("rounded_power_with_whole_exponents", powers, fuzz::complex_of(fuzz::reals(-3.0, 3.0), fuzz::reals(-3.0, 3.0)), fuzz::integers(-60, 60))
        .law("rounded_power", any_powers, fuzz::complex_of(fuzz::reals(-3.0, 3.0), fuzz::reals(-3.0, 3.0)), fuzz::complex_of(fuzz::reals(-9.0, 9.0), fuzz::reals(-9.0, 9.0)))
        .law("big_power", big_powers, points, points, fuzz::integers(2, 200))
        .law("big_modulus", modulus_and_argument, points, fuzz::integers(2, 200))
        .law("big_argument", modulus_and_argument, points, fuzz::integers(2, 200))
        .law("rounded_power_zeros_have_the_sign_beside", power_zeros, parts, fuzz::reals(-70.0, 70.0), fuzz::Arbitrary<bool>::make(), fuzz::Arbitrary<bool>::make(), fuzz::Arbitrary<bool>::make())
        .law("rounded_modulus", modulus, wild)
        .law("rounded_product", products, points, points)
        .law("rounded_quotient", products, points, points)
        .law("rounded_product_of_any_size", products, wild, wild)
        .run();
}
