// Fuzz tests for nimblecas.widefloat (Code Policy Rule 76).
// The arithmetic is compared with nimblecas.bigfloat, the functions by their addition theorems.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigfloat;
import nimblecas.widefloat;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
// |a - b| < 2^-bits max(|a|, |b|, floor).
auto close(const WideComplex& a, const WideComplex& b, std::int64_t bits = 480, std::int64_t floor = -(std::int64_t{1} << 41)) -> bool {
    const WideComplex d = a - b;
    return d.defined() && (d.is_zero() || d.exponent() < std::max({a.exponent(), b.exponent(), floor}) - bits);
}
auto finite() -> fuzz::Domain<double> { return fuzz::mixed(fuzz::reals(-12.0, 12.0), fuzz::magnitudes(-40.0, 40.0, true), 0.3); }

// A number with all its bits in use: x + y / 3 2^-80.
auto full(double x, double y) -> WideReal { return WideReal{x} + (WideReal{y} / WideReal{3.0}).scaled(-80); }
auto big(double x, double y) -> Result<BigFloat> {
    const auto n = [](double v) { return BigFloat::from_double(v, 2000); };
    return zip_results(n(x), zip_results(zip_results(n(y), n(0x1p-80)).and_then(unpacked([&](const auto& first, const auto& second) { return first.multiply(second, 2000); })), n(3.0)).and_then(unpacked([&](const auto& first_value, const auto& second_value) { return first_value.divide(second_value, 2000); }))).and_then(unpacked([&](const auto& first_part, const auto& second_part) { return first_part.add(second_part, 2000); }));
}
// Agreement with software arithmetic of 700 bits, through three doubles of the difference.
auto same(const WideReal& got, const Result<BigFloat>& want, double floor = 0.0) -> bool {
    if (!want) {
        return !got.defined();
    }
    WideReal rest = got;
    BigFloat left = *want;
    double scale = 0.0;
    for (int i = 0; i < 9; ++i) {
        const double part = left.to_double();
        scale = i == 0 ? std::max(floor, std::abs(part)) : scale;
        rest -= WideReal{part};
        const auto next = BigFloat::from_double(part, 700).and_then([&](const auto& value) { return left.subtract(value, 700); });
        if (!next) {
            return false;
        }
        left = *next;
    }
    return rest.is_zero() || rest.exponent() < WideReal{scale}.exponent() - 440;
}
auto arithmetic(double a, double b, double c, double d) -> fuzz::Verdict {
    const WideReal x = full(a, b);
    const WideReal y = full(c, d);
    const auto p = big(a, b);
    const auto q = big(c, d);
    if (!p || !q) { return "big gives an error"; }
    const double size = std::max({std::abs(a), std::abs(c), 0x1p-80});
    if (!same(x + y, p->add(*q, 700), size) || !same(x - y, p->subtract(*q, 700), size)) {
        return "a sum";
    }
    if (!same(x * y, p->multiply(*q, 700)) || !same(x / y, p->divide(*q, 700))) {
        return "a product or quotient";
    }
    if (!same(wide_sqrt(x.abs()), (p->sign() < 0 ? p->negate() : *p).sqrt(700))) {
        return "a square root";
    }
    WideReal z = x;
    z += y;
    z -= y;
    z *= WideReal{2.0};
    z /= WideReal{4.0};
    const std::int64_t gap = std::max<std::int64_t>(0, y.exponent() - x.exponent());
    return holds(close(z, x.scaled(-1), 500 - std::min<std::int64_t>(gap, 400)) && (x < y) == (*p < *q) && (x == y) == (*p == *q) &&
                     x.negative() == (p->sign() < 0) && x.abs() >= x && -(-x) == x && x.is_zero() == p->is_zero(),
                 "assignment, order or sign");
}
auto conversions(double a, double b, std::int64_t n, std::int64_t d) -> fuzz::Verdict {
    if (WideReal{a}.to_double() != a || full(a, b).to_double() != full(a, b).rounded().value_or(std::nan(""))) {
        return "a double and back";
    }
    if (d != 0 && !close(WideReal::ratio(n, d) * WideReal::ratio(d, 1), WideReal::ratio(n, 1), 500)) {
        return "a ratio";
    }
    if (WideReal::parse(std::format("{}", a)).to_double() != a) {
        return "a decimal";
    }
    const WideReal k = full(a, b).nearest_integer();
    return holds((full(a, b) - k).abs() <= WideReal{0.5} && k.nearest_integer() == k &&
                     (std::abs(a) > 1e15 || k.to_double() == std::round(k.to_double())) &&
                     WideReal{a}.scaled(n % 1000).scaled(-(n % 1000)) == WideReal{a},
                 "the nearest integer or a scaling");
}
auto exponentials(double a, double b) -> fuzz::Verdict {
    const WideReal x = full(a, b);
    if (std::abs(a) > 1e6) {
        return fuzz::skip();
    }
    const WideReal e = wide_exp(x);
    // The absolute error of x is that of the logarithm.
    if (!close(wide_log(e), x, 480, 1) || !close(e * wide_exp(-x), WideReal{1.0}, 470)) {
        return "exp and log";
    }
    if (!close(wide_exp(x + WideReal{1.0}), e * wide_exp(WideReal{1.0}), 480 - std::max<std::int64_t>(0, x.exponent()))) {
        return "the addition theorem";
    }
    const WideReal s = wide_sinh(x);
    const WideReal c = wide_cosh(x);
    if (!close(s + c, e, 478, c.exponent()) || !close(wide_sinh(x.scaled(1)), (s * c).scaled(1), 470)) {
        return "sinh and cosh";
    }
    const WideReal p = x.abs() + WideReal{0.25};
    return holds(close(wide_pow(p, WideReal{3.0}), p * p * p, 470) && close(wide_pow(p, WideReal{0.5}), wide_sqrt(p), 470), "a power");
}
auto circular(double a, double b, double c) -> fuzz::Verdict {
    const WideReal x = full(a, b);
    const WideReal y = full(c, b);
    if (std::max(std::abs(a), std::abs(c)) > 1e38) {
        return holds(!wide_sincos(WideReal{1.0}.scaled(128)).sin.defined(), "an argument that cannot be reduced");
    }
    const auto f = wide_sincos(x);
    const auto g = wide_sincos(y);
    const std::int64_t bits = 480 - std::max<std::int64_t>({0, x.exponent(), y.exponent()});
    if (!close(wide_sincos(x + y).sin, f.sin * g.cos + f.cos * g.sin, bits, 1) ||
        !close(wide_sincos(x + y).cos, f.cos * g.cos - f.sin * g.sin, bits, 1)) {
        return "the addition theorem";
    }
    const auto h = wide_sincos_pi(x);
    const auto quarter = wide_sincos_pi(x + WideReal{0.5});
    if (!close(h.sin * h.sin + h.cos * h.cos, WideReal{1.0}, 480) || !close(quarter.sin, h.cos, bits, 1) ||
        !close(wide_sin_pi(x), h.sin, 500) || (std::abs(a) < 100 && !close(wide_sincos(x * wide_pi()).sin, h.sin, 470, 1))) {
        return "sin(pi x)";
    }
    // The angle of the point at this angle.
    const WideReal r = y.abs() + WideReal{1.0};
    const WideReal angle = wide_atan2(r * f.sin, r * f.cos);
    return holds(close(wide_sincos(angle).sin, f.sin, 470, 1) && close(wide_sincos(angle).cos, f.cos, 470, 1) &&
                     angle.abs() <= wide_pi(),
                 "the angle of a point");
}
auto small() -> fuzz::Domain<double> { return fuzz::reals(-9.0, 9.0); }
auto complex_functions(double a, double b, double c, double d) -> fuzz::Verdict {
    const WideComplex z{full(a, c), full(b, d)};
    const WideComplex w{full(c, a), full(d, b)};
    if (z.is_zero() || w.is_zero()) {
        return fuzz::skip();
    }
    if (!close(z / w * w, z, 500) || !close((z * w).norm(), z.norm() * w.norm(), 495) || !close(z * z.conj(), z.norm(), 495) ||
        !close(z - w + w, z, 500, w.exponent()) || !close(-z.scaled(1) + z + z, 0.0, 490, z.exponent())) {
        return "arithmetic";
    }
    WideComplex v = z;
    v += w;
    v -= w;
    v *= w;
    v /= w;
    if (!close(v, z, 495, w.exponent())) {
        return "assignment";
    }
    const WideComplex root = wide_sqrt(z);
    if (!close(root * root, z, 495) || root.re.negative() || !close(wide_abs(z) * wide_abs(z), z.norm(), 495)) {
        return "the root";
    }
    const WideComplex l = wide_log(z);
    if (!close(wide_exp(l), z, 480) || l.im.abs() > wide_pi() || !close(wide_exp(z + w), wide_exp(z) * wide_exp(w), 470)) {
        return "exp and log";
    }
    if (!close(wide_sin(z + w), wide_sin(z) * wide_cos(w) + wide_cos(z) * wide_sin(w), 440, 1) ||
        !close(wide_sin(z * WideComplex{wide_pi()}), wide_sin_pi(z), 440, 1)) {
        return "sin and cos";
    }
    return holds(close(wide_pow(z, WideComplex{-3.0}), wide_power(z, -3), 470) &&
                     close(wide_pow(z, w) * wide_pow(z, WideComplex{1.0} - w), z, 440) &&
                     close(wide_power(z, 7), wide_power(z, 3) * wide_power(z, 4), 490),
                 "powers");
}
auto gammas(double a, double b, double c) -> fuzz::Verdict {
    const WideComplex z{full(a, c), full(b, c)};
    const WideComplex g = wide_reciprocal_gamma(z);
    if (!close(wide_reciprocal_gamma(z + WideComplex{1.0}) * z, g, 460)) {
        return "the recurrence";
    }
    const WideComplex half{0.5};
    const WideComplex duplicated = g * wide_reciprocal_gamma(z + half) * WideComplex{wide_sqrt(wide_pi())};
    // Gamma(z) Gamma(z + 1/2) = 2^(1 - 2z) sqrt(pi) Gamma(2z), for the reciprocals.
    if (!close(duplicated * wide_pow(WideComplex{2.0}, WideComplex{1.0} - z.scaled(1)), wide_reciprocal_gamma(z.scaled(1)), 440)) {
        return "the duplication formula";
    }
    if (g.is_zero()) {
        return holds(!wide_gamma(z).defined() && !wide_digamma(z).defined(), "a pole");
    }
    const WideComplex p = wide_digamma(z);
    return holds(close(wide_gamma(z) * g, 1.0, 500) && close(wide_digamma(z + WideComplex{1.0}) - WideComplex{1.0} / z, p, 440, 1) &&
                     close((p + wide_digamma(z + half)).scaled(-1) + WideComplex{wide_ln2()}, wide_digamma(z.scaled(1)), 440, 1),
                 "Gamma or psi");
}
// Fewer words: cut towards 0, and a root with the stated error.
auto shorter(double a, double b, std::int64_t words) -> fuzz::Verdict {
    const WideReal x = full(a, b);
    const int n = static_cast<int>(words);
    const WideReal cut = x.truncated(n);
    const WideReal rest = x.abs() - cut.abs();
    if (rest.negative() || (!rest.is_zero() && rest.exponent() > x.exponent() - 64 * n) || cut.truncated(n) != cut || (n >= 8 && cut != x) || x.is_zero() != cut.is_zero()) {
        return "a cut";
    }
    const WideComplex z{x, WideReal{b}};
    if (z.truncated(n).re != cut || z.truncated(n).im != WideReal{b}) {
        return "a complex cut";
    }
    const std::int64_t bits = std::min(64 * n - 9, 500);
    return holds(close(wide_sqrt(x.abs(), n), wide_sqrt(x.abs()), bits) && close(wide_sqrt(z, n), wide_sqrt(z), bits - 2), "a root");
}
// The rule is exact for x^k with k < 2 n.
auto gauss(std::int64_t n, std::int64_t k) -> fuzz::Verdict {
    const auto rule = wide_gauss_legendre(static_cast<std::size_t>(n));
    k %= 2 * n;
    WideReal sum;
    for (const auto& [x, weight] : std::views::zip(rule->nodes, rule->weights)) {
        sum += weight * wide_power(WideComplex{x}, k).re;
    }
    const WideReal error = sum - (k % 2 == 0 ? WideReal::ratio(2, k + 1) : WideReal{});
    return holds(static_cast<std::int64_t>(rule->nodes.size()) == n && rule->weights.size() == rule->nodes.size() && (error.is_zero() || error.exponent() < -485) &&
                     std::ranges::is_sorted(rule->nodes, [](const WideReal& a, const WideReal& b) { return a < b; }),
                 "a power");
}
auto constants(std::int64_t) -> fuzz::Verdict {
    return holds(wide_sincos(wide_pi()).sin.exponent() < -505 && close(wide_exp(wide_ln2()), 2.0) &&
                     close(wide_digamma(1.0), -wide_euler_gamma()),
                 "a constant");
}
// Any double, NaN and infinities included: undefined or a number, and no surprise in rounding.
auto anything(double a, double b) -> fuzz::Verdict {
    const WideComplex z{a, b};
    const WideComplex w = wide_gamma(z) + wide_digamma(z) + wide_pow(z, z) + wide_sin(z) + wide_sin_pi(z) + wide_power(z, 1'000'000'007);
    const auto r = w.rounded();
    return holds(w.defined() || !r, "an undefined number was rounded");
}

}  // namespace

auto main() -> int {
    const auto digits = fuzz::reals(-1.0, 1.0);
    const auto any = fuzz::any_real();
    const auto wide = fuzz::Arbitrary<std::int64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.widefloat", 100)
        .law("WideReal: + - * / += -= *= /= sqrt abs negative is_zero", arithmetic, finite(), digits, finite(), digits)
        .law("WideReal: ratio parse to_double rounded nearest_integer scaled exponent defined", conversions, finite(), digits, wide, wide)
        .law("WideComplex: norm conj scaled exponent rounded", complex_functions, small(), small(), small(), small())
        .function("wide_exp", exponentials, finite(), digits)
        .function("wide_log", exponentials, finite(), digits)
        .function("wide_pow", exponentials, finite(), digits)
        .function("wide_sinh", exponentials, finite(), digits)
        .function("wide_cosh", exponentials, finite(), digits)
        .function("wide_sqrt", exponentials, finite(), digits)
        .function("wide_sincos", circular, finite(), digits, finite())
        .function("wide_sincos_pi", circular, finite(), digits, finite())
        .function("wide_atan2", circular, finite(), digits, finite())
        .function("wide_abs", complex_functions, small(), small(), small(), small())
        .function("wide_sin", complex_functions, small(), small(), small(), small())
        .function("wide_cos", complex_functions, small(), small(), small(), small())
        .function("wide_sin_pi", complex_functions, small(), small(), small(), small())
        .function("wide_power", complex_functions, small(), small(), small(), small())
        .function("wide_gamma", gammas, fuzz::reals(-60.0, 60.0), fuzz::reals(-20.0, 20.0), digits)
        .function("wide_reciprocal_gamma", gammas, fuzz::reals(-60.0, 60.0), fuzz::reals(-20.0, 20.0), digits)
        .function("wide_digamma", gammas, fuzz::reals(-60.0, 60.0), fuzz::reals(-20.0, 20.0), digits)
        .law("WideReal and WideComplex: truncated, wide_sqrt with fewer words", shorter, finite(), digits, fuzz::integers(1, 9))
        .function("wide_gauss_legendre", gauss, fuzz::integers(1, 60), fuzz::integers(0, 119))
        .function("wide_pi", constants, fuzz::integers(0, 0))
        .function("wide_ln2", constants, fuzz::integers(0, 0))
        .function("wide_euler_gamma", constants, fuzz::integers(0, 0))
        .law("any arguments", anything, any, any)
        .run();
}
