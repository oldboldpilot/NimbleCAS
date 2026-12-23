// Fuzz tests for nimblecas.hypergeometric_functions (Code Policy Rule 76).
// The laws are contiguous relations, Wronskians and transformations of DLMF 13 and 15, in the arithmetic with
// error bounds: the difference of the two sides has to be below its own bound, and that bound small.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

auto wide(Complex z) -> WideComplex { return WideComplex{z}; }
const WideComplex kOne{1.0};

// The sum of the terms is 0: within its error, and that is 56 bits below the largest term. Where a function
// says that it has fewer bits, or none, there is nothing to compare.
auto cancels(std::initializer_list<WideBall> terms, std::string_view what) -> fuzz::Verdict {
    WideBall sum;
    std::int64_t largest = WideBall::kExact;
    for (const WideBall& t : terms) {
        if (t.failure() || !t.value().defined()) {
            return fuzz::skip();
        }
        sum = sum + t;
        largest = std::max(largest, t.exponent());
    }
    if (sum.value().is_zero()) {
        return fuzz::pass();
    }
    if (sum.exponent() > sum.error() + 1) {
        return std::format("{}: 2^{} where the bound is 2^{} and the terms are 2^{}", what, sum.exponent(), sum.error(), largest);
    }
    return sum.error() < largest - 56 ? fuzz::pass() : fuzz::skip();
}

auto kummer(Complex a0, Complex b0, Complex z0) -> fuzz::Verdict {
    const WideComplex a = wide(a0);
    const WideComplex b = wide(b0);
    const WideComplex z = wide(z0);
    const auto m = [&](const WideComplex& p, const WideComplex& q) { return ball_olver_m(p, q, z); };
    // 13.3.1, 13.3.2 and 13.2.39.
    if (auto v = cancels({WideBall{b - a} * m(a - kOne, b), WideBall{a.scaled(1) - b + z} * m(a, b), -(WideBall{a} * m(a + kOne, b))}, "a - 1, a, a + 1"); v && !v->empty()) {
        return v;
    }
    if (auto v = cancels({m(a, b - kOne), WideBall{kOne - b - z} * m(a, b), WideBall{z * (b - a)} * m(a, b + kOne)}, "b - 1, b, b + 1"); v && !v->empty()) {
        return v;
    }
    return cancels({m(a, b), -(ball_exp(z) * ball_olver_m(b - a, b, -z))}, "the transformation of Kummer");
}
auto tricomi(Complex a0, Complex b0, Complex z0) -> fuzz::Verdict {
    const WideComplex a = wide(a0);
    const WideComplex b = wide(b0);
    const WideComplex z = wide(z0);
    if (z.is_zero()) {
        return fuzz::skip();
    }
    const auto u = [&](const WideComplex& p, const WideComplex& q) { return ball_tricomi_u(p, q, z); };
    // 13.3.7, 13.2.40 and the Wronskian 13.2.34 with M.
    if (auto v = cancels({u(a - kOne, b), WideBall{b - a.scaled(1) - z} * u(a, b), WideBall{a * (a - b + kOne)} * u(a + kOne, b)}, "a - 1, a, a + 1"); v && !v->empty()) {
        return v;
    }
    if (auto v = cancels({u(a, b), -(ball_pow(z, kOne - b) * u(a - b + kOne, WideComplex{2.0} - b))}, "the transformation of Kummer"); v && !v->empty()) {
        return v;
    }
    return cancels({WideBall{a} * ball_olver_m(a, b, z) * u(a + kOne, b + kOne), WideBall{a} * ball_olver_m(a + kOne, b + kOne, z) * u(a, b),
                    -(ball_pow(z, -b) * ball_exp(z) * ball_reciprocal_gamma(a))},
                   "the Wronskian");
}
auto gauss(Complex a0, Complex b0, Complex c0, Complex z0) -> fuzz::Verdict {
    const WideComplex a = wide(a0);
    const WideComplex b = wide(b0);
    const WideComplex c = wide(c0);
    const WideComplex z = wide(z0);
    const auto f = [&](const WideComplex& p, const WideComplex& q) { return ball_olver_f(p, b, q, z); };
    // 15.5.11, 15.5.18 and 15.8.1.
    if (auto v = cancels({WideBall{c - a} * f(a - kOne, c), WideBall{a.scaled(1) - c + (b - a) * z} * f(a, c), WideBall{a * (z - kOne)} * f(a + kOne, c)}, "a - 1, a, a + 1"); v && !v->empty()) {
        return v;
    }
    if (auto v = cancels({WideBall{z - kOne} * f(a, c - kOne), WideBall{c - kOne - (c.scaled(1) - a - b - kOne) * z} * f(a, c), WideBall{(c - a) * (c - b) * z} * f(a, c + kOne)}, "c - 1, c, c + 1");
        v && !v->empty()) {
        return v;
    }
    if (z == kOne) {
        return fuzz::pass();
    }
    return cancels({f(a, c), -(ball_pow(kOne - z, c - a - b) * ball_olver_f(c - a, c - b, c, z))}, "the transformation of Euler");
}
auto general(std::vector<Complex> upper, std::vector<Complex> lower, Complex z0) -> fuzz::Verdict {
    const auto a = upper | std::views::transform(wide) | std::ranges::to<std::vector>();
    const auto b = lower | std::views::transform(wide) | std::ranges::to<std::vector>();
    const WideComplex z = wide(z0);
    const auto with = [&](double first, double last) {
        auto moved = a;
        moved.front() += WideComplex{first};
        moved.back() += WideComplex{last};
        return ball_pfq(moved, b, z);
    };
    // (a - b) F = a F(a + 1) - b F(b + 1), as each term has the factor (a + n) - (b + n).
    if (auto v = cancels({WideBall{a.front() - a.back()} * with(0, 0), -(WideBall{a.front()} * with(1, 0)), WideBall{a.back()} * with(0, 1)}, "two upper parameters"); v && !v->empty()) {
        return v;
    }
    // A parameter above and below cancels.
    auto more = a;
    auto below = b;
    more.push_back(WideComplex{0.375});
    below.push_back(WideComplex{0.375});
    if (auto v = cancels({with(0, 0), -ball_pfq(more, below, z)}, "a common parameter"); v && !v->empty()) {
        return v;
    }
    const auto& c = b.front();
    return b.size() == 1 ? cancels({ball_reciprocal_gamma(c) * with(0, 0), -ball_olver_f(a.front(), a.back(), c, z)}, "2F1") : fuzz::pass();
}
// 3F2 outside of the disk where its series is summed: one law of three, because a value takes a tenth of a second.
auto continued(std::vector<Complex> upper, std::vector<Complex> lower, Complex z0, std::int64_t law) -> fuzz::Verdict {
    const auto a = upper | std::views::transform(wide) | std::ranges::to<std::vector>();
    const auto b = lower | std::views::transform(wide) | std::ranges::to<std::vector>();
    const WideComplex z = wide(z0);
    const WideComplex& first = a.front();
    const WideComplex& last = a.back();
    const WideComplex& c = b.front();
    auto first_up = a;
    first_up.front() += kOne;
    const WideBall here = ball_pfq(a, b, z);
    if (law == 0) {
        auto last_up = a;
        last_up.back() += kOne;
        return cancels({WideBall{first - last} * here, -(WideBall{first} * ball_pfq(first_up, b, z)), WideBall{last} * ball_pfq(last_up, b, z)}, "two upper parameters");
    }
    if (law == 1) {
        // A common parameter leaves 2F1, which has other formulas. A common parameter 0, -1, .. ends the series.
        if (b.back().im.is_zero() && !(WideReal{} < b.back().re) && (b.back().re - b.back().re.nearest_integer()).is_zero()) {
            return fuzz::skip();
        }
        return cancels({ball_reciprocal_gamma(c) * ball_pfq(std::array{first, b.back(), last}, b, z), -ball_olver_f(first, last, c, z)}, "2F1");
    }
    // c F(c) = (c - a) F(c + 1) + a F(a + 1; c + 1), as (a + n) - (c + n) = a - c.
    auto c_up = b;
    c_up.front() += kOne;
    return cancels({WideBall{c} * here, -(WideBall{c - first} * ball_pfq(a, c_up, z)), -(WideBall{first} * ball_pfq(first_up, c_up, z))}, "an upper and a lower parameter");
}
auto regularized(Complex a0, Complex b0, Complex c0, Complex z0) -> fuzz::Verdict {
    const std::array a{wide(a0)};
    const std::array b{wide(b0)};
    const WideComplex c = wide(c0);
    const WideComplex z = wide(z0);
    const auto f = [&](const WideComplex& shift, const WideComplex& first) { return ball_regularized_pfq(std::array{first}, b, c + shift, z); };
    // Each term with 1 / Gamma(c - 1 + n) has the factor c - 1 + n = (a + n) + (c - 1 - a).
    if (auto v = cancels({f(-kOne, a.front()), -(WideBall{a.front()} * f({}, a.front() + kOne)), -(WideBall{c - kOne - a.front()} * f({}, a.front()))}, "c - 1, a + 1"); v && !v->empty()) {
        return v;
    }
    return cancels({f({}, a.front()), -(ball_reciprocal_gamma(c) * ball_pfq(a, std::array{b.front(), c}, z))}, "1 / Gamma(c)");
}
// exp(x) E_1(x) x for the integral of exp(-t) / (1 + t / x), whose alternating series brackets it.
auto asymptotic(double x) -> fuzz::Verdict {
    const std::array a{kOne, kOne};
    const WideComplex z{x};
    const WideBall want = WideBall{z} * ball_tricomi_u(kOne, kOne, z);
    return cancels({ball_asymptotic(a, -(kOne / z)), -want}, "the asymptotic series of E_1");
}

auto exponential(Complex x, Complex y) -> fuzz::Verdict {
    return cancels({ball_exp(wide(x) + wide(y)), -(ball_exp(wide(x)) * ball_exp(wide(y)))}, "exp(x + y)");
}
auto powers(Complex z, Complex a, Complex b) -> fuzz::Verdict {
    if (auto v = cancels({ball_pow(wide(z), wide(a) + wide(b)), -(ball_pow(wide(z), wide(a)) * ball_pow(wide(z), wide(b)))}, "z^(a + b)"); v && !v->empty()) {
        return v;
    }
    // log z^2 = 2 log z in the right half plane.
    return z.real() > 0.0 ? cancels({ball_log(wide(z) * wide(z)), -(WideBall{2.0} * ball_log(wide(z)))}, "log z^2") : fuzz::skip();
}
auto sine(Complex z0) -> fuzz::Verdict {
    const WideComplex z = wide(z0);
    const WideBall s = ball_sin_pi(z);
    const WideBall c = ball_sin_pi(z + WideComplex{0.5});
    if (auto v = cancels({s * s, c * c, WideBall{-1.0}}, "sin^2 + cos^2"); v && !v->empty()) {
        return v;
    }
    const WideComplex turn{-wide_pi() * z.im, wide_pi() * z.re};
    const WideBall e = ball_exp(turn).widened(ball_exp(turn).exponent() - 480);
    return cancels({c, WideBall{WideComplex{Complex{0.0, 1.0}}} * s, -e}, "exp(pi i z)");
}
auto gamma(Complex z0) -> fuzz::Verdict {
    const WideComplex z = wide(z0);
    // 5.5.1, 5.5.3 and 5.5.2.
    if (auto v = cancels({ball_reciprocal_gamma(z), -(WideBall{z} * ball_reciprocal_gamma(z + kOne))}, "Gamma(z + 1)"); v && !v->empty()) {
        return v;
    }
    if (auto v = cancels({ball_pi() * ball_reciprocal_gamma(z) * ball_reciprocal_gamma(kOne - z), -ball_sin_pi(z)}, "the reflection"); v && !v->empty()) {
        return v;
    }
    if (auto v = cancels({ball_gamma(z) * ball_reciprocal_gamma(z), WideBall{-1.0}}, "the reciprocal"); v && !v->empty()) {
        return v;
    }
    return cancels({ball_digamma(z + kOne), -ball_digamma(z), -(WideBall{1.0} / WideBall{z})}, "psi(z + 1)");
}
auto parts(Complex z, Complex w) -> fuzz::Verdict {
    const WideBall x = ball_exp(wide(z)) * ball_exp(wide(w));
    const WideBall i{WideComplex{Complex{0.0, 1.0}}};
    return cancels({x, -ball_real(x), -(i * ball_imag(x))}, "real and imaginary part");
}
// (exp(a d) - 1) / d at d = 0.
auto limit(Complex a) -> fuzz::Verdict {
    return cancels({ball_limit([&](const WideComplex& d) { return (ball_exp(wide(a) * d) - WideBall{1.0}) / WideBall{d}; }), WideBall{-wide(a)}}, "the limit");
}

// A value with an error of 2^e has as many certain bits as e is below its exponent, and is rounded from 56 on.
auto certainty(Complex v, std::int64_t lost) -> fuzz::Verdict {
    if (v.real() == 0.0) {
        return fuzz::skip();
    }
    const WideComplex exact{v};
    const WideBall ball{exact, exact.exponent() - lost};
    const Result<Complex> want = lost >= 56 ? Result<Complex>{v} : std::unexpected(MathError::not_implemented);
    const WideBall real{WideComplex{v.real()}, WideComplex{v.real()}.exponent() - lost};
    const Result<double> want_real = lost >= 56 ? Result<double>{v.real()} : std::unexpected(MathError::not_implemented);
    return ball.bits() == lost && ball.rounded() == want && real.rounded_real() == want_real ? fuzz::pass() : fuzz::Verdict{"the certain bits"};
}

}  // namespace

auto main() -> int {
    const auto free = fuzz::complex_of(fuzz::reals(-9.0, 9.0), fuzz::mixed(fuzz::reals(0.0, 0.0), fuzz::reals(-6.0, 6.0), 0.5));
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-12, 12), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), fuzz::reals(0.0, 0.0));
    const auto parameter = fuzz::mixed(free, whole, 0.4);
    const auto near = fuzz::complex_of(fuzz::reals(-2.0, 2.0), fuzz::mixed(fuzz::reals(-2.0, 2.0), fuzz::reals(0.0, 0.0), 0.3));
    const auto middle = fuzz::complex_of(fuzz::reals(-50.0, 50.0), fuzz::mixed(fuzz::reals(-50.0, 50.0), fuzz::reals(0.0, 0.0), 0.3));
    const auto far = fuzz::complex_of(fuzz::reals(-900.0, 900.0), fuzz::reals(-900.0, 900.0));
    const auto z = fuzz::mixed(near, fuzz::mixed(middle, far, 0.3), 0.6);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto loose = fuzz::mixed(parameter, any, 0.3);
    const auto disk = fuzz::complex_of(fuzz::reals(-0.6, 0.6), fuzz::reals(-0.6, 0.6));
    return fuzz::Suite("fuzz: nimblecas.hypergeometric_functions", 80)
        .function("ball_olver_m", kummer, parameter, parameter, z)
        .function("ball_tricomi_u", tricomi, parameter, parameter, z)
        .function("ball_olver_f", gauss, parameter, parameter, parameter, fuzz::mixed(near, z, 0.2))
        .function("ball_pfq", general, fuzz::vectors_of(parameter, 2, 2), fuzz::vectors_of(parameter, 1, 3), disk)
        .function("ball_pfq", continued, fuzz::vectors_of(parameter, 3, 3), fuzz::vectors_of(parameter, 2, 2), fuzz::mixed(near, middle, 0.3), fuzz::integers(0, 2))
        .function("ball_regularized_pfq", regularized, parameter, parameter, parameter, fuzz::mixed(near, middle, 0.5))
        .function("ball_asymptotic", asymptotic, fuzz::reals(45.0, 900.0))
        .function("olver_m", olver_m, loose, loose, loose)
        .function("tricomi_u", tricomi_u, loose, loose, loose)
        .function("olver_f", olver_f, loose, loose, loose, fuzz::mixed(near, any, 0.3))
        .function("complex_hypergeom_pfq", [](const std::vector<Complex>& a, const std::vector<Complex>& b, Complex x) { return complex_hypergeom_pfq(a, b, x); },
                  fuzz::vectors_of(loose, 0, 4), fuzz::vectors_of(loose, 0, 3), fuzz::mixed(disk, loose, 0.4))
        .function("ball_exp", exponential, z, z)
        .function("ball_log", powers, z, parameter, parameter)
        .function("ball_pow", powers, z, parameter, parameter)
        .function("ball_sin_pi", sine, z)
        .function("ball_reciprocal_gamma", gamma, z)
        .function("ball_gamma", gamma, z)
        .function("ball_digamma", gamma, z)
        .function("ball_pi", gamma, near)
        .function("ball_real", parts, near, near)
        .function("ball_imag", parts, near, near)
        .function("ball_limit", limit, z)
        .function("WideBall::bits", certainty, near, fuzz::integers(1, 300))
        .function("WideBall::rounded", certainty, near, fuzz::integers(1, 300))
        .function("WideBall::rounded_real", certainty, near, fuzz::integers(1, 300))
        .run();
}
