// Fuzz tests for nimblecas.oscillatory (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Integrals with a closed form in drawn parameters, right to their own error estimate, over frequencies
// of many sizes.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.oscillatory;
import nimblecas.quadrature;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

// `rounding` is what the closed form and the arguments of the caller's functions leave.
auto right(const auto& r, auto expected, double rounding, const QuadratureOptions& options) -> fuzz::Verdict {
    if (!r) {
        return "refused";
    }
    if (r->error > std::max(options.absolute, options.relative * std::abs(r->value))) {
        return "accepted above the tolerance";
    }
    const double miss = std::abs(r->value - expected);
    return miss <= r->error + rounding ? fuzz::pass() : std::format("off by {}, claimed error {}", miss, r->error);
}

// exp(p x) exp(i w x) over [a, a + length].
auto damped_wave(double p, double log_w, double a, double length) -> fuzz::Verdict {
    const Complex s{p, std::exp2(log_w)};
    const double b = a + length;
    const Complex expected = (std::exp(s * b) - std::exp(s * a)) / s;
    const double height = std::exp(std::abs(p) * (std::abs(a) + length));
    const double rounding = 1e-15 * height * (length + std::abs(a) + 4.0 / std::abs(s));
    const QuadratureOptions options{.absolute = 1e-11 * height * (1.0 + length)};
    return right(integrate_oscillatory([=](double x) { return std::exp(p * x); }, [=](double x) { return s.imag() * x; }, a, b, options),
                 expected, rounding, options);
}
// phase'(x) exp(i phase(x)) for a cubic phase, with up to two stationary points.
auto cubic_phase(double log_w, double c1, double c2, double c3) -> fuzz::Verdict {
    const double w = std::exp2(log_w);
    const auto phase = [=](double x) { return w * x * (c1 + x * (c2 + x * c3)); };
    const auto slope = [=](double x) { return w * (c1 + x * (2.0 * c2 + x * 3.0 * c3)); };
    const Complex expected = (std::polar(1.0, phase(1.0)) - std::polar(1.0, phase(-1.0))) * Complex{0.0, -1.0};
    const QuadratureOptions options{.absolute = 1e-9 + 1e-13 * w * 10.0};
    return right(integrate_oscillatory(slope, phase, -1.0, 1.0, options), expected, 1e-15 * (1.0 + 10.0 * w), options);
}
// x^(s - 1) with the cosine and the sine: Gamma(s) cos(pi s / 2) / w^s and with sin.
auto power_of_x(double s, double log_w, bool with_sine) -> fuzz::Verdict {
    const double w = std::exp2(log_w);
    const double size = std::tgamma(s) * std::pow(w, -s);
    const double angle = 0.5 * std::numbers::pi * s;
    const QuadratureOptions options{.absolute = 1e-9 * size};
    const Oscillation kernel{w, with_sine ? OscillatingKernel::sine : OscillatingKernel::cosine};
    return right(integrate_fourier([=](double x) { return std::pow(x, s - 1.0); }, kernel, 0.0, kInf, options),
                 size * (with_sine ? std::sin(angle) : std::cos(angle)), 1e-14 * size, options);
}
// exp(-c |x - a|) from a, and over the line, for periods far shorter and far longer than 1/c.
auto exponential(double c, double log_w, double a) -> fuzz::Verdict {
    const double w = std::exp2(log_w);
    const Complex one_side = std::polar(1.0, w * a) / Complex{c, -w};
    const auto f = [=](double x) { return std::exp(-c * std::abs(x - a)); };
    const QuadratureOptions options{.absolute = 1e-10 / c, .breakpoints = {a}};
    const double rounding = 1e-15 * (1.0 + (c + w) * std::abs(a)) / c;
    if (auto bad = right(integrate_fourier(f, {w}, a, kInf, options), one_side.real(), rounding, options)) {
        return bad;
    }
    if (auto bad = right(integrate_fourier(f, {-w, OscillatingKernel::sine}, a, kInf, options), -one_side.imag(), rounding, options)) {
        return bad;
    }
    const double both = 2.0 * c / (c * c + w * w) * std::cos(w * a);
    return right(integrate_fourier(f, {w}, -kInf, kInf, options), both, 2.0 * rounding, options);
}
// exp(-c x) J_v(w x): (sqrt(c^2 + w^2) - c)^v / (w^v sqrt(c^2 + w^2)); c = 0 gives 1/w.
auto bessel(double c, double w, double order) -> fuzz::Verdict {
    const double root = std::hypot(c, w);
    const double expected = std::pow(w / (root + c), order) / root;
    const QuadratureOptions options{.absolute = 1e-9 / root};
    return right(integrate_fourier([=](double x) { return std::exp(-c * x); }, {w, OscillatingKernel::bessel_j, order}, 0.0, kInf, options),
                 expected, 1e-13 / root, options);
}
// Splitting the half line anywhere gives the same integral.
auto additive(double cut, double log_w, double p) -> fuzz::Verdict {
    const double w = std::exp2(log_w);
    const auto f = [=](double x) { return std::pow(1.0 + x * x, -p); };
    const QuadratureOptions options{.absolute = 1e-10};
    const auto parts = zip_results(integrate_fourier(f, {w}, 0.0, kInf, options), integrate_fourier(f, {w}, 0.0, cut, options),
                                   integrate_fourier(f, {w}, cut, kInf, options));
    if (!parts) {
        return "refused";
    }
    const auto& [whole, head, tail] = *parts;
    const double miss = std::abs(whole.value - head.value - tail.value);
    return miss <= whole.error + head.error + tail.error + 1e-15 ? fuzz::pass() : std::format("off by {}", miss);
}
auto divergent(double p, double w, bool with_sine) -> fuzz::Verdict {
    const Oscillation kernel{w, with_sine ? OscillatingKernel::sine : OscillatingKernel::cosine};
    const auto r = integrate_fourier([=](double x) { return std::pow(1.0 + x, p); }, kernel, 0.0, kInf);
    return r ? std::format("a divergent integral has the value {}", r->value) : fuzz::pass();
}
auto contract(double a, double b, double w, double order) -> fuzz::Verdict {
    const QuadratureOptions options{.max_evaluations = 20'000};
    const auto f = [](double x) { return 1.0 / (1.0 + x * x); };
    const auto sound = [](const Result<QuadratureResult>& r) { return !r || (std::isfinite(r->value) && std::isfinite(r->error)); };
    const auto r = integrate_oscillatory(f, [=](double x) { return w * x; }, a, b, options);
    const bool ok = (!r || std::isfinite(std::abs(r->value) + r->error)) && sound(integrate_fourier(f, {w}, a, b, options)) &&
                    sound(integrate_fourier(f, {w, OscillatingKernel::bessel_j, order}, a, b, options));
    return ok ? fuzz::pass() : fuzz::Verdict{"a value that is not finite"};
}

}  // namespace

auto main() -> int {
    using fuzz::any_real;
    using fuzz::reals;
    const auto coin = fuzz::one_of(std::vector{false, true});
    return fuzz::Suite("fuzz: nimblecas.oscillatory", 100)
        .law("integrate_oscillatory", damped_wave, reals(-3.0, 3.0), reals(-3.0, 24.0), reals(-3.0, 3.0), reals(0.01, 5.0))
        .law("integrate_oscillatory_stationary", cubic_phase, reals(0.0, 14.0), reals(-3.0, 3.0), reals(-3.0, 3.0), reals(-3.0, 3.0))
        .law("integrate_fourier_power", power_of_x, reals(0.1, 0.9), reals(-10.0, 14.0), coin)
        .law("integrate_fourier_exponential", exponential, reals(0.1, 10.0), reals(-12.0, 12.0), reals(-5.0, 5.0))
        .law("integrate_fourier_bessel", bessel, reals(0.0, 3.0), reals(0.1, 20.0), reals(0.0, 8.0))
        .law("integrate_fourier_additive", additive, reals(0.01, 30.0), reals(-3.0, 8.0), reals(0.2, 3.0))
        .law("integrate_fourier_divergent", divergent, reals(0.0, 3.0), reals(0.1, 10.0), coin)
        .law("contract", contract, any_real(), any_real(), any_real(), reals(0.0, 100.0))
        .run();
}
