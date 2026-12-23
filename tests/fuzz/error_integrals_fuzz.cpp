// Fuzz tests for nimblecas.error_integrals (Code Policy Rule 76).
// The laws are the recurrence of the repeated integrals, reflections, and the defining integrals by quadrature.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.error_integrals;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

constexpr Complex kI{0.0, 1.0};
auto value(const Result<Complex>& v) -> Complex { return v.value_or(Complex{std::nan("")}); }
// The terms add up to 0, relative to the largest; without a value of one of them there is nothing to compare.
auto cancels(std::initializer_list<Complex> terms, double tolerance, std::string_view what) -> fuzz::Verdict {
    const Complex sum = std::ranges::fold_left(terms, Complex{}, std::plus{});
    const double scale = std::ranges::fold_left(terms, 0.0, [](double m, Complex v) { return std::max(m, std::abs(v)); });
    if (!std::isfinite(std::abs(sum)) || scale > 1e290 || scale < 1e-280) {
        return fuzz::skip();
    }
    return std::abs(sum) <= tolerance * scale ? fuzz::pass() : fuzz::Verdict{std::format("{}: {} for terms of {}", what, std::abs(sum), scale)};
}
// The first of two verdicts that is a failure; one that passes counts before one that had nothing to compare.
auto both(const fuzz::Verdict& a, const fuzz::Verdict& b) -> fuzz::Verdict {
    const auto skipped = fuzz::skip();
    return a && a != skipped ? a : b && b != skipped ? b : a ? b : a;
}

auto repeated(std::int64_t n, Complex z) -> fuzz::Verdict {
    // 7.18.7, and erfc(z) + erfc(-z) = 2.
    const auto recurrence = cancels({static_cast<double>(2 * n) * value(repeated_erfc(n, z)), 2.0 * z * value(repeated_erfc(n - 1, z)), -value(repeated_erfc(n - 2, z))}, 1e-15, "the recurrence");
    return both(recurrence, cancels({value(repeated_erfc(0, z)), value(repeated_erfc(0, -z)), -2.0}, 1e-15, "erfc(-z)"));
}
auto fresnel(Complex z) -> fuzz::Verdict {
    const Complex f = value(fresnel_auxiliary_f(z));
    const Complex g = value(fresnel_auxiliary_g(z));
    const Complex phase = 0.5 * std::numbers::pi * kI * z * z;
    const double loss = 1e-15 * (3.0 + 4.0 * std::norm(z));
    return both(cancels({value(fresnel_f(z)), value(fresnel_f(-z)), {-1.0, -1.0}}, 1e-15, "F(-z)"),
                both(cancels({value(fresnel_f(z)) * std::exp(-phase), -g, -kI * f}, loss, "7.5.4"),
                     // The function with -i for i has the conjugate values at the conjugate point.
                     cancels({std::conj(value(fresnel_f(std::conj(z)))) * std::exp(phase), -g, kI * f}, loss, "its conjugate")));
}
auto staton(Complex z) -> fuzz::Verdict {
    const Complex v = value(goodwin_staton(z));
    if (z.imag() != 0.0) {
        // G(z) - G(-z) = -+pi i exp(-z^2) erfc(-+i z) above and below the real axis.
        const double sign = z.imag() > 0.0 ? 1.0 : -1.0;
        const Complex jump = sign * std::numbers::pi * kI * std::exp(-z * z) * value(repeated_erfc(0, -sign * kI * z));
        if (const auto r = cancels({v, -value(goodwin_staton(-z)), jump}, 1e-15 * (4.0 + 4.0 * std::norm(z)), "G(-z)"); r && !r->empty()) {
            return r;
        }
    }
    if (z.real() < 0.25) {
        return fuzz::skip();
    }
    // The trapezoidal rule after t = exp(s - exp(-s)).
    constexpr double kStep = 0.03125;
    Complex sum;
    for (int k = -160; k <= 96; ++k) {
        const double s = kStep * k;
        const double t = std::exp(s - std::exp(-s));
        sum += t * (1.0 + std::exp(-s)) * std::exp(-t * t) / (t + z);
    }
    return cancels({v, -kStep * sum}, 1e-13, "the integral");
}
auto voigt(double x, double t) -> fuzz::Verdict {
    // The trapezoidal rule converges like exp(-2 pi / h) for the poles at +-i.
    constexpr double kStep = 0.125;
    double u = 0.0;
    double v = 0.0;
    for (int k = -240; k <= 240; ++k) {
        const double y = kStep * k + x;
        const double w = std::exp(-(x - y) * (x - y) / (4.0 * t)) / (1.0 + y * y);
        u += w;
        v += w * y;
    }
    const double factor = kStep / std::sqrt(4.0 * std::numbers::pi * t);
    const double a = voigt_u(x, t).value_or(std::nan(""));
    const double b = voigt_v(x, t).value_or(std::nan(""));
    return std::abs(a - factor * u) < 1e-13 * a && std::abs(b - factor * v) < 1e-13 * std::max(a, std::abs(b)) ? fuzz::pass() : fuzz::Verdict{"the integral"};
}

}  // namespace

auto main() -> int {
    const auto z = fuzz::complex_of(fuzz::reals(-5.0, 5.0), fuzz::mixed(fuzz::reals(-5.0, 5.0), fuzz::reals(0.0, 0.0), 0.3));
    const auto any = fuzz::mixed(z, fuzz::complex_of(fuzz::any_real(), fuzz::any_real()), 0.5);
    const auto x = fuzz::reals(-12.0, 12.0);
    const auto t = fuzz::reals(0.1, 4.0);
    return fuzz::Suite("fuzz: nimblecas.error_integrals", 200)
        .function("repeated_erfc", repeated, fuzz::integers(1, 40), z)
        .function("fresnel_f", fresnel, z)
        .function("fresnel_auxiliary_f", fresnel, z)
        .function("fresnel_auxiliary_g", fresnel, z)
        .function("goodwin_staton", staton, z)
        .function("voigt_u", voigt, x, t)
        .function("voigt_v", voigt, x, t)
        .function("repeated_erfc", repeated_erfc, fuzz::mixed(fuzz::integers(-3, 300), fuzz::Arbitrary<std::int64_t>::make(), 0.2), any)
        .function("fresnel_f", fresnel_f, any)
        .function("fresnel_auxiliary_f", fresnel_auxiliary_f, any)
        .function("fresnel_auxiliary_g", fresnel_auxiliary_g, any)
        .function("goodwin_staton", goodwin_staton, any)
        .function("voigt_u", voigt_u, fuzz::any_real(), fuzz::any_real())
        .function("voigt_v", voigt_v, fuzz::any_real(), fuzz::any_real())
        .run();
}
