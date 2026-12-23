// Tests for nimblecas.oscillatory against closed forms, evaluated with mpmath at 40 digits where they hold
// exponential, Fresnel, Struve or Bessel functions.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.oscillatory;
import nimblecas.quadrature;
import nimblecas.testing;

using namespace nimblecas;
using std::numbers::e;
using std::numbers::pi;
using testing::TestContext;
using testing::TestSuite;
using enum OscillatingKernel;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

auto close(TestContext& t, const Result<QuadratureResult>& r, double expected, std::string_view what) -> void {
    const double miss = r ? std::abs(r->value - expected) : kInf;
    t.expect(r && miss <= 1e-9 * std::max(1.0, std::abs(expected)) && miss <= r->error + 1e-15,
             std::format("{}: got {}, error {}, expected {}", what, r ? r->value : kNan, r ? r->error : kNan, expected));
}
auto close(TestContext& t, const Result<OscillatoryResult>& r, std::complex<double> expected, std::size_t evaluations,
           std::string_view what) -> void {
    const double miss = r ? std::abs(r->value - expected) : kInf;
    t.expect(r && miss <= 1e-11 && miss <= r->error + 1e-16 && r->evaluations <= evaluations,
             r ? std::format("{}: got {} + {}i, error {}, {} evaluations", what, r->value.real(), r->value.imag(),
                             r->error, r->evaluations)
               : std::format("{}: refused", what));
}
auto refused(TestContext& t, const auto& r, MathError error, std::string_view what) -> void {
    t.expect(r == std::unexpected(error), what);
}

auto finite_ranges(TestContext& t) -> void {
    const auto f = [](double x) { return 1.0 / (1.0 + x); };
    close(t, integrate_oscillatory(f, [](double x) { return 100.0 * x; }, 0.0, 1.0),
          {-0.0024533162723144811, 0.0056992807895991666}, 2000, "frequency 100");
    close(t, integrate_oscillatory(f, [](double x) { return 1e6 * x; }, 0.0, 1.0),
          {-1.7499598527359087e-7, 5.3162402373003734e-7}, 2000, "frequency 10^6 for no more evaluations");
    close(t, integrate_oscillatory(f, [](double x) { return 100.0 * x; }, 1.0, 0.0),
          {0.0024533162723144811, -0.0056992807895991666}, 2000, "reversed");
    close(t, integrate_oscillatory([](double) { return 1.0; }, [](double x) { return 1000.0 * x * x; }, -1.0, 2.0),
          {0.039875718712384734, 0.039534385020516919}, 4000, "a stationary phase");
    close(t, integrate_oscillatory([](double x) { return 3.0 * x * x; }, [](double x) { return 500.0 * x * x * x; }, -1.0, 1.0),
          {2.0 * std::sin(500.0) / 500.0, 0.0}, 4000, "a stationary point of order 2");
    close(t, integrate_oscillatory([](double x) { return std::exp(x); }, [](double) { return pi / 2.0; }, 0.0, 1.0),
          {0.0, e - 1.0}, 200, "a constant phase");
    const auto root = integrate_oscillatory([](double x) { return 1.0 / std::sqrt(x); }, [](double x) { return 1e4 * x; }, 0.0, 1.0);
    t.expect(root && std::abs(root->value.real() - 0.012502584695272051) <= 1e-11, "1/sqrt(x) at the end");
    const auto kink = integrate_oscillatory([](double x) { return std::abs(x - 0.3); }, [](double x) { return 200.0 * x; },
                                            0.0, 1.0, {.breakpoints = {0.3}});
    // (x - c) e^(iwx) / (iw) + e^(iwx) / w^2 on each side
    const auto part = [](double x) { return std::polar(1.0, 200.0 * x) * std::complex{1.0 / 4e4, -(x - 0.3) / 200.0}; };
    close(t, kink, part(1.0) - 2.0 * part(0.3) + part(0.0), 2000, "a kink at a breakpoint");
}
auto fourier(TestContext& t) -> void {
    const auto lorentz = [](double x) { return 1.0 / (1.0 + x * x); };
    close(t, integrate_fourier(lorentz, {1.0}, 0.0, kInf), pi / (2.0 * e), "cos(x)/(1 + x^2)");
    close(t, integrate_fourier(lorentz, {-1.0}, kInf, 0.0), -pi / (2.0 * e), "the same, reversed");
    close(t, integrate_fourier(lorentz, {3.0}, -kInf, kInf), pi * std::exp(-3.0), "over the line");
    close(t, integrate_fourier([](double x) { return x / (1.0 + x * x); }, {1.0, sine}, -kInf, kInf), pi / e, "x sin(x)/(1 + x^2)");
    close(t, integrate_fourier([](double x) { return 1.0 / x; }, {5.0, sine}, 0.0, kInf), pi / 2.0, "sin(5x)/x");
    close(t, integrate_fourier([](double x) { return 1.0 / x; }, {-5.0, sine}, 0.0, kInf), -pi / 2.0, "sin(-5x)/x");
    close(t, integrate_fourier([](double x) { return 1.0 / std::sqrt(x); }, {1.0}, 0.0, kInf), std::sqrt(pi / 2.0), "cos(x)/sqrt(x)");
    close(t, integrate_fourier([](double x) { return 1.0 / (1.0 + x); }, {1.0, sine}, 0.0, kInf), 0.62144962423581336, "sin(x)/(1 + x)");
    close(t, integrate_fourier([](double x) { return std::exp(-x); }, {1e-4}, 0.0, kInf), 1.0 / (1.0 + 1e-8),
          "a period 10^4 times the decay");
    close(t, integrate_fourier([](double x) { return std::exp(-x); }, {1e4, sine}, 0.0, kInf), 1e4 / (1.0 + 1e8), "a high frequency");
    // Of the sine a zero lies 1/2 after the limit, and half a period of 12868 follows.
    close(t, integrate_fourier([](double x) { return std::exp(-8.0 * (x + 0.5)); }, {0x1p-12, sine}, -0.5, kInf),
          (0x1p-12 * std::cos(0x1p-13) - 8.0 * std::sin(0x1p-13)) / (64.0 + 0x1p-24), "a zero of the kernel next to the limit");
    close(t, integrate_fourier([](double x) { return x < 2.0 ? 1.0 : 0.0; }, {1.0}, 0.0, kInf, {.breakpoints = {2.0}}),
          std::sin(2.0), "a step at a breakpoint");
    close(t, integrate_fourier([](double x) { return x; }, {2.0}, 0.0, 3.0),
          (std::cos(6.0) - 1.0) / 4.0 + 1.5 * std::sin(6.0), "a finite range");
    close(t, integrate_fourier(lorentz, {0.0}, 0.0, kInf), pi / 2.0, "frequency 0");
}
auto hankel(TestContext& t) -> void {
    close(t, integrate_fourier([](double) { return 1.0; }, {2.0, bessel_j}, 0.0, kInf), 0.5, "J0(2x)");
    close(t, integrate_fourier([](double x) { return x / (1.0 + x * x); }, {1.0, bessel_j}, 0.0, kInf), 0.42102443824070833, "K0(1)");
    close(t, integrate_fourier([](double x) { return 1.0 / (1.0 + x); }, {1.0, bessel_j}, 0.0, kInf), 0.75461002577097217, "J0(x)/(1 + x)");
    close(t, integrate_fourier([](double x) { return 1.0 / x; }, {1.0, bessel_j, 2.5}, 0.0, kInf), 0.4, "J2.5(x)/x");
}
auto refusals(TestContext& t) -> void {
    const auto one = [](double) { return 1.0; };
    const auto nothing = MathError::not_converged;
    refused(t, integrate_fourier(one, {1.0}, 0.0, kInf), nothing, "cos(x) to infinity");
    refused(t, integrate_fourier([](double x) { return x; }, {1.0, sine}, 0.0, kInf), nothing, "x sin(x)");
    refused(t, integrate_fourier([](double x) { return std::cos(x) / std::sqrt(1.0 + x); }, {1.0}, 0.0, kInf), nothing,
            "cos(x)^2/sqrt(1 + x)");
    refused(t, integrate_fourier([](double x) { return 1.0 / x; }, {1.0}, 0.0, kInf), nothing, "cos(x)/x at 0");
    refused(t, integrate_oscillatory(one, [](double x) { return 1e17 * x; }, 0.0, 1.0, {.absolute = 1e-20}), nothing,
            "a phase without digits");
    const auto bad = MathError::domain_error;
    refused(t, integrate_oscillatory(one, one, 0.0, kInf), bad, "an infinite limit");
    refused(t, integrate_oscillatory([](double) { return kNan; }, one, 0.0, 1.0), bad, "NaN");
    refused(t, integrate_fourier(one, {kNan}, 0.0, 1.0), bad, "a NaN frequency");
    refused(t, integrate_fourier(one, {0.0, bessel_j}, 0.0, 1.0), bad, "a Bessel kernel of frequency 0");
    refused(t, integrate_fourier(one, {1.0, bessel_j}, -1.0, 1.0), bad, "a Bessel kernel below 0");
    refused(t, integrate_fourier(one, {1.0, cosine, 1.0}, 0.0, 1.0), bad, "an order for the cosine");
    refused(t, integrate_fourier(one, {1.0}, 0.0, 1.0, {.absolute = 0.0, .relative = 0.0}), bad, "no tolerance");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.oscillatory")
        .test("finite ranges", finite_ranges)
        .test("Fourier integrals", fourier)
        .test("Hankel integrals", hankel)
        .test("refusals", refusals)
        .run();
}
