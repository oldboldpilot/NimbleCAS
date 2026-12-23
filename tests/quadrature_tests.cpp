// Tests for nimblecas.quadrature against integrals with a closed form.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.quadrature;
import nimblecas.testing;

using namespace nimblecas;
using std::numbers::egamma;
using std::numbers::ln2;
using std::numbers::pi;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

// The value is right, and the estimate covers the true error.
auto close(TestContext& t, const Result<QuadratureResult>& r, double expected, std::string_view what) -> void {
    const double miss = r ? std::abs(r->value - expected) : kInf;
    t.expect(r && miss <= 1e-9 * std::max(1.0, std::abs(expected)) && miss <= r->error + 1e-15,
             std::format("{}: got {}, error {}, expected {}", what, r ? r->value : kNan,
                         r ? r->error : kNan, expected));
}
auto refused(TestContext& t, const Result<QuadratureResult>& r, MathError error, std::string_view what) -> void {
    t.expect(!r && r.error() == error, r ? std::format("{}: accepted as {}", what, r->value) : std::string{what});
}

auto finite_ranges(TestContext& t) -> void {
    close(t, integrate_adaptive([](double x) { return std::exp(x); }, 0.0, 1.0), std::numbers::e - 1.0, "exp");
    close(t, integrate_adaptive([](double x) { return std::exp(x); }, 1.0, 0.0), 1.0 - std::numbers::e, "reversed");
    close(t, integrate_adaptive([](double x) { return 1.0 / (1.0 + 1e6 * x * x); }, -1.0, 1.0),
          2e-3 * std::atan(1e3), "a narrow peak");
    close(t, integrate_adaptive([](double x) { return std::cos(500.0 * x); }, 0.0, 1.0), std::sin(500.0) / 500.0,
          "80 periods");
    close(t, integrate_adaptive([](double x) { return std::abs(x - 0.3); }, 0.0, 1.0, {.breakpoints = {0.3}}),
          0.29, "a kink at a breakpoint");
    close(t, integrate_adaptive([](double x) { return 1.0 / std::sqrt(x); }, 0.0, 1.0), 2.0, "1/sqrt(x)");
    close(t, integrate_adaptive([](double) { return 1.0; }, 2.0, 2.0), 0.0, "an empty range");
}
auto infinite_ranges(TestContext& t) -> void {
    const auto gauss = [](double x) { return std::exp(-x * x); };
    const auto lorentz = [](double x) { return 1.0 / (1.0 + x * x); };
    close(t, integrate_adaptive(gauss, -kInf, kInf), std::sqrt(pi), "the Gaussian");
    close(t, integrate_adaptive(gauss, kInf, -kInf), -std::sqrt(pi), "the Gaussian, reversed");
    close(t, integrate_adaptive(gauss, 1.0, kInf), 0.5 * std::sqrt(pi) * std::erfc(1.0), "its tail");
    close(t, integrate_adaptive(lorentz, -kInf, 0.0), pi / 2.0, "1/(1 + x^2) from the left");
    close(t, integrate_adaptive([](double x) { return x > 1e300 ? 0.0 : std::exp(-x) * std::log(x); }, 0.0, kInf),
          -egamma, "Euler's constant");
    close(t, integrate_adaptive([](double x) { return std::exp(-std::abs(x - 40.0)); }, -kInf, kInf,
                                {.breakpoints = {40.0}}),
          2.0, "a peak far from 0, at a breakpoint");
}
auto end_singularities(TestContext& t) -> void {
    close(t, integrate_endpoint_singular([](double x) { return std::log(x); }, 0.0, 1.0), -1.0, "log x");
    close(t, integrate_endpoint_singular([](double x) { return std::pow(x, -0.75); }, 0.0, 1.0), 4.0, "x^(-3/4)");
    const auto arcsine = [](double, double from_a, double to_b) { return 1.0 / std::sqrt(from_a * to_b); };
    close(t, integrate_endpoint_distances(arcsine, 3.0, 5.0), pi, "both ends, by distances");
    close(t, integrate_endpoint_distances(arcsine, 5.0, 3.0), -pi, "reversed");
    // Doubles near 1 are 1e-16 apart, which hides 2e-8 of this integral.
    refused(t, integrate_endpoint_singular([](double x) { return 1.0 / std::sqrt(1.0 - x); }, 0.0, 1.0),
            MathError::not_converged, "a singularity that rounding hides is refused");
    close(t, integrate_endpoint_singular([](double x) { return std::log(std::abs(x)); }, -1.0, 1.0,
                                         {.breakpoints = {0.0}}),
          -2.0, "a singularity at a breakpoint");
}
auto principal_values(TestContext& t) -> void {
    close(t, integrate_principal_value([](double) { return 1.0; }, -1.0, 2.0, 0.0), ln2, "1/x on [-1, 2]");
    close(t, integrate_principal_value([](double x) { return std::exp(x); }, -1.0, 1.0, 0.0),
          2.1145017507514574, "exp(x)/x: 2 Shi(1)");
    close(t, integrate_principal_value([](double x) { return x * x; }, 0.0, 3.0, 1.0), 7.5 + ln2,
          "x^2/(x - 1)");
    refused(t, integrate_principal_value([](double) { return 1.0; }, 0.0, 1.0, 1.0), MathError::domain_error,
            "the pole at an end");
}
auto boxes(TestContext& t) -> void {
    const std::vector<double> zero(3, 0.0);
    const std::vector<double> one(3, 1.0);
    const QuadratureOptions loose{.absolute = 1e-9, .relative = 1e-9, .max_evaluations = 3'000'000};
    const auto product = [](std::span<const double> x) {
        return std::ranges::fold_left(x, 1.0, [](double p, double v) { return p * std::exp(v); });
    };
    const double expected = std::pow(std::numbers::e - 1.0, 3);
    const auto r = integrate_box(product, zero, one, loose);
    t.expect(r && std::abs(r->value - expected) < 1e-8, "exp(x + y + z)");
    const auto reversed = integrate_box(product, one, zero, loose);
    t.expect(reversed && std::abs(reversed->value + expected) < 1e-8, "three reversed axes change the sign");
    const auto peak = integrate_box(
        [](std::span<const double> x) { return std::exp(-50.0 * (x.front() * x.front() + x.back() * x.back())); },
        std::vector{-2.0, -2.0}, std::vector{2.0, 2.0}, loose);
    t.expect(peak && std::abs(peak->value - pi / 50.0) < 1e-9, "a Gaussian in the plane");
    const auto oblique = integrate_box(
        [](std::span<const double> x) { return std::exp(1.5 * x[1] + x.back() - 1.3 * x.front()); },
        std::vector{-0.5, -0.5, -0.5}, std::vector{-1.0, 1.0, 1.0}, {.absolute = 1e-7, .relative = 1e-7});
    t.expect(oblique && std::abs(oblique->value + 7.614620345421255) <= oblique->error,
             "the errors along two axes cancel in one rule: the estimate still covers the error");
    const auto first_box = integrate_box(
        [](std::span<const double> x) {
            return std::exp(0.679 * x[0] + 1.0 * x[1] + 0.579 * x[2] + 0.707 * x[3]);
        },
        std::vector{-0.5, -0.5, -0.5, -0.5}, std::vector{-1.0, 1.0, 1.0, 1.0}, {.absolute = 1e-7, .relative = 1e-7});
    t.expect(first_box && std::abs(first_box->value + 2.1383006804298232) <= first_box->error,
             "the same on the first box, which has no history");
    refused(t, integrate_box(product, std::vector{0.0}, std::vector{1.0}), MathError::domain_error, "one dimension");
    refused(t, integrate_box(product, zero, std::vector{1.0, 1.0}), MathError::domain_error, "unequal sizes");
}
auto rules(TestContext& t) -> void {
    // Abramowitz and Stegun, Tables 25.4, 25.9 and 25.10.
    const auto legendre = gauss_legendre(5);
    t.expect(legendre && std::abs(legendre->nodes.back() - 0.906179845938664) < 1e-15 &&
                 std::abs(legendre->weights.back() - 0.236926885056189) < 1e-15,
             "Legendre, 5 points");
    const auto laguerre = gauss_laguerre(5);
    t.expect(laguerre && std::abs(laguerre->nodes.back() - 12.6408008442757827) < 1e-13 &&
                 std::abs(laguerre->weights.back() / 2.33699723857762e-5 - 1.0) < 1e-12,
             "Laguerre, 5 points");
    const auto hermite = gauss_hermite(5);
    t.expect(hermite && std::abs(hermite->nodes.back() - 2.020182870456086) < 1e-14 &&
                 std::abs(hermite->weights.back() / 1.99532420590459e-2 - 1.0) < 1e-12,
             "Hermite, 5 points");
    // Chebyshev: equal weights pi / n at cos((2k - 1) pi / 2n). Here alpha + beta = -1.
    const auto chebyshev = gauss_jacobi(6, -0.5, -0.5);
    t.expect(chebyshev && std::ranges::all_of(chebyshev->weights,
                                              [](double w) { return std::abs(w - pi / 6.0) < 1e-14; }) &&
                 std::abs(chebyshev->nodes.back() - std::cos(pi / 12.0)) < 1e-15,
             "Chebyshev, 6 points");
    t.expect(!gauss_legendre(0) && !gauss_legendre(1001) && !gauss_jacobi(3, -1.0, 0.0) &&
                 !gauss_laguerre(3, kNan),
             "bad parameters");
}
auto refusals(TestContext& t) -> void {
    const auto one = [](double) { return 1.0; };
    refused(t, integrate_adaptive([](double x) { return 1.0 / x; }, 0.0, 1.0), MathError::not_converged, "1/x diverges");
    refused(t, integrate_adaptive(one, 0.0, kInf), MathError::not_converged, "1 on a half-line diverges");
    refused(t, integrate_endpoint_singular([](double x) { return 1.0 / x; }, 0.0, 1.0), MathError::not_converged,
            "1/x by tanh-sinh");
    refused(t, integrate_adaptive([](double x) { return x < 0.7 ? 0.0 : kNan; }, 0.0, 1.0), MathError::domain_error,
            "a NaN value");
    refused(t, integrate_adaptive(one, kNan, 1.0), MathError::domain_error, "a NaN limit");
    refused(t, integrate_adaptive(one, 0.0, 1.0, {.absolute = 0.0, .relative = 0.0}), MathError::domain_error,
            "no tolerance");
    refused(t, integrate_adaptive([](double x) { return std::cos(1e5 * x); }, 0.0, 1.0, {.max_evaluations = 1000}),
            MathError::not_converged, "too few evaluations");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.quadrature")
        .test("finite_ranges", finite_ranges)
        .test("infinite_ranges", infinite_ranges)
        .test("end_singularities", end_singularities)
        .test("principal_values", principal_values)
        .test("boxes", boxes)
        .test("rules", rules)
        .test("refusals", refusals)
        .run();
}
