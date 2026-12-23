// Tests for nimblecas.parabolic_cylinder_w. The tables are from mpmath with 60 digits.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.parabolic_cylinder_w;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using Complex = std::complex<double>;

namespace {

// Relative to the modulus.
auto near(TestContext& t, const Result<Complex>& got, Complex want, std::string_view what, double tolerance = 4e-16) -> void {
    const Complex v = got.value_or(Complex{std::nan("")});
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {} + {} i, not {} + {} i", what, v.real(), v.imag(), want.real(), want.imag()));
}
[[maybe_unused]] auto near(TestContext& t, const Result<double>& got, double want, std::string_view what, double tolerance = 4e-16) -> void {
    const double v = got.value_or(std::nan(""));
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {}, not {}", what, v, want));
}
auto w_function(TestContext& t) -> void {
    near(t, parabolic_cylinder_w(0.0, 0.0), 1.022765672113168672, "parabolic_cylinder_w");
    near(t, parabolic_cylinder_w(0.5, 1.5), 0.3377149125354124769, "parabolic_cylinder_w");
    near(t, parabolic_cylinder_w(-3.0, -2.25), -0.6805940573788577813, "parabolic_cylinder_w");
    near(t, parabolic_cylinder_w(8.0, 4.0), 1.781348534540671639e-5, "parabolic_cylinder_w");
    near(t, parabolic_cylinder_w(8.0, -4.0), 14276.11550710161188, "parabolic_cylinder_w");
    near(t, parabolic_cylinder_w(-1.25, 30.0), -0.09981248560958660364, "parabolic_cylinder_w");
    near(t, parabolic_cylinder_w(20.0, 12.0), -5.916052230388525098e-15, "parabolic_cylinder_w");
    near(t, parabolic_cylinder_w_prime(0.0, 0.0), -0.4888705337234618988, "parabolic_cylinder_w_prime");
    near(t, parabolic_cylinder_w_prime(0.5, 1.5), -0.267263535067488586, "parabolic_cylinder_w_prime");
    near(t, parabolic_cylinder_w_prime(-3.0, -2.25), -0.3472882564464879008, "parabolic_cylinder_w_prime");
    near(t, parabolic_cylinder_w_prime(8.0, 4.0), -3.254959375163234403e-5, "parabolic_cylinder_w_prime");
    near(t, parabolic_cylinder_w_prime(8.0, -4.0), -30051.29145209631118, "parabolic_cylinder_w_prime");
    near(t, parabolic_cylinder_w_prime(-1.25, 30.0), 3.536362390886664087, "parabolic_cylinder_w_prime");
    near(t, parabolic_cylinder_w_prime(20.0, 12.0), -2.116232160998444541e-14, "parabolic_cylinder_w_prime");
}
auto u_bar(TestContext& t) -> void {
    near(t, parabolic_cylinder_u_bar(0.0, 0.5), 1.508775659182088551, "parabolic_cylinder_u_bar");
    near(t, parabolic_cylinder_u_bar(0.25, -3.0), 15.12447940628854504, "parabolic_cylinder_u_bar");
    near(t, parabolic_cylinder_u_bar(-2.5, 1.5), -0.7839469440318519298, "parabolic_cylinder_u_bar");
    near(t, parabolic_cylinder_u_bar(-0.5, -2.0), -1.38805420103843615, "parabolic_cylinder_u_bar");
    near(t, parabolic_cylinder_u_bar(-7.75, 3.0), 16.02273335325302414, "parabolic_cylinder_u_bar");
    near(t, parabolic_cylinder_u_bar(3.0, 10.0), -17495983783228.47683, "parabolic_cylinder_u_bar");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const double nan = std::nan("");
    t.expect(parabolic_cylinder_w(nan, 1.0) == domain && parabolic_cylinder_w_prime(1.0, nan) == domain && parabolic_cylinder_u_bar(nan, 1.0) == domain, "not finite");
    t.expect(parabolic_cylinder_u_bar(0.5, 1.0) == domain && parabolic_cylinder_u_bar(2.5, 1.0) == domain, "the poles");
    t.expect(parabolic_cylinder_u_bar(0.0, 100.0) == std::unexpected(MathError::overflow), "the range of double");
    t.expect(parabolic_cylinder_w(1e6, 1e3) == std::unexpected(MathError::not_implemented), "large arguments");
    // About 4.09e-69 from terms of the size 1e68: a value or a refusal, but not 0.
    const auto recessive = parabolic_cylinder_u_bar(0.0, -24.96886033652009);
    t.expect(recessive == std::unexpected(MathError::not_implemented) || std::abs(recessive.value_or(0.0) / 4.0876101297134699e-69 - 1.0) < 1e-13, "a recessive value");
    // The even part of U-bar(-1/2, x) vanishes: an odd function.
    t.expect(parabolic_cylinder_u_bar(-0.5, 0.0) == 0.0, "U-bar(-1/2, 0)");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.parabolic_cylinder_w")
        .test("W", w_function)
        .test("U-bar", u_bar)
        .test("refusals", refusals)
        .run();
}
