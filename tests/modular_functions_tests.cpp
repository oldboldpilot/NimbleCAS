// Tests for nimblecas.modular_functions. Reference values: q-series summed by mpmath 1.3 with 60
// digits or more, and closed forms.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.modular_functions;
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
auto table(TestContext& t) -> void {
    near(t, modular_lambda({0.3, 0.8}), {0.7660028750453566524, 0.4097863252796356457}, "modular_lambda");
    near(t, klein_invariant({0.3, 0.8}), {-0.1422077718402678504, 0.2497845458853257752}, "klein_invariant");
    near(t, dedekind_eta({0.3, 0.8}), {0.8106015619000563261, 0.05873955417176298698}, "dedekind_eta");
    near(t, modular_lambda({-0.4375, 0.875}), {0.555934242446930017, -0.6910813268997346812}, "modular_lambda");
    near(t, klein_invariant({-0.4375, 0.875}), {0.003349076066356665422, -0.005618541430928388887}, "klein_invariant");
    near(t, dedekind_eta({-0.4375, 0.875}), {0.793180161507962376, -0.09000279668169290265}, "dedekind_eta");
    near(t, modular_lambda({2.25, 0.125}), {1.086569496815959211, -0.06714074765613461313}, "modular_lambda");
    near(t, klein_invariant({2.25, 0.125}), {4.585827586637263588, 12.77932593219035566}, "klein_invariant");
    near(t, dedekind_eta({2.25, 0.125}), {1.208670659865987993, 0.2950851497612014461}, "dedekind_eta");
    near(t, modular_lambda({0.3125, 0.015625}), {-187.7874160981488236, 48.34379176885966433}, "modular_lambda");
    near(t, klein_invariant({0.3125, 0.015625}), {4906.337618947436013, -2697.04521997702455}, "klein_invariant");
    near(t, dedekind_eta({0.3125, 0.015625}), {1.723935317891886523, 0.6150507994964197685}, "dedekind_eta");
    near(t, modular_lambda({0.0, 5.0}), {2.411224733617145423e-6, 0.0}, "modular_lambda");
    near(t, klein_invariant({0.0, 5.0}), {25481195521.62964642, 0.0}, "klein_invariant");
    near(t, dedekind_eta({0.0, 5.0}), {0.270090838144013719, 0.0}, "dedekind_eta");
}

auto special_values(TestContext& t) -> void {
    // lambda(i) = 1/2, J(i) = 1, J(1 + 2i) = (11/2)^3 = 287496 / 1728, eta(i) = Gamma(1/4) / (2 pi^(3/4)).
    near(t, modular_lambda({0.0, 1.0}), 0.5, "lambda(i)");
    near(t, klein_invariant({0.0, 1.0}), 1.0, "J(i)");
    near(t, klein_invariant({1.0, 2.0}), 287496.0 / 1728.0, "J(1 + 2i)");
    near(t, dedekind_eta({0.0, 1.0}), std::tgamma(0.25) / (2.0 * std::pow(std::numbers::pi, 0.75)), "eta(i)", 1e-15);
    // Near the triple zero exp(2 pi i / 3) the rounding of tau decides.
    t.expect_that(klein_invariant({-0.5, std::sqrt(3.0) / 2.0}), [&](const auto& value) { return std::abs(value) < 1e-40; }, "J at the corner");
    // Near a cusp: eta is below the range of double.
    t.expect(dedekind_eta({0.0, 1e-4}) == Complex{} && modular_lambda({0.0, 1e-4}) == Complex{1.0}, "near the cusp 0");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto open = std::unexpected(MathError::not_implemented);
    t.expect(modular_lambda(1.0) == domain && klein_invariant({0.0, -1.0}) == domain && dedekind_eta({std::nan(""), 1.0}) == domain, "outside the half plane");
    t.expect(modular_lambda({0.0, 1e16}) == open && klein_invariant({0.0, 1e-16}) == open && dedekind_eta({1e16, 1.0}) == open, "too far out");
    t.expect(klein_invariant({0.0, 200.0}) == std::unexpected(MathError::overflow), "overflow");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.modular_functions")
        .test("table", table)
        .test("special values", special_values)
        .test("refusals", refusals)
        .run();
}
