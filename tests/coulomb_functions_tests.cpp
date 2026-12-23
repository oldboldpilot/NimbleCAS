// Tests for nimblecas.coulomb_functions. The tables are from mpmath with 50 digits: 33.2.8 for H, and
// 33.14.4 and 33.14.7 (33.20.1 at the energy 0) for the others.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.coulomb_functions;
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
auto h_plus(TestContext& t) -> void {
    near(t, coulomb_h_plus(0, 0.5, 2.0), {0.5322112059077912322, 1.02112022429570365}, "coulomb_h_plus");
    near(t, coulomb_h_plus(3, -10.0, 0.25), {1.748257210856226795, 0.02738446327717047018}, "coulomb_h_plus");
    near(t, coulomb_h_plus(1, 0.0, 5.0), {-0.902191837570493216, -0.4754470403958539582}, "coulomb_h_plus");
    near(t, coulomb_h_plus(20, 4.0, 30.0), {-1.183834517601363424, 0.711416435095098848}, "coulomb_h_plus");
    near(t, coulomb_h_plus(0, -2.0, 100.0), {-0.8538395985404510179, -0.5015371374364615971}, "coulomb_h_plus");
}
auto regular(TestContext& t) -> void {
    near(t, coulomb_f(-0.25, 0, 3.0), -0.6693904804452894868, "coulomb_f");
    near(t, coulomb_f(-1.0, 2, 1.5), 0.1590289081772584049, "coulomb_f");
    near(t, coulomb_f(0.0, 1, 2.0), 0.8603429477512438807, "coulomb_f");
    near(t, coulomb_f(0.0, 2, -6.0), -85.53873102402278084, "coulomb_f");
    near(t, coulomb_f(0.5, 3, 10.0), -0.1613546044546545281, "coulomb_f");
    near(t, coulomb_f(2.0, 0, -1.0), -3.655175106985051268, "coulomb_f");
    near(t, coulomb_f(-0.3, 1, -4.0), 83.27043217287674909, "coulomb_f");
    near(t, coulomb_f(-1e-06, 1, 5.0), 0.0526617686521254447, "coulomb_f");
    near(t, coulomb_s(-0.25, 0, 3.0), -0.4733305479845852326, "coulomb_s");
    near(t, coulomb_s(0.0, 1, 2.0), 0.6083543325009280963, "coulomb_s");
    near(t, coulomb_s(0.0, 2, -6.0), -60.48501676117862074, "coulomb_s");
    near(t, coulomb_s(0.5, 3, 10.0), -0.5676544019418736143, "coulomb_s");
    near(t, coulomb_s(2.0, 0, -1.0), -2.599934521286171193, "coulomb_s");
    near(t, coulomb_s(-0.3, 1, -4.0), 49.26345203079239711, "coulomb_s");
    near(t, coulomb_s(-1e-06, 1, 5.0), 0.0372374751044435383, "coulomb_s");
}
auto irregular(TestContext& t) -> void {
    near(t, coulomb_h(-0.25, 0, 3.0), -0.7364943322356749765, "coulomb_h");
    near(t, coulomb_h(-1.0, 2, 1.5), 0.951043958593632026, "coulomb_h");
    near(t, coulomb_h(0.0, 1, 2.0), 0.3640442319069700214, "coulomb_h");
    near(t, coulomb_h(0.0, 2, -6.0), 0.005222174046419982348, "coulomb_h");
    near(t, coulomb_h(0.5, 3, 10.0), 2.171961337323612051, "coulomb_h");
    near(t, coulomb_h(2.0, 0, -1.0), 0.09011833864791827837, "coulomb_h");
    near(t, coulomb_h(-0.3, 1, -4.0), -0.003937746688094131299, "coulomb_h");
    near(t, coulomb_c(-0.25, 0, 3.0), -0.5207801366293038604, "coulomb_c");
    near(t, coulomb_c(0.0, 1, 2.0), 0.2574181450332666136, "coulomb_c");
    near(t, coulomb_c(0.0, 2, -6.0), 0.003692634680759961932, "coulomb_c");
    near(t, coulomb_c(0.5, 3, 10.0), 0.3086877872133014042, "coulomb_c");
    near(t, coulomb_c(2.0, 0, -1.0), 0.0633474238316141343, "coulomb_c");
    near(t, coulomb_c(-0.3, 1, -4.0), -0.003328003367485879934, "coulomb_c");
}

auto special_values(TestContext& t) -> void {
    // H_0^+(0, rho) = exp(i rho), and f(0, l; 0) = 0.
    near(t, coulomb_h_plus(0, 0.0, 3.0), std::polar(1.0, 3.0), "H_0^+(0, rho)");
    near(t, coulomb_h_minus(0, 0.0, 3.0), std::polar(1.0, -3.0), "H_0^-(0, rho)");
    t.expect(coulomb_f(-0.25, 2, 0.0) == 0.0 && coulomb_s(0.5, 0, 0.0) == 0.0, "r = 0");
    // The bound state epsilon = -1, l = 0: f = 2 r exp(-r), and A(-1, 1) = 0.
    near(t, coulomb_f(-1.0, 0, 1.5), 3.0 * std::exp(-1.5), "the ground state");
    t.expect(coulomb_s(-1.0, 1, 2.0) == 0.0 && coulomb_c(-1.0, 1, 2.0) == std::unexpected(MathError::domain_error), "B = 0");
}

// 33.13, by loggamma, 1F1 and Whittaker's W of mpmath with 50 digits.
auto complex_waves(TestContext& t) -> void {
    near(t, complex_coulomb_f(0.5, 1.5, 3.0), {0.6320617340147572848, 3.717576669969412649e-52}, "complex_coulomb_f");
    near(t, complex_coulomb_g(0.5, 1.5, 3.0), {1.476735436990227541, 0.0}, "complex_coulomb_g");
    near(t, complex_coulomb_h_plus(0.5, 1.5, 3.0), {1.476735436990227541, 0.6320617340147572848}, "complex_coulomb_h_plus");
    near(t, complex_coulomb_h_minus(0.5, 1.5, 3.0), {1.476735436990227541, -0.6320617340147572848}, "complex_coulomb_h_minus");
    near(t, complex_coulomb_f({1.25, 0.75}, {-0.5, 1.0}, {2.0, 1.0}), {1.247908846988478874, -0.2095939751394599518}, "complex_coulomb_f");
    near(t, complex_coulomb_g({1.25, 0.75}, {-0.5, 1.0}, {2.0, 1.0}), {0.5517877321850150036, 0.9713115083340992747}, "complex_coulomb_g");
    near(t, complex_coulomb_h_plus({1.25, 0.75}, {-0.5, 1.0}, {2.0, 1.0}), {0.7613817073244749554, 2.219220355322578149}, "complex_coulomb_h_plus");
    near(t, complex_coulomb_h_minus({1.25, 0.75}, {-0.5, 1.0}, {2.0, 1.0}), {0.3421937570455550518, -0.2765973386543795993}, "complex_coulomb_h_minus");
    near(t, complex_coulomb_f({-2.5, 1.0}, {3.0, -2.0}, {6.0, -4.0}), {0.6580832506458884561, -0.03463575919960363408}, "complex_coulomb_f");
    near(t, complex_coulomb_g({-2.5, 1.0}, {3.0, -2.0}, {6.0, -4.0}), {1.839496199703246919, -0.2531182909328006053}, "complex_coulomb_g");
    near(t, complex_coulomb_h_plus({-2.5, 1.0}, {3.0, -2.0}, {6.0, -4.0}), {1.874131958902850554, 0.4049649597130878509}, "complex_coulomb_h_plus");
    near(t, complex_coulomb_h_minus({-2.5, 1.0}, {3.0, -2.0}, {6.0, -4.0}), {1.804860440503643285, -0.9112015415786890614}, "complex_coulomb_h_minus");
    near(t, complex_coulomb_f({4.0, 2.0}, {0.25, -3.0}, {-3.0, 2.0}), {-0.02285617131001986844, -0.03701371902864925117}, "complex_coulomb_f");
    near(t, complex_coulomb_g({4.0, 2.0}, {0.25, -3.0}, {-3.0, 2.0}), {-1.798897136267457702, -2.207522199127102277}, "complex_coulomb_g");
    near(t, complex_coulomb_h_plus({4.0, 2.0}, {0.25, -3.0}, {-3.0, 2.0}), {-3.241675651356663237, -4.63492642488360472}, "complex_coulomb_h_plus");
    near(t, complex_coulomb_h_minus({4.0, 2.0}, {0.25, -3.0}, {-3.0, 2.0}), {-0.3561186211782521668, 0.2198820266294001656}, "complex_coulomb_h_minus");
    const auto domain = std::unexpected(MathError::domain_error);
    const auto large = std::unexpected(MathError::not_implemented);
    t.expect(complex_coulomb_f(-1.0, 0.0, 1.0) == domain && complex_coulomb_g({0.0, 1.0}, {1.0, 0.0}, 0.0) == domain && complex_coulomb_h_plus({0.0, 1.0}, {-1.0, 1.0}, 1.0) == domain, "poles");
    t.expect(complex_coulomb_f(2000.0, 0.0, 1.0) == large && complex_coulomb_f(0.0, 0.0, 1e6) == large && complex_coulomb_f(0.5, 1.0, 0.0) == std::complex<double>{}, "large arguments, and F at 0");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto missing = std::unexpected(MathError::not_implemented);
    const double nan = std::nan("");
    t.expect(coulomb_h_plus(-1, 0.0, 1.0) == domain && coulomb_h_plus(0, nan, 1.0) == domain && coulomb_h_minus(0, 0.0, 0.0) == domain, "H");
    t.expect(coulomb_f(nan, 0, 1.0) == domain && coulomb_h(1.0, 0, 0.0) == domain && coulomb_h(1.0, -1, 1.0) == domain && coulomb_f(1.0, 0, nan) == domain, "f and h");
    t.expect(coulomb_s(-0.5, 2, 1.0) == domain && coulomb_c(-0.5, 2, 1.0) == domain, "B < 0");
    t.expect(coulomb_f(0.0, 0, 1e6) == missing && coulomb_h(0.0, 0, 1e6) == missing && coulomb_f(1.0, 1001, 1.0) == missing, "too few bits");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.coulomb_functions")
        .test("H", h_plus)
        .test("f and s", regular)
        .test("h and c", irregular)
        .test("special values", special_values)
        .test("complex arguments", complex_waves)
        .test("refusals", refusals)
        .run();
}
