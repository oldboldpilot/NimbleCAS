// Tests for nimblecas.theta_functions. Reference values: the defining series summed by mpmath 1.3 with
// at least 60 digits, and closed forms.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.theta_functions;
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
auto jacobi(TestContext& t) -> void {
    near(t, complex_theta(1, {0.5, 0.25}, {0.3, 0.8}, 0), {0.4628799737607966566, 0.345670704855373794}, "complex_theta");
    near(t, complex_theta(2, {0.5, 0.25}, {0.3, 0.8}, 0), {0.9738158726779572608, 0.1033525861192829005}, "complex_theta");
    near(t, complex_theta(3, {0.5, 0.25}, {0.3, 0.8}, 0), {1.115477097403921084, 0.03820486590954352245}, "complex_theta");
    near(t, complex_theta(4, {0.5, 0.25}, {0.3, 0.8}, 0), {0.884504200200906461, -0.03799098814698179859}, "complex_theta");
    near(t, complex_theta(1, {0.0, 0.0}, {0.0, 1.0}, 1), {0.9067676551677312202, 0.0}, "complex_theta");
    near(t, complex_theta(3, {0.0, 0.0}, {0.0, 1.0}, 0), {1.086434811213308015, 0.0}, "complex_theta");
    near(t, complex_theta(3, {1.2, 1.0}, {-0.06, 0.18268352405273466}, 0), {-0.1798283212193900392, 0.3701413365532642344}, "complex_theta");
    near(t, complex_theta(3, {1.2, 1.0}, {-0.06, 0.18268352405273466}, 12), {8786856867.994326039, 6257534068.572593258}, "complex_theta");
    near(t, complex_theta(3, {-2.0, 1.0}, {0.5, 0.01}, 3), {-2.382987907835199316e+17, -3.908046705578630341e+17}, "complex_theta");
    near(t, complex_theta(2, {3.0, 4.0}, {-7.25, 0.125}, 1), {-4.171346390450917597e+18, 5.307798031600091683e+18}, "complex_theta");
    near(t, complex_theta(4, {0.001, 0.0}, {0.25, 0.005}, 12), {-2.212563244611057721e+17, -2.212563245077817392e+17}, "complex_theta");
    near(t, complex_theta(1, {10000000000.0, 0.0}, {1.0, 2.0}, 0), {-0.1433189786691860275, -0.1433189786691860275}, "complex_theta");
    near(t, complex_theta(3, {0.5, 0.0}, {0.0, 40.0}, 2), {-1.149933309990005808e-54, -3.117699026869228715e-226}, "complex_theta");
    near(t, complex_theta(1, {9.094947017729282e-13, 0.0}, {0.1, 0.02}, 0), {8.669349604786848795e-12, 8.773513131580685665e-12}, "complex_theta");
}
auto nome(TestContext& t) -> void {
    near(t, complex_theta_nome(3, {0.5, 0.25}, {-0.5, 0.0}, 0), {0.3194945651103087835, 0.3061678370278061467}, "complex_theta_nome");
    near(t, complex_theta_nome(2, {0.5, 0.0}, {-0.25, 0.5}, 0), {1.277130401599490276, 0.6952092792826555815}, "complex_theta_nome");
    near(t, complex_theta_nome(1, {1.0, 0.0}, {0.99, 0.0}, 1), {1.674947106075874966e-11, -1.00993597313615411e-182}, "complex_theta_nome");
}
auto neville(TestContext& t) -> void {
    near(t, neville_theta(NevilleKind::s, {0.75, -0.5}, {0.3, 0.8}), {0.8127450980818664592, -0.4346470279724691488}, "neville_theta");
    near(t, neville_theta(NevilleKind::c, {0.75, -0.5}, {0.3, 0.8}), {0.9978710038505794429, 0.2657990000537877082}, "neville_theta");
    near(t, neville_theta(NevilleKind::d, {0.75, -0.5}, {0.3, 0.8}), {0.8693166787317044435, 0.09885561013258763195}, "neville_theta");
    near(t, neville_theta(NevilleKind::n, {0.75, -0.5}, {0.3, 0.8}), {1.184170397994472378, -0.07433400338616953279}, "neville_theta");
}

auto special_values(TestContext& t) -> void {
    // theta_3(0 | i) = pi^(1/4) / Gamma(3/4), theta_1'(0) = theta_2 theta_3 theta_4 (20.4.6).
    near(t, complex_theta(3, 0.0, {0.0, 1.0}), std::pow(std::numbers::pi, 0.25) / std::tgamma(0.75), "pi^(1/4) / Gamma(3/4)", 1e-15);
    const Complex tau{0.25, 0.75};
    const auto at = [&](int j) { return complex_theta(j, 0.0, tau).value_or(std::complex<double>{std::nan("")}); };
    near(t, complex_theta(1, 0.0, tau, 1), at(2) * at(3) * at(4), "the derivative of theta_1", 1e-15);
    t.expect(complex_theta(1, 0.0, tau) == Complex{} && complex_theta(3, 0.0, tau, 5) == Complex{}, "exact zeros at 0");
    t.expect(complex_theta_nome(1, 0.5, 0.0) == Complex{} && complex_theta_nome(4, 0.5, 0.0) == Complex{1.0} &&
                 complex_theta_nome(4, 0.5, 0.0, 1) == Complex{},
             "q = 0");
    // 1e10 is far from 0 in units of the width of theta_3 for a small Im tau.
    t.expect(complex_theta(3, 1e10, {0.0, 1e-3}).has_value(), "a large argument near the real axis of tau");
}
auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto open = std::unexpected(MathError::not_implemented);
    t.expect(complex_theta(0, 1.0, {0.0, 1.0}) == domain && complex_theta(5, 1.0, {0.0, 1.0}) == domain && complex_theta(1, 1.0, 1.0) == domain &&
                 complex_theta(1, 1.0, {0.0, 1.0}, -1) == domain && complex_theta(1, std::nan(""), {0.0, 1.0}) == domain,
             "outside the domain");
    t.expect(complex_theta(1, 1e16, {0.0, 1.0}) == open && complex_theta(1, 1.0, {0.0, 1e-16}) == open && complex_theta(1, 1.0, {0.0, 1.0}, 13) == open,
             "not covered");
    t.expect(complex_theta_nome(1, 1.0, 1.0) == domain && complex_theta_nome(7, 1.0, 0.0) == domain, "the nome");
    t.expect(complex_theta(3, {0.0, 1000.0}, {0.0, 1.0}) == std::unexpected(MathError::overflow), "overflow");
    t.expect(neville_theta(NevilleKind::c, 1.0, -1.0) == domain, "Neville");
    t.expect(wide_theta(5, {}, WideComplex{0.0, 1.0}, 0).empty() && wide_theta(1, {}, WideComplex{1.0}, 0).empty(), "wide_theta");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.theta_functions")
        .test("Jacobi", jacobi)
        .test("the nome", nome)
        .test("Neville", neville)
        .test("special values", special_values)
        .test("refusals", refusals)
        .run();
}
