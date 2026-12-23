// Tests for nimblecas.spheroidal_functions. The tables are from a separate program in mpmath with 45
// digits: expansions in Ferrers and spherical Bessel functions.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.spheroidal_functions;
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
auto eigenvalues(TestContext& t) -> void {
    near(t, spheroidal_lambda(0, 0, 1.0), -0.6809999448531072602, "spheroidal_lambda");
    near(t, spheroidal_lambda(3, 1, 4.0), 9.881493416554015989, "spheroidal_lambda");
    near(t, spheroidal_lambda(5, 2, -30.0), 47.34091336186709333, "spheroidal_lambda");
    near(t, spheroidal_lambda(12, 0, 400.0), -5.0648107186164687, "spheroidal_lambda");
    near(t, spheroidal_lambda(2, 2, -0.001), 6.0008571409134722, "spheroidal_lambda");
    near(t, spheroidal_lambda(1, 0, 0.0), 2.0, "spheroidal_lambda");
}
auto angular(TestContext& t) -> void {
    near(t, spheroidal_ps(0, 0, 1.0, 0.5), 1.011736722289583913, "spheroidal_ps");
    near(t, spheroidal_ps(3, 1, 4.0, -0.75), -1.881788955570724954, "spheroidal_ps");
    near(t, spheroidal_ps(5, 2, -30.0, 0.125), -5.135787487553742624, "spheroidal_ps");
    near(t, spheroidal_ps(12, 0, 400.0, 0.5), -0.1597208456442025012, "spheroidal_ps");
    near(t, spheroidal_ps(2, 2, -0.001, 0.999), 0.005997366319093980559, "spheroidal_ps");
    near(t, spheroidal_ps(1, 0, 0.0, 0.25), 0.25, "spheroidal_ps");
}
auto second_kind(TestContext& t) -> void {
    near(t, spheroidal_qs(0, 0, 1.0, 0.5), 0.4115717168443300927, "spheroidal_qs");
    near(t, spheroidal_qs(3, 1, 4.0, -0.75), -0.4343695507045446491, "spheroidal_qs");
    near(t, spheroidal_qs(5, 2, -30.0, 0.125), 16.7274960410019837, "spheroidal_qs");
    near(t, spheroidal_qs(2, 2, -0.001, 0.999), 1002.390391164411897, "spheroidal_qs");
    near(t, spheroidal_qs(1, 0, 0.0, 0.25), -0.9361467970292511646, "spheroidal_qs");
}
auto radial(TestContext& t) -> void {
    near(t, spheroidal_radial(1, 0, 0, {1.0, 0.0}, {1.5, 0.0}), 0.7589013136491579095, "spheroidal_radial");
    near(t, spheroidal_radial(2, 3, 1, {2.0, 0.0}, {1.25, 0.0}), -1.759721081169755726, "spheroidal_radial");
    near(t, spheroidal_radial(3, 2, 1, {0.25, 0.0}, {2.0, 0.5}), {-20.65556360788363117, -18.61207822960822917}, "spheroidal_radial");
    near(t, spheroidal_radial(4, 5, 3, {4.0, 0.0}, {-1.5, 1.0}), {-0.01938915774825442642, 2.913028063236003365}, "spheroidal_radial");
    near(t, spheroidal_radial(1, 2, 0, {-0.0, -3.0}, {0.0, 2.0}), {-0.09035925121377346998, 0.0}, "spheroidal_radial");
    near(t, spheroidal_radial(2, 1, 1, {-0.0, -1.0}, {0.0, 1.5}), {-0.5292507600952131888, 0.0}, "spheroidal_radial");
    near(t, spheroidal_radial(3, 4, 0, {0.0, 2.0}, {1.5, -1.0}), {0.07910094613418905255, 0.1217194418282638581}, "spheroidal_radial");
    near(t, spheroidal_radial(2, 0, 0, {5.0, 0.0}, {40.0, 0.0}), -0.002206000765231845566, "spheroidal_radial");
}

auto special_values(TestContext& t) -> void {
    t.expect(spheroidal_lambda(7, 3, 0.0) == 56.0, "gamma = 0");
    near(t, spheroidal_ps(1, 0, 0.0, 0.625), 0.625, "P_1");
    near(t, spheroidal_ps(1, 1, 0.0, 0.6), -0.8, "P_1^1");
    near(t, spheroidal_qs(0, 0, 0.0, 0.5), std::atanh(0.5), "Q_0");
    t.expect(spheroidal_ps(3, 1, 9.0, 1.0) == 0.0 && spheroidal_ps(3, 0, 9.0, 0.0) == 0.0, "zeros");
    // For large z the functions are the spherical Bessel functions, up to terms of the order 1 / z.
    const Complex h = spheroidal_radial(3, 0, 0, 1.0, 1e4).value_or(Complex{});
    near(t, h, std::polar(1e-4, 1e4 - 0.5 * std::numbers::pi), "S^(3) at 1e4", 1e-3);
    // S^(3) = S^(1) + i S^(2).
    const Complex sum = spheroidal_radial(1, 2, 1, 3.0, 1.5).value_or(Complex{}) + Complex{0.0, 1.0} * spheroidal_radial(2, 2, 1, 3.0, 1.5).value_or(Complex{});
    near(t, spheroidal_radial(3, 2, 1, 3.0, 1.5), sum, "30.11.6", 1e-15);
}

// 30.6: Ps by its series of Legendre functions, and Qs by a Taylor integration from the cut.
auto complex_argument(TestContext& t) -> void {
    near(t, complex_spheroidal_ps(2, 1, 4.0, {1.5, 0.5}), {3.844128911869826834, 1.373940970314620223}, "complex_spheroidal_ps");
    near(t, complex_spheroidal_qs(2, 1, 4.0, {1.5, 0.5}), {-0.4137265004348492651, 0.5087929309685205605}, "complex_spheroidal_qs");
    near(t, complex_spheroidal_ps(3, 2, -9.0, {-2.0, -1.0}), {611.3342444251843972, 37.9627673753399494}, "complex_spheroidal_ps");
    near(t, complex_spheroidal_qs(3, 2, -9.0, {-2.0, -1.0}), {45.17675462825688828, 2.810700926022434939}, "complex_spheroidal_qs");
    near(t, complex_spheroidal_ps(4, 0, 16.0, {0.25, 2.0}), {715.4909083316437896, -1076.613467521098671}, "complex_spheroidal_ps");
    near(t, complex_spheroidal_qs(4, 0, 16.0, {0.25, 2.0}), {-14.92916344488778389, -9.921572981491640807}, "complex_spheroidal_qs");
    near(t, complex_spheroidal_ps(1, 1, -2.5, {2.0, 0.0}), {4.155312550070764956, 0.0}, "complex_spheroidal_ps");
    near(t, complex_spheroidal_qs(1, 1, -2.5, {2.0, 0.0}), {2.017866767428363777, 0.0}, "complex_spheroidal_qs");
    // Q_2^1(2) and Q_3^2 of DLMF 14.3.7.
    near(t, complex_spheroidal_qs(2, 1, 0.0, 2.0), {-0.06494578651818185, 0.0}, "gamma = 0", 1e-15);
    near(t, complex_spheroidal_qs(3, 2, 0.0, {0.5, 1.5}), {0.062359003521822717, 0.10614104610608018}, "gamma = 0", 1e-15);
    // Qs is real beyond 1, which fixes the coefficient of Ps in its values on the cut (30.6.5).
    t.expect_that(complex_spheroidal_qs(5, 3, 40.0, {1.5, 1e-300}), [](Complex v) { return std::abs(v.imag()) < 1e-100 * std::abs(v); }, "real on (1, inf)");
    const auto domain = std::unexpected(MathError::domain_error);
    t.expect(complex_spheroidal_ps(2, 1, 4.0, 1.0) == domain && complex_spheroidal_qs(2, 1, 4.0, -3.0) == domain && complex_spheroidal_qs(1, 2, 4.0, {0.0, 1.0}) == domain, "the cut");
    t.expect(complex_spheroidal_qs(40, 0, 4.0, {10.0, 3.0}) == std::unexpected(MathError::not_implemented), "Qs far from the cut");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto missing = std::unexpected(MathError::not_implemented);
    const double nan = std::nan("");
    t.expect(spheroidal_lambda(1, 2, 1.0) == domain && spheroidal_lambda(1, -1, 1.0) == domain && spheroidal_lambda(1, 0, nan) == domain, "lambda");
    t.expect(spheroidal_ps(1, 0, 1.0, 1.5) == domain && spheroidal_qs(1, 0, 1.0, 1.0) == domain && spheroidal_qs(1, 0, 1.0, nan) == domain, "Ps and Qs");
    t.expect(spheroidal_radial(0, 0, 0, 1.0, 2.0) == domain && spheroidal_radial(5, 0, 0, 1.0, 2.0) == domain && spheroidal_radial(1, 0, 0, 0.0, 2.0) == domain, "kind and gamma");
    t.expect(spheroidal_radial(1, 0, 0, 1.0, 0.5) == domain && spheroidal_radial(1, 0, 0, {1.0, 1.0}, 2.0) == domain, "z on the cut, and complex gamma^2");
    t.expect(spheroidal_lambda(301, 0, 1.0) == missing && spheroidal_lambda(0, 0, 2e5) == missing && spheroidal_radial(1, 0, 0, 1.0, 2e5) == missing, "too large");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.spheroidal_functions")
        .test("eigenvalues", eigenvalues)
        .test("angular", angular)
        .test("second kind", second_kind)
        .test("radial", radial)
        .test("special values", special_values)
        .test("complex argument", complex_argument)
        .test("refusals", refusals)
        .run();
}
