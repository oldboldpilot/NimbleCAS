// Tests for nimblecas.diffraction_integrals. Reference values are from separate mpmath programs:
// quadrature on turned contours.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.diffraction_integrals;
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
auto cuspoids(TestContext& t) -> void {
    near(t, cuspoid_integral(std::array{-2.0}), {2.155708275481456086, 0.0}, "cuspoid_integral");
    near(t, cuspoid_integral(std::array{1.0, 0.0}), {1.550927127599231613, 0.4278926248262674945}, "cuspoid_integral");
    near(t, cuspoid_integral(std::array{1.5, -3.0}), {0.9455071818546049752, -0.2160720394970812034}, "cuspoid_integral");
    near(t, cuspoid_integral(std::array{2.0, -1.0, 0.5}), {0.5660889749832643016, 0.1823699120955789421}, "cuspoid_integral");
    near(t, cuspoid_integral(std::array{1.0, 2.0, -1.0}), {1.513082972021347504, 0.8736177401423994341}, "cuspoid_integral");
    near(t, cuspoid_integral(std::array{0.5, -1.0, 1.0, 2.0}), {1.541148315945272487, 0.1078078585308864024}, "cuspoid_integral");
    near(t, cuspoid_integral(std::array{1.0, 0.0, -1.0, 0.0, 1.0}), {1.409171060640234917, 0.0}, "cuspoid_integral");
}
auto umbilics(TestContext& t) -> void {
    near(t, umbilic_integral(Umbilic::elliptic, 1.0, -2.0, 0.5), {0.9018105668022211824, 0.04634707538206123683}, "umbilic_integral");
    near(t, umbilic_integral(Umbilic::elliptic, -3.0, 0.5, 1.5), {1.139364556488785706, -1.67698067389653048}, "umbilic_integral");
    near(t, umbilic_integral(Umbilic::elliptic, 2.0, 1.0, -2.5), {1.212228161667335707, -0.6683652073532566448}, "umbilic_integral");
    near(t, umbilic_integral(Umbilic::elliptic, 0.0, 0.0, 2.0), {1.067323851643310062, 3.697471623861117015}, "umbilic_integral");
    near(t, umbilic_integral(Umbilic::elliptic, 0.0, 0.0, 5.0), {1.01675628052319999, 0.2621369030762251061}, "umbilic_integral");
    near(t, umbilic_integral(Umbilic::elliptic, 0.0, 0.0, 8.0), {0.6110806384864007716, 0.688951759247538095}, "umbilic_integral");
    near(t, umbilic_integral(Umbilic::hyperbolic, 1.0, -2.0, 0.5), {1.837521367538402794, 0.211776545634367157}, "umbilic_integral");
    near(t, umbilic_integral(Umbilic::hyperbolic, -4.0, 2.0, -4.0), {-0.9428671328513687595, -0.1904436870465830343}, "umbilic_integral");
    near(t, umbilic_integral(Umbilic::hyperbolic, 0.5, 0.25, 6.0), {1.17665628231117966, -0.6091578109523508504}, "umbilic_integral");
    // The inner sums start far below the largest term and then grow.
    near(t, umbilic_integral(Umbilic::elliptic, 20.0, 20.0, 8.0), {-0.4619114075927818976, -0.6006406376436624241}, "umbilic_integral");
    near(t, umbilic_integral(Umbilic::elliptic, 3.0, 2.0, 10.0), {0.02893414548724121955, 0.5982163531319636151}, "umbilic_integral");
}

auto special_values(TestContext& t) -> void {
    const double pi = std::numbers::pi;
    // 36.2.3: sqrt(pi) exp(i pi / 4); 36.2.17 and 36.2.20: the values at the origin.
    near(t, cuspoid_integral(std::span<const double>{}), std::sqrt(pi) * std::polar(1.0, pi / 4.0), "Psi_0");
    near(t, pearcey_integral(0.0, 0.0), 0.5 * std::tgamma(0.25) * std::polar(1.0, pi / 8.0), "Psi_2(0)", 1e-15);
    near(t, umbilic_integral(Umbilic::elliptic, 0.0, 0.0, 0.0), Complex{std::sqrt(pi) * std::tgamma(1.0 / 6.0) / 3.0}, "Psi^(E)(0)", 1e-15);
    near(t, umbilic_integral(Umbilic::hyperbolic, 0.0, 0.0, 0.0), Complex{std::pow(std::tgamma(1.0 / 3.0), 2.0) / 3.0}, "Psi^(H)(0)", 1e-15);
    // Psi_1(x) = 2 pi 3^(-1/3) Ai(3^(-1/3) x) with Ai(1) = 0.13529241631288141552.
    near(t, cuspoid_integral(std::array{std::cbrt(3.0)}), Complex{2.0 * pi / std::cbrt(3.0) * 0.13529241631288141552}, "Airy", 2e-15);
    t.expect(pearcey_integral(-3.0, 1.5) == cuspoid_integral(std::array{1.5, -3.0}), "the order of the arguments");
    // The scale 36.2.12 for k = 16.
    near(t, cuspoid_integral(std::array{0.5, -0.75}, 16.0), 2.0 * cuspoid_integral(std::array{4.0, -3.0}).value_or(Complex{}), "k = 16", 1e-15);
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto missing = std::unexpected(MathError::not_implemented);
    const double nan = std::nan("");
    t.expect(cuspoid_integral(std::array{nan}) == domain && cuspoid_integral(std::array{1.0}, 0.0) == domain && pearcey_integral(nan, 0.0) == domain, "cuspoids");
    t.expect(umbilic_integral(Umbilic::elliptic, 0.0, nan, 0.0) == domain && umbilic_integral(Umbilic::hyperbolic, 0.0, 0.0, 0.0, -1.0) == domain, "umbilics");
    t.expect(cuspoid_integral(std::vector<double>(17, 0.0)) == missing && pearcey_integral(100.0, 0.0) == missing && umbilic_integral(Umbilic::hyperbolic, 0.0, 0.0, 100.0) == missing, "too large");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.diffraction_integrals")
        .test("cuspoids", cuspoids)
        .test("umbilics", umbilics)
        .test("special values", special_values)
        .test("refusals", refusals)
        .run();
}
