// Tests for nimblecas.lame_functions. The tables are from a separate program in mpmath with 34 digits:
// eigenvectors of the trigonometric recurrences and the normalization by a quadrature.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.lame_functions;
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
    near(t, lame_a(2.5, 0, 0.5), 1.665171372289977895, "lame_a");
    near(t, lame_a(2.5, 3, 0.5), 8.947295259312779747, "lame_a");
    near(t, lame_a(-0.25, 2, 0.9), 1.39040870229281802, "lame_a");
    near(t, lame_a(7.0, 5, 0.25), 29.25474383155273599, "lame_a");
    near(t, lame_a(12.75, 4, 0.75), 85.22009917515608297, "lame_a");
    near(t, lame_b(2.5, 3, 0.5), 8.929307758381928045, "lame_b");
    near(t, lame_b(-0.25, 2, 0.9), 1.366498317199635908, "lame_b");
    near(t, lame_b(7.0, 5, 0.25), 29.2495916099463063, "lame_b");
    near(t, lame_b(12.75, 4, 0.75), 69.33818100328933812, "lame_b");
}
auto functions(TestContext& t) -> void {
    near(t, lame_ec(2.5, 0, 0.5, 1.0), 0.5219061895623495501, "lame_ec");
    near(t, lame_ec(2.5, 3, 0.5, -2.5), -0.1874518408508890127, "lame_ec");
    near(t, lame_ec(-0.25, 2, 0.9, 0.75), -0.6208503727270789856, "lame_ec");
    near(t, lame_ec(7.0, 5, 0.25, 11.0), 0.9863931685209757277, "lame_ec");
    near(t, lame_ec(12.75, 4, 0.75, 1.5), 0.1058153808479953625, "lame_ec");
    near(t, lame_es(2.5, 3, 0.5, -2.5), -1.032020686869158497, "lame_es");
    near(t, lame_es(-0.25, 2, 0.9, 0.75), 0.8012604166395448043, "lame_es");
    near(t, lame_es(7.0, 5, 0.25, 11.0), 0.1679074910434585487, "lame_es");
    near(t, lame_es(12.75, 4, 0.75, 1.5), 0.02922803295530009986, "lame_es");
}
auto polynomials(TestContext& t) -> void {
    near(t, lame_polynomial(LamePolynomial::u, 2, 1, 0.5, 0.75), 0.4610158243799476633, "lame_polynomial");
    near(t, lame_polynomial(LamePolynomial::s, 2, 1, 0.5, 0.75), -0.2280961753881408567, "lame_polynomial");
    near(t, lame_polynomial(LamePolynomial::c, 2, 1, 0.5, 0.75), 0.8948319389137005145, "lame_polynomial");
    near(t, lame_polynomial(LamePolynomial::d, 2, 1, 0.5, 0.75), 0.6824730179918797119, "lame_polynomial");
    near(t, lame_polynomial(LamePolynomial::sc, 2, 1, 0.5, 0.75), 0.2604927386976126707, "lame_polynomial");
    near(t, lame_polynomial(LamePolynomial::sd, 2, 1, 0.5, 0.75), 0.03290022239961539142, "lame_polynomial");
    near(t, lame_polynomial(LamePolynomial::cd, 2, 1, 0.5, 0.75), 1.010518604118430295, "lame_polynomial");
    near(t, lame_polynomial(LamePolynomial::scd, 2, 1, 0.5, 0.75), 0.4792069970308648648, "lame_polynomial");
    near(t, lame_polynomial_eigenvalue(LamePolynomial::u, 2, 1, 0.5), 10.0, "lame_polynomial_eigenvalue");
    near(t, lame_polynomial_eigenvalue(LamePolynomial::s, 2, 1, 0.5), 16.36878388049418539, "lame_polynomial_eigenvalue");
    near(t, lame_polynomial_eigenvalue(LamePolynomial::c, 2, 1, 0.5), 15.0, "lame_polynomial_eigenvalue");
    near(t, lame_polynomial_eigenvalue(LamePolynomial::d, 2, 1, 0.5), 13.63121611950581461, "lame_polynomial_eigenvalue");
    near(t, lame_polynomial_eigenvalue(LamePolynomial::sc, 2, 1, 0.5), 23.83155551759429584, "lame_polynomial_eigenvalue");
    near(t, lame_polynomial_eigenvalue(LamePolynomial::sd, 2, 1, 0.5), 21.0, "lame_polynomial_eigenvalue");
    near(t, lame_polynomial_eigenvalue(LamePolynomial::cd, 2, 1, 0.5), 18.16844448240570416, "lame_polynomial_eigenvalue");
    near(t, lame_polynomial_eigenvalue(LamePolynomial::scd, 2, 1, 0.5), 28.0, "lame_polynomial_eigenvalue");
}

auto special_values(TestContext& t) -> void {
    const double k2 = 0.5;
    const double quarter = 1.8540746773013719;  // K(k) for k^2 = 1/2
    // At nu = 0 the solutions are cos and sin of m am-free arguments: h = (m pi / (2 K))^2.
    near(t, lame_a(0.0, 2, k2), std::pow(std::numbers::pi / quarter, 2.0), "a_0^2", 1e-15);
    near(t, lame_b(-1.0, 2, k2), std::pow(std::numbers::pi / quarter, 2.0), "b_(-1)^2", 1e-15);
    // sn, cn and dn: 1 + k^2, 1 and k^2.
    near(t, lame_polynomial_eigenvalue(LamePolynomial::s, 0, 0, k2), 1.0 + k2, "sE_1");
    near(t, lame_polynomial_eigenvalue(LamePolynomial::c, 0, 0, k2), 1.0, "cE_1");
    near(t, lame_polynomial_eigenvalue(LamePolynomial::d, 0, 0, k2), k2, "dE_1");
    near(t, lame_a(1.0, 1, k2), 1.0 + k2, "a_1^1");
    near(t, lame_b(1.0, 1, k2), 1.0, "b_1^1");
    near(t, lame_a(1.0, 0, k2), k2, "a_1^0");
    // The functions of z are even or odd around K, and Es^(2m) and Ec^(2m+1) are odd in z.
    t.expect(lame_ec(2.5, 1, k2, 0.0) == 0.0 && lame_es(2.5, 2, k2, 0.0) == 0.0, "odd functions at 0");
    // The dependence on nu is through nu (nu + 1).
    t.expect(lame_ec(1.25, 3, 0.25, 0.5) == lame_ec(-2.25, 3, 0.25, 0.5) && lame_ec(1.25, 3, 0.25, 0.5).has_value(), "-1 - nu");
    // a_3^9 and b_3^9 differ only by about 1e-7 here; the search for the eigenvalue must still find one.
    near(t, lame_a(3.0, 9, 0.13517548328743162), lame_b(3.0, 9, 0.13517548328743162).value_or(0.0), "a_3^9", 1e-6);
}

// By the Fourier series in z inside of the strip |Im z| < K', and by Taylor's method along the vertical line beyond.
auto complex_argument(TestContext& t) -> void {
    near(t, complex_lame_ec(0.5, 1, 0.5, {1.0, 1.0}), {1.120581190670729497, 0.5714535765406433004}, "complex_lame_ec");
    near(t, complex_lame_es(1.25, 2, 0.25, {-2.0, 0.5}), {0.7616013481521142112, -0.8724782646295871195}, "complex_lame_es");
    near(t, complex_lame_ec(-1.5, 0, 0.75, {0.75, 3.0}), {-0.1429270742002187861, -0.5486232198622561591}, "complex_lame_ec beyond K'");
    near(t, complex_lame_es(4.75, 3, 0.5, {3.0, -2.5}), {-0.9527327107757975301, 20.35464329312527092}, "complex_lame_es beyond K'");
    // sE_1 is a multiple of sn, here beyond a pole.
    near(t, complex_lame_polynomial(LamePolynomial::s, 0, 0, 0.5, {0.5, 3.0}), {0.6513531094031185952, -0.6290803839556596386}, "sE_1 beyond its first pole");
    const auto domain = std::unexpected(MathError::domain_error);
    const auto missing = std::unexpected(MathError::not_implemented);
    t.expect(complex_lame_ec(0.5, 1, 0.5, {0.0, 3.0}) == domain && complex_lame_es(0.5, 0, 0.5, {1.0, 1.0}) == domain && complex_lame_ec(0.5, 1, 0.5, {1.0, std::nan("")}) == domain, "a cut, and no function");
    t.expect(complex_lame_ec(0.5, 1, 0.5, {1.0, 200.0}) == missing, "too far");
    // On both sides of a cut, and a polynomial there: with sn(3 i) for k^2 = 1/2 that is sn(i (2 K' - 3)) in the other direction.
    const auto above = [](double x) { return complex_lame_ec(-1.5, 0, 0.75, {x, 3.0}); };
    t.expect_that(zip_results(above(1e-300), above(1e-9), above(-1e-300)), [](const auto& v) {
        const auto& [right, beside, left] = v;
        return std::abs(right - beside) < 1e-7 * std::abs(right) && std::abs(left - std::conj(right)) < 1e-14 * std::abs(right);
    }, "beside the cut");
    t.expect_that(zip_results(complex_lame_polynomial(LamePolynomial::s, 0, 0, 0.5, {0.0, 3.0}), complex_lame_polynomial(LamePolynomial::s, 0, 0, 0.5, {0.0, 2.0 * 1.8540746773013719184 - 3.0})), [](const auto& v) {
        return std::abs(std::get<0>(v) + std::get<1>(v)) < 1e-14 * std::abs(std::get<0>(v));
    }, "sE_1 beyond its pole on the imaginary axis");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto missing = std::unexpected(MathError::not_implemented);
    const double nan = std::nan("");
    t.expect(lame_a(nan, 0, 0.5) == domain && lame_a(1.0, -1, 0.5) == domain && lame_a(1.0, 0, 0.0) == domain && lame_a(1.0, 0, 1.0) == domain, "a");
    t.expect(lame_b(1.0, 0, 0.5) == domain && lame_es(1.0, 0, 0.5, 1.0) == domain && lame_ec(1.0, 0, 0.5, nan) == domain, "b, Es and Ec");
    t.expect(lame_polynomial(LamePolynomial::u, 1, 2, 0.5, 0.0) == domain && lame_polynomial_eigenvalue(LamePolynomial::u, -1, 0, 0.5) == domain, "polynomials");
    t.expect(lame_a(301.0, 0, 0.5) == missing && lame_a(1.0, 301, 0.5) == missing && lame_a(1.0, 0, 1.0 - 1e-6) == missing, "too large");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.lame_functions")
        .test("eigenvalues", eigenvalues)
        .test("functions", functions)
        .test("polynomials", polynomials)
        .test("special values", special_values)
        .test("complex argument", complex_argument)
        .test("refusals", refusals)
        .run();
}
