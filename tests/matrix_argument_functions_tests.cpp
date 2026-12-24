// Tests for nimblecas.matrix_argument_functions. Reference values are from separate mpmath programs:
// determinants and Pfaffians of integrals, series of zonal polynomials from another recurrence, and
// integrals over eigenvalues.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.matrix_argument_functions;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using Complex = std::complex<double>;

namespace {

// Relative to the modulus.
auto near(TestContext& t, const Result<Complex>& got, Complex want, std::string_view what, double tolerance = 1e-15) -> void {
    const Complex v = got.value_or(Complex{std::nan("")});
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {} + {} i, not {} + {} i", what, v.real(), v.imag(), want.real(), want.imag()));
}
[[maybe_unused]] auto near(TestContext& t, const Result<double>& got, double want, std::string_view what, double tolerance = 1e-15) -> void {
    const double v = got.value_or(std::nan(""));
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {}, not {}", what, v, want));
}
using Partition = std::vector<int>;
using Eigenvalues = std::vector<double>;
auto near_integral(TestContext& t, const Result<double>& got, double want, std::string_view what) -> void { near(t, got, want, what, 1e-12); }

auto zonal(TestContext& t) -> void {
    // Muirhead 1982, 7.2.4: C_(2) = (s_1^2 + 2 s_2) / 3, C_(1,1) = 2 (s_1^2 - s_2) / 3, C_(3), C_(2,1) and C_(1,1,1).
    const Eigenvalues x{1.0, 2.0, 4.0};
    const double s1 = 7.0;
    const double s2 = 21.0;
    const double s3 = 73.0;
    near(t, zonal_polynomial(Partition{1}, x), s1, "Z_(1)");
    near(t, zonal_polynomial(Partition{2}, x), (s1 * s1 + 2.0 * s2) / 3.0, "Z_(2)");
    near(t, zonal_polynomial(Partition{1, 1}, x), 2.0 * (s1 * s1 - s2) / 3.0, "Z_(1,1)");
    near(t, zonal_polynomial(Partition{3}, x), (s1 * s1 * s1 + 6.0 * s1 * s2 + 8.0 * s3) / 15.0, "Z_(3)");
    near(t, zonal_polynomial(Partition{2, 1}, x), 3.0 * (s1 * s1 * s1 + s1 * s2 - 2.0 * s3) / 5.0, "Z_(2,1)");
    near(t, zonal_polynomial(Partition{1, 1, 1}, x), (s1 * s1 * s1 - 3.0 * s1 * s2 + 2.0 * s3) / 3.0, "Z_(1,1,1)");
    // 35.4.3 at the identity: |kappa|! 2^(2 |kappa|) [m/2]_kappa prod_(j<l) (2 k_j - 2 k_l - j + l) / prod_j (2 k_j + l - j)!.
    near(t, zonal_polynomial(Partition{4, 2, 1}, Eigenvalues{1.0, 1.0, 1.0, 1.0}), 5120.0, "Z_(4,2,1)(I)");
    t.expect(zonal_polynomial(Partition{1, 1, 1}, Eigenvalues{1.0, 2.0}) == 0.0 && zonal_polynomial(Partition{}, x) == 1.0 && zonal_polynomial(Partition{2, 0}, x) == zonal_polynomial(Partition{2}, x), "parts");
    near(t, partitional_shifted_factorial(2.5, Partition{2, 1}), Complex{2.5 * 3.5 * 2.0}, "[a]_kappa");
}

auto special_values(TestContext& t) -> void {
    const Eigenvalues x{0.5, -0.25, 0.125};
    const std::span<const double> none{};
    near(t, matrix_hypergeometric(none, none, x), std::exp(0.375), "0F0");
    near(t, matrix_hypergeometric(std::array{1.5}, none, x), std::pow(0.5 * 1.25 * 0.875, -1.5), "1F0", 1e-15);
    // Equal parameters above and below cancel, by the sum over the partitions of up to three and four parts.
    near(t, matrix_hypergeometric(std::array{2.25}, std::array{2.25}, x), std::exp(0.375), "1F1(a; a)", 1e-15);
    near(t, matrix_hypergeometric(std::array{1.75, 2.5}, std::array{1.75, 2.5}, Eigenvalues{0.5, 0.25, -0.5, 0.125}), std::exp(0.375), "2F2(a, b; a, b)", 1e-15);
    near(t, matrix_hypergeometric(std::array{1.5, 2.5}, std::array{2.5}, x), std::pow(0.5 * 1.25 * 0.875, -1.5), "2F1(a, b; b)", 1e-15);
    // 35.7.7: 2F1(a, b; c; I) from below is beyond the domain, and m = 1 is the scalar function.
    near(t, matrix_hypergeometric(std::array{1.0, 1.0}, std::array{2.0}, std::array{-1.0}), std::numbers::ln2, "m = 1");
    near(t, matrix_bessel_b(0.5, std::array{1.0}), std::sqrt(std::numbers::pi) * std::exp(-2.0), "B_(1/2) for m = 1");
    near(t, matrix_tricomi_psi(1.0, 2.0, std::array{4.0}), 0.25, "Psi for m = 1");
    // L and P at T = 0: Gamma_m(gamma + nu + (m + 1) / 2) / Gamma_m(gamma + (m + 1) / 2).
    near(t, matrix_laguerre(1.0, 0.5, std::array{0.0, 0.0}), 2.0 * 1.5, "L at 0");
    near(t, matrix_jacobi(1.0, 0.5, 3.0, std::array{0.0, 0.0}), 2.0 * 1.5, "P at 0");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto missing = std::unexpected(MathError::not_implemented);
    const auto began = std::chrono::steady_clock::now();
    t.expect(matrix_hypergeometric(std::array{-0.734375, -0.5}, std::array{-3548673.2212124555, -1.09375}, std::array{0.390625, -0.21875, -0.28125}) == missing &&
                 std::chrono::steady_clock::now() - began < std::chrono::seconds{2}, "a sum that cannot end is refused at once");
    t.expect(matrix_hypergeometric(std::array{-2.0}, std::array{-1e6 - 0.3}, std::array{0.5, 0.25, 0.125}).has_value(), "one that stops is not");
    const double nan = std::nan("");
    const std::array two{1.0, 2.0};
    const std::span<const double> none{};
    t.expect(multivariate_gamma(2, 0.5) == domain && multivariate_gamma(0, 1.0) == domain && multivariate_beta(2, -1.0, 3.0) == domain && multivariate_gamma(1001, 2000.0) == missing, "gamma and beta");
    t.expect(partitional_shifted_factorial(1.0, Partition{1, 2}) == domain && zonal_polynomial(Partition{1, 2}, two) == domain && zonal_polynomial(Partition{1}, none) == domain, "partitions");
    t.expect(matrix_hypergeometric(std::array{1.0}, none, two) == domain && matrix_hypergeometric(none, std::array{0.5}, two) == domain && matrix_hypergeometric(std::array{1.0, 1.0}, std::array{2.0}, two) == domain, "pFq");
    t.expect(matrix_hypergeometric(std::array{1.0, 1.0}, none, two) == domain && matrix_hypergeometric(none, std::array{nan}, two) == domain, "p > q + 1");
    t.expect(matrix_bessel_a(-1.0, two) == domain && matrix_bessel_b(1.0, std::array{1.0, -1.0}) == domain && matrix_tricomi_psi(0.5, 1.0, two) == domain, "A, B and Psi");
    t.expect(matrix_bessel_b(1.0, std::array{1.0, 1.0, 1.0}) == missing && matrix_tricomi_psi(2.0, 1.0, std::array{1.0, 1.0, 1.0}) == missing, "m = 3");
    t.expect(matrix_bessel_a(-17.25, std::array{-1.4e196, 1.375}) == missing && matrix_bessel_a(1.0, std::array{1e196, 2.0, 3.0}) == missing, "terms that do not fall");
    t.expect(matrix_laguerre(1.0, -1.5, two) == domain && matrix_jacobi(1.0, -1.5, 1.0, std::array{0.0, 0.5}) == domain, "L and P");
}

auto gamma_and_beta(TestContext& t) -> void {
    near(t, multivariate_gamma(1, {0.5, 0.0}), {1.772453850905516027, 0.0}, "multivariate_gamma");
    near(t, multivariate_gamma(2, {1.25, 0.0}), {1.968701243215302468, 0.0}, "multivariate_gamma");
    near(t, multivariate_gamma(5, {-3.25, 0.0}), {0.007517230675127569377, 0.0}, "multivariate_gamma");
    near(t, multivariate_gamma(8, {4.0, 3.0}), {10.7355460416751176, 4.647451842560877657}, "multivariate_gamma");
    near(t, multivariate_beta(2, {1.25, 0.0}, {2.5, 0.0}), {0.2321061239015835697, 0.0}, "multivariate_beta");
    near(t, multivariate_beta(4, {3.0, -1.0}, {-0.75, 0.0}), {-5914.416931788405222, -12038.92873883413214}, "multivariate_beta");
}
auto two_by_two(TestContext& t) -> void {
    near(t, matrix_hypergeometric(std::array{0.75}, std::array{2.5}, std::array{3.0, -1.0}), 2.67313897812834841, "matrix_hypergeometric");
    near(t, matrix_hypergeometric(std::array{-1.5}, std::array{1.25}, std::array{-20.0, -7.5}), 1541.111740614808616, "matrix_hypergeometric");
    near(t, matrix_hypergeometric(std::array{2.25}, std::array{3.0}, std::array{40.0, 1.0}), 53007069170097527.3, "matrix_hypergeometric");
    near(t, matrix_hypergeometric(std::span<const double>{}, std::array{0.75}, std::array{3.0, -1.0}), -10.64876388332020035, "matrix_hypergeometric");
    near(t, matrix_hypergeometric(std::span<const double>{}, std::array{2.5}, std::array{-30.0, -12.0}), -0.000942760971130344946, "matrix_hypergeometric");
    near(t, matrix_hypergeometric(std::array{0.75, 1.5}, std::array{2.5}, std::array{0.5, 0.25}), 1.522661241139157214, "matrix_hypergeometric");
    near(t, matrix_hypergeometric(std::array{-0.25, 3.0}, std::array{1.75}, std::array{-2.0, 0.375}), 1.122017539275163497, "matrix_hypergeometric");
    near(t, matrix_bessel_a(0.5, std::array{2.0, 1.0}), 0.1201378369443659387, "matrix_bessel_a");
    near(t, matrix_bessel_a(-0.25, std::array{30.0, -3.0}), -0.6261023725487352718, "matrix_bessel_a");
    near(t, matrix_laguerre(1.25, 0.5, std::array{2.0, 1.0}), 0.59520337078975126, "matrix_laguerre");
    near(t, matrix_laguerre(3, 0, std::array{5.0, 0.25}), 36.96875, "matrix_laguerre");
    near(t, matrix_jacobi(1.25, 0.5, 0.25, std::array{0.5, 0.125}), 0.2508549169301287958, "matrix_jacobi");
}
auto integrals(TestContext& t) -> void {
    near_integral(t, matrix_bessel_b(0.0, std::array{0.5, 2.0}), 0.04844153153644852603, "matrix_bessel_b");
    near_integral(t, matrix_bessel_b(1.25, std::array{1.0, 1.0}), 0.1149995508634091759, "matrix_bessel_b");
    near_integral(t, matrix_tricomi_psi(0.75, 3.25, std::array{1.0, 2.0}), 1.319276643206143684, "matrix_tricomi_psi");
    near_integral(t, matrix_tricomi_psi(2.5, -1.0, std::array{0.25, 3.0}), 0.0003485159964432758821, "matrix_tricomi_psi");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.matrix_argument_functions")
        .test("gamma and beta", gamma_and_beta)
        .test("zonal polynomials", zonal)
        .test("two by two", two_by_two)
        .test("integrals", integrals)
        .test("special values", special_values)
        .test("refusals", refusals)
        .run();
}
