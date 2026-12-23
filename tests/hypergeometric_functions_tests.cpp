// Tests for nimblecas.hypergeometric_functions. The tables are from mpmath with 60 digits.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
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
auto kummer(TestContext& t) -> void {
    near(t, olver_m({0.5, 0.0}, {1.25, 0.0}, {2.0, 0.0}), 3.059480829552447235, "olver_m");
    near(t, olver_m({0.5, 1.0}, {-1.5, 0.0}, {-30.0, 4.0}), {-0.7343620013914149004, 0.618563282841652264}, "olver_m");
    near(t, olver_m({2.0, 0.0}, {-3.0, 0.0}, {0.0, 1.5}), {-5.784192137310808423, 25.78625247357924676}, "olver_m");
    near(t, olver_m({0.25, 0.0}, {3.0, 0.0}, {-450.0, 0.0}), 0.1348626745798518253, "olver_m");
    near(t, olver_m({1.75, -2.0}, {0.5, 0.0}, {0.0, 400.0}), {21386.23516926573657, 147703.9053365387702}, "olver_m");
    near(t, olver_m({1.5, 0.0}, {2.5, 0.0}, {280.0, 0.0}), 1.610550499723506259e+119, "olver_m");
    near(t, olver_m({-4.0, 0.0}, {0.5, 0.0}, {1000.0, 0.0}), 84772650623.2340288, "olver_m");
    near(t, olver_m({1.000000000001, 0.0}, {1.0, 0.0}, {0.75, 0.0}), 2.117000016614008231, "olver_m");
}
auto tricomi(TestContext& t) -> void {
    near(t, tricomi_u({0.5, 0.0}, {1.25, 0.0}, {2.0, 0.0}), 0.6747194958936807084, "tricomi_u");
    near(t, tricomi_u({0.5, 1.0}, {-1.5, 0.0}, {-30.0, 4.0}), {0.2805225012673689725, 3.653857774719175486}, "tricomi_u");
    near(t, tricomi_u({2.0, 0.0}, {-3.0, 0.0}, {0.0, 1.5}), {0.02712048330469530063, -0.02670969208675547338}, "tricomi_u");
    near(t, tricomi_u({0.25, 0.0}, {3.0, 0.0}, {-45.0, 0.0}), {0.2703855688138150989, -0.2703855688138150989}, "tricomi_u");
    near(t, tricomi_u({1.75, -2.0}, {0.5, 0.0}, {0.0, 400.0}), {-1.210032026186827621e-6, 2.336823604388099429e-7}, "tricomi_u");
    near(t, tricomi_u({1.5, 0.0}, {1.0, 0.0}, {0.0625, 0.0}), 2.108009140377879589, "tricomi_u");
    near(t, tricomi_u({-4.0, 0.0}, {0.5, 0.0}, {1000.0, 0.0}), 986052447506.5625, "tricomi_u");
    near(t, tricomi_u({1.0, 0.0}, {1.0, 0.0}, {30.0, 0.0}), 0.03228973875898012522, "tricomi_u");
    near(t, tricomi_u({0.5, 0.0}, {0.0, 0.0}, {1e-09, 0.0}), 1.128379155511377653, "tricomi_u");
}
auto gauss(TestContext& t) -> void {
    near(t, olver_f({0.5, 0.0}, {1.25, 0.0}, {2.5, 0.0}, {0.5, 0.0}), 0.879454547531869854, "olver_f");
    near(t, olver_f({0.5, 1.0}, {-1.5, 0.0}, {2.0, 0.0}, {0.5, 0.8660254037844386}), {1.371510636429528867, -0.7857992838211255947}, "olver_f");
    near(t, olver_f({1.5, 0.0}, {2.5, 0.0}, {-3.0, 0.0}, {0.5, -0.8660254037844386}), {345.6197676478793902, 463.0378552180445738}, "olver_f");
    near(t, olver_f({0.5, 0.0}, {0.5, 0.0}, {1.0, 0.0}, {0.96875, 0.0}), 1.996434613820992003, "olver_f");
    near(t, olver_f({1.0, 0.0}, {1.0, 0.0}, {2.0, 0.0}, {-1.0, 0.0}), 0.6931471805599453094, "olver_f");
    near(t, olver_f({1.5, 0.0}, {2.5, 0.0}, {4.0, 0.0}, {-7.0, 3.0}), {0.01389895431896865864, 0.006782206142331831774}, "olver_f");
    near(t, olver_f({0.5, 0.0}, {2.5, 0.0}, {1.25, 0.0}, {3.0, 0.0}), {0.03086368364947149424, -0.3134508367868494486}, "olver_f");
    near(t, olver_f({0.3333333333333333, 0.0}, {0.6666666666666666, 0.0}, {1.0, 0.0}, {20.0, 0.0}), {0.310494931843968094, -0.4024431393909336096}, "olver_f");
    near(t, olver_f({-5.0, 0.0}, {3.0, 0.0}, {0.5, 0.0}, {100.0, 0.0}), -466146503324.5625972, "olver_f");
    near(t, olver_f({2.5, 0.0}, {0.25, 0.0}, {2.75, 0.0}, {1.25, -0.25}), {0.7226621978783677852, -0.3987926050194007343}, "olver_f");
    near(t, olver_f({3.0, 0.0}, {1.5, 0.0}, {2.0, 0.0}, {0.75, 0.0}), 26.0, "olver_f");
    near(t, olver_f({0.5, 0.0}, {0.25, 0.0}, {2.0, 0.0}, {1.0, 0.0}), 1.112835788898764248, "olver_f");
}
auto general(TestContext& t) -> void {
    near(t, complex_hypergeom_pfq(std::vector<Complex>{}, std::vector<Complex>{{0.5, 0.0}}, {-20.0, 0.0}), -0.8867611255077019436, "complex_hypergeom_pfq");
    near(t, complex_hypergeom_pfq(std::vector<Complex>{{0.5, 0.0}, {1.0, 0.0}}, std::vector<Complex>{{1.5, 0.0}, {2.0, 0.0}}, {-12.0, 3.0}), {0.4217596420421974813, 0.04196848098126940453}, "complex_hypergeom_pfq");
    near(t, complex_hypergeom_pfq(std::vector<Complex>{{0.5, 0.0}, {0.5, 0.0}, {0.5, 0.0}}, std::vector<Complex>{{1.0, 0.0}, {1.0, 0.0}}, {0.9375, 0.0}), 1.256221593093231897, "complex_hypergeom_pfq");
    near(t, complex_hypergeom_pfq(std::vector<Complex>{{0.5, 1.0}, {2.0, 0.0}, {-0.5, 0.0}}, std::vector<Complex>{{1.5, 0.0}, {0.0, 1.0}, {3.0, 0.0}}, {25.0, 0.0}), {-8008845.969541851174, 9959754.95427758488}, "complex_hypergeom_pfq");
    near(t, complex_hypergeom_pfq(std::vector<Complex>{{-3.0, 0.0}, {1.0, 0.0}, {1.0, 0.0}, {2.0, 0.0}}, std::vector<Complex>{{0.5, 0.0}}, {7.0, 0.0}), -153433.4, "complex_hypergeom_pfq");
}

// Outside of the disk of convergence of 3F2 and 4F3.
auto continuation(TestContext& t) -> void {
    const std::vector<Complex> ones{1.0, 1.0, 1.0};
    const std::vector<Complex> twos{2.0, 2.0};
    // Li_2(z) / z
    near(t, complex_hypergeom_pfq(ones, twos, -1.5), 0.7649204402503805027, "Li_2(-1.5)");
    near(t, complex_hypergeom_pfq(ones, twos, 2.0), {1.233700550136169827, -1.088793045151801065}, "Li_2 on the cut, from below");
    near(t, complex_hypergeom_pfq(ones, twos, {2.0, 1e-300}), {1.233700550136169827, 1.088793045151801065}, "Li_2 above the cut");
    near(t, complex_hypergeom_pfq(ones, twos, 1.0), 1.644934066848226436, "zeta(2)");
    // (2 K / pi)^2 by Clausen's formula
    const std::vector<Complex> halves{0.5, 0.5, 0.5};
    const std::vector<Complex> pair{1.0, 1.0};
    near(t, complex_hypergeom_pfq(halves, pair, 1.0), 1.393203929685676859, "Clausen at 1");
    near(t, complex_hypergeom_pfq(halves, pair, 0.99999), 1.391194961424258115, "Clausen next to 1");
    near(t, complex_hypergeom_pfq(halves, pair, 1.0000001), {1.393203887583050459, -0.0002013168384108775482}, "Clausen beyond 1");
    const std::vector<Complex> upper{0.5, 1.25, 0.75};
    const std::vector<Complex> lower{1.5, 2.25};
    near(t, complex_hypergeom_pfq(upper, lower, -3.99), 0.7400641449731012815, "3F2 by its equation");
    near(t, complex_hypergeom_pfq(upper, lower, -4.01), 0.7393637485913302934, "3F2 by 16.8.8");
    near(t, complex_hypergeom_pfq(std::vector<Complex>{0.5, 0.5, 0.5, 0.5}, std::vector<Complex>{1.0, 1.0, 1.0}, -30.0), 0.6728973644642852599, "four equal parameters");
    const std::vector<Complex> complex_upper{{0.5, 1.0}, {1.25, -0.5}, {0.75, 0.0}};
    const std::vector<Complex> complex_lower{{1.5, 0.25}, {2.0, 0.0}};
    near(t, complex_hypergeom_pfq(complex_upper, complex_lower, {1.5, 2.0}), {0.5002811800318585505, 0.3995645572983623628}, "complex parameters");
    near(t, complex_hypergeom_pfq(complex_upper, complex_lower, {-1.5, -1.0}), {0.7034861684875729364, -0.2929008602840115535}, "complex parameters");
}

auto elementary(TestContext& t) -> void {
    // 13.6.1, 13.6.2, 15.4.1, 15.4.20 and sums that end.
    t.expect(olver_m(2.0, 2.0, 1.0) == Complex{std::numbers::e} && olver_m(0.0, -3.0, 5.0) == Complex{} && olver_m(0.0, 3.0, 5.0) == Complex{0.5}, "M");
    t.expect(tricomi_u(3.0, 4.0, 2.0) == Complex{0.125} && tricomi_u(-1.0, 3.0, 5.0) == Complex{2.0} && tricomi_u(-2.0, 3.0, 0.0) == Complex{12.0}, "U");
    t.expect(tricomi_u(1.0, 0.0, 0.0) == Complex{1.0} && tricomi_u(-1.0, 3.0, 3.0) == Complex{}, "U at 0, and a zero");
    t.expect(olver_f(1.0, 1.0, 1.0, 0.75) == Complex{4.0} && olver_f(-2.0, 1.0, 1.0, 3.0) == Complex{4.0} && olver_f(1.0, 1.0, 3.0, 1.0) == Complex{1.0}, "F");
    near(t, olver_f(1.0, 1.0, 2.0, 2.0), {0.0, -0.5 * std::numbers::pi}, "the cut, from below");
    near(t, olver_f(1.0, 1.0, 2.0, {2.0, 1e-300}), {0.0, 0.5 * std::numbers::pi}, "above the cut");
    near(t, tricomi_u(0.5, 0.5, {-1.0, 0.0}), tricomi_u(0.5, 0.5, {-1.0, 1e-300}).value_or(0.0), "the cut of U, from above");
    const std::vector<Complex> none;
    t.expect(complex_hypergeom_pfq(none, none, 1.0) == Complex{std::numbers::e} && complex_hypergeom_pfq(std::vector<Complex>{-1.0}, std::vector<Complex>{-1.0}, 3.0) == Complex{4.0}, "pFq");
}

auto bounds(TestContext& t) -> void {
    // 1 / 3 - 0.333.. to 512 bits is known to be 0 only within the error.
    const WideBall third = WideBall{1.0} / WideBall{3.0};
    const WideBall zero = third * WideBall{3.0} - WideBall{1.0};
    t.expect(zero.value().is_zero() || zero.exponent() <= zero.error(), "the error covers the rounding");
    t.expect(zero.rounded() == Complex{} && zero.widened(-150).rounded() == std::unexpected(MathError::not_implemented), "no certain bits");
    t.expect((WideBall{1.0} / WideBall{0.0}).rounded() == std::unexpected(MathError::domain_error) && WideBall{}.rounded() == Complex{}, "0");
    t.expect((WideBall{MathError::overflow} * WideBall{0.0} + third).failure() == MathError::overflow, "a failure stays");
    t.expect(WideBall{1.0}.widened(-54).rounded() == std::unexpected(MathError::not_implemented) && WideBall{1.0}.widened(-60).rounded() == Complex{1.0}, "56 bits");
    t.expect(third.scaled(1).bits() == third.bits() && third.bits() > 490 && (-third).rounded_real() == -1.0 / 3.0, "bits");
    // An error of 2^-200 in 3 is one of 2^-200 / 9 in 1 / 3, and of 2^-200 5 in a product with 5.
    const std::int64_t quotient = (WideBall{1.0} / WideBall{3.0}.widened(-200)).error();
    const std::int64_t product = (WideBall{5.0} * WideBall{3.0}.widened(-200)).error();
    t.expect(quotient >= -204 && quotient < -195 && product >= -198 && product < -190, "errors of the operands");
    t.expect(ball_exp(WideComplex{1e20}).rounded() == std::unexpected(MathError::overflow) && ball_exp(WideComplex{-1e20}).rounded() == Complex{}, "the range");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto open = std::unexpected(MathError::not_implemented);
    const double nan = std::nan("");
    const std::vector<Complex> none;
    const std::vector<Complex> pair{0.5, 0.25};
    t.expect(olver_m(nan, 1.0, 1.0) == domain && tricomi_u(1.0, nan, 1.0) == domain && olver_f(1.0, 1.0, 1.0, {0.0, nan}) == domain, "not finite");
    t.expect(olver_m(1.0, 1.0, 1000.0) == std::unexpected(MathError::overflow) && olver_m(1.0, 1.0, -1000.0) == Complex{}, "the range of double");
    t.expect(tricomi_u(0.5, 1.0, 0.0) == domain && olver_f(1.0, 1.0, 1.0, 1.0) == domain, "singularities");
    t.expect(olver_m(1e5, 1.5, -1e5) == open && olver_m(0.5, 1e9, 1e9) == open, "large arguments");
    t.expect(complex_hypergeom_pfq(pair, none, 0.1) == domain && complex_hypergeom_pfq(pair, std::vector<Complex>{-2.0}, 0.1) == domain, "no series");
    t.expect(complex_hypergeom_pfq(std::vector<Complex>{0.5, 0.5, 1.0}, std::vector<Complex>{1.0, 1.0}, 1.0) == domain && complex_hypergeom_pfq(none, none, nan) == domain, "no limit at 1");
    t.expect(complex_hypergeom_pfq(std::vector<Complex>(13, 0.5), std::vector<Complex>(12, 1.0), 2.0) == open && complex_hypergeom_pfq(std::vector<Complex>{0.5, 0.5, 0.5}, std::vector<Complex>{1.0, 1.0}, {1.0, 1e-100}) == open, "outside the disk");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.hypergeometric_functions")
        .test("Kummer", kummer)
        .test("Tricomi", tricomi)
        .test("Gauss", gauss)
        .test("pFq", general)
        .test("continuation of pFq", continuation)
        .test("elementary cases", elementary)
        .test("error bounds", bounds)
        .test("refusals", refusals)
        .run();
}
