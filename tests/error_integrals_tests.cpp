// Tests for nimblecas.error_integrals. The tables are from mpmath with 60 digits, by other formulas.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.error_integrals;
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
auto erfc_integrals(TestContext& t) -> void {
    near(t, repeated_erfc(-1, {0.5, 0.0}), 0.8787825789354447941, "repeated_erfc");
    near(t, repeated_erfc(-1, {-1.25, 0.0}), 0.2365211224472907872, "repeated_erfc");
    near(t, repeated_erfc(-1, {2.0, -3.0}), {141.3171144317489632, -89.85789030123234522}, "repeated_erfc");
    near(t, repeated_erfc(-1, {-4.0, 4.0}), {0.9413202606999555794, 0.6222183792937414909}, "repeated_erfc");
    near(t, repeated_erfc(-1, {20.0, 0.0}), 2.161037474386798461e-174, "repeated_erfc");
    near(t, repeated_erfc(0, {0.5, 0.0}), 0.4795001221869534623, "repeated_erfc");
    near(t, repeated_erfc(0, {-1.25, 0.0}), 1.92290012825645823, "repeated_erfc");
    near(t, repeated_erfc(0, {2.0, -3.0}), {21.82946142761456839, 8.687318271470163144}, "repeated_erfc");
    near(t, repeated_erfc(0, {-4.0, 4.0}), {1.978549233076081926, -0.09733969063083186535}, "repeated_erfc");
    near(t, repeated_erfc(0, {20.0, 0.0}), 5.395865611607900929e-176, "repeated_erfc");
    near(t, repeated_erfc(1, {0.5, 0.0}), 0.1996412283742456659, "repeated_erfc");
    near(t, repeated_erfc(1, {-1.25, 0.0}), 2.521885721544218181, "repeated_erfc");
    near(t, repeated_erfc(1, {2.0, -3.0}), {0.9376795462348553948, 3.18480258928720627}, "repeated_erfc");
    near(t, repeated_erfc(1, {-4.0, 4.0}), {7.995498300130978032, -7.992446505180784419}, "repeated_erfc");
    near(t, repeated_erfc(1, {20.0, 0.0}), 1.345614871819044718e-177, "repeated_erfc");
    near(t, repeated_erfc(2, {0.5, 0.0}), 0.06996472345317694911, "repeated_erfc");
    near(t, repeated_erfc(2, {-1.25, 0.0}), 2.056903608029250921, "repeated_erfc");
    near(t, repeated_erfc(2, {2.0, -3.0}), {-0.2575180732620227028, 0.393546297932617608}, "repeated_erfc");
    near(t, repeated_erfc(2, {-4.0, 4.0}), {0.5007408981694077062, -32.00022453328123287}, "repeated_erfc");
    near(t, repeated_erfc(2, {20.0, 0.0}), 3.35153108293051445e-179, "repeated_erfc");
    near(t, repeated_erfc(9, {0.5, 0.0}), 3.689273948244900803e-6, "repeated_erfc");
    near(t, repeated_erfc(9, {-1.25, 0.0}), 0.004205962299894967452, "repeated_erfc");
    near(t, repeated_erfc(9, {2.0, -3.0}), {2.514814316886585679e-7, 3.448896241590855221e-7}, "repeated_erfc");
    near(t, repeated_erfc(9, {-4.0, 4.0}), {33.87678709215831783, -8.092660107996888035}, "repeated_erfc");
    near(t, repeated_erfc(9, {20.0, 0.0}), 1.925854721983011696e-190, "repeated_erfc");
}
auto fresnel(TestContext& t) -> void {
    near(t, fresnel_f({0.5, 0.0}), {0.007655774128553607121, 0.4352675671400007224}, "fresnel_f");
    near(t, fresnel_f({-1.25, 0.0}), {1.180090741075455084, 1.158655511636679131}, "fresnel_f");
    near(t, fresnel_f({2.0, -3.0}), {7576201.400365790946, 11631798.20588093796}, "fresnel_f");
    near(t, fresnel_f({-4.0, 4.0}), {2.717783919847521422e+20, -2.717783919847521422e+20}, "fresnel_f");
    near(t, fresnel_f({20.0, 0.0}), {1.266502765561181299e-5, 0.01591546407404610729}, "fresnel_f");
    near(t, fresnel_auxiliary_f({0.5, 0.0}), {0.3992050585257022399, 0.0}, "fresnel_auxiliary_f");
    near(t, fresnel_auxiliary_f({-1.25, 0.0}), {-1.644294463183471465, 0.0}, "fresnel_auxiliary_f");
    near(t, fresnel_auxiliary_f({2.0, -3.0}), {0.0489359721090657818, 0.07361346172110816513}, "fresnel_auxiliary_f");
    near(t, fresnel_auxiliary_f({-4.0, 4.0}), {3.380583487390931215e+21, 3.380583487390931215e+21}, "fresnel_auxiliary_f");
    near(t, fresnel_auxiliary_f({20.0, 0.0}), {0.01591546407404610729, 0.0}, "fresnel_auxiliary_f");
    near(t, fresnel_auxiliary_f({-3.0, 0.0}), {-1.10572078929768563, 0.0}, "fresnel_auxiliary_f");
    near(t, fresnel_auxiliary_g({0.5, 0.0}), {0.173642699613237748, 0.0}, "fresnel_auxiliary_g");
    near(t, fresnel_auxiliary_g({-1.25, 0.0}), {-0.1771792035264039234, 0.0}, "fresnel_auxiliary_g");
    near(t, fresnel_auxiliary_g({2.0, -3.0}), {-0.002137602079303270955, 0.0004033738360619340012}, "fresnel_auxiliary_g");
    near(t, fresnel_auxiliary_g({-4.0, 4.0}), {3.380583487390931215e+21, -3.380583487390931215e+21}, "fresnel_auxiliary_g");
    near(t, fresnel_auxiliary_g({20.0, 0.0}), {1.266502765561181299e-5, 0.0}, "fresnel_auxiliary_g");
    near(t, fresnel_auxiliary_g({-3.0, 0.0}), {0.9963129989673750361, 0.0}, "fresnel_auxiliary_g");
}
auto staton(TestContext& t) -> void {
    near(t, goodwin_staton({0.5, 0.0}), 0.9635604620869772856, "goodwin_staton");
    near(t, goodwin_staton({-1.25, 0.0}), {-1.24460614866724593, -0.658513593982654899}, "goodwin_staton");
    near(t, goodwin_staton({2.0, -3.0}), {0.1438876737820732355, 0.1720746302001713989}, "goodwin_staton");
    near(t, goodwin_staton({-4.0, 4.0}), {-0.1084877650511523425, -0.1280174040337884992}, "goodwin_staton");
    near(t, goodwin_staton({5.0, 0.0}), 0.1601546947966477867, "goodwin_staton");
    near(t, goodwin_staton({0.0, 0.001}), {6.619154565682501707, -1.569025442559466923}, "goodwin_staton");
    near(t, goodwin_staton({-3.0, -0.5}), {-0.3595012508265886879, 0.08114905547341060852}, "goodwin_staton");
}
auto voigt(TestContext& t) -> void {
    near(t, voigt_u(0.5, 1.0), 0.5261607700835554687, "voigt_u");
    near(t, voigt_u(-3.0, 0.01), 0.1005238215974023776, "voigt_u");
    near(t, voigt_u(1e-05, 20.0), 0.1754496121671419148, "voigt_u");
    near(t, voigt_u(40.0, 3.0), 0.00063176105548445265, "voigt_u");
    near(t, voigt_v(0.5, 1.0), 0.1105700340827622821, "voigt_v");
    near(t, voigt_v(-3.0, 0.01), -0.3003598315717883202, "voigt_v");
    near(t, voigt_v(1e-05, 20.0), 2.061375969580104994e-7, "voigt_v");
    near(t, voigt_v(40.0, 3.0), 0.02507884852735504757, "voigt_v");
}

auto special_values(TestContext& t) -> void {
    const double pi = std::numbers::pi;
    t.expect(repeated_erfc(0, 0.0) == Complex{1.0} && repeated_erfc(2, 0.0) == Complex{0.25}, "i^n erfc(0)");
    near(t, repeated_erfc(1, 0.0), 1.0 / std::sqrt(pi), "i erfc(0)");
    near(t, fresnel_f(0.0), {0.5, 0.5}, "F(0)");
    near(t, fresnel_auxiliary_f(0.0), 0.5, "f(0)");
    near(t, fresnel_auxiliary_g(0.0), 0.5, "g(0)");
    // 1 / (pi z) and 1 / (pi^2 z^3) for large z.
    near(t, fresnel_auxiliary_f(1e6), 1e-6 / pi, "f at 10^6");
    near(t, fresnel_auxiliary_g(1e6), 1e-18 / (pi * pi), "g at 10^6");
    t.expect(voigt_u(2.0, 0.0) == 0.2 && voigt_v(2.0, 0.0) == 0.4 && voigt_v(0.0, 1.0) == 0.0, "t = 0 and x = 0");
    t.expect(goodwin_staton(3.0).transform([](Complex v) { return v.imag(); }) == 0.0, "real on the positive axis");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const double nan = std::nan("");
    t.expect(repeated_erfc(-2, 1.0) == domain && repeated_erfc(1, nan) == domain && fresnel_f(nan) == domain && fresnel_auxiliary_f(nan) == domain && fresnel_auxiliary_g(nan) == domain, "arguments");
    t.expect(repeated_erfc(1'000'000, 1.0) == std::unexpected(MathError::not_implemented), "the order");
    t.expect(goodwin_staton(0.0) == domain && voigt_u(1.0, -1.0) == domain && voigt_v(nan, 1.0) == domain && voigt_u(1.0, std::numeric_limits<double>::infinity()) == domain, "the domain");
    t.expect(repeated_erfc(0, {0.0, 40.0}) == std::unexpected(MathError::overflow) && repeated_erfc(0, 40.0) == Complex{}, "the range of double");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.error_integrals")
        .test("repeated integrals", erfc_integrals)
        .test("Fresnel", fresnel)
        .test("Goodwin-Staton", staton)
        .test("Voigt", voigt)
        .test("special values", special_values)
        .test("refusals", refusals)
        .run();
}
