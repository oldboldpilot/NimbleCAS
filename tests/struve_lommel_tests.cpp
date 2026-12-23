// Tests for nimblecas.struve_lommel. The tables are from mpmath with 60 digits.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.struve_lommel;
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
auto struve_functions(TestContext& t) -> void {
    near(t, struve_k({0.5, 1.0}, {2.0, -1.0}), {0.9649625649216251369, 0.9630954665492476429}, "struve_k");
    near(t, struve_k({2.0, 0.0}, {-3.0, 0.0}), {-0.581986276192559456, -0.9721825211717821538}, "struve_k");
    near(t, struve_k({-1.5, 0.0}, {0.0, 0.125}), 0.0, "struve_k");
    near(t, struve_k({-0.5, 0.0}, {4.0, 0.0}), 0.0, "struve_k");
    near(t, struve_k({3.0, 0.0}, {40.0, 5.0}), {67.05842499117469486, 16.97623624381370081}, "struve_k");
    near(t, struve_k({0.3333333333333333, 0.0}, {-300.0, 20.0}), {-0.0081512730349464433, -0.01568697469875908795}, "struve_k");
    near(t, struve_k({7.0, 0.0}, {300.0, 0.0}), 3434808707.664063017, "struve_k");
    near(t, struve_m({0.5, 1.0}, {2.0, -1.0}), {-1.452306862396966488, -0.3868678513110181436}, "struve_m");
    near(t, struve_m({2.0, 0.0}, {-3.0, 0.0}), {-3.992869768666229429, 4.688069985766576475e-230}, "struve_m");
    near(t, struve_m({-1.5, 0.0}, {0.0, 0.125}), {-12.87379760728177184, -12.85720097058019953}, "struve_m");
    near(t, struve_m({-0.5, 0.0}, {4.0, 0.0}), -0.007306882745280776168, "struve_m");
    near(t, struve_m({3.0, 0.0}, {40.0, 5.0}), {-66.63400545318265677, -16.97623969535613324}, "struve_m");
    near(t, struve_m({0.3333333333333333, 0.0}, {-300.0, 20.0}), {-8.918247028567488271e+128, 6.248242300962798749e+127}, "struve_m");
    near(t, struve_m({7.0, 0.0}, {300.0, 0.0}), -3433816572.77198836, "struve_m");
}
auto lommel_functions(TestContext& t) -> void {
    near(t, lommel_s({0.5, 1.0}, {0.25, 0.0}, {2.0, -1.0}), {1.217326081573448908, -1.061992008792025029}, "lommel_s");
    near(t, lommel_s({1.0, 0.0}, {1.0, 0.0}, {3.0, 0.0}), 1.602384364206400684, "lommel_s");
    near(t, lommel_s({0.0, 0.0}, {0.5, 0.0}, {-7.0, 0.0}), {-0.09504005178637047434, 6.519780110227508037e-231}, "lommel_s");
    near(t, lommel_s({2.0, 0.0}, {-1.5, 0.0}, {0.0, 100.0}), {0.0, -2.948073714937604399e+42}, "lommel_s");
    near(t, lommel_s({1.5, 0.0}, {0.0, 0.0}, {-300.0, 20.0}), {-139689.027655813149, 12968861.81716286504}, "lommel_s");
    near(t, lommel_s({-0.25, 0.0}, {4.0, 0.0}, {280.0, 0.0}), -0.001052703373511190207, "lommel_s");
    near(t, lommel_second({0.5, 1.0}, {0.25, 0.0}, {2.0, -1.0}), {0.3918251810056594591, 0.9544534196903268015}, "lommel_second");
    near(t, lommel_second({1.0, 0.0}, {1.0, 0.0}, {3.0, 0.0}), 1.09238697033919536, "lommel_second");
    near(t, lommel_second({0.0, 0.0}, {0.5, 0.0}, {-7.0, 0.0}), {-0.09504005178637047434, -0.6683496435695064835}, "lommel_second");
    near(t, lommel_second({2.0, 0.0}, {-1.5, 0.0}, {0.0, 100.0}), {-4.162249762033011919e-45, 99.98750156355709822}, "lommel_second");
    near(t, lommel_second({1.5, 0.0}, {0.0, 0.0}, {-300.0, 20.0}), {0.5770349209456750328, 17.33006953392529001}, "lommel_second");
    near(t, lommel_second({-0.25, 0.0}, {4.0, 0.0}, {280.0, 0.0}), 0.0008732376155824408807, "lommel_second");
    near(t, lommel_second({-1.0, 0.0}, {0.0, 0.0}, {1.5, 0.0}), 0.2557157544968121622, "lommel_second");
    near(t, lommel_second({-2.0, 0.0}, {1.0, 0.0}, {0.5, -3.0}), {-0.03542620159496085114, -0.0150621330446850404}, "lommel_second");
    near(t, lommel_second({-4.0, 0.0}, {1.0, 0.0}, {2.0, 0.0}), 0.007619400348465270932, "lommel_second");
    near(t, lommel_second({-1.0, 0.0}, {0.0, 0.0}, {300.0, 0.0}), 1.111061737170702083e-5, "lommel_second");
}
auto anger_weber(TestContext& t) -> void {
    near(t, anger_weber_a({0.5, 0.0}, {2.0, 0.0}), 0.1174749560314115777, "anger_weber_a");
    near(t, anger_weber_a({-1.25, 0.0}, {0.75, 0.0}), 0.8945279195744274462, "anger_weber_a");
    near(t, anger_weber_a({2.0, 0.0}, {5.0, 0.0}), 0.04487456484968982063, "anger_weber_a");
    near(t, anger_weber_a({1.0, 1.0}, {-3.0, 0.5}), {-0.1366958500927646115, -0.1303019710185172897}, "anger_weber_a");
    near(t, anger_weber_a({0.0, 0.0}, {300.0, 0.0}), 0.001061021165869523264, "anger_weber_a");
}

auto special_values(TestContext& t) -> void {
    // Half-integer orders: K_(1/2) = sqrt(2 / (pi z)), and K_(-1/2) = 0.
    near(t, struve_k(0.5, 2.0), std::sqrt(1.0 / std::numbers::pi), "K_(1/2)");
    t.expect(struve_k(-0.5, 2.0) == Complex{} && struve_k(-1.5, {3.0, 4.0}) == Complex{}, "K_(-1/2)");
    // S_(1, 0) = 1 and S_(0, 1) = 1 / z, the series 11.9.9 that end.
    t.expect(lommel_second(1.0, 0.0, 3.0) == Complex{1.0} && lommel_second(0.0, 1.0, 4.0) == Complex{0.25} && lommel_s(1.0, 0.0, 0.0) == Complex{}, "Lommel");
    near(t, anger_weber_a(2.0, 0.0), 0.5 / std::numbers::pi, "A_nu(0) = 1 / (pi nu)");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const double nan = std::nan("");
    t.expect(struve_k(nan, 1.0) == domain && struve_m(1.0, nan) == domain && struve_k(1.0, 0.0) == domain, "Struve");
    t.expect(lommel_s(-1.0, 0.0, 1.0) == domain && lommel_s(-2.0, 1.0, 1.0) == domain && lommel_second(1.0, 0.5, 0.0) == domain && lommel_s(0.0, 0.0, nan) == domain, "Lommel");
    t.expect(anger_weber_a(-1.0, 0.0) == domain && anger_weber_a(0.0, 0.0) == domain, "A at 0");
    t.expect(struve_m(0.5, -900.0) == std::unexpected(MathError::overflow), "the range of double");
    t.expect(anger_weber_a({-6.0, -79995298808.0}, {-264.828125, 312.5}) == std::unexpected(MathError::not_implemented), "a large order");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.struve_lommel")
        .test("Struve", struve_functions)
        .test("Lommel", lommel_functions)
        .test("Anger-Weber", anger_weber)
        .test("special values", special_values)
        .test("refusals", refusals)
        .run();
}
