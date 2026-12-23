// Tests for nimblecas.appell_functions. Reference values are from separate mpmath programs: double
// series and integrals, with 30 digits or more.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.appell_functions;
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
auto first(TestContext& t) -> void {
    near(t, appell_f1({1.5, 0.0}, {0.5, 0.0}, {0.25, 0.0}, {2.5, 0.0}, {0.3, 0.0}, {-0.4, 0.0}), 1.050187210131047516, "appell_f1");
    near(t, appell_f1({-0.75, 0.5}, {2.0, 0.0}, {1.25, 0.0}, {0.5, 1.0}, {0.2, 0.3}, {-0.5, 0.0}), {0.5140107101518814572, -0.1428260878831938125}, "appell_f1");
    near(t, appell_f1({3.0, 0.0}, {-0.5, 0.0}, {0.5, 0.0}, {-1.5, 0.0}, {-0.25, 0.0}, {0.0, 0.45}), {2.132503776471026309, -1.362865633359172734}, "appell_f1");
    near(t, appell_f1({1.25, 0.0}, {0.5, 0.0}, {0.75, 0.0}, {3.0, 0.0}, {-4.0, 0.0}, {-2.5, 1.0}), {0.4161765348167225609, 0.04718682142432269495}, "appell_f1");
    near(t, appell_f1({0.75, 0.0}, {-1.5, 0.0}, {2.25, 0.0}, {2.5, 0.0}, {0.85, 0.0}, {-0.5, 0.0}), 0.5444963880825106622, "appell_f1");
    near(t, appell_f1({1.5, 0.0}, {0.5, 0.0}, {0.25, 0.0}, {4.0, 0.0}, {0.5, -0.625}, {0.5, 0.625}), {1.117778422534155002, -0.08503606181704358388}, "appell_f1");
}
auto second(TestContext& t) -> void {
    near(t, appell_f2({1.5, 0.0}, {0.5, 0.0}, {0.25, 0.0}, {2.5, 0.0}, {-0.5, 0.0}, {0.3, 0.0}, {-0.4, 0.0}), 1.202961557448762504, "appell_f2");
    near(t, appell_f2({-0.75, 0.5}, {2.0, 0.0}, {1.25, 0.0}, {0.5, 1.0}, {3.0, 0.0}, {0.2, 0.3}, {-0.25, 0.0}), {0.6090854871090280105, 0.2588664325456571186}, "appell_f2");
    near(t, appell_f2({0.75, 0.0}, {1.5, 0.0}, {0.25, 0.0}, {3.0, 0.0}, {1.25, 0.0}, {-5.0, 0.0}, {-1.5, 0.0}), 0.4047709653972628443, "appell_f2");
    near(t, appell_f2({1.25, 0.0}, {1.5, 0.0}, {-0.5, 0.0}, {3.0, 0.0}, {2.5, 0.0}, {0.25, 0.0}, {-3.0, 1.0}), {1.947560470869544017, -0.1953853486285517074}, "appell_f2");
}
auto third(TestContext& t) -> void {
    near(t, appell_f3({1.5, 0.0}, {-0.5, 0.0}, {0.5, 0.0}, {0.25, 0.0}, {2.5, 0.0}, {0.3, 0.0}, {-0.6, 0.0}), 1.138790305416773623, "appell_f3");
    near(t, appell_f3({-0.75, 0.5}, {2.0, 0.0}, {1.25, 0.0}, {0.5, 0.0}, {-0.5, 1.0}, {0.2, 0.5}, {0.55, 0.0}), {-0.1265391669789100455, 2.120711040342861606}, "appell_f3");
}
auto fourth(TestContext& t) -> void {
    near(t, appell_f4({1.5, 0.0}, {0.5, 0.0}, {2.5, 0.0}, {-0.5, 0.0}, {0.15, 0.0}, {-0.1, 0.0}), 1.164649893732463471, "appell_f4");
    near(t, appell_f4({-0.75, 0.5}, {2.0, 0.0}, {1.25, 0.0}, {0.5, 1.0}, {0.0, 0.1}, {0.125, 0.0}), {0.9296979231251746377, 0.06702327450132554865}, "appell_f4");
    near(t, appell_f4({0.75, 0.0}, {1.25, 0.0}, {1.5, 0.0}, {1.5, 0.0}, {2.125, 0.0}, {-14.0, 0.0}), 0.1646826608357272168, "appell_f4");
    near(t, appell_f4({0.75, 0.0}, {1.75, 0.0}, {1.5, 0.0}, {2.0, 0.0}, {-0.0625, 0.0}, {0.125, 0.0}), 1.021710836378835614, "appell_f4");
}

auto special_values(TestContext& t) -> void {
    // int_0^1 du / ((1 - u x) (1 - u y)) = ln((1 - y) / (1 - x)) / (x - y).
    near(t, appell_f1(1.0, 1.0, 1.0, 2.0, 0.5, -3.0), Complex{std::log(8.0) / 3.5}, "F1(1; 1, 1; 2)");
    near(t, appell_f1(1.0, 1.0, 1.0, 2.0, 0.75, 0.75), Complex{4.0}, "F1 with x = y");
    t.expect(appell_f1(1.5, 0.5, 2.0, 1.0, 0.0, 0.0) == Complex{1.0} && appell_f4(1.5, 0.5, 2.0, 1.0, 0.0, 0.0) == Complex{1.0}, "the origin");
    // One variable: 2F1(1, 1; 2; x) = -ln(1 - x) / x.
    near(t, appell_f2(1.0, 1.0, 5.0, 2.0, 3.0, -1.0, 0.0), Complex{std::numbers::ln2}, "F2 with y = 0");
    near(t, appell_f3(1.0, 7.0, 1.0, 3.0, 2.0, -1.0, 0.0), Complex{std::numbers::ln2}, "F3 with y = 0");
    // 16.16.3 with a = b = 1, c = 2: F3(1, 1; 1, 1; 2; x, y) = 2F1(1, 1; 2; x + y - x y).
    near(t, appell_f3(1.0, 1.0, 1.0, 1.0, 2.0, 0.5, 0.5), Complex{std::numbers::ln2 * 2.0 / 0.75}, "16.16.3");
    // A negative integer among the upper parameters: polynomials.
    near(t, appell_f1(-1.0, 2.0, 3.0, 4.0, 8.0, 0.5), Complex{1.0 - 2.0 * 2.0 - 3.0 / 8.0}, "a = -1");
    near(t, appell_f2(1.5, -3.0, -2.0, 0.5, 2.5, 7.0, -9.0), Complex{-3570912.0 / 7.0}, "F2, a finite sum");
    near(t, appell_f3(-3.0, 1.25, 0.5, -2.0, 2.5, 7.0, -9.0), Complex{-51.57069597069597070}, "F3, a finite sum");
    near(t, appell_f4(-4.0, 0.5, 1.5, 2.5, 7.0, 9.0), Complex{7836.862626262626263}, "F4, a finite sum");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto missing = std::unexpected(MathError::not_implemented);
    const Complex nan{std::nan("")};
    t.expect(appell_f1(1.0, 1.0, 1.0, 0.0, 0.1, 0.1) == domain && appell_f1(1.0, 1.0, 1.0, 2.0, nan, 0.1) == domain, "F1");
    t.expect(appell_f2(1.0, 1.0, 1.0, 2.0, -1.0, 0.1, 0.1) == domain && appell_f3(1.0, 1.0, 1.0, 2.0, -3.0, 0.1, 0.1) == domain && appell_f4(1.0, 1.0, -2.0, 1.0, 0.1, 0.1) == domain, "lower parameters");
    t.expect(appell_f3(1.0, 1.0, 1.0, 1.5, 2.5, 2.0, 2.0) == missing && appell_f4(1.0, 0.5, 1.5, 1.25, 0.25, 0.25) == missing, "outside of the series");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.appell_functions")
        .test("F1", first)
        .test("F2", second)
        .test("F3", third)
        .test("F4", fourth)
        .test("special values", special_values)
        .test("refusals", refusals)
        .run();
}
