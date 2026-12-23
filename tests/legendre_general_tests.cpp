// Tests for nimblecas.legendre_general. The tables are from mpmath with 60 digits.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.legendre_general;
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
auto ferrers(TestContext& t) -> void {
    near(t, ferrers_p({0.5, 0.0}, {0.25, 0.0}, 0.5), 0.6771249960403708821, "ferrers_p");
    near(t, ferrers_p({1.5, 2.0}, {-0.75, 0.0}, -0.875), {-14.37978652682228517, 29.13922265538301734}, "ferrers_p");
    near(t, ferrers_p({2.0, 0.0}, {1.0, 0.0}, 0.25), -0.726184377413890666, "ferrers_p");
    near(t, ferrers_p({3.0, 0.0}, {-2.0, 0.0}, -0.5), -0.046875, "ferrers_p");
    near(t, ferrers_p({-0.5, 0.0}, {2.5, -1.0}, 0.9990234375), {-8500.055908514400373, 52623.53851928853053}, "ferrers_p");
    near(t, ferrers_p({12.25, 0.0}, {3.0, 0.0}, 0), 174.8511686083219218, "ferrers_p");
    near(t, ferrers_q({0.5, 0.0}, {0.25, 0.0}, 0.5), -0.7514212281044845461, "ferrers_q");
    near(t, ferrers_q({1.5, 2.0}, {-0.75, 0.0}, -0.875), {45.76985722717044785, 22.58627013817672732}, "ferrers_q");
    near(t, ferrers_q({2.0, 0.0}, {1.0, 0.0}, 0.25), 1.686465156886134013, "ferrers_q");
    near(t, ferrers_q({3.0, 0.0}, {-2.0, 0.0}, -0.5), -0.004112385595452290219, "ferrers_q");
    near(t, ferrers_q({-0.5, 0.0}, {2.5, -1.0}, 0.9990234375), {-82352.70761607405354, -13302.08186028636339}, "ferrers_q");
    near(t, ferrers_q({12.25, 0.0}, {3.0, 0.0}, 0), 663.0772102492298077, "ferrers_q");
}
auto associated(TestContext& t) -> void {
    near(t, legendre_p_general({0.5, 0.0}, {0.25, 0.0}, {1.5, 0.0}), 1.228092104091833788, "legendre_p_general");
    near(t, legendre_p_general({1.5, 2.0}, {-0.75, 0.0}, {-3.0, 1.0}), {0.05536017751041103004, -0.4538671433653243953}, "legendre_p_general");
    near(t, legendre_p_general({2.0, 0.0}, {1.0, 0.0}, {20.0, 0.0}), 1198.499061326290735, "legendre_p_general");
    near(t, legendre_p_general({3.0, 0.0}, {-2.0, 0.0}, {0.0, 0.5}), {-2.430865342914508479e-63, -0.078125}, "legendre_p_general");
    near(t, legendre_p_general({-0.5, 0.0}, {2.5, -1.0}, {1.0009765625, 0.0}), {-8489.625565620288652, 52697.26475709745341}, "legendre_p_general");
    near(t, legendre_p_general({-2.0, 0.0}, {0.5, 0.0}, {-1.0, -2.0}), {-1.118538429425257226, -2.332490694020678234}, "legendre_p_general");
    near(t, legendre_q_olver({0.5, 0.0}, {0.25, 0.0}, {1.5, 0.0}), 0.4459136297821816415, "legendre_q_olver");
    near(t, legendre_q_olver({1.5, 2.0}, {-0.75, 0.0}, {-3.0, 1.0}), {5.249831080110984196, -0.5554327647024631244}, "legendre_q_olver");
    near(t, legendre_q_olver({2.0, 0.0}, {1.0, 0.0}, {20.0, 0.0}), 8.352721761253464414e-6, "legendre_q_olver");
    near(t, legendre_q_olver({3.0, 0.0}, {-2.0, 0.0}, {0.0, 0.5}), {0.01475400642233667945, 3.012399831378605147e-122}, "legendre_q_olver");
    near(t, legendre_q_olver({-0.5, 0.0}, {2.5, -1.0}, {1.0009765625, 0.0}), {-3922.379122582442211, 1961.257550683985304}, "legendre_q_olver");
    near(t, legendre_q_olver({-2.0, 0.0}, {0.5, 0.0}, {-1.0, -2.0}), {0.9757754244728907197, 2.049925084386857749}, "legendre_q_olver");
    near(t, legendre_q_olver({-2.0, 0.0}, {-1.0, 0.0}, {3.0, 0.0}), -2.828427124746190098, "legendre_q_olver");
    near(t, legendre_q_general({0.5, 0.0}, {0.25, 0.0}, {1.5, 0.0}), {0.2897882740257943609, 0.2897882740257943609}, "legendre_q_general");
    near(t, legendre_q_general({1.5, 2.0}, {-0.75, 0.0}, {-3.0, 1.0}), {0.152560975320776638, -1.441547337725061644}, "legendre_q_general");
    near(t, legendre_q_general({2.0, 0.0}, {1.0, 0.0}, {20.0, 0.0}), {-5.011633056752078648e-5, 0.0}, "legendre_q_general");
    near(t, legendre_q_general({3.0, 0.0}, {-2.0, 0.0}, {0.0, 0.5}), {0.01475400642233667945, 3.012399831378605147e-122}, "legendre_q_general");
    near(t, legendre_q_general({-0.5, 0.0}, {2.5, -1.0}, {1.0009765625, 0.0}), {-165244.7555098294143, -26621.23160012150743}, "legendre_q_general");
    near(t, legendre_q_general({-2.0, 0.0}, {0.5, 0.0}, {-1.0, -2.0}), {7.26679521977860185, -3.459033817451879325}, "legendre_q_general");
}
auto conical(TestContext& t) -> void {
    near(t, conical_p(0.0, 1.0, 0.5), 1.39212578122590476, "conical_p");
    near(t, conical_q(0.0, 1.0, 0.5), 0.471544488260567792, "conical_q");
    near(t, conical_p(1.0, 2.5, -0.75), 57.80790152258969735, "conical_p");
    near(t, conical_q(1.0, 2.5, -0.75), 0.0006862602401403154675, "conical_q");
    near(t, conical_p(0.5, 0.0, 0.25), 1.068810957977898243, "conical_p");
    near(t, conical_p(1.25, 12.0, 0.125), 174717.8605315516736, "conical_p");
    near(t, conical_q(1.25, 12.0, 0.125), 4.778189977224082467e-10, "conical_q");
    near(t, conical_p(0.0, 1.0, 1.5), 0.7403772992160141831, "conical_p");
    near(t, conical_p(2.5, 3.0, 30.0), -0.002496657010964816701, "conical_p");
}

auto special_values(TestContext& t) -> void {
    // P_2 = (3 x^2 - 1) / 2, P_1^1 = -(1 - x^2)^(1/2), and Q_0.
    t.expect(ferrers_p(2.0, 0.0, 0.5) == Complex{-0.125} && legendre_p_general(2.0, 0.0, 3.0) == Complex{13.0}, "P_2");
    near(t, ferrers_p(1.0, 1.0, 0.6), -0.8, "P_1^1");
    near(t, ferrers_q(0.0, 0.0, 0.5), 0.5 * std::log(3.0), "Q_0 on the cut");
    near(t, legendre_q_general(0.0, 0.0, 3.0), 0.5 * std::log(2.0), "Q_0");
    near(t, legendre_q_general(0.0, 0.0, -3.0 + 0.0 * Complex{0.0, 1.0} + Complex{0.0, 1e-300}), -0.5 * std::log(2.0), "Q_0 near the negative axis");
    t.expect(conical_p(0.0, 2.0, 1.0) == 1.0 && conical_p(1.5, 2.0, 1.0) == 0.0 && conical_p(-2.0, 1.0, 1.0) == 0.0, "x = 1");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const double nan = std::nan("");
    t.expect(ferrers_p(1.0, 0.0, 1.0) == domain && ferrers_q(1.0, 0.0, -1.0) == domain && ferrers_p(nan, 0.0, 0.0) == domain && ferrers_q(0.0, 0.0, nan) == domain, "the interval");
    t.expect(ferrers_q(-1.0, 0.0, 0.5) == domain && ferrers_q(0.5, -2.5, 0.5) == domain && legendre_q_general(-1.0, 0.0, 2.0) == domain, "the poles of Q");
    t.expect(legendre_p_general(1.0, 0.0, 1.0) == domain && legendre_q_olver(1.0, 0.0, 0.5) == domain && legendre_q_general(1.0, 0.0, -2.0) == domain, "the cut");
    t.expect(conical_p(0.0, 1.0, -1.0) == domain && conical_p(-0.5, 1.0, 1.0) == domain && conical_q(0.0, 1.0, 1.0) == domain && conical_q(0.5, 0.0, 0.0) == domain, "conical");
    t.expect(legendre_p_general(1e7, 0.0, 1.5) == std::unexpected(MathError::not_implemented), "a large degree");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.legendre_general")
        .test("Ferrers", ferrers)
        .test("associated", associated)
        .test("conical", conical)
        .test("special values", special_values)
        .test("refusals", refusals)
        .run();
}
