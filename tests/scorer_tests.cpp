// Tests for nimblecas.scorer. The tables are from mpmath with 60 digits.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.scorer;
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
auto scorer_gi_values(TestContext& t) -> void {
    near(t, scorer_gi({0.0, 0.0}), 0.2049755424820002451, "scorer_gi");
    near(t, scorer_gi({0.5, 0.0}), 0.2447210432765581977, "scorer_gi");
    near(t, scorer_gi({-2.0, 0.0}), -0.553251584197889689, "scorer_gi");
    near(t, scorer_gi({2.0, -3.0}), {-0.08416833593543541176, 0.06322435970267867463}, "scorer_gi");
    near(t, scorer_gi({-20.0, 0.0}), -0.2160508346367535838, "scorer_gi");
    near(t, scorer_gi({20.0, 0.0}), 0.01591948320056103765, "scorer_gi");
    near(t, scorer_gi({6.0, 10.5}), {0.008955147837104426535, -0.2052007490228481696}, "scorer_gi");
    near(t, scorer_gi({50.0, 0.0}), 0.006366299599144166116, "scorer_gi");
    near(t, scorer_gi({-60.0, 3.0}), {-982831208.3673598053, 781485657.7755065209}, "scorer_gi");
    near(t, scorer_gi({0.0, 40.0}), {1.848854749493122407e+50, 6.710548362077669482e+50}, "scorer_gi");
    near(t, scorer_gi({20.0, -34.75}), {-0.0169220195396104117, -0.1500336967870913304}, "scorer_gi");
    near(t, scorer_gi({-0.001, 0.0}), 0.2048259538404557477, "scorer_gi");
}
auto scorer_gi_prime_values(TestContext& t) -> void {
    near(t, scorer_gi_prime({0.0, 0.0}), 0.1494294524512754526, "scorer_gi_prime");
    near(t, scorer_gi_prime({0.5, 0.0}), 0.01987355366557591924, "scorer_gi_prime");
    near(t, scorer_gi_prime({-2.0, 0.0}), 0.2246791969314647427, "scorer_gi_prime");
    near(t, scorer_gi_prime({2.0, -3.0}), {0.2407078485057184073, -0.1165941302754163306}, "scorer_gi_prime");
    near(t, scorer_gi_prime({-20.0, 0.0}), -0.792224016227585296, "scorer_gi_prime");
    near(t, scorer_gi_prime({20.0, 0.0}), -0.0007965740071449510622, "scorer_gi_prime");
    near(t, scorer_gi_prime({6.0, 10.5}), {-0.3016415562478115316, 0.5593883136408558813}, "scorer_gi_prime");
    near(t, scorer_gi_prime({50.0, 0.0}), -0.0001273321054897097643, "scorer_gi_prime");
    near(t, scorer_gi_prime({-60.0, 3.0}), {6241273455.236896889, 7467118001.684044788}, "scorer_gi_prime");
    near(t, scorer_gi_prime({0.0, 40.0}), {2.170012025929645267e+51, -3.826731276726883014e+51}, "scorer_gi_prime");
    near(t, scorer_gi_prime({20.0, -34.75}), {0.6111599326327411613, 0.7943718328307932416}, "scorer_gi_prime");
    near(t, scorer_gi_prime({-0.001, 0.0}), 0.1497478647753808713, "scorer_gi_prime");
}
auto scorer_hi_values(TestContext& t) -> void {
    near(t, scorer_hi({0.0, 0.0}), 0.4099510849640004901, "scorer_hi");
    near(t, scorer_hi({0.5, 0.0}), 0.6095559998265972956, "scorer_hi");
    near(t, scorer_hi({-2.0, 0.0}), 0.1409489962414912009, "scorer_hi");
    near(t, scorer_hi({2.0, -3.0}), {-0.3121999191049566735, 0.5065065532532710457}, "scorer_hi");
    near(t, scorer_hi({-20.0, 0.0}), 0.01591152531410223451, "scorer_hi");
    near(t, scorer_hi({20.0, 0.0}), 2.103765049651103814e+25, "scorer_hi");
    near(t, scorer_hi({6.0, 10.5}), {-0.2327871112681830914, 0.1438462555435628624}, "scorer_hi");
    near(t, scorer_hi({50.0, 0.0}), 4.909099699444219329e+101, "scorer_hi");
    near(t, scorer_hi({-60.0, 3.0}), {0.005291887032103798106, 0.0002645870457346791531}, "scorer_hi");
    near(t, scorer_hi({0.0, 40.0}), {-2.486795305830910718e-7, 0.007957747076882509103}, "scorer_hi");
    near(t, scorer_hi({20.0, -34.75}), {0.1218090964693551894, 0.09004215619674244142}, "scorer_hi");
    near(t, scorer_hi({-0.001, 0.0}), 0.4096523851457407472, "scorer_hi");
}
auto scorer_hi_prime_values(TestContext& t) -> void {
    near(t, scorer_hi_prime({0.0, 0.0}), 0.2988589049025509053, "scorer_hi_prime");
    near(t, scorer_hi_prime({0.5, 0.0}), 0.5246990104750163826, "scorer_hi_prime");
    near(t, scorer_hi_prime({-2.0, 0.0}), 0.05411596998970477996, "scorer_hi_prime");
    near(t, scorer_hi_prime({2.0, -3.0}), {0.1087498234237480729, 1.221922719209272683}, "scorer_hi_prime");
    near(t, scorer_hi_prime({-20.0, 0.0}), 0.0007949823880488166444, "scorer_hi_prime");
    near(t, scorer_hi_prime({20.0, 0.0}), 9.381839336133964349e+25, "scorer_hi_prime");
    near(t, scorer_hi_prime({6.0, 10.5}), {-0.8732666377522824831, -0.02660830936216430807}, "scorer_hi_prime");
    near(t, scorer_hi_prime({50.0, 0.0}), 3.468798779545976724e+102, "scorer_hi_prime");
    near(t, scorer_hi_prime({-60.0, 3.0}), {8.775586777281063242e-5, 8.797092517139945911e-6}, "scorer_hi_prime");
    near(t, scorer_hi_prime({0.0, 40.0}), {-0.0001989436652652416051, -2.486794285865964939e-8}, "scorer_hi_prime");
    near(t, scorer_hi_prime({20.0, -34.75}), {0.9966624256890784977, 0.1318208872877649979}, "scorer_hi_prime");
    near(t, scorer_hi_prime({-0.001, 0.0}), 0.2985407998923297367, "scorer_hi_prime");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const double nan = std::nan("");
    t.expect(scorer_gi(nan) == domain && scorer_gi_prime(nan) == domain && scorer_hi({0.0, nan}) == domain && scorer_hi_prime(nan) == domain, "not finite");
    t.expect(scorer_hi(150.0) == std::unexpected(MathError::overflow) && scorer_hi_prime(150.0) == std::unexpected(MathError::overflow), "the range of double");
    // -1 / (pi z) far away, on the negative axis and at the edge of its sector.
    near(t, scorer_hi(-1e9), 1e-9 / std::numbers::pi, "Hi(-10^9)");
    near(t, scorer_gi(1e9), 1e-9 / std::numbers::pi, "Gi(10^9)");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.scorer")
        .test("Gi", scorer_gi_values)
        .test("Gi'", scorer_gi_prime_values)
        .test("Hi", scorer_hi_values)
        .test("Hi'", scorer_hi_prime_values)
        .test("refusals", refusals)
        .run();
}
