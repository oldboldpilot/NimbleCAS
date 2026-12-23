// Tests for nimblecas.incomplete_gamma. The tables are from mpmath with 60 digits, by other formulas.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.incomplete_gamma;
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
auto gamma(TestContext& t) -> void {
    near(t, lower_incomplete_gamma({0.5, 0.0}, {2.0, 0.0}), 1.691806732945198337, "lower_incomplete_gamma");
    near(t, lower_incomplete_gamma({2.5, -1.0}, {-3.0, 4.0}), {1133.693277706124805, 992.3691080024306786}, "lower_incomplete_gamma");
    near(t, lower_incomplete_gamma({-1.5, 0.0}, {0.125, 0.0}), -9.07935703566180248, "lower_incomplete_gamma");
    near(t, lower_incomplete_gamma({-2.999999999, 0.0}, {40.0, 0.0}), -166666653.0859589196, "lower_incomplete_gamma");
    near(t, lower_incomplete_gamma({12.25, 0.0}, {0.0, 150.0}), {-2.710751429798212321e+24, 1.331503268974074194e+24}, "lower_incomplete_gamma");
    near(t, lower_incomplete_gamma({1.0, 0.0}, {-5.0, 0.0}), -147.4131591025766034, "lower_incomplete_gamma");
    near(t, upper_incomplete_gamma({0.5, 0.0}, {2.0, 0.0}), 0.08064711796031769079, "upper_incomplete_gamma");
    near(t, upper_incomplete_gamma({2.5, -1.0}, {-3.0, 4.0}), {-1132.918515601573722, -993.0767392068102712}, "upper_incomplete_gamma");
    near(t, upper_incomplete_gamma({-1.5, 0.0}, {0.125, 0.0}), 11.44262883686915718, "upper_incomplete_gamma");
    near(t, upper_incomplete_gamma({-2.999999999, 0.0}, {40.0, 0.0}), 1.511649679717813025e-24, "upper_incomplete_gamma");
    near(t, upper_incomplete_gamma({12.25, 0.0}, {0.0, 150.0}), {2.710751429798212395e+24, -1.331503268974074194e+24}, "upper_incomplete_gamma");
    near(t, upper_incomplete_gamma({1.0, 0.0}, {-5.0, 0.0}), 148.4131591025766034, "upper_incomplete_gamma");
    near(t, upper_incomplete_gamma({0.0, 0.0}, {0.5, 0.0}), 0.5597735947761608117, "upper_incomplete_gamma");
    near(t, upper_incomplete_gamma({-2.0, 0.0}, {3.0, -1.0}), {-0.0002260919614209220149, 0.0008456882689149687769}, "upper_incomplete_gamma");
    near(t, upper_incomplete_gamma({-1.0, 0.0}, {-2.0, 0.0}), {1.25970630653656505, 3.141592653589793238}, "upper_incomplete_gamma");
    near(t, incomplete_gamma_star({0.5, 0.0}, {2.0, 0.0}), 0.6749332360396550468, "incomplete_gamma_star");
    near(t, incomplete_gamma_star({2.5, -1.0}, {-3.0, 4.0}), {-2.191394604055729709, -1.75208512575289813}, "incomplete_gamma_star");
    near(t, incomplete_gamma_star({-1.5, 0.0}, {0.125, 0.0}), -0.1697877843930802218, "incomplete_gamma_star");
    near(t, incomplete_gamma_star({-2.999999999, 0.0}, {40.0, 0.0}), 63999.99976391169584, "incomplete_gamma_star");
    near(t, incomplete_gamma_star({12.25, 0.0}, {0.0, 150.0}), {-5.960188062254161515e-11, 6.774787158908275502e-11}, "incomplete_gamma_star");
    near(t, incomplete_gamma_star({1.0, 0.0}, {-5.0, 0.0}), 29.48263182051532068, "incomplete_gamma_star");
    near(t, incomplete_gamma_star({-2.0, 0.0}, {3.0, -1.0}), {8.0, -6.0}, "incomplete_gamma_star");
}
auto beta(TestContext& t) -> void {
    near(t, incomplete_beta({0.5, 0.0}, {2.5, 0.0}, {0.25, 0.0}), 0.8798383713274708936, "incomplete_beta");
    near(t, incomplete_beta({1.5, 1.0}, {-2.0, 0.0}, {0.75, 0.0}), {4.857392578571298342, -2.581578451884932995}, "incomplete_beta");
    near(t, incomplete_beta({-0.5, 0.0}, {0.5, 0.0}, {-3.0, 1.0}), {-0.08764109812787312305, 2.282034391082014234}, "incomplete_beta");
    near(t, incomplete_beta({20.0, 0.0}, {30.0, 0.0}, {0.4375, 0.0}), 1.255221631879440282e-15, "incomplete_beta");
    near(t, incomplete_beta({0.25, 0.0}, {0.75, 0.0}, {0.99, 0.0}), 4.400582950092247373, "incomplete_beta");
}
auto exponential(TestContext& t) -> void {
    near(t, generalized_exponential_integral({1.5, 0.0}, {0.75, 0.0}), 0.2672764104875146542, "generalized_exponential_integral");
    near(t, generalized_exponential_integral({2.0, 0.0}, {3.0, -1.0}), {0.003545758238146622401, 0.009732005282886867493}, "generalized_exponential_integral");
    near(t, generalized_exponential_integral({-2.5, 2.0}, {-6.0, 0.0}), {-42.85944457458371247, -10.34848965551133933}, "generalized_exponential_integral");
    near(t, generalized_exponential_integral({40.0, 0.0}, {0.001, 0.0}), 0.02561472336043703093, "generalized_exponential_integral");
    near(t, generalized_exponential_integral({1.0, 0.0}, {0.0, 100.0}), {0.005148825142610492144, -0.008570859905840325879}, "generalized_exponential_integral");
    near(t, entire_exponential_integral({0.5, 0.0}), 0.4438420791177483629, "entire_exponential_integral");
    near(t, entire_exponential_integral({-20.0, 3.0}), {24171590.80302432254, 7456215.51873206575}, "entire_exponential_integral");
    near(t, entire_exponential_integral({45.0, 0.0}), 4.383878154671852618, "entire_exponential_integral");
    near(t, entire_exponential_integral({0.0, 0.001}), {2.499999895833335752e-7, 0.0009999999444444461319}, "entire_exponential_integral");
}
auto sine_cosine(TestContext& t) -> void {
    near(t, sine_integral_tail({0.5, 0.0}, {2.0, 0.0}), {-0.157538845385892011, 0.0}, "sine_integral_tail");
    near(t, sine_integral_tail({1.5, -1.0}, {-3.0, 4.0}), {-542.5395397241243567, 187.9546636621079255}, "sine_integral_tail");
    near(t, sine_integral_tail({-0.5, 0.0}, {0.125, -3.0}), {-1.056310999195319579, 3.222489461015464617}, "sine_integral_tail");
    near(t, sine_integral_tail({0.25, 0.0}, {-40.0, 0.0}), {2.397550448024481363, 1.010089603929243379}, "sine_integral_tail");
    near(t, sine_integral_tail({3.0, 0.0}, {50.0, -1.0}), {3730.004208289247977, -806.2419208564088053}, "sine_integral_tail");
    near(t, sine_integral_tail({0.0, 0.0}, {-2.0, 0.0}), {3.176209303597591468, 0.0}, "sine_integral_tail");
    near(t, cosine_integral_tail({0.5, 0.0}, {2.0, 0.0}), {-0.634934896379013901, 0.0}, "cosine_integral_tail");
    near(t, cosine_integral_tail({1.5, -1.0}, {-3.0, 4.0}), {187.7645802142080581, 542.2307293583359398}, "cosine_integral_tail");
    near(t, cosine_integral_tail({-0.5, 0.0}, {0.125, -3.0}), {-3.21693553496394313, -1.052440232013504539}, "cosine_integral_tail");
    near(t, cosine_integral_tail({0.25, 0.0}, {-40.0, 0.0}), {0.9474302031454725091, -2.402196583930873423}, "cosine_integral_tail");
    near(t, cosine_integral_tail({3.0, 0.0}, {50.0, -1.0}), {976.0668630164982982, 2824.996792916433648}, "cosine_integral_tail");
    near(t, cosine_integral_tail({0.0, 0.0}, {-2.0, 0.0}), {-0.4229808287748649957, -3.141592653589793238}, "cosine_integral_tail");
    near(t, generalized_sine_integral({0.5, 0.0}, {2.0, 0.0}), 1.410852982701392262, "generalized_sine_integral");
    near(t, generalized_sine_integral({1.5, -1.0}, {-3.0, 4.0}), {543.7038388565516678, -187.1749823562382571}, "generalized_sine_integral");
    near(t, generalized_sine_integral({-0.5, 0.0}, {0.125, -3.0}), {3.562939273826320082, -3.222489461015464617}, "generalized_sine_integral");
    near(t, generalized_sine_integral({0.25, 0.0}, {-40.0, 0.0}), {-1.010089603929243379, -1.010089603929243379}, "generalized_sine_integral");
    near(t, generalized_sine_integral({3.0, 0.0}, {50.0, -1.0}), {-3732.004208289247977, 806.2419208564088053}, "generalized_sine_integral");
    near(t, generalized_sine_integral({0.0, 0.0}, {-2.0, 0.0}), -1.605412976802694849, "generalized_sine_integral");
    near(t, generalized_sine_integral({-2.0, 0.0}, {1.5, 0.0}), -0.9075863853873062393, "generalized_sine_integral");
    near(t, generalized_sine_integral({-2.0, 0.0}, {-0.0, -35.0}), {0.0, 20293804883.05065458}, "generalized_sine_integral");
    near(t, generalized_cosine_integral({0.5, 0.0}, {2.0, 0.0}), 1.888249033694514152, "generalized_cosine_integral");
    near(t, generalized_cosine_integral({1.5, -1.0}, {-3.0, 4.0}), {-188.6417952161970115, -541.1380312075279771}, "generalized_cosine_integral");
    near(t, generalized_cosine_integral({-0.5, 0.0}, {0.125, -3.0}), {0.7103072603329426275, 1.052440232013504539}, "generalized_cosine_integral");
    near(t, generalized_cosine_integral({0.25, 0.0}, {-40.0, 0.0}), {2.402196583930873423, 2.402196583930873423}, "generalized_cosine_integral");
    near(t, generalized_cosine_integral({3.0, 0.0}, {50.0, -1.0}), {-976.0668630164982982, -2824.996792916433648}, "generalized_cosine_integral");
    near(t, generalized_cosine_integral({-1.0, 0.0}, {1.5, 0.0}), -1.371841665617254954, "generalized_cosine_integral");
    near(t, generalized_cosine_integral({-3.0, 0.0}, {31.0, 2.0}), {0.2617982208003160667, 3.740998439524569183e-6}, "generalized_cosine_integral");
}
auto auxiliary(TestContext& t) -> void {
    near(t, entire_cosine_integral({0.5, 0.0}), 0.06185256314820045253, "entire_cosine_integral");
    near(t, entire_cosine_integral({-20.0, 3.0}), {3.110103344450724341, 0.007633494263614888075}, "entire_cosine_integral");
    near(t, entire_cosine_integral({60.0, 0.0}), 4.676373470501076761, "entire_cosine_integral");
    near(t, entire_cosine_integral({-45.0, -20.0}), {-4906011.533291945141, -760905.6751083823624}, "entire_cosine_integral");
    near(t, shifted_sine_integral({0.5, 0.0}), -1.07768890875182993, "shifted_sine_integral");
    near(t, shifted_sine_integral({-20.0, 3.0}), {-2.983660438792171205, 0.4719825978925607584}, "shifted_sine_integral");
    near(t, shifted_sine_integral({60.0, 0.0}), 0.0159492894650507931, "shifted_sine_integral");
    near(t, shifted_sine_integral({-60.0, 0.0}), -3.157541943054844032, "shifted_sine_integral");
    near(t, sine_integral_f({0.5, 0.0}), {0.8605267657261585623, 0.0}, "sine_integral_f");
    near(t, sine_integral_f({100.0, 0.0}), {0.009998002392839961825, 0.0}, "sine_integral_f");
    near(t, sine_integral_f({-3.0, 2.0}), {-0.6473336692801555641, -0.1847609170951894693}, "sine_integral_f");
    near(t, sine_integral_f({-3.0, -2.0}), {-0.6473336692801555641, 0.1847609170951894693}, "sine_integral_f");
    near(t, sine_integral_f({-0.0, -2.0}), {0.2125841657938181642, 0.5159056633391479329}, "sine_integral_f");
    near(t, sine_integral_f({-7.0, 0.0}), {2.230462788378830119, -2.063984272041893273}, "sine_integral_f");
    near(t, sine_integral_g({0.5, 0.0}), {0.6726917928685491116, 0.0}, "sine_integral_g");
    near(t, sine_integral_g({100.0, 0.0}), {9.994011949958949317e-5, 0.0}, "sine_integral_g");
    near(t, sine_integral_g({-3.0, 2.0}), {-0.02433955662376170027, 0.4728275847013417861}, "sine_integral_g");
    near(t, sine_integral_g({-3.0, -2.0}), {-0.02433955662376170027, -0.4728275847013417861}, "sine_integral_g");
    near(t, sine_integral_g({-0.0, -2.0}), {-0.1545770464509253482, 0.2125841657938181642}, "sine_integral_g");
    near(t, sine_integral_g({-7.0, 0.0}), {-2.045463361468874602, -2.368453783769709643}, "sine_integral_g");
}

auto special_values(TestContext& t) -> void {
    const Complex e = std::numbers::e;
    near(t, lower_incomplete_gamma(1.0, 1.0), 1.0 - 1.0 / e, "1 - exp(-1)");
    near(t, upper_incomplete_gamma(1.0, -1.0), e, "Gamma(1, z) = exp(-z)");
    near(t, upper_incomplete_gamma(0.5, 0.0), std::sqrt(std::numbers::pi), "Gamma(a, 0)");
    t.expect(incomplete_gamma_star(-2.0, 3.0) == Complex{9.0} && incomplete_gamma_star(0.0, 7.0) == Complex{1.0}, "gamma*(-n, z) = z^n");
    t.expect(incomplete_beta(1.0, 1.0, 0.375) == Complex{0.375} && incomplete_beta(2.0, 1.0, 1.0) == Complex{0.5} && lower_incomplete_gamma(2.0, 0.0) == Complex{}, "B");
    t.expect(generalized_exponential_integral(3.0, 0.0) == Complex{0.5} && entire_exponential_integral(0.0) == Complex{} && entire_cosine_integral(0.0) == Complex{}, "at 0");
    near(t, generalized_exponential_integral(0.0, 2.0), 0.5 * std::exp(-2.0), "E_0");
    near(t, shifted_sine_integral(0.0), -0.5 * std::numbers::pi, "si(0)");
    // The cut: E_1(-x + i 0) = -Ei(x) - i pi.
    near(t, upper_incomplete_gamma(0.0, {-1.0, 0.0}), {-1.895117816355936755, -std::numbers::pi}, "the cut, from above");
    near(t, upper_incomplete_gamma(0.0, {-1.0, -1e-300}), {-1.895117816355936755, std::numbers::pi}, "below the cut");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const double nan = std::nan("");
    t.expect(lower_incomplete_gamma(-1.0, 1.0) == domain && lower_incomplete_gamma(nan, 1.0) == domain && upper_incomplete_gamma(0.0, 0.0) == domain, "gamma");
    t.expect(incomplete_beta(-1.0, 1.0, 0.5) == domain && incomplete_beta(1.0, -1.0, 1.0) == domain && generalized_exponential_integral(1.0, 0.0) == domain, "B and E");
    t.expect(generalized_sine_integral(-3.0, 1.0) == domain && generalized_sine_integral(-3.0, 40.0) == domain && generalized_cosine_integral(0.0, 40.0) == domain &&
                 generalized_cosine_integral(-2.0, 1.0) == domain,
             "the poles of Si and Ci");
    t.expect(sine_integral_f(0.0) == domain && sine_integral_g(0.0) == domain && cosine_integral_tail(0.0, 0.0) == domain && shifted_sine_integral({0.0, nan}) == domain, "at 0");
    t.expect(upper_incomplete_gamma(1.0, -1000.0) == std::unexpected(MathError::overflow) && upper_incomplete_gamma(1.0, 1000.0) == Complex{}, "the range of double");
    t.expect(lower_incomplete_gamma(1e8, 1e8) == std::unexpected(MathError::not_implemented), "large parameters");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.incomplete_gamma")
        .test("gamma", gamma)
        .test("beta", beta)
        .test("exponential integrals", exponential)
        .test("sine and cosine integrals", sine_cosine)
        .test("auxiliary functions", auxiliary)
        .test("special values", special_values)
        .test("refusals", refusals)
        .run();
}
