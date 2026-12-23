// Tests for nimblecas.q_functions. Reference values: the defining products and sums in mpmath 1.3 with
// 40 digits or more, and closed forms.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.q_functions;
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
auto products(TestContext& t) -> void {
    near(t, q_pochhammer({0.75, -0.5}, {0.5, 0.25}, 5), {0.1148815928027033806, 0.1424058545380830765}, "q_pochhammer");
    near(t, q_pochhammer({0.75, -0.5}, {0.5, 0.25}, -4), {-0.001482903636894860436, 0.003906161707380372454}, "q_pochhammer");
    near(t, q_pochhammer({0.75, -0.5}, {1.5, 0.0}, 9), {60438.52131059363432, 65723.78395582169342}, "q_pochhammer");
    near(t, q_pochhammer({-1.0, 0.0}, {0.0, 0.0}, 9), 2.0, "q_pochhammer");
    near(t, q_pochhammer_infinite({0.75, -0.5}, {0.5, 0.25}), {0.1313638284959642464, 0.141163918406294483}, "q_pochhammer_infinite");
    near(t, q_pochhammer_infinite({5.0, 3.0}, {-0.9, 0.0}), {1838634.845170606095, 554152.9952766219169}, "q_pochhammer_infinite");
    near(t, q_pochhammer_infinite({0.5, 0.0}, {0.9921875, 0.0}), 4.06654730356322405e-33, "q_pochhammer_infinite");
    near(t, q_gamma({0.5, 0.0}, 0.5), 1.572032725786323883, "q_gamma");
    near(t, q_gamma({-2.5, 1.0}, 0.75), {0.004963928020411790692, -0.03257283861185570287}, "q_gamma");
    near(t, q_gamma({7.0, 0.0}, 0.0625), {1.375088735230910312, 0.0}, "q_gamma");
    near(t, q_gamma({-0.999999, 0.0}, 0.875), -819096.2622371165607, "q_gamma");
    // q near 1, by the formula of Euler and Maclaurin with the dilogarithm.
    near(t, q_gamma(0.5, 0.99993896484375), 1.772433566415533674, "q_gamma");
    near(t, q_gamma({-2.5, 1.0}, 0.9999923706054688), {-0.04173413376444616057, -0.08636731436381499692}, "q_gamma");
    near(t, q_gamma(7.0, 0.999999999), 719.9999946000001728, "q_gamma");
    near(t, q_gamma({100.0, 40.0}, 0.99997), {-3.224976157555851649e+152, 1.279685368770594019e+152}, "q_gamma");
    near(t, q_gamma(-0.999999, 0.99995), -999925.4238294538346, "q_gamma");
    near(t, q_beta(2.0, 1.0, 0.9999990234375), 1.0 / 1.9999990234375, "B(2, 1) = 1 / (1 + q)");
    // 17.3.7 with 80 digits.
    near(t, q_bernoulli(3, {0.5, 1.0}, 0.5), {-2.693403801428284456, -0.4941347693084388982}, "q_bernoulli");
    near(t, q_bernoulli(10, 0.25, 1.5), -0.002959263699052772326, "q_bernoulli");
    near(t, q_bernoulli(6, {2.0, -1.0}, 0.9999999), {-21.97619686547436042, 20.99999078095097128}, "q_bernoulli");
    near(t, q_bernoulli(5, 0.75, 0.9), 0.0303490221381457418, "q_bernoulli");
    near(t, q_bernoulli(6, {2.0, -1.0}, 1.0), Complex{-22.0 + 1.0 / 42.0, 21.0}, "B_6(2 - i)");
    near(t, q_beta({0.5, 0.0}, {1.25, 0.0}, 0.5), 1.551326451301129739, "q_beta");
    near(t, q_beta({-0.5, 1.0}, {2.5, -3.0}, 0.9), {-0.1102051460920847507, 0.304170607462579044}, "q_beta");
    near(t, small_q_exponential({1.5, 0.5}, {0.625, 0.0}), {4.101007599059764512, 4.315733426211005995}, "small_q_exponential");
    near(t, big_q_exponential({1.5, 0.5}, {0.625, 0.0}), {3.45072881453960463, 1.372810771758569551}, "big_q_exponential");
    near(t, small_q_sine({1.5, 0.5}, {0.625, 0.0}), {0.8722505767498051429, -0.08201691139120697448}, "small_q_sine");
    near(t, small_q_cosine({1.5, 0.5}, {0.625, 0.0}), {0.05443232330582250929, -0.3721313837352779775}, "small_q_cosine");
    near(t, big_q_sine({1.5, 0.5}, {0.625, 0.0}), {1.332105785275320811, 0.2627733309602309022}, "big_q_sine");
    near(t, big_q_cosine({1.5, 0.5}, {0.625, 0.0}), {0.2449681769450041483, -0.5288886992842428866}, "big_q_cosine");
}
auto series(TestContext& t) -> void {
    near(t, basic_hypergeometric(std::vector<Complex>{{0.5, 0.0}, {0.25, 0.5}}, std::vector<Complex>{{-0.75, 0.0}}, {0.5, 0.0}, {0.75, 0.0}), {1.636221292811935436, -0.7094252126256933699}, "basic_hypergeometric");
    near(t, basic_hypergeometric(std::vector<Complex>{}, std::vector<Complex>{{0.3, 0.1}}, {0.75, 0.0}, {-2.0, 1.0}), {-0.1292843949291142333, 1.64079120496104308}, "basic_hypergeometric");
    near(t, basic_hypergeometric(std::vector<Complex>{{0.5, 0.0}}, std::vector<Complex>{{0.25, 0.0}}, {0.875, 0.0}, {4.0, 0.0}), 2.054811661118401075e-5, "basic_hypergeometric");
    near(t, basic_hypergeometric(std::vector<Complex>{{0.5, 0.0}, {0.25, 0.5}}, std::vector<Complex>{{-0.75, 0.0}}, {0.625, 0.0}, {2.5, -1.0}), {-0.1481007826400169882, -0.6554856452258671068}, "basic_hypergeometric");
    near(t, basic_hypergeometric(std::vector<Complex>{{0.5, 0.0}, {0.25, 0.0}, {2.0, 0.0}}, std::vector<Complex>{{-0.75, 0.0}, {0.3, 0.0}}, {2.0, 1.0}, {0.125, 0.0}), {1.018576927870233714, -0.01921272852043153618}, "basic_hypergeometric");
    near(t, terminating_basic_hypergeometric(6, std::vector<Complex>{{0.5, 0.0}, {0.0, 0.25}}, std::vector<Complex>{{-0.75, 0.0}}, {0.3, 0.2}, {0.7, 0.0}), {-227087502899074.0899, -8529871810434.929411}, "terminating_basic_hypergeometric");
    near(t, bilateral_basic_hypergeometric(std::vector<Complex>{{1.5, 0.0}, {-0.0, -0.5}}, std::vector<Complex>{{0.25, 0.0}, {0.5, 0.0}}, {0.5, 0.0}, {0.75, 0.25}), {0.5453983623979783537, -1.477570358788198757}, "bilateral_basic_hypergeometric");
    near(t, bilateral_basic_hypergeometric(std::vector<Complex>{{0.75, 0.0}}, std::vector<Complex>{{0.25, 0.0}, {0.0, 0.0}}, {0.625, 0.0}, {1.5, 0.0}), 2.071988714432357428, "bilateral_basic_hypergeometric");
}
auto appell(TestContext& t) -> void {
    near(t, q_appell_1({0.5, 0.0}, {0.75, -0.5}, {-0.25, 0.0}, {0.3, 0.1}, {0.625, 0.0}, {0.5, 0.0}, {0.25, -0.5}), {2.028968162036880544, -1.56980804354786196}, "q_appell_1");
    near(t, q_appell_2({0.5, 0.0}, {0.75, -0.5}, {-0.25, 0.0}, {0.3, 0.1}, {-0.5, 0.0}, {0.625, 0.0}, {0.5, 0.0}, {0.25, -0.5}), {1.823670102272617288, -0.00469702733431285602}, "q_appell_2");
    near(t, q_appell_3({0.5, 0.0}, {1.5, 0.0}, {0.75, -0.5}, {-0.25, 0.0}, {0.3, 0.1}, {0.625, 0.0}, {0.5, 0.0}, {0.25, -0.5}), {-0.5493051555230078877, 1.608380054406324504}, "q_appell_3");
    near(t, q_appell_4({0.5, 0.0}, {0.75, -0.5}, {0.3, 0.1}, {-0.5, 0.0}, {0.625, 0.0}, {0.5, 0.0}, {0.25, -0.5}), {1.854894174580210641, 1.039264832102588541}, "q_appell_4");
    // |x| and |y| near 1, by the double sums with 26 digits.
    near(t, q_appell_2(0.5, {0.75, -0.5}, -0.25, {0.3, 0.1}, -0.5, 0.625, 0.95, 0.9), {-360.0830942300670427, 281.8105758035322582}, "q_appell_2");
    near(t, q_appell_2(3.5, {0.75, -0.5}, -0.25, {0.3, 0.1}, -0.5, 0.625, 0.5, 0.97), {-2.365824713838445593, -10.09622806658292625}, "q_appell_2, a > 1");
    near(t, q_appell_2(30.0, 0.7, 0.2, 0.3, 0.4, 0.9, 0.95, 0.9), 4.526453855515182898e+21, "q_appell_2, a = 30");
    near(t, q_appell_3(0.5, 1.5, {0.75, -0.5}, -0.25, {0.3, 0.1}, 0.625, 0.95, -0.9), {-19.44493687922456291, 19.92519853137956959}, "q_appell_3");
    near(t, q_appell_3(0.5, 1.5, {0.75, -0.5}, -0.25, {4.5, 0.1}, 0.8, 0.95, 0.95), {3846.477673982116388, 3434.019666198542163}, "q_appell_3, c > 1");
    near(t, q_appell_4(0.5, {0.75, -0.5}, {0.3, 0.1}, -0.5, 0.625, {0.0, 0.93}, 0.9), {0.5371124222502482167, -0.11256074968691144}, "q_appell_4");
    near(t, q_appell_4(2.5, {0.75, -0.5}, {0.3, 0.1}, -0.5, 0.9, 0.93, 0.9), {-0.09009688976713632746, -0.7935791274766914706}, "q_appell_4, a > 1");
    // q = 0: 1 + (1 - a) (r X + s Y + r s X Y) with X = 9, Y = 3, r = 5 / 7 and s = 5 / 6.
    near(t, q_appell_2(0.5, 0.5, 0.5, 0.3, 0.4, 0.0, 0.9, 0.75), 1.0 + 0.5 * (45.0 / 7.0 + 2.5 + 45.0 / 7.0 * 2.5), "q = 0", 1e-15);
}

auto special_values(TestContext& t) -> void {
    // Vandermonde's sum (c/b; q)_n b^n / (c; q)_n for b = c.
    const std::vector<Complex> same{{1.0806046117362795, -1.682941969615793}};
    const Complex base{-0.8520722535381227, -0.049823948942433374};
    t.expect(terminating_basic_hypergeometric(1, same, same, base, base) == Complex{}, "a sum that is 0");
    const std::vector<Complex> none;
    // (q; q)_inf at q = exp(-pi): Gamma(1/4) pi^(-3/4) exp(pi / 24) 2^(-7/8) (from eta(i/2)).
    const double q = std::exp(-std::numbers::pi);
    near(t, q_pochhammer_infinite(q, q), std::tgamma(0.25) * std::pow(std::numbers::pi, -0.75) * std::exp(std::numbers::pi / 24.0) * std::exp2(-0.875), "Euler's function", 1e-14);
    // Gamma_q(4) = [1][2][3], Gamma_q -> Gamma.
    near(t, q_gamma(4.0, 0.5), 1.5 * 1.75, "Gamma_q(4)");
    near(t, q_gamma(0.5, 1.0 - std::exp2(-16)), std::sqrt(std::numbers::pi), "q near 1", 1e-4);
    // 1 phi 0 (a; q, z) with a = q^2: 1 / ((1 - z)(1 - qz)), also outside the unit circle.
    near(t, basic_hypergeometric(std::vector<Complex>{0.25}, none, 0.5, 3.0), 1.0 / ((1.0 - 3.0) * (1.0 - 1.5)), "the continuation");
    // At q = 0: 1 + (1-a)/(1-c) z / (1-z).
    near(t, basic_hypergeometric(std::vector<Complex>{0.5, 0.0}, std::vector<Complex>{-1.0}, 0.0, 0.5), 1.25, "q = 0");
    // A series that ends: (1 - a)(1 - b) = 0.
    near(t, basic_hypergeometric(std::vector<Complex>{1.0, 3.0, 5.0}, none, 0.5, 7.0), 1.0, "a = 1");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto open = std::unexpected(MathError::not_implemented);
    const std::vector<Complex> none;
    const std::vector<Complex> half{0.5};
    const double nan = std::nan("");
    t.expect(q_pochhammer(nan, 0.5, 2) == domain && q_pochhammer(0.5, 0.5, -1) == domain && q_pochhammer(0.5, 0.0, -1) == domain, "q_pochhammer");
    t.expect(q_pochhammer(2.0, 3.0, 1000) == std::unexpected(MathError::overflow) && q_pochhammer(2.0, 1.0 / 3.0, -1000) == Complex{}, "the range of double");
    t.expect(q_pochhammer_infinite(0.5, 1.0) == domain && q_pochhammer_infinite(5.0, 1.0 - 1e-9) == open, "q_pochhammer_infinite");
    // At q = 0 e_q(x) = 1 / (1 - x), so that sin_q has a pole at x = +-i.
    t.expect(small_q_sine({0.0, 1.0}, 0.0) == domain && small_q_cosine({0.0, -1.0}, 0.0) == domain && big_q_cosine({0.0, 1.0}, 0.0) == Complex{1.0}, "the poles at q = 0");
    t.expect(q_gamma(-2.0, 1.0 - 1e-9) == domain && q_beta(-1.0, 0.5, 1.0 - 1e-9) == domain && q_bernoulli(-1, 0.5, 0.5) == domain && q_bernoulli(2, 0.5, 0.0) == domain && q_bernoulli(1001, 0.5, 0.5) == open, "q near 1, and q_bernoulli");
    t.expect(q_gamma(-2.0, 0.5) == domain && q_gamma(1.0, 1.0) == domain && q_gamma(1e5, 1.0 - 5e-5) == open && q_beta(0.0, 1.0, 0.5) == domain, "gamma");
    t.expect(q_beta(0.5, -1.5, 0.5) == Complex{}, "a zero of beta");
    // A pole of e_q at x = 1 / (1 - q).
    t.expect(small_q_exponential(2.0, 0.5) == domain && big_q_exponential(-2.0, 0.5) == Complex{} && big_q_sine(1.0, 1.0) == domain, "the exponentials");
    t.expect(basic_hypergeometric(half, none, 0.5, 2.0) == domain && basic_hypergeometric(half, std::vector<Complex>{4.0}, 0.5, 0.5) == domain, "poles");
    t.expect(basic_hypergeometric(half, none, -1.0, 0.5) == open && basic_hypergeometric(std::vector<Complex>{0.3, 0.3}, none, 0.5, 0.1) == open &&
                 basic_hypergeometric(std::vector<Complex>{0.0}, none, 2.0, 0.1) == open,
             "series without a sum");
    t.expect(terminating_basic_hypergeometric(-1, none, none, 0.5, 1.0) == domain && terminating_basic_hypergeometric(2, none, none, 0.0, 1.0) == domain, "terminating");
    t.expect(bilateral_basic_hypergeometric(half, std::vector<Complex>{0.25}, 0.5, 0.4) == open && bilateral_basic_hypergeometric(half, std::vector<Complex>{0.25}, 0.5, 0.0) == domain &&
                 bilateral_basic_hypergeometric(half, none, 0.5, 0.5) == open,
             "the bilateral series");
    t.expect(q_appell_1(0.5, 0.5, 0.5, 0.25, 0.5, 1.0, 0.5) == domain && q_appell_2(0.5, 0.5, 0.5, 0.3, 0.3, 0.999, 0.9, 0.9) == open &&
                 q_appell_4(0.3, 0.3, 4.0, 0.3, 0.5, 0.1, 0.1) == domain && q_appell_3(nan, 0.5, 0.5, 0.5, 0.25, 0.5, 0.5, 0.5) == domain,
             "Appell");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.q_functions")
        .test("products", products)
        .test("series", series)
        .test("Appell", appell)
        .test("special values", special_values)
        .test("refusals", refusals)
        .run();
}
