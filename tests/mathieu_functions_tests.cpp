// Tests for nimblecas.mathieu_functions. The tables are from a separate program in mpmath with 50
// digits, which has the radial functions from the series 28.23 and the second solutions from the
// differential equation.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.mathieu_functions;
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
    near(t, mathieu_lambda(0.5, 1.0), -0.3072853506319686691, "mathieu_lambda");
    near(t, mathieu_lambda(0.5, 30.0), -49.30169026152159229, "mathieu_lambda");
    near(t, mathieu_lambda(-3.7, -4.0), 14.35257216942301497, "mathieu_lambda");
    near(t, mathieu_lambda(2.0, 1.0), 4.371300982735085661, "mathieu_lambda");
    near(t, mathieu_lambda(-2.0, 1.0), 3.917024772998471187, "mathieu_lambda");
    near(t, mathieu_lambda(1.0009765625, 1.0), 1.859111031566072638, "mathieu_lambda");
}
auto of_real_order(TestContext& t) -> void {
    near(t, mathieu_me(0.5, 1.0, {0.75, 0.0}), {0.7045058779484068524, 0.5189423973861033373}, "mathieu_me");
    near(t, mathieu_me(-1.25, -5.0, {1.0, -0.5}), {1.015716917508045943, -0.3833684311528392533}, "mathieu_me");
    near(t, mathieu_me(6.75, 20.0, {0.0, 2.0}), {0.222277577069869815, 0.0}, "mathieu_me");
    near(t, mathieu_me(3.0, 2.0, {0.5, 0.0}), 0.5937755242642346141, "mathieu_me");
    near(t, mathieu_me(-2.0, 2.0, {0.5, 0.0}), {0.0, -0.9686823596241000657}, "mathieu_me");
    near(t, mathieu_ce_of_order(0.5, 1.0, {0.75, 0.0}), 0.7045058779484068524, "mathieu_ce_of_order");
    near(t, mathieu_ce_of_order(-1.25, -5.0, {1.0, -0.5}), {-0.0319416350859662392, 0.01699552198630644125}, "mathieu_ce_of_order");
    near(t, mathieu_ce_of_order(6.75, 20.0, {0.0, 2.0}), {-0.8530740948363869453, 0.0}, "mathieu_ce_of_order");
    near(t, mathieu_ce_of_order(3.0, 2.0, {0.5, 0.0}), 0.4198626997098376855, "mathieu_ce_of_order");
    near(t, mathieu_ce_of_order(-2.0, 2.0, {0.5, 0.0}), 0.8597104670960106331, "mathieu_ce_of_order");
    near(t, mathieu_se_of_order(0.5, 1.0, {0.75, 0.0}), 0.5189423973861033373, "mathieu_se_of_order");
    near(t, mathieu_se_of_order(-1.25, -5.0, {1.0, -0.5}), {-0.4003639531391456945, -1.047658552594012182}, "mathieu_se_of_order");
    near(t, mathieu_se_of_order(6.75, 20.0, {0.0, 2.0}), {0.0, -1.07535167190625676}, "mathieu_se_of_order");
    near(t, mathieu_se_of_order(3.0, 2.0, {0.5, 0.0}), 0.98722386868344816, "mathieu_se_of_order");
    near(t, mathieu_se_of_order(-2.0, 2.0, {0.5, 0.0}), -0.6849618653059870636, "mathieu_se_of_order");
}
auto second_solutions(TestContext& t) -> void {
    near(t, mathieu_fe(0, 1.0, {0.75, 0.0}), 2.65982573430304285, "mathieu_fe");
    near(t, mathieu_fe(1, -2.0, {0.5, 1.0}), {0.3251932497678694128, 0.03695228735011611384}, "mathieu_fe");
    near(t, mathieu_fe(2, 3.0, {2.0, 0.0}), -1.000876341391075795, "mathieu_fe");
    near(t, mathieu_fe(5, 0.5, {-1.0, 0.0}), 0.966908857832739188, "mathieu_fe");
    near(t, mathieu_ge(1, -2.0, {0.5, 1.0}), {-1.065254217583127374, -4.835196713163924828}, "mathieu_ge");
    near(t, mathieu_ge(2, 3.0, {2.0, 0.0}), -1.242710250214891243, "mathieu_ge");
    near(t, mathieu_ge(5, 0.5, {-1.0, 0.0}), 0.2370241736609290519, "mathieu_ge");
}
auto modified(TestContext& t) -> void {
    near(t, mathieu_modified_ce(0.5, 1.0, {0.75, 0.0}), {0.1498450364295493293, 0.0}, "mathieu_modified_ce");
    near(t, mathieu_modified_ce(3.0, 2.0, {0.5, -1.0}), {-2.152261701089895894, -1.185896119168952896}, "mathieu_modified_ce");
    near(t, mathieu_modified_se(0.5, 1.0, {0.75, 0.0}), {0.328586516731985935, 0.0}, "mathieu_modified_se");
    near(t, mathieu_modified_se(3.0, 2.0, {0.5, -1.0}), {-2.125727925174095568, -1.295964009716867953}, "mathieu_modified_se");
    near(t, mathieu_modified_me(0.5, 1.0, {0.75, 0.0}), {0.4784315531615352643, 0.0}, "mathieu_modified_me");
    near(t, mathieu_modified_me(3.0, 2.0, {0.5, -1.0}), {-3.043757687457519139, -1.677110375294353325}, "mathieu_modified_me");
    near(t, mathieu_modified_fe(1, -2.0, {0.5, 0.25}), {0.1164165213983815197, 0.08075672181339539754}, "mathieu_modified_fe");
    near(t, mathieu_modified_fe(2, 3.0, {0.75, 0.0}), {1.321863547962616024, 0.0}, "mathieu_modified_fe");
    near(t, mathieu_modified_ge(1, -2.0, {0.5, 0.25}), {1.212080265221684977, 0.8397036981610324811}, "mathieu_modified_ge");
    near(t, mathieu_modified_ge(2, 3.0, {0.75, 0.0}), {0.106915969222322272, 0.0}, "mathieu_modified_ge");
}
auto radial(TestContext& t) -> void {
    near(t, mathieu_m(1, 0.5, 1.0, {1.5, 0.0}), -0.3583315583720056574, "mathieu_m");
    near(t, mathieu_m(2, -1.25, 2.0, {1.25, 0.5}), {4.001817407169851372, 0.64028486609791052}, "mathieu_m");
    near(t, mathieu_m(3, 2.75, 0.5, {2.0, 0.0}), {0.4398656156667313659, -0.1983888706886424899}, "mathieu_m");
    near(t, mathieu_m(4, 0.5, 1.0, {1.5, 0.0}), {-0.3583315583720056574, -0.108115807813234371}, "mathieu_m");
    near(t, mathieu_mc(1, 0, 1.0, {1.5, 0.0}), -0.3320689906071880847, "mathieu_mc");
    near(t, mathieu_mc(2, 3, 2.0, {1.25, 0.5}), {3.099714148199976089, -0.03638741326459858316}, "mathieu_mc");
    near(t, mathieu_mc(3, 2, 0.5, {2.0, 0.0}), {0.4291028485257607632, 0.1186980622209700938}, "mathieu_mc");
    near(t, mathieu_ms(1, 1, 1.0, {1.5, 0.0}), -0.1843740407775919242, "mathieu_ms");
    near(t, mathieu_ms(2, 4, 2.0, {1.25, 0.5}), {1.001791618734873294, 2.31484644994334504}, "mathieu_ms");
    near(t, mathieu_ms(4, 2, 0.5, {2.0, 0.0}), {0.4293229796459143162, -0.1168244615522589547}, "mathieu_ms");
}
auto exponential(TestContext& t) -> void {
    near(t, mathieu_ie(0, 1.0, {1.5, 0.0}), {18.19156393576135843, 0.0}, "mathieu_ie");
    near(t, mathieu_ie(1, 0.5, {2.0, 0.0}), {7.706885468984186239, 0.0}, "mathieu_ie");
    near(t, mathieu_ie(2, 2.0, {1.25, 0.5}), {-43.78792345019477906, -9.658589096349402663}, "mathieu_ie");
    near(t, mathieu_ie(3, 1.0, {1.5, 0.0}), {5.764086259279556951, 0.0}, "mathieu_ie");
    near(t, mathieu_io(1, 0.5, {2.0, 0.0}), {7.118018395305289978, 0.0}, "mathieu_io");
    near(t, mathieu_io(2, 2.0, {1.25, 0.5}), {-58.57377078170047001, -3.656728893636537862}, "mathieu_io");
    near(t, mathieu_io(3, 1.0, {1.5, 0.0}), {5.74386971347742395, 0.0}, "mathieu_io");
    near(t, mathieu_ke(0, 1.0, {1.5, 0.0}), {0.006244848340688758474, 0.0}, "mathieu_ke");
    near(t, mathieu_ke(1, 0.5, {2.0, 0.0}), {0.01720223743934783545, 0.0}, "mathieu_ke");
    near(t, mathieu_ke(2, 2.0, {1.25, 0.5}), {-0.001217283704007644355, 0.0009437328926352880677}, "mathieu_ke");
    near(t, mathieu_ke(3, 1.0, {1.5, 0.0}), {0.01602752749055224286, 0.0}, "mathieu_ke");
    near(t, mathieu_ko(1, 0.5, {2.0, 0.0}), {0.01826477738160405755, 0.0}, "mathieu_ko");
    near(t, mathieu_ko(2, 2.0, {1.25, 0.5}), {-0.001035585461895706663, 0.0006173623267965257912}, "mathieu_ko");
    near(t, mathieu_ko(3, 1.0, {1.5, 0.0}), {0.01607517971217670262, 0.0}, "mathieu_ko");
}
auto joining(TestContext& t) -> void {
    near(t, mathieu_joining_ge(0, 1.0), 1.183754619635266555, "mathieu_joining_ge");
    near(t, mathieu_joining_ge(3, 0.5), 150.7924858055674076, "mathieu_joining_ge");
    near(t, mathieu_joining_ge(4, 3.0), 1.911196004504457306, "mathieu_joining_ge");
    near(t, mathieu_joining_go(1, 1.0), 0.8894287145131932363, "mathieu_joining_go");
    near(t, mathieu_joining_go(4, 0.5), 618.0721715861436629, "mathieu_joining_go");
}

auto special_values(TestContext& t) -> void {
    // q = 0: exponentials, 28.12.1 and 28.5.7.
    t.expect(mathieu_lambda(2.5, 0.0) == 6.25 && mathieu_lambda(-3.0, 0.0) == 9.0, "lambda_nu(0) = nu^2");
    near(t, mathieu_me(0.5, 0.0, 1.0), std::polar(1.0, 0.5), "me_nu(z, 0)");
    t.expect(mathieu_fe(0, 0.0, 0.75) == Complex{0.75}, "fe_0(z, 0) = z");
    t.expect(mathieu_fe(7, -1.0, 0.0) == Complex{} && mathieu_modified_fe(2, 1.0, 0.0) == Complex{}, "fe_n is odd");
    near(t, mathieu_ge(2, 0.0, 0.75), std::cos(1.5), "ge_2(z, 0)");
    // The order next to an integer: the limits of ce_nu and lambda_nu are not ce_1 and a_1.
    t.expect(std::abs(mathieu_lambda(1.0 + 1e-9, 1.0).value_or(0.0) - mathieu_lambda(1.0, 1.0).value_or(0.0)) < 1e-6, "lambda_nu from above");
    t.expect(std::abs(mathieu_lambda(1.0 - 1e-9, 1.0).value_or(0.0) - mathieu_lambda(-1.0, 1.0).value_or(0.0)) < 1e-6, "lambda_nu from below");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto missing = std::unexpected(MathError::not_implemented);
    const double nan = std::nan("");
    t.expect(mathieu_lambda(nan, 1.0) == domain && mathieu_me(1.0, nan, 0.0) == domain && mathieu_ce_of_order(1.0, 1.0, nan) == domain && mathieu_se_of_order(0.0, 1.0, 1.0) == domain, "not finite, and se_0");
    t.expect(mathieu_fe(-1, 1.0, 0.0) == domain && mathieu_ge(0, 1.0, 0.0) == domain && mathieu_modified_fe(-1, 1.0, 0.0) == domain && mathieu_modified_ge(0, 1.0, 0.0) == domain, "orders");
    t.expect(mathieu_m(0, 0.5, 1.0, 1.0) == domain && mathieu_mc(5, 0, 1.0, 1.0) == domain && mathieu_ms(1, 0, 1.0, 1.0) == domain && mathieu_mc(1, 0, 0.0, 1.0) == domain && mathieu_m(1, 0.5, -1.0, 1.0) == domain, "radial functions");
    t.expect(mathieu_ie(0, -1.0, 1.0) == domain && mathieu_io(0, 1.0, 1.0) == domain && mathieu_ke(-1, 1.0, 1.0) == domain && mathieu_ko(0, 1.0, 1.0) == domain && mathieu_joining_ge(0, 0.0) == domain && mathieu_joining_go(0, 1.0) == domain, "I, K and joining factors");
    t.expect(mathieu_lambda(301.0, 1.0) == missing && mathieu_lambda(0.5, 1e6) == missing && mathieu_mc(3, 0, 10.0, 4.0) == missing && mathieu_me(0.5, 100.0, {0.0, 4.0}) == missing && mathieu_ke(1, 10.0, 4.0) == missing, "too few bits");
    // a_40 - b_40 is about 10^-400 here.
    t.expect(mathieu_fe(40, 1e-6, 1.0) == missing, "a_n and b_n that cannot be told apart");
    // h^2 is no double, nor is e^800.
    t.expect(mathieu_ms(1, 1, 1e-200, {800.0, 0.0}) == missing, "a product of nothing and infinity");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.mathieu_functions")
        .test("eigenvalues", eigenvalues)
        .test("real order", of_real_order)
        .test("second solutions", second_solutions)
        .test("modified", modified)
        .test("radial", radial)
        .test("I and K", exponential)
        .test("joining factors", joining)
        .test("special values", special_values)
        .test("refusals", refusals)
        .run();
}
