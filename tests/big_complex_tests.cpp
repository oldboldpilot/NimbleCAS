// Tests for nimblecas.big_complex with known answers.
// @author Olumuyiwa Oluwasanmi
//
// The table is from mpmath with 60 digits.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::balls;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr ComplexArithmetic kA{200};

struct Row {
    std::string_view function;
    std::complex<double> z;
    std::string_view re;
    std::string_view im;
};
auto table() -> std::vector<Row> {
    return {
        {"exp", {1.5, -0.75}, "3.2792020065198245429772072279277833184901626995000", "-3.0548929807153677664919015836632796118689280342195"},
        {"log", {1.5, -0.75}, "0.51703688376526925986116066061926638825929096623650", "-0.46364760900080611621425623146121440202853705428612"},
        {"sqrt", {1.5, -0.75}, "1.2603672050487592467748566425243416343868897314382", "-0.29753233700292332452158230442691360953006391866861"},
        {"sin_pi", {1.5, -0.75}, "-5.3227521495199585202790466581251119918926717021403", "0.0"},
        {"cos_pi", {1.5, -0.75}, "0.0", "-5.2279719246778036674880247893201936821866122539512"},
        {"pow", {1.5, -0.75}, "0.46323559284891359989168828371583157030655003395482", "-0.55821900341378137604231008669624599776312622681745"},
        {"exp", {-2.0, 0.125}, "0.13427935232118763424213334601593499102894871737637", "0.016872890355138961717272178990606655387278429627771"},
        {"log", {-2.0, 0.125}, "0.69509650076777397092420079300609802158086201141271", "3.0791738435938358899886642702939977705908955115776"},
        {"sqrt", {-2.0, 0.125}, "0.044172631431547467913179716341248285239265626346684", "1.4149032551265076990329121387316789581930776897248"},
        {"sin_pi", {-2.0, 0.125}, "0.0", "0.40287038191706637710158692268253629625744965623110"},
        {"cos_pi", {-2.0, 0.125}, "1.0781022885728435941336546700482137515003080550011", "0.0"},
        {"pow", {-2.0, 0.125}, "52.058802515489819202051215248106248717082137597503", "41.304532980154086937859694118472247245048444448511"},
        {"exp", {0.25, 3.0}, "-1.2711755279651244728919826080520548666663736208980", "0.18120167715204844653821939466277666139773638841573"},
        {"log", {0.25, 3.0}, "1.1020725100903965820575514398776964863590568653751", "1.4876550949064553893206533769889701445674533590595"},
        {"sqrt", {0.25, 3.0}, "1.2767925917505305352499237851760015879885255655620", "1.1748188466095685405120136807949110575328015702305"},
        {"sin_pi", {0.25, 3.0}, "4381.1091260582448032791142113546705369491962660532", "4381.1090689950686908337926307425844431848705518191"},
        {"cos_pi", {0.25, 3.0}, "4381.1091260582448032791142113546705369491962660532", "-4381.1090689950686908337926307425844431848705518191"},
        {"pow", {0.25, 3.0}, "8.9772298859822589143960286499127817691140853184950", "-6.5973141201444009886722937037192651334202737462688"},
        {"exp", {-0.5, -6.0}, "0.58237271739851484365105394186023163992104195352511", "0.16947406645652864581800473539535369917681389016949"},
        {"log", {-0.5, -6.0}, "1.7952196906503418914747835613358730544345569997354", "-1.6539375586833378491419900062905327396297160403156"},
        {"sqrt", {-0.5, -6.0}, "1.6614447462067686438695768055072558311945674089987", "-1.8056573995910945979743600944976887136431173154873"},
        {"sin_pi", {-0.5, -6.0}, "-76776467.697723350217519185800934010151561995836924", "0.0"},
        {"cos_pi", {-0.5, -6.0}, "0.0", "-76776467.697723343705107049721033281939398679119887"},
        {"pow", {-0.5, -6.0}, "-0.30965196558928141343112397757467260244006169048265", "-0.021897593079615012369675202233377210705988685161981"},
        {"exp", {0.0, 1.0}, "0.54030230586813971740093660744297660373231042061792", "0.84147098480789650665250232163029899962256306079837"},
        {"log", {0.0, 1.0}, "0.0", "1.5707963267948966192313216916397514420985846996876"},
        {"sqrt", {0.0, 1.0}, "0.70710678118654752440084436210484903928483593768847", "0.70710678118654752440084436210484903928483593768847"},
        {"sin_pi", {0.0, 1.0}, "0.0", "11.548739357257748377977334315388409684495189066395"},
        {"cos_pi", {0.0, 1.0}, "11.591953275521520627751752052560137695770917176205", "0.0"},
        {"pow", {0.0, 1.0}, "5.0375599009706542447492531008407314417191178612050", "5.0375599009706542447492531008407314417191178612050"},
        {"exp", {-3.0, 0.0}, "0.049787068367863942979342415650061776631699592188423", "0.0"},
        {"log", {-3.0, 0.0}, "1.0986122886681096913952452369225257046474905578227", "3.1415926535897932384626433832795028841971693993751"},
        {"sqrt", {-3.0, 0.0}, "0.0", "1.7320508075688772935274463415058723669428052538104"},
        {"sin_pi", {-3.0, 0.0}, "0.0", "0.0"},
        {"cos_pi", {-3.0, 0.0}, "-1.0000000000000000000000000000000000000000000000000", "0.0"},
        {"pow", {-3.0, 0.0}, "86.199080795577899134219395537238208123261518745426", "17.251955245424939149928535084966236072117267552180"},
        {"exp", {2.0, 0.0}, "7.3890560989306502272304274605750078131803155705518", "0.0"},
        {"log", {2.0, 0.0}, "0.69314718055994530941723212145817656807550013436026", "0.0"},
        {"sqrt", {2.0, 0.0}, "1.4142135623730950488016887242096980785696718753769", "0.0"},
        {"sin_pi", {2.0, 0.0}, "0.0", "0.0"},
        {"cos_pi", {2.0, 0.0}, "1.0000000000000000000000000000000000000000000000000", "0.0"},
        {"pow", {2.0, 0.0}, "0.91577124457193023409568443814681589670538892984390", "-1.0776655453410292358556209392927587596651345325116"},
    };
}
auto number(std::string_view text) -> Ball {
    // 50 digits.
    return BigFloat::from_string(text, 400).transform([](const BigFloat& v) { return widened(from_bigfloat(v), power_of_two(std::max<std::int64_t>(from_bigfloat(v).top(), 0) - 160)); }).value_or(fails(MathError::syntax_error));
}
auto value(std::string_view f, const ComplexBall& z) -> ComplexBall {
    return f == "exp" ? kA.exp(z) : f == "log" ? kA.log(z) : f == "sqrt" ? kA.sqrt(z) : f == "sin_pi" ? kA.sin_pi(z) : f == "cos_pi" ? kA.cos_pi(z) : kA.pow(z, complex_ball({0.5, -1.25}));
}
// Known to about 180 bits.
auto sharp(const ComplexBall& z) -> bool { return z.exact_zero() || (z.usable() && (z.re.r + z.im.r).top() < upper_bound(z).top() - 170); }
auto about(std::int64_t re, std::int64_t im, std::int64_t e) -> ComplexBall { return widened(complex_ball(re, im), power_of_two(e)); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.big_complex")
        .test("functions",
              [](TestContext& t) {
                  for (const Row& row : table()) {
                      const ComplexBall v = value(row.function, complex_ball(row.z));
                      t.expect(sharp(v) && overlap(v, {number(row.re), number(row.im)}), std::format("{}({}, {})", row.function, row.z.real(), row.z.imag()));
                  }
              })
        .test("exact_results",
              [](TestContext& t) {
                  const auto is = [](const ComplexBall& z, std::int64_t re, std::int64_t im) { return kA.subtract(z, complex_ball(re, im)).exact_zero(); };
                  t.expect(is(kA.multiply(complex_ball(1, 2), complex_ball(3, -4)), 11, 2), "(1 + 2 i)(3 - 4 i)");
                  t.expect(is(kA.divide(complex_ball(11, 2), complex_ball(3, -4)), 1, 2), "and back");
                  t.expect(is(kA.power(complex_ball(1, 1), 8), 16, 0), "(1 + i)^8");
                  t.expect(is(kA.power(complex_ball(0, 1), -3), 0, 1), "i^-3");
                  t.expect(is(kA.root_of_unity(3, 4), 0, -1) && is(kA.root_of_unity(-6, 12), -1, 0) && is(kA.root_of_unity(7, 7), 1, 0), "roots of unity on the axes");
                  t.expect(is(kA.sin_pi(complex_ball(-5)), 0, 0) && is(kA.cos_pi(complex_ball(-5)), -1, 0), "sin(-5 pi) and cos(-5 pi)");
                  t.expect(kA.log(complex_ball(1)).exact_zero(), "log(1)");
              })
        .test("roots_of_unity",
              [](TestContext& t) {
                  t.expect(overlap(kA.root_of_unity(3, 7), {number("-0.90096886790241912623610231950744505116591916213186"), number("0.43388373911755812047576833284835875460999072778746")}), "exp(6 pi i / 7)");
                  t.expect(kA.root_of_unity(1, 0).failure() == MathError::domain_error, "n = 0");
              })
        .test("cut",
              [](TestContext& t) {
                  t.expect(kA.log(about(-2, 0, -50)).im.lost && kA.sqrt(about(-2, 0, -50)).re.lost, "a ball on the cut");
                  t.expect(kA.log(about(0, 0, -50)).re.lost, "a ball about 0");
                  t.expect(kA.argument(about(2, 0, -50)).usable() && kA.argument(about(0, 2, -50)).usable() && kA.argument(about(0, -2, -50)).usable(), "the other axes are no obstacle");
                  // The ball 1/8 +- 1/4 + 2 i holds 3/8 + 2 i, whose argument is below a quarter turn.
                  const ComplexBall wide{widened(from_double(0.125), power_of_two(-2)), whole(2)};
                  t.expect(overlap(real_ball(kA.argument(wide)), real_ball(kA.argument(complex_ball({0.375, 2.0})))) && overlap(real_ball(kA.argument(wide)), real_ball(kA.argument(complex_ball({-0.125, 2.0})))), "near the imaginary axis");
                  t.expect(!overlap(real_ball(kA.argument(wide)), real_ball(kA.argument(complex_ball({-0.5, 2.0})))), "and not more than that");
                  t.expect(kA.log(complex_ball(0)).failure() == MathError::domain_error, "log(0)");
                  t.expect(kA.divide(complex_ball(1), complex_ball(0)).failure() == MathError::division_by_zero, "1 / 0");
                  // The side of -2 does not depend on the sign of its imaginary part 0.
                  t.expect(kA.argument(conjugate(complex_ball(-2))).m.sign() > 0, "arg(-2) = pi");
              })
        .test("bounds",
              [](TestContext& t) {
                  const ComplexBall z = about(3, -4, -10);
                  t.expect_that(to_bounded(z), [](const ComplexBounded& b) { return b.re.to_double() == 3.0 && b.im.to_double() == -4.0 && b.radius.to_double() == 0x1p-10; }, "parts and radius");
                  t.expect_error(to_bounded(kA.log(about(-1, 0, -9))), MathError::not_converged, "a ball that is lost");
                  t.expect_error(to_bounded(kA.log(complex_ball(0))), MathError::domain_error, "a failure");
                  t.expect(!z.may_be_zero() && about(0, 0, -3).may_be_zero() && complex_ball(0).may_be_zero() && !about(0, 1, -3).may_be_zero(), "whether 0 is in it");
                  t.expect(overlap(complex_ball(1), about(1, 0, -5)) && !overlap(complex_ball(1), about(2, 0, -5)) && !overlap(complex_ball(1), complex_failure(MathError::overflow)), "overlap");
                  t.expect(kA.real().subtract(kA.rational(BigRational::make(BigInt::from_i64(3), BigInt::from_i64(8)).value_or(BigRational{})), from_double(0.375)).exact_zero(), "3/8");
              })
        .run();
}
