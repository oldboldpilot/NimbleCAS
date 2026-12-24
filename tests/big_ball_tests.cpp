// Tests for nimblecas.big_ball: every value against 90 digits from mpmath, and the bounds of wide balls.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.big_ball;
import nimblecas.testing;

using nimblecas::BigFloat;
using nimblecas::BigInt;
using nimblecas::MathError;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
namespace balls = nimblecas::balls;
using balls::Arithmetic;
using balls::Ball;

namespace {

constexpr std::int64_t kBits = 200;
constexpr Arithmetic kFine{kBits};
constexpr Arithmetic kExact{4000};

auto number(std::string_view digits) -> Ball {
    return BigFloat::from_string(digits, 320).transform([](const BigFloat& v) { return balls::from_bigfloat(v); }).value_or(balls::fails(MathError::syntax_error));
}
// Whether v lies in a. The bound of a is taken with `slack` more.
auto contains(const Ball& a, const Ball& v, const balls::Radius& slack = {}) -> bool {
    const Ball distance = balls::magnitude(kExact.subtract(Ball{a.m, a.e, {}}, Ball{v.m, v.e, {}}));
    const Ball bound{BigInt::from_u64((a.r + slack).m), (a.r + slack).e, {}};
    return a.usable() && v.usable() && !kExact.subtract(bound, distance).m.is_negative();
}
// The digits, within the bound, and the bound small.
auto agrees(const Ball& a, std::string_view digits) -> bool {
    const Ball v = number(digits);
    return contains(a, v, balls::power_of_two(v.top() - 290)) && a.r.top() <= a.top() - kBits + 12;
}

auto value(std::string_view f, const Ball& x) -> Ball {
    return f == "exp"      ? kFine.exp(x)
           : f == "expm1"  ? kFine.expm1(x)
           : f == "sinh"   ? kFine.sinh(x)
           : f == "cosh"   ? kFine.cosh(x)
           : f == "log"    ? kFine.log(x)
           : f == "log1p"  ? kFine.log1p(x)
           : f == "sin"    ? kFine.sincos(x).sin
           : f == "cos"    ? kFine.sincos(x).cos
           : f == "sin_pi" ? kFine.sincos_pi(x).sin
           : f == "cos_pi" ? kFine.sincos_pi(x).cos
                           : kFine.sqrt(x);
}

struct Known {
    std::string_view f;
    double x;
    std::string_view digits;
};
constexpr std::array kKnown = std::to_array<Known>({
    {"exp", 1, "2.71828182845904523536028747135266249775724709369995957496696762772407663035354759457138218"},
    {"exp", -700.25, "7.67872381311087221164988744437894445969253446360107274025114643895818138776110464561252827e-305"},
    {"exp", 0.0078125, "1.00784309720644797769345355976012357919339214988403723154210802894161158890447681571725749"},
    {"expm1", 1.5, "3.48168907033806482260205546011927581900574986836966705677265008278593667446671377298105383"},
    {"expm1", -3, "-0.950212931632136057020657584349938223368300407811576784432372272393939332269800449845945756"},
    {"expm1", 0.0009765625, "0.000977039492416535242845292611606506465851629181744199401864082649162504288968691736568536909"},
    {"sinh", 0.25, "0.252612316808168307914125150542057905519754287427660807488094965301981076906859379060653702"},
    {"sinh", -20, "-242582597.704895137953976604051491365359349304394513138988901762358437151585232539268407913"},
    {"cosh", 0.25, "1.03141309987957317615929541752037855281652657785380228172941233157022668896037862369265272"},
    {"cosh", 3, "10.0676619957777658419539360351158898368098037153712866799732809786524532729110866406792757"},
    {"log", 10, "2.30258509299404568401799145468436420760110148862877297603332790096757260967735248023599721"},
    {"log", 0.75, "-0.287682072451780927439219005993827431503509710897761056506665685349292950720780464338110899"},
    {"log", 1.0009765625, "0.000976085973055458895960824908017186672611834333784536237758598274400372124025879163951627594"},
    {"log1p", -0.875, "-2.07944154167983592825169636437452970422650040308076576236204002848018086590908414681758998"},
    {"log1p", 0.0009765625, "0.000976085973055458895960824908017186672611834333784536237758598274400372124025879163951627594"},
    {"sin", 1, "0.841470984807896506652502321630298999622563060798371065672751709991910404391239668948639744"},
    {"sin", 1048576.5, "0.742520864092771863655327632426650491207295525625751294385204992317483690265490437643695832"},
    {"sin", -0.0009765625, "-0.000976562344779578298906910168119786366802418046208258492718128820853233014206008377129243731"},
    {"cos", 1, "0.540302305868139717400936607442976603732310420617922227670097255381100394774471764517951856"},
    {"cos", 1048576.5, "0.669822936593636971940372898185111073534747494174563635088873952843599296049272570782379729"},
    {"cos", 0.0009765625, "0.999999523162879692486369202949889069215510235208243466564977596463295975774499988352427028"},
    {"sin_pi", 0.125, "0.382683432365089771728459984030398866761344562485627041433800635627546033960089692237013785"},
    {"sin_pi", -7.75, "0.707106781186547524400844362104849039284835937688474036588339868995366239231053519425193767"},
    {"cos_pi", 0.125, "0.923879532511286756128183189396788286822416625863642486115097731280535007501102358714839935"},
    {"cos_pi", 1.25, "-0.707106781186547524400844362104849039284835937688474036588339868995366239231053519425193767"},
    {"sqrt", 2, "1.41421356237309504880168872420969807856967187537694807317667973799073247846210703885038753"},
});

struct Angle {
    double y;
    double x;
    std::string_view digits;
};
constexpr std::array kAngles = std::to_array<Angle>({
    {1, 3, "0.321750554396642193401404614358661319020755295557656191432803059356756237405810544356408422"},
    {3, 1, "1.24904577239825442582991707728109012307782940412989671905466923679715196573729395495760899"},
    {1, -3, "2.8198420991931510450612387689208415651764141038174496295421415329510601688803984542716264"},
    {-3, -1, "-1.89254688119153881263272630599841276111933999524520910192027535551066444054891504367042584"},
    {-1, 2, "-0.463647609000806116214256231461214402028537054286120263810933088720197864165741705300600284"},
    {1, 1, "0.785398163397448309615660845819875721049292349843776455243736148076954101571552249657008706"},
});

auto exactly(const Ball& a, std::int64_t n) -> bool { return a.usable() && a.r.is_zero() && kExact.subtract(a, balls::whole(n)).exact_zero(); }
auto about(double middle, double radius) -> Ball {
    const Ball r = balls::from_double(radius);
    return balls::widened(balls::from_double(middle), {r.m.to_u64().value_or(0), r.e});
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.big_ball")
        .test("digits",
              [](TestContext& t) {
                  std::ranges::for_each(kKnown, [&](const Known& k) { t.expect(agrees(value(k.f, balls::from_double(k.x)), k.digits), std::format("{}({})", k.f, k.x)); });
                  std::ranges::for_each(kAngles, [&](const Angle& a) { t.expect(agrees(kFine.atan2(balls::from_double(a.y), balls::from_double(a.x)), a.digits), std::format("atan2({}, {})", a.y, a.x)); });
                  t.expect(agrees(kFine.pi(), "3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803483"), "pi");
                  t.expect(agrees(kFine.ln2(), "0.693147180559945309417232121458176568075500134360255254120680009493393621969694715605863327"), "ln 2");
                  t.expect(agrees(kFine.divide(balls::whole(2), balls::whole(3)), "0.666666666666666666666666666666666666666666666666666666666666666666666666666666666666666667"), "2/3");
              })
        .test("exact_results_have_no_radius",
              [](TestContext& t) {
                  t.expect(exactly(kFine.sqrt(balls::from_double(1e6)), 1000), "the root of a square");
                  t.expect(exactly(kFine.divide(balls::whole(-84), balls::whole(7)), -12), "a quotient without rest");
                  t.expect(exactly(kFine.exp(balls::whole(0)), 1) && exactly(kFine.log(balls::whole(1)), 0), "exp(0) and log(1)");
                  t.expect(exactly(kFine.sincos_pi(balls::from_double(2.5)).sin, 1) && kFine.sincos_pi(balls::from_double(2.5)).cos.exact_zero(), "sin(5 pi / 2)");
                  t.expect(kFine.sincos_pi(balls::whole(-3)).sin.exact_zero() && exactly(kFine.sincos_pi(balls::whole(-3)).cos, -1), "cos(3 pi)");
                  t.expect(kFine.sincos(balls::whole(0)).sin.exact_zero() && kFine.expm1(balls::whole(0)).exact_zero() && kFine.log1p(balls::whole(0)).exact_zero(), "the zeros at 0");
                  t.expect(kFine.atan2(balls::whole(0), balls::whole(5)).exact_zero(), "the argument of a positive number");
              })
        .test("signs_of_zeros",
              [](TestContext& t) {
                  const Ball minus = balls::from_double(-0.0);
                  const Ball plus = balls::from_double(0.0);
                  t.expect(minus.exact_zero() && minus.negative() && !plus.negative(), "-0 and +0");
                  t.expect(kFine.add(minus, minus).negative() && !kFine.add(minus, plus).negative(), "sums");
                  t.expect(kFine.multiply(minus, balls::whole(-2)).exact_zero() && !kFine.multiply(minus, balls::whole(-2)).negative() && kFine.multiply(plus, balls::whole(-2)).negative(), "products");
                  t.expect(kFine.sqrt(minus).negative() && kFine.expm1(minus).negative() && kFine.sinh(minus).negative() && kFine.sincos(minus).sin.negative(), "odd functions");
                  t.expect(agrees(kFine.atan2(minus, balls::whole(-1)), "-3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803483"), "below the cut");
              })
        // The radius is the largest error over the ball: here the values at both ends must lie in the result.
        .test("wide_balls_hold_the_values_of_their_ends",
              [](TestContext& t) {
                  const auto holds_ends = [&](std::string_view f, double middle, double radius) {
                      const Ball image = value(f, about(middle, radius));
                      const auto inside = [&](double x) {
                          const Ball v = value(f, balls::from_double(x));
                          return contains(image, {v.m, v.e, {}}, balls::power_of_two(-100));
                      };
                      t.expect(image.usable() && inside(middle - radius) && inside(middle + radius), std::format("{} on {} +- {}", f, middle, radius));
                  };
                  holds_ends("exp", 1, 0.375);
                  holds_ends("expm1", 0.96875, 0.0009765625);
                  holds_ends("expm1", 0.96875, 0.375);
                  holds_ends("expm1", -0.5, 0.375);
                  holds_ends("sinh", 0.125, 0.25);
                  holds_ends("cosh", 0.125, 0.25);
                  holds_ends("log", 1, 0.125);
                  holds_ends("log", 5, 0.5);
                  holds_ends("log1p", 0.03125, 0.0625);
                  holds_ends("sqrt", 0.25, 0.25);
                  holds_ends("sin", 100, 0.5);
                  holds_ends("cos", 0, 0.5);
                  holds_ends("sin_pi", 3, 0.125);
                  holds_ends("cos_pi", 0.5, 0.125);
              })
        .test("what_cannot_be_said_is_lost_and_what_does_not_exist_fails",
              [](TestContext& t) {
                  t.expect(kFine.divide(balls::whole(1), about(0.5, 0.5)).lost, "1 over a ball with 0");
                  t.expect(kFine.log(about(1, 0.9990234375)).lost, "the logarithm of a ball that comes near 0");
                  t.expect(kFine.atan2(about(0, 1), balls::whole(1)).lost, "the argument of a number of unknown sign");
                  t.expect(kFine.divide(balls::whole(1), balls::whole(0)).failure == MathError::division_by_zero, "1/0");
                  t.expect(kFine.log(balls::whole(-1)).failure == MathError::domain_error && kFine.log(balls::whole(0)).failure == MathError::domain_error, "log(-1), log(0)");
                  t.expect(kFine.sqrt(balls::whole(-1)).failure == MathError::domain_error, "the root of -1");
                  t.expect(kFine.log1p(balls::whole(-1)).failure == MathError::domain_error, "log1p(-1)");
                  t.expect(kFine.exp(balls::scaled(balls::whole(1), 70)).failure == MathError::overflow, "exp(2^70)");
                  t.expect(balls::from_double(std::numeric_limits<double>::infinity()).failure == MathError::domain_error, "an infinity");
                  t.expect(balls::scaled(balls::whole(1), std::numeric_limits<std::int64_t>::max()).failure == MathError::overflow, "2^(2^63 - 1)");
                  t.expect(Arithmetic{100000}.pi().failure == MathError::not_implemented, "pi to 100000 bits");
                  t.expect(kFine.add(kFine.divide(balls::whole(1), balls::whole(0)), about(0, 1)).failure == MathError::division_by_zero, "a failure goes on");
              })
        .test("conversions",
              [](TestContext& t) {
                  t.expect_that(balls::to_bigfloat(about(0.75, 0.125)), [](const balls::Bounded& b) { return b.middle.to_double() == 0.75 && b.radius.to_double() == 0.125; }, "a middle and a radius");
                  t.expect_error(balls::to_bigfloat(balls::fails(MathError::overflow)), MathError::overflow, "a failure");
                  t.expect_error(balls::to_bigfloat(kFine.divide(balls::whole(1), about(0, 1))), MathError::not_converged, "a lost ball");
                  t.expect(balls::from_double(5e-324).e == -1074 && balls::from_double(-6.0).m == BigInt::from_i64(-3), "the parts of a double");
              })
        .test("rounding",
              [](TestContext& t) {
                  const auto gives = [](const Ball& a, std::int64_t prec, std::int64_t lowest, bool patient, std::int64_t n, std::int64_t e) {
                      const auto r = balls::decided(a, prec, lowest, patient);
                      return r && !r->minus && kExact.subtract({r->m, r->e, {}}, balls::scaled(balls::whole(n), e)).exact_zero();
                  };
                  constexpr std::int64_t kFree = -100000;
                  t.expect(gives(balls::whole(19), 4, kFree, true, 5, 2) && gives(balls::whole(21), 4, kFree, true, 5, 2) && gives(balls::whole(23), 4, kFree, true, 3, 3), "exact ties go to even");
                  t.expect(gives(balls::whole(31), 4, kFree, true, 1, 5), "a carry");
                  t.expect(gives(balls::from_double(0.375), 53, -2, true, 1, -1) && gives(balls::from_double(0.125), 53, -2, true, 0, 0), "multiples of 1/4");
                  t.expect(gives(balls::from_double(0.0625), 53, -2, true, 0, 0), "far below the last bit");
                  t.expect(!balls::decided(about(19, 0.25), 4, kFree, true) && gives(about(19.5, 0.25), 4, kFree, true, 5, 2), "a ball that decides, and one that does not");
                  const Ball tie = balls::widened(balls::whole(19), balls::power_of_two(-1100));
                  t.expect(!balls::decided(tie, 4, kFree, true) && gives(tie, 4, kFree, false, 5, 2), "a tie that no number of bits decides");
                  t.expect(!balls::decided(about(0, 0.5), 4, kFree, false), "a ball about 0");
                  // A radius far below the last bit of a short middle: 1 - 2^-32 has few bits too, and is not the result.
                  t.expect(gives(balls::widened(balls::whole(1), balls::power_of_two(-100000)), 53, kFree, true, 1, 0), "1 within 2^-100000");
              })
        .run();
}
