// Tests for nimblecas.zero_test. The identities are those of the DLMF, 4.8, 4.21, 4.24, 4.35 and 4.38, and of school algebra; the
// near misses are known ones (Ramanujan's constant; Bailey and Borwein, "Future prospects for computer-assisted mathematics").
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.zero_test;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto p(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("not read")); }
auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }

auto expect(TestContext& t, ZeroVerdict want, std::initializer_list<std::string_view> all) -> void {
    for (const std::string_view s : all) {
        const auto d = decide_zero(p(s));
        const std::string have = d.transform([](const ZeroDecision& z) { return std::format("{}, {} digits at {} points", to_string_view(z.verdict), z.digits, z.points); }).value_or("an error");
        t.expect_that(d, [&](const ZeroDecision& z) { return z.verdict == want && z.proved == (want != ZeroVerdict::undecided); }, std::format("{}: {}", s, have));
    }
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.zero_test")
        .test("exponentials and logarithms",
              [](TestContext& t) {
                  expect(t, ZeroVerdict::zero,
                         {"exp(x)*exp(-x) - 1", "exp(2*x) - exp(x)^2", "exp(x/2)^2 - exp(x)", "exp(x/2)*exp(x/3) - exp(5*x/6)", "exp(x + 1) - exp(1)*exp(x)", "exp(exp(x) + 1) - exp(1)*exp(exp(x))",
                          "log(x*y) - log(x) - log(y)", "log(x^2) - 2*log(x)", "log(x) - log(x^2)/2", "log(sqrt(x)) - log(x)/2", "log((x - 1)/(x + 1)) - log(x - 1) + log(x + 1)", "log(exp(x)*y) - x - log(y)",
                          "exp(3*log(x)) - x^3", "exp(log(x)/2) - sqrt(x)", "x^y*x^2 - x^(y + 2)", "x^x - exp(x*log(x))", "2^x*3^x - 6^x", "4^x - 2^(2*x)", "log(6) - log(2) - log(3)", "log(8)/log(2) - 3", "log10(x)*log(10) - log(x)",
                          "e^2 - exp(2)", "exp(pi)*exp(-pi) - 1"});
              })
        .test("circular and hyperbolic functions",
              [](TestContext& t) {
                  expect(t, ZeroVerdict::zero,
                         {"sin(x)^2 + cos(x)^2 - 1", "sin(2*x) - 2*sin(x)*cos(x)", "cos(x) - 1 + 2*sin(x/2)^2", "tan(x/2) - sin(x)/(1 + cos(x))", "sin(x/2)*cos(x/3) - (sin(5*x/6) + sin(x/6))/2",
                          "cos(5*x) - 16*cos(x)^5 + 20*cos(x)^3 - 5*cos(x)", "sin(x + y) - sin(x)*cos(y) - cos(x)*sin(y)", "tan(x)^2 + 1 - sec(x)^2", "cot(x) - tan(x) - 2*cot(2*x)", "csc(2*x) - (cot(x) + tan(x))/2",
                          "sin(x + pi) + sin(x)", "cos(x + pi/3) - cos(x)/2 + sqrt(3)/2*sin(x)", "sin(pi/12) - (sqrt(6) - sqrt(2))/4", "cos(pi/8 + pi/8) - sqrt(2)/2",
                          "cosh(x)^2 - sinh(x)^2 - 1", "tanh(x) - (exp(2*x) - 1)/(exp(2*x) + 1)", "cosh(x/2)^2 - (1 + cosh(x))/2", "sinh(x + y) - sinh(x)*cosh(y) - cosh(x)*sinh(y)", "sech(x)^2 + tanh(x)^2 - 1", "coth(x)*tanh(x) - 1",
                          "log(1 + cos(x)) + log(1 - cos(x)) - 2*log(sin(x))"});
              })
        .test("inverse functions",
              [](TestContext& t) {
                  expect(t, ZeroVerdict::zero,
                         {"atan(1) - pi/4", "atan(2 - sqrt(3)) - pi/12", "atan(x) + atan(-x)", "atan(x) + atan(1/x) - sign(x)*pi/2", "sin(atan(x)) - x/sqrt(1 + x^2)", "tan(atan(x)) - x", "cos(asin(x)) - sqrt(1 - x^2)",
                          "asin(x) + acos(x) - pi/2", "acot(x) + atan(x) - pi/2", "asin(1) - pi/2", "asinh(x) - log(x + sqrt(x^2 + 1))", "atanh(x) - log((1 + x)/(1 - x))/2", "sinh(asinh(x)) - x", "acsch(x) - asinh(1/x)",
                          "acosh(x) - log(x + sqrt(x - 1)*sqrt(x + 1))"});
                  // Machin's formula is one of constants: true, and not in the tower.
                  t.with(decide_zero(p("16*atan(1/5) - 4*atan(1/239) - pi")), "Machin", [&](const ZeroDecision& z) {
                      t.expect(z.verdict == ZeroVerdict::undecided && !z.proved && z.digits > 1200 && z.points == 1, std::format("{} digits at {} points", z.digits, z.points));
                  });
              })
        .test("roots",
              [](TestContext& t) {
                  expect(t, ZeroVerdict::zero,
                         {"sqrt(8) - 2*sqrt(2)", "sqrt(2)*sqrt(3) - sqrt(6)", "sqrt(3 + 2*sqrt(2)) - 1 - sqrt(2)", "1/(1 + sqrt(2) + sqrt(3)) - (1/2 + sqrt(2)/4 - sqrt(6)/4)", "2^(1/3)*4^(1/3) - 2", "sqrt(2)*2^(1/3) - 2^(5/6)",
                          "sqrt(x)*sqrt(x) - x", "sqrt(x^3) - x*sqrt(x)", "sqrt(x*y) - sqrt(x)*sqrt(y)", "sqrt(2 - x^2)/sqrt(2) - sqrt((2 - x^2)/2)", "x^(1/3)*x^(1/6) - sqrt(x)", "1/sqrt(x + 1) - sqrt(x + 1)/(x + 1)",
                          "sqrt(x - 1)*sqrt(x + 1) - sqrt(x^2 - 1)", "sqrt(exp(x)) - exp(x/2)", "sqrt((x^2 + 1)^2) - x^2 - 1"});
                  // Both signs have to be tried.
                  expect(t, ZeroVerdict::zero, {"sqrt(x^2) - abs(x)", "abs(x)*abs(y) - abs(x*y)", "sqrt((1 - cos(x))/2) - abs(sin(x/2))", "sqrt(x^2 + 2*x + 1) - abs(x + 1)", "sign(x)*abs(x) - x"});
                  expect(t, ZeroVerdict::nonzero, {"sqrt(x^2) - x", "sqrt((1 - cos(x))/2) - sin(x/2)", "abs(x + y) - abs(x) - abs(y)"});
              })
        .test("not zero",
              [](TestContext& t) {
                  expect(t, ZeroVerdict::nonzero,
                         {"x + 1", "exp(x)*exp(y) - exp(x*y)", "pi - exp(1)", "log(2)^2 - log(4)", "sqrt(2) + sqrt(3) - sqrt(5)", "sin(pi/5) - 3/5", "atan(x) + atan(1/x) - pi/2", "sin(x)/x - 1", "sin(x^2) - sin(x)^2",
                          // Close to 0: 22 in 10^12, 7.5 in 10^13, and 10^-60 of x.
                          "exp(pi*sqrt(163)) - 262537412640768744", "exp(pi) - pi - 19999099979/1000000000", "x + x/10^60 - x"});
              })
        .test("on an interval",
              [](TestContext& t) {
                  const auto on = [&](std::string_view s, const BigRational& a, const BigRational& b, ZeroVerdict want) {
                      t.expect_that(decide_zero_on(p(s), "x", a, b), [&](const ZeroDecision& z) { return z.verdict == want; }, s);
                  };
                  on("sqrt(x^2) - x", q(0), q(1), ZeroVerdict::zero);
                  on("sqrt(x^2) + x", q(-1), q(0), ZeroVerdict::zero);
                  on("sqrt(x^2) - x", q(-1), q(1), ZeroVerdict::nonzero);
                  on("sqrt((1 - cos(x))/2) - sin(x/2)", q(0), q(6), ZeroVerdict::zero);
                  on("sqrt((1 - cos(x))/2) + sin(x/2)", q(7), q(12), ZeroVerdict::zero);
                  on("atan(x) + atan(1/x) - pi/2", q(0), q(1), ZeroVerdict::zero);
                  on("atan(x) + atan(1/x) + pi/2", q(-9), q(-1), ZeroVerdict::zero);
                  on("atan(tan(x)) - x", q(0), q(1), ZeroVerdict::zero);
                  // The sign at the middle is not the sign everywhere: a root of a polynomial, and zeros of other functions.
                  on("abs(x - 1/4) - x + 1/4", q(0), q(1), ZeroVerdict::nonzero);
                  on("abs(sin(x)) - sin(x)", q(1), q(5), ZeroVerdict::nonzero);
                  on("abs(exp(x) - 2) + exp(x) - 2", q(0), q(1), ZeroVerdict::nonzero);
                  on("abs(exp(x) - 3) + exp(x) - 3", q(0), q(1), ZeroVerdict::zero);
                  on("atan(tan(x)) - x + pi", q(2), q(4), ZeroVerdict::zero);
                  on("atan(2*x/(1 - x^2)) - 2*atan(x)", q(-1, 2), q(1, 2), ZeroVerdict::zero);
                  on("atan(2*x/(1 - x^2)) - 2*atan(x) + pi", q(2), q(5), ZeroVerdict::zero);
                  t.expect_error(decide_zero_on(p("x"), "x", q(1), q(1)), MathError::domain_error, "an empty interval");
              })
        .test("rational multiples of pi and roots of negative numbers",
              [](TestContext& t) {
                  // Morrie's law, the heptagon, a period of Gauss for 17, and the values for the pentagon.
                  expect(t, ZeroVerdict::zero, {"cos(pi/9)*cos(2*pi/9)*cos(4*pi/9) - 1/8", "cos(pi/7) - cos(2*pi/7) + cos(3*pi/7) - 1/2", "cos(pi/5) - (1 + sqrt(5))/4", "sin(pi/5)*sin(2*pi/5) - sqrt(5)/4",
                                                "tan(3*pi/11) + 4*sin(2*pi/11) - sqrt(11)", "sin(pi/7)*sin(2*pi/7)*sin(3*pi/7) - sqrt(7)/8", "sin(x + 2*pi/5) + sin(x - 2*pi/5) - (sqrt(5) - 1)/2*sin(x)",
                                                "cos(2*pi/17) + cos(4*pi/17) + cos(8*pi/17) + cos(16*pi/17) - (sqrt(17) - 1)/4", "sin(pi/8)^2 - (2 - sqrt(2))/4", "atan(tan(2*pi/7)) - 2*pi/7",
                                                "cos(pi/5)^2 + sin(pi/5)^2 - 1", "sqrt(-2)*sqrt(-3) + sqrt(6)", "(-8)^(1/3) - 1 - sqrt(-3)", "(-1)^(1/5) - cos(pi/5) - sqrt(-1)*sin(pi/5)", "exp(sqrt(-1)*x) - cos(x) - sqrt(-1)*sin(x)",
                                                "cos(sqrt(-1)*x) - cosh(x)", "log(-6) - log(-2) - log(3)", "sqrt(-pi/2)*sqrt(-2*pi) + pi", "sqrt(cos(1))^2 - cos(1)", "log(x^2*abs(x)/x) - 2*log(x)", "acot(x) + atan(x) - pi/2", "(1 + (x + y)^(-64))^2 - 1 - 2*(x + y)^(-64) - (x + y)^(-128)", "(x + y)^300*(y + x)^(-200) - (x + y)^100", "log((x*y)^2097152) - 2097152*log(abs(x*y))", "sqrt((x*y)^2097153) - abs(x*y)^1048576*sqrt(x*y)", "tan(atan(x)/2) - (sqrt(1 + x^2) - 1)/x", "sin(atan(x)/2)*cos(atan(x)/2) - x/sqrt(1 + x^2)/2", "4*cos(atan(x)/3)^3 - 3*cos(atan(x)/3) - 1/sqrt(1 + x^2)", "cos(atan(x^2)/2)*cos(atan(x^2)/3) - cos(atan(x^2)*5/6)/2 - cos(atan(x^2)/6)/2", "sin(pi/127)*cos(pi/127) - sin(2*pi/127)/2", "((-8/9)^(-1000/127))^2 - (-8/9)^(-2000/127)", "sin(atan(cos(3)^2))^2 + cos(atan(cos(3)^2))^2 - 1", "cos(1)*sin((7/3)^(-6))^2 + cos(1)*cos((7/3)^(-6))^2 - cos(1)", "((8/7*x)^2097152 + x)^2 - (8/7*x)^2097152*((8/7*x)^2097152 + 2*x) - x^2", "sqrt(sin(pi/5))^4 - 1/2*(1 - cos(2*pi/5))", "(sin(x + y)^(-8/5) + x)^2 - sin(x + y)^(-16/5) - 2*x*sin(x + y)^(-8/5) - x^2", "sin(x)^(1/5)*cos(x)^(1/5) - (sin(2*x)/2)^(1/5)", "sqrt(exp(1) + 1)^2 - exp(1) - 1", "(8^(-40000/2187) + x)^2 - 8^(-40000/2187)*(8^(-40000/2187) + 2*x) - x^2", "(exp(1) + 1)^(1/3)*sqrt(exp(1) + 1) - (exp(1) + 1)^(5/6)", "sqrt(pi)*sqrt(log(2)) - sqrt(pi*log(2))", "(asin(2) + 1)^2 - asin(2)^2 - 2*asin(2) - 1", "((-4/3)^(-7/5) + x)^2 - (-4/3)^(-14/5) - 2*x*(-4/3)^(-7/5) - x^2"});
                  expect(t, ZeroVerdict::nonzero, {"cos(pi/5) - sqrt(5)/3", "log(-1)", "sqrt(-1) + 1", "cos(pi/9)*cos(2*pi/9)*cos(4*pi/9) - 1/7"});
                  expect(t, ZeroVerdict::undecided, {"abs(asin(2)) - asin(2)"});
              })
        .test("functions that are not known",
              [](TestContext& t) {
                  expect(t, ZeroVerdict::zero, {"f(x + x) - f(2*x)", "sin(f(x))^2 + cos(f(x))^2 - 1", "exp(f(x)/2)^2 - exp(f(x))", "zeta(x)*2 - zeta(x) - zeta(x)", "(x + y)^200 - (y + x)^200"});
                  expect(t, ZeroVerdict::undecided, {"f(x) - g(x)", "gamma(x + 1) - x*gamma(x)"});
              })
        .test("errors",
              [](TestContext& t) {
                  t.expect_error(decide_zero(p("1/(x - x)")), MathError::division_by_zero, "a denominator that is 0");
                  t.expect_error(decide_zero(p("1/(sin(x)^2 + cos(x)^2 - 1)")), MathError::division_by_zero, "a denominator that is 0 by an identity");
                  t.expect_error(decide_zero(p("log(-1 - x^2)")), MathError::domain_error, "defined nowhere");
                  t.expect(is_zero_proved(p("x - x")) && !is_zero_proved(p("x")) && !is_zero_proved(p("f(x) - g(x)")), "is_zero_proved");
              })
        .run();
}
