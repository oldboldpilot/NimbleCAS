// Tests for nimblecas.ball_evaluation. The decimal values are from mpmath with 45 digits (320 for the small differences).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigfloat;
import nimblecas.big_ball;
import nimblecas.ball_evaluation;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto p(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("not read")); }
auto q(std::int64_t n, std::int64_t d) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }
// The middle with 40 decimals.
auto digits(std::string_view e, const RationalPoint& at) -> std::string {
    return evaluate_ball(p(e), at, 200).and_then(balls::to_bigfloat).transform([](const balls::Bounded& b) { return b.middle.to_string(40); }).value_or("no value");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.ball_evaluation")
        .test("values",
              [](TestContext& t) {
                  const RationalPoint at{{"x", q(3, 7)}};
                  const auto check = [&](std::string_view e, std::string_view want) {
                      const std::string have = digits(e, at);
                      t.expect(have == want, std::format("{} is {}", e, have));
                  };
                  check("exp(x)*sin(5*x) - log(x)/sqrt(x + 2)", "1.8343628573715536263544222092027525371228");
                  check("asin(x) + acos(x/2)*atan(3*x) - atanh(x) + acosh(x + 2) - asinh(-x)", "3.1688443320845289069275069840125647714251");
                  check("acot(x) + asec(x + 3) + acsc(x + 3) + acoth(x + 3) + acsch(x) + asech(x)", "6.1115731131190869675395104869259313086956");
                  t.expect(digits("acot(-1)", {}) == digits("3*pi/4", {}) && digits("acot(0)", {}) == digits("pi/2", {}), "acot lies between 0 and pi");
                  check("x^(2/3) + pi^x + x^100 + log2(x) + log10(x + 1)", "1.1342397730158698158751824730140352687392");
              })
        .test("close to 0",
              [](TestContext& t) {
                  // Doubles see 0 in both. 262537412640768744 is Ramanujan's near miss.
                  const RationalPoint tiny{{"x", BigRational::make(BigInt::from_i64(1), BigInt::from_i64(10).pow(50)).value_or(BigRational{})}};
                  t.with(separate_from_zero(p("sin(x) - x"), tiny), "sin(x) - x at 10^-50", [&](const Separation& s) {
                      t.expect(s.sign == -1 && std::abs(s.value / -1.66666666667e-151 - 1) < 1e-10, std::format("{} with {} bits", s.value, s.bits));
                  });
                  t.with(separate_from_zero(p("exp(pi*sqrt(163)) - 262537412640768744"), {}), "Ramanujan", [&](const Separation& s) {
                      t.expect(s.sign == -1 && std::abs(s.value + 7.49927402802e-13) <= s.radius + 1e-23 && s.radius < 1e-14, std::format("{} within {}", s.value, s.radius));
                  });
                  t.with(separate_from_zero(p("sin(1)^2 + cos(1)^2 - 1"), {}, 1024), "a true 0", [&](const Separation& s) {
                      t.expect(s.sign == 0 && !s.exact && s.zero_bits > 1000, "no sign, but 1000 bits of evidence");
                  });
                  t.expect_that(separate_from_zero(p("x - x"), {{"x", q(1, 3)}}), [](const Separation& s) { return s.sign == 0 && !s.exact; }, "1/3 is not exact in binary");
                  t.expect_that(separate_from_zero(p("x - x"), {{"x", q(1, 4)}}), [](const Separation& s) { return s.exact; }, "1/4 is");
              })
        .test("where there is no value",
              [](TestContext& t) {
                  t.expect_error(evaluate_ball(p("log(x)"), {{"x", q(-1, 2)}}, 64), MathError::domain_error, "log of a negative number");
                  t.expect_error(evaluate_ball(p("sqrt(x)"), {{"x", q(-1, 2)}}, 64), MathError::domain_error, "root of a negative number");
                  t.expect_error(evaluate_ball(p("1/(x - 1)"), {{"x", q(1, 1)}}, 64), MathError::division_by_zero, "a pole");
                  t.expect_error(evaluate_ball(p("sqrt(sin(1)^2 + cos(1)^2 - 1)"), {}, 4096), MathError::not_converged, "the sign under the root is not decided");
                  t.expect_error(evaluate_ball(p("zeta(x)"), {{"x", q(2, 1)}}, 64), MathError::not_implemented, "a function that is not known");
                  t.expect_error(evaluate_ball(p("x + y"), {{"x", q(2, 1)}}, 64), MathError::domain_error, "a symbol without a value");
                  t.expect_error(evaluate_ball(p("x"), {{"x", q(2, 1)}}, kMaxBallBits + 1), MathError::not_implemented, "too many bits");
                  const Expr whole = Expr::power(Expr::integer(-3), Expr::rational(3, 1).value_or(Expr::integer(0)));
                  t.expect_that(evaluate_ball(whole, {}, 64), [](const balls::Ball& b) { return b.r.is_zero() && b.negative(); }, "the exponent 3/1 is whole");
                  t.expect(digits("0^3000000 + (-1)^3000001", {}) == "-1.0000000000000000000000000000000000000000", "large powers of 0 and -1");
              })
        .run();
}
