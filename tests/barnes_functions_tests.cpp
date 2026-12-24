// Tests for nimblecas.barnes_functions with known answers.
// @author Olumuyiwa Oluwasanmi
//
// The table is from a separate program with mpmath: the Laplace integral of zeta_r with its first terms taken out, with 45 digits.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigfloat;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.big_zeta;
import nimblecas.testing;
import nimblecas.barnes_functions;

using namespace nimblecas;
using balls::Ball;
using balls::complex_ball;
using balls::ComplexBall;
using balls::ComplexBounded;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using C = std::complex<double>;
const balls::ComplexArithmetic kA{250};
struct Row {
    std::string_view function;
    C s;
    C w;
    std::vector<double> periods;
    std::string_view re;
    std::string_view im;
};
auto table() -> std::vector<Row> {
    return {
        {"gamma", {0.0, 0.0}, {0.5, 0.25}, {1.0, 1.4375}, "-0.18196094974494140159397018890419", "-0.25818609348938287015079771611166"},
        {"gamma", {0.0, 0.0}, {0.75, 0.0}, {1.0, 1.5, 2.25}, "-0.11872008939819290892325805651290", "0.0"},
        {"gamma", {0.0, 0.0}, {2.5, -1.0}, {1.0, 1.0, 2.0, 0.5}, "0.096560467351393646451606093233915", "0.42154853968925732072153480762984"},
        {"gamma", {0.0, 0.0}, {3.0, 0.0}, {1.0, 1.0}, "1.6724559227088945543467398125685", "0.0"},
        {"gamma", {0.0, 0.0}, {6.25, 0.0}, {3.0}, "0.85796429292159346943842638947003", "0.0"},
        {"gamma", {0.0, 0.0}, {1.75, 2.0}, {0.375, 5.0}, "-2.3262447810765090241654860482718", "2.0929988020996527069002287589815"},
        {"zeta", {0.5, 1.0}, {1.25, 0.0}, {1.0, 1.5}, "-0.052463595106343893282489699762807", "-0.20643507581321204444703392606110"},
        {"zeta", {3.5, 0.0}, {0.75, -0.5}, {1.0, 2.25}, "-0.51534607578256977216424619075837", "1.4156324509695200784632264420894"},
        {"zeta", {-1.5, 0.0}, {2.0, 0.0}, {1.0, 1.5, 0.5}, "-0.0066522963887982273947043947863707", "0.0"},
        {"zeta", {4.0, 0.0}, {1.0, 0.0}, {1.0, 1.0, 1.0}, "1.4234954850039103609360766640787", "0.0"},
        {"zeta", {0.25, -6.0}, {1.5, 1.0}, {1.25}, "-0.0018359119151203557751750588921891", "0.0059760738355762576391893522042813"},
        {"zeta", {5.5, 0.0}, {0.5, 0.0}, {1.0, 1.5, 2.0, 2.5}, "45.411677528938296102459901190832", "0.0"},
    };
}
auto periods_of(const std::vector<double>& p) -> std::vector<Ball> { return p | std::views::transform(balls::from_double) | std::ranges::to<std::vector>(); }
auto ball(const ComplexBounded& v) -> ComplexBall {
    return widened(ComplexBall{balls::from_bigfloat(v.re), balls::from_bigfloat(v.im)}, balls::upper_bound(balls::from_bigfloat(v.radius)));
}
// 32 digits, and an error below 2^(20 - prec).
auto is(std::string_view re, std::string_view im, std::int64_t prec) {
    return [=](const ComplexBounded& v) {
        return zip_results(BigFloat::from_string(re, 300), BigFloat::from_string(im, 300)).transform([&](const auto& p) {
            const ComplexBall wanted{balls::from_bigfloat(std::get<0>(p)), balls::from_bigfloat(std::get<1>(p))};
            const auto size = std::max<std::int64_t>(upper_bound(wanted).top(), 0);
            return overlap(ball(v), widened(wanted, balls::power_of_two(size - std::min<std::int64_t>(prec, 100)))) && balls::from_bigfloat(v.radius).top() < size - prec + 20;
        }).value_or(false);
    };
}
auto near(const Result<ComplexBounded>& v, const ComplexBall& wanted) -> bool {
    return v.transform([&](const ComplexBounded& b) { return overlap(ball(b), wanted) && balls::from_bigfloat(b.radius).top() < -140; }).value_or(false);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.barnes_functions")
        .test("table",
              [](TestContext& t) {
                  for (const Row& r : table()) {
                      const auto p = periods_of(r.periods);
                      const std::int64_t prec = p.size() > 3 ? 90 : 160;  // the time grows with prec^r
                      const auto v = r.function == "gamma" ? big_log_multiple_gamma(complex_ball(r.w), p, prec) : big_multiple_zeta(complex_ball(r.s), complex_ball(r.w), p, prec);
                      t.expect_that(v, is(r.re, r.im, prec), std::format("{} of {} periods at ({}, {})", r.function, p.size(), r.w.real(), r.w.imag()));
                  }
              })
        .test("remainder",
              [](TestContext& t) {
                  // At w = 8 to 14 no step is needed for few bits, so little is rounded, and the radius is the bound of what the series leaves out.
                  for (const std::vector<double>& p : {std::vector<double>{1.0, 1.0}, std::vector<double>{1.0, 0.75, 0.5}}) {
                      for (int k = 0; k <= 12; ++k) {
                          const ComplexBall w = complex_ball({8.0 + k / 2.0, 0.0});
                          const auto gamma = [&](std::int64_t bits) { return balls::log_multiple_gamma(balls::ComplexArithmetic{bits}, w, periods_of(p)); };
                          const auto zeta = [&](std::int64_t bits) { return balls::multiple_zeta(balls::ComplexArithmetic{bits}, complex_ball({0.5, 0.0}), w, periods_of(p)); };
                          t.expect(overlap(gamma(24), gamma(200)), std::format("log Gamma_{} at {}", p.size(), 8.0 + k / 2.0));
                          t.expect(overlap(zeta(24), zeta(200)), std::format("zeta_{} at {}", p.size(), 8.0 + k / 2.0));
                      }
                  }
              })
        .test("order_1",
              [](TestContext& t) {
                  const auto& r = kA.real();
                  t.expect(near(big_multiple_gamma(complex_ball(1), periods_of({1.0}), 160), real_ball(r.divide(balls::whole(1), r.sqrt(scaled(r.pi(), 1))))), "gamma(1) / sqrt(2 pi)");
                  t.expect(near(big_multiple_sine(complex_ball({0.25, 0.0}), periods_of({1.0}), 160), real_ball(r.sqrt(balls::whole(2)))), "2 sin(pi / 4)");
                  t.expect(near(big_multiple_sine(complex_ball({0.75, 0.0}), periods_of({4.5}), 160), complex_ball(1)), "2 sin(pi / 6)");
              })
        .test("order_2",
              [](TestContext& t) {
                  // zeta_2(s, w | 1, 1) = zeta(s - 1, w) + (1 - w) zeta(s, w): at s = 0 and w = 1 the derivative is zeta'(-1).
                  const auto known = balls::hurwitz_zeta_series(kA, complex_ball(-1), complex_ball(1), 1);
                  t.expect(near(big_log_multiple_gamma(complex_ball(1), periods_of({1.0, 1.0}), 160), known.back()), "log Gamma_2(1 | 1, 1) = zeta'(-1)");
                  // S_2 is 1 at the middle (p_1 + p_2) / 2.
                  t.expect(near(big_multiple_sine(complex_ball({1.625, 0.0}), periods_of({1.0, 2.25}), 160), complex_ball(1)), "S_2 in the middle");
              })
        .test("polynomials",
              [](TestContext& t) {
                  // zeta_2(0, w | 1, 1) = w^2 / 2 - w + 5/12, and zeta_1(-1, w | 1) = -(w^2 - w + 1/6) / 2.
                  const auto third = kA.real().divide(balls::whole(5), balls::whole(12));
                  t.expect(near(big_multiple_zeta(complex_ball(0), complex_ball(2), periods_of({1.0, 1.0}), 160), real_ball(third)), "zeta_2(0, 2)");
                  t.expect(near(big_multiple_zeta(complex_ball(0), complex_ball(0), periods_of({1.0, 1.0}), 160), real_ball(third)), "zeta_2(0, 0)");
                  t.expect(near(big_multiple_zeta(complex_ball(-1), complex_ball(0), periods_of({1.0}), 160), real_ball(kA.real().divide(balls::whole(-1), balls::whole(12)))), "zeta_1(-1, 0) = -1/12");
              })
        .test("errors",
              [](TestContext& t) {
                  const auto p = periods_of({2.0, 3.0});
                  t.expect_error(big_multiple_gamma(complex_ball(0), p, 60), MathError::domain_error, "the pole at 0");
                  t.expect_error(big_multiple_gamma(complex_ball(-5), p, 60), MathError::domain_error, "the pole at -5 = -(2 + 3)");
                  t.expect_that(big_multiple_gamma(complex_ball(-1), p, 60), [](const ComplexBounded&) { return true; }, "no pole at -1");
                  t.expect_error(big_multiple_sine(complex_ball(8), p, 60), MathError::domain_error, "2 + 3 - 8 = -3");
                  t.expect_error(big_multiple_zeta(complex_ball(1), complex_ball(1), p, 60), MathError::domain_error, "the pole s = 1");
                  t.expect_error(big_multiple_zeta(complex_ball(2), complex_ball(1), p, 60), MathError::domain_error, "the pole s = 2");
                  t.expect_error(big_multiple_gamma(complex_ball(1), {}, 60), MathError::domain_error, "no period");
                  t.expect_error(big_multiple_gamma(complex_ball(1), periods_of({1.0, -1.0}), 60), MathError::domain_error, "a period below 0");
                  t.expect_error(big_multiple_gamma(complex_ball(1), std::vector<Ball>(9, balls::whole(1)), 60), MathError::not_implemented, "9 periods");
                  t.expect_error(big_multiple_gamma(complex_ball(-1'000'000), periods_of({1.0, 1.0, 1.0}), 60), MathError::not_implemented, "far to the left");
                  t.expect_error(big_multiple_gamma(complex_ball(1), p, 1), MathError::domain_error, "1 bit");
              })
        .run();
}
