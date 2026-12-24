// Tests for nimblecas.laplace_inversion with transforms of DLMF table 1.14(iii) and of erfc, whose inverses were evaluated by another program from their
// closed forms.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bigfloat;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.elementary;
import nimblecas.testing;
import nimblecas.laplace_inversion;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using C = std::complex<double>;
using balls::Arithmetic;
using balls::Ball;
using balls::ComplexArithmetic;
using balls::ComplexBall;

constexpr LaplaceSingularities kOnAxis{.abscissa = 0.0, .height = 0.0};
constexpr LaplaceSingularities kPair{.abscissa = 0.0, .height = 1.0};
constexpr double kDiffusion = 0.0880163316910748694436701103991294;  // exp(-1 / (4 t)) / (2 sqrt(pi) t^(3/2)) at 2
constexpr double kLogarithm = -1.27036284546147817002374421154057;   // -gamma - ln 2
constexpr double kErfc = 0.663795997553658787145701771941832;        // 1 - exp(2) erfc(sqrt(2))
constexpr double kBessel = 0.223890779141235668051827454649948;      // J_0(2)
constexpr double kBesselFar = 0.0558123276692518150047504785294339;  // J_0(50)
constexpr double kBesselFarther = 0.0247866861524201746;            // J_0(1000)
constexpr double kSine = 0.909297426825681695396019865911744;        // sin 2

// The value within the tolerance, and the estimate neither above it nor far below the true error.
auto near(double wanted, double tolerance) {
    return [=](const LaplaceEstimate& e) { return std::abs(e.value - wanted) <= tolerance && e.error <= tolerance && std::abs(e.value - wanted) <= 10.0 * e.error; };
}
auto diffusion(C s) -> Result<C> { return elementary::exp(-elementary::sqrt(s)); }
auto step_at_one(C s) -> Result<C> { return elementary::exp(-s) / s; }
auto bessel(C s) -> Result<C> { return 1.0 / (elementary::sqrt(s + C{0.0, 1.0}) * elementary::sqrt(s - C{0.0, 1.0})); }
auto sine(C s) -> Result<C> { return 1.0 / (s * s + 1.0); }
auto nothing(C) -> Result<C> { return C{}; }

// Whether the bound holds the number, given to 59 digits, and is below 2^-bits.
auto holds_digits(std::string_view text, std::int64_t bits) {
    return [=](const balls::Bounded& v) {
        const Ball wanted = BigFloat::from_string(text, 240).transform([](const BigFloat& x) { return widened(balls::from_bigfloat(x), balls::power_of_two(-190)); }).value_or(Ball{});
        return overlap(real_ball(widened(balls::from_bigfloat(v.middle), balls::upper_bound(balls::from_bigfloat(v.radius)))), real_ball(wanted)) && balls::from_bigfloat(v.radius).top() < -bits;
    };
}
constexpr std::string_view kDiffusionDigits = "0.0880163316910748694436701103991294132775787950939279874138673";
constexpr std::string_view kSineDigits = "0.909297426825681695396019865911744842702254971447890268378973";
auto two() -> BigRational { return BigRational::from_int(2); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.laplace_inversion")
        .test("hyperbola",
              [](TestContext& t) {
                  t.expect_that(inverse_laplace_at(diffusion, 2.0, kOnAxis), near(kDiffusion, 1e-12), "exp(-sqrt(s))");
                  t.expect_that(inverse_laplace_at([](C s) -> Result<C> { return elementary::log(s) / s; }, 2.0, kOnAxis), near(kLogarithm, 1e-11), "ln(s) / s");
                  t.expect_that(inverse_laplace_at([](C s) -> Result<C> { return 1.0 / (s * (1.0 + elementary::sqrt(s))); }, 2.0, kOnAxis), near(kErfc, 1e-11), "1 / (s (1 + sqrt(s)))");
                  t.expect_that(inverse_laplace_at(sine, 2.0, kPair), near(kSine, 1e-9), "1 / (s^2 + 1)");
                  t.expect_that(inverse_laplace_at([](C s) -> Result<C> { return 1.0 / (s - 3.0); }, 2.0, {.abscissa = 3.0, .height = 0.0}), near(std::exp(6.0), 1e-8), "1 / (s - 3)");
                  t.expect_that(inverse_laplace_at(nothing, 2.0, kOnAxis), near(0.0, 0.0), "0");
              })
        .test("line",
              [](TestContext& t) {
                  t.expect_that(inverse_laplace_at(diffusion, 2.0), near(kDiffusion, 1e-9), "exp(-sqrt(s))");
                  t.expect_that(inverse_laplace_at(bessel, 2.0), near(kBessel, 1e-9), "J_0(2)");
                  // The singularities i and -i lie too high for the hyperbola at t = 50.
                  t.expect_that(inverse_laplace_at(bessel, 50.0, kPair), near(kBesselFar, 1e-7), "J_0(50)");
                  // At t = 1000 they are above what is looked at when the height is not given.
                  t.expect_that(inverse_laplace_at(bessel, 1000.0, kPair), near(kBesselFarther, 1e-6), "J_0(1000)");
                  t.expect_error(inverse_laplace_at(bessel, 16000.0, kPair), MathError::not_implemented, "J_0(16000)");
                  // tanh(s / 2) / s: 1 and -1 in turn, singular at all odd multiples of pi i.
                  t.expect_that(inverse_laplace_at([](C s) -> Result<C> { return elementary::tanh(s / 2.0) / s; }, 2.25), near(1.0, 1e-4), "a square wave");
                  t.expect_that(inverse_laplace_at(step_at_one, 0.5), [](const LaplaceEstimate& e) { return std::abs(e.value) < 2e-14 && e.error < 1e-14; }, "a step at 1, before it: 10^-14 f(5 / 2) is left");
                  t.expect_that(inverse_laplace_at(step_at_one, 2.0), near(1.0, 1e-6), "a step at 1, after it");
                  t.expect_error(inverse_laplace_at(step_at_one, 1.000001), MathError::not_converged, "next to the step");
                  t.expect_that(inverse_laplace_at(nothing, 2.0), near(0.0, 0.0), "0");
              })
        .test("contour",
              [](TestContext& t) {
                  t.expect_that(laplace_contour(2.0, 12), [](const std::vector<LaplaceNode>& nodes) {
                      const double sum = std::ranges::fold_left(nodes, 0.0, [](double v, const LaplaceNode& n) { return v + (n.weight * elementary::exp(-elementary::sqrt(n.s))).real(); });
                      return nodes.size() == 12 && std::abs(sum - kDiffusion) < 1e-11;
                  }, "12 points");
                  t.expect_error(laplace_contour(2.0, 0), MathError::domain_error, "no points");
                  t.expect_error(laplace_contour(0.0, 12), MathError::domain_error, "t = 0");
                  t.expect_error(laplace_contour(1e3, 12, 1.0), MathError::overflow, "exp(1000)");
              })
        .test("formula",
              [](TestContext& t) {
                  const Expr s = Expr::symbol("s");
                  const Expr f = Expr::power(Expr::sum({Expr::power(s, Expr::integer(2)), Expr::integer(1)}), Expr::integer(-1));
                  t.expect_that(inverse_laplace_at(f, "s", 2.0), near(kSine, 1e-9), "1 / (s^2 + 1)");
                  t.expect_error(inverse_laplace_at(Expr::symbol("a"), "s", 2.0), MathError::domain_error, "another symbol");
              })
        .test("from_real",
              [](TestContext& t) {
                  t.expect_that(inverse_laplace_from_real([](double s) -> Result<double> { return std::exp(-std::sqrt(s)); }, 2.0), near(kDiffusion, 1e-4), "exp(-sqrt(s))");
                  t.expect_that(inverse_laplace_from_real([](double s) -> Result<double> { return 1.0 / (s - 3.0); }, 2.0, 3.0), near(std::exp(6.0), 0.1), "1 / (s - 3)");
                  t.expect_error(inverse_laplace_from_real([](double s) -> Result<double> { return 1.0 / (s - s); }, 2.0), MathError::domain_error, "infinite values");
              })
        .test("big",
              [](TestContext& t) {
                  const auto image = [](const ComplexArithmetic& a, const ComplexBall& s) { return a.exp(-a.sqrt(s)); };
                  t.expect_that(big_inverse_laplace_at(image, two(), kOnAxis, 180), holds_digits(kDiffusionDigits, 170), "exp(-sqrt(s))");
                  const auto pair = [](const ComplexArithmetic& a, const ComplexBall& s) { return a.divide(balls::complex_ball(1), a.add(a.multiply(s, s), balls::complex_ball(1))); };
                  t.expect_that(big_inverse_laplace_at(pair, two(), kPair, 180), holds_digits(kSineDigits, 170), "1 / (s^2 + 1)");
                  const auto real = [](const Arithmetic& a, const Ball& s) { return a.exp(-a.sqrt(s)); };
                  t.expect_that(big_inverse_laplace_from_real(real, two(), 0.0, 100), holds_digits(kDiffusionDigits, 95), "exp(-sqrt(s)) from real s");
                  t.expect_error(big_inverse_laplace_at(pair, two(), {}, 100), MathError::domain_error, "no height");
                  t.expect_error(big_inverse_laplace_at(pair, two(), {.abscissa = 0.0, .height = 501.0}, 100), MathError::not_implemented, "too high");
                  t.expect_error(big_inverse_laplace_from_real(real, two(), 0.0, 1001), MathError::not_implemented, "too many bits");
              })
        .test("refusals",
              [](TestContext& t) {
                  t.expect_error(inverse_laplace_at(diffusion, 0.0), MathError::domain_error, "t = 0");
                  t.expect_error(inverse_laplace_at(diffusion, 1.0, {.abscissa = 0.0, .height = -1.0}), MathError::domain_error, "a height below 0");
                  t.expect_error(inverse_laplace_at(LaplaceImage{}, 1.0), MathError::domain_error, "no function");
                  t.expect_error(inverse_laplace_at([](C s) -> Result<C> { return 1.0 / (s + C{0.0, 1.0}); }, 1.0), MathError::domain_error, "f is not real");
                  t.expect_error(inverse_laplace_at([](C) -> Result<C> { return make_error<C>(MathError::overflow); }, 1.0), MathError::overflow, "an error of F");
              })
        .run();
}
