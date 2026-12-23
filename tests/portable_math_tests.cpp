// Known answers for nimblecas.portable_math, from mpmath with 40 digits.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.portable_math;
import nimblecas.rng;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

auto close(const Result<double>& r, double expected, double tolerance = 1e-15) -> bool {
    return r && std::abs(*r - expected) <= tolerance * std::abs(expected);
}
auto refused(const Result<double>& r, MathError error) -> bool {
    return !r && r.error() == error;
}

auto logarithms(TestContext& t) -> void {
    t.expect(close(portable_log(0x1p-1074), -0x1.74385446d71c3p+9), "smallest subnormal");
    t.expect(close(portable_log(1.5), 0x1.9f323ecbf984cp-2), "1.5");
    t.expect(close(portable_log(0x1.6a09e667f3bcdp0), 0x1.62e42fefa39f0p-2), "sqrt 2");
    t.expect(close(portable_log(0x1.fffffffffffffp-1), -0x1p-53), "just below 1");
    t.expect(close(portable_log(0x1.921fb54442d18p1), 0x1.250d048e7a1bdp+0), "pi");
    t.expect(close(portable_log(std::numeric_limits<double>::max()), 0x1.62e42fefa39efp+9), "max");
    t.expect(portable_log(1.0) == 0.0, "1");
    for (const double bad : {0.0, -1.0, kInf, std::nan("")}) {
        t.expect(refused(portable_log(bad), MathError::domain_error), "outside the domain");
    }
}

auto exponentials(TestContext& t) -> void {
    t.expect(close(portable_exp(1.0), 0x1.5bf0a8b145769p+1), "e");
    t.expect(close(portable_exp(-1.0), 0x1.78b56362cef38p-2), "1/e");
    t.expect(close(portable_exp(0x1p-30), 0x1.0000000400000p+0), "2^-30");
    t.expect(close(portable_exp(0x1.62ep9), 0x1.ef85a11e73f2dp+1023), "709.75");
    t.expect(close(portable_exp(-0x1.6p9), 0x1.44a3824e5285fp-1016), "-704");
    t.expect(portable_exp(-0x1.74p9) == 0x0.0000000000002p-1022, "-744, a subnormal");
    t.expect(close(portable_exp(10.0), 0x1.5829dcf950560p+14), "10");
    t.expect(portable_exp(0.0) == 1.0, "0");
    t.expect(portable_exp(-1e300) == 0.0, "far below");
    t.expect(refused(portable_exp(709.79), MathError::overflow), "709.79");
    t.expect(refused(portable_exp(1e300), MathError::overflow), "far above");
    t.expect(refused(portable_exp(-kInf), MathError::domain_error), "-infinity");
}

auto powers(TestContext& t) -> void {
    t.expect(close(portable_pow(2.0, 0.5), 0x1.6a09e667f3bcdp+0), "sqrt 2");
    t.expect(close(portable_pow(10.0, 300.0), 0x1.7e43c8800759cp+996, 1e-12), "10^300");
    t.expect(portable_pow(0.0, 0.0) == 1.0, "0^0");
    t.expect(portable_pow(0.0, 2.0) == 0.0, "0^2");
    t.expect(portable_pow(0.5, 1e300) == 0.0, "underflow");
    t.expect(refused(portable_pow(0.0, -1.0), MathError::domain_error), "0^-1");
    t.expect(refused(portable_pow(-1.0, 2.0), MathError::domain_error), "a negative base");
    t.expect(refused(portable_pow(2.0, 1e300), MathError::overflow), "overflow");
}

// Moments, within five standard errors for 40000 draws.
auto variates(TestContext& t) -> void {
    Rng rng = Rng::seeded(7);
    constexpr int kDraws = 40'000;
    double sum = 0.0;
    double squares = 0.0;
    double gammas = 0.0;
    double gamma_squares = 0.0;
    for (int i = 0; i < kDraws; ++i) {
        const double x = portable_normal(rng);
        sum += x;
        squares += x * x;
        const double g = portable_gamma(2.5, rng).value_or(kInf);
        gammas += g;
        gamma_squares += g * g;
    }
    t.expect(std::abs(sum / kDraws) < 0.025, "normal mean 0");
    t.expect(std::abs(squares / kDraws - 1.0) < 0.036, "normal variance 1");
    t.expect(std::abs(gammas / kDraws - 2.5) < 0.04, "gamma mean 2.5");
    t.expect(std::abs(gamma_squares / kDraws - 8.75) < 0.4, "gamma second moment 8.75");
    t.expect(refused(portable_gamma(0.5, rng), MathError::domain_error), "shape below 1");
}

}  // namespace

auto main() -> int {
    return TestSuite("portable_math")
        .test("logarithms", logarithms)
        .test("exponentials", exponentials)
        .test("powers", powers)
        .test("variates", variates)
        .run();
}
