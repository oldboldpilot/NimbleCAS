// Tests for nimblecas.lame_equation: sn, cn and dn solve the equation for nu = 1 and h = 1 + k^2, 1 and k^2. Values from mpmath.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.lame_equation;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using Complex = std::complex<double>;

namespace {

const WideReal kQuarter{0.25};
auto near(double a, double b) -> bool { return std::abs(a - b) <= 4e-16 * std::abs(b); }

auto periods(TestContext& t) -> void {
    const QuarterPeriods p = wide_quarter_periods(kQuarter);
    t.expect(near(p.real.to_double(), 1.6857503548125960429) && near(p.imaginary.to_double(), 2.1565156474996432354), "K and K' for k^2 = 1/4");
    const QuarterPeriods q = wide_quarter_periods(WideReal{0.5});
    t.expect(near(q.real.to_double(), 1.8540746773013719184) && q.real == q.imaginary, "k^2 = 1/2");
    const WideComplex phase = wide_jacobi_phase(WideReal{0.75}, kQuarter);
    t.expect(near(phase.re.to_double(), 0.67011132822387532999) && near(phase.im.to_double(), 0.74226060638163576636), "sn and cn at 3/4");
    t.expect(wide_jacobi_phase(WideReal{}, kQuarter) == WideComplex{WideReal{}, WideReal{1.0}}, "at 0");
}

auto solutions(TestContext& t) -> void {
    const LameEquation sn{WideReal{1.25}, WideReal{0.5}, kQuarter};
    const LameEquation cn{WideReal{1.0}, WideReal{0.5}, kQuarter};
    const WideComplex z{Complex{0.5, 2.5}};  // beyond the first pole, 2.16 i
    const auto value = [](const LameJet& v) { return v.value.rounded(); };
    const auto is = [](Complex want) { return [want](Complex v) { return std::abs(v - want) <= 4e-16 * std::abs(want); }; };
    t.expect_that(lame_continued(sn, WideComplex{}, {WideBall{0.0}, WideBall{1.0}}, z, 60).and_then(value), is(Complex{2.9250103238104114122, -1.7213689052551282688}), "sn");
    t.expect_that(lame_continued(cn, WideComplex{}, {WideBall{1.0}, WideBall{0.0}}, z, 60).and_then(value), is(Complex{-1.7993450553221393269, -2.7982525108593187315}), "cn");
    t.expect_that(lame_continued(sn, z, {WideBall{1.0}, WideBall{0.0}}, z, 0).and_then(value), is(1.0), "no way to go");
    const LameJet start{WideBall{0.0}, WideBall{1.0}};
    t.expect_error(lame_continued({WideReal{1.0}, WideReal{1.0}, WideReal{1.0}}, WideComplex{}, start, z, 60), MathError::domain_error, "k = 1");
    t.expect_error(lame_continued(sn, WideComplex{}, start, WideComplex{WideReal{}, wide_quarter_periods(kQuarter).imaginary}, 60), MathError::domain_error, "at a pole");
    t.expect_error(lame_continued(sn, WideComplex{}, start, z, 2), MathError::not_implemented, "too few steps");
    t.expect_error(lame_continued(sn, WideComplex{}, start, WideComplex{Complex{0.0, 3.0}}, 60), MathError::not_implemented, "through a pole");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.lame_equation").test("periods", periods).test("solutions", solutions).run(); }
