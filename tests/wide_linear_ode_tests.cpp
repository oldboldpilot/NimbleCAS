// Tests for nimblecas.wide_linear_ode: equations with solutions in closed form.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.wide_linear_ode;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto number(double x, double y = 0.0) -> WideComplex { return {WideReal{x}, WideReal{y}}; }
auto exact(const WideComplex& w, const WideComplex& slope) -> BallJet { return {WideBall{w}, WideBall{slope}}; }

// The value is within its own error of the reference, and has at least `bits` certain bits.
auto agrees(const WideBall& v, const WideComplex& reference, std::int64_t bits) -> bool {
    const WideComplex gap = v.value() - reference;
    return v.bits() >= bits && (gap.is_zero() || gap.exponent() <= std::max(v.error(), reference.exponent() - 495));
}

auto elementary(TestContext& t) -> void {
    // w'' = w: exp(z) far away in the plane, and the recessive exp(-z), whose error grows.
    const WideLinearOde growth{{number(1.0)}, {}, {number(-1.0)}, {}};
    const WideComplex far = number(20.0, -30.0);
    const auto up = ode_continued(growth, number(0.0), exact(number(1.0), number(1.0)), far, 10.0);
    t.expect(up && agrees(up->value, wide_exp(far), 400) && agrees(up->derivative, wide_exp(far), 400), "exp(z)");
    const auto down = ode_continued(growth, number(0.0), exact(number(1.0), number(-1.0)), number(40.0), 10.0);
    t.expect(down && agrees(down->value, wide_exp(number(-40.0)), 300) && down->value.bits() < 420, "exp(-z)");
    // z^2 w'' + z w' - w / 9 = 0: z^(1/3) along a line above the branch point.
    const WideLinearOde power{{number(0.0), number(0.0), number(1.0)}, {number(0.0), number(1.0)}, {WideComplex{WideReal::ratio(-1, 9)}}, {number(0.0)}};
    const WideComplex third{WideReal::ratio(1, 3)};
    const auto root = [&](const WideComplex& z) { return wide_pow(z, third); };
    const auto over = ode_continued(power, number(1.0, 0.25), exact(root(number(1.0, 0.25)), root(number(1.0, 0.25)) * third / number(1.0, 0.25)), number(-1.0, 0.25), 1.0);
    t.expect(over && agrees(over->value, root(number(-1.0, 0.25)), 400), "z^(1/3)");
    // (1 - z^2) w'' - 2 z w' + 2 w = 0: z itself, up to 2^-40 from the singular point 1.
    const WideLinearOde legendre{{number(1.0), number(0.0), number(-1.0)}, {number(0.0), number(-2.0)}, {number(2.0)}, {number(1.0), number(-1.0)}};
    const WideComplex near_one{WideReal{1.0} - WideReal{1.0}.scaled(-40)};
    const auto line = ode_continued(legendre, number(0.0), exact(number(0.0), number(1.0)), near_one, 1.0);
    t.expect(line && agrees(line->value, near_one, 350), "P_1");
}

auto errors_of_the_start(TestContext& t) -> void {
    const WideLinearOde growth{{number(1.0)}, {}, {number(-1.0)}, {}};
    const BallJet start{WideBall{1.0}.widened(-200), WideBall{1.0}.widened(-200)};
    const auto end = ode_continued(growth, number(0.0), start, number(10.0), 10.0);
    // exp(10) is below 2^15.
    t.expect(end && end->value.error() >= -186 && end->value.error() < -170, "an error grows with the solution");
    const auto same = ode_continued(growth, number(3.0), start, number(3.0), 10.0);
    t.expect(same && same->value.value() == number(1.0) && same->value.error() >= -200, "no step");
}

auto refusals(TestContext& t) -> void {
    const auto code = [](const Result<BallJet>& r) { return r ? std::optional<MathError>{} : std::optional{r.error()}; };
    const WideLinearOde power{{number(0.0), number(1.0)}, {}, {}, {number(0.0)}};
    const BallJet one = exact(number(1.0), number(0.0));
    t.expect(code(ode_continued(power, number(1.0), one, number(-1.0), 1.0)) == MathError::domain_error, "through a singular point");
    t.expect(code(ode_continued(power, number(1.0), one, number(0.0), 1.0)) == MathError::domain_error, "to a singular point");
    t.expect(code(ode_continued(power, number(1.0), one, number(1e100), 1.0)) == MathError::not_implemented, "far away");
    t.expect(code(ode_continued({}, number(1.0), one, number(2.0), 1.0)) == MathError::domain_error && code(ode_continued(power, number(1.0), one, number(2.0), 0.0)) == MathError::domain_error, "no equation, no step");
    t.expect(code(ode_continued(power, number(1.0), {WideBall{MathError::overflow}, WideBall{1.0}}, number(2.0), 1.0)) == MathError::overflow, "a failed start");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.wide_linear_ode").test("elementary solutions", elementary).test("errors of the start", errors_of_the_start).test("refusals", refusals).run();
}
