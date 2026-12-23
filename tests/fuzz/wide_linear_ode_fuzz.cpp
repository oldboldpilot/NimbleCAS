// Fuzz tests for nimblecas.wide_linear_ode (Code Policy Rule 76). The laws: the way back, a detour that does not
// go around a singular point, and Abel's identity for the Wronskian.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.wide_linear_ode;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

auto same(const WideBall& a, const WideBall& b) -> bool {
    const WideComplex gap = a.value() - b.value();
    return gap.is_zero() || gap.exponent() <= std::max(a.error(), b.error()) + 2;
}

// (z - s) w'' + (q0 + q1 z) w' + (r0 + r1 z) w = 0.
auto continuation(Complex s, const std::vector<Complex>& c, Complex from, Complex to, Complex w) -> fuzz::Verdict {
    const WideLinearOde ode{{WideComplex{-s}, WideComplex{1.0}}, {WideComplex{c.front()}, WideComplex{c.at(1)}}, {WideComplex{c.at(2)}, WideComplex{c.back()}}, {WideComplex{s}}};
    const WideComplex a{from};
    const WideComplex b{to};
    const BallJet start{WideBall{WideComplex{w}}, WideBall{1.0}};
    const auto end = ode_continued(ode, a, start, b, 1.0);
    if (!end) {
        return end.error_or(MathError::overflow) == MathError::domain_error || end.error_or(MathError::overflow) == MathError::not_implemented ? fuzz::skip() : fuzz::Verdict{"an error"};
    }
    if (end->value.failure()) {
        return fuzz::Verdict{"a failure inside a value"};
    }
    const auto back = ode_continued(ode, b, *end, a, 1.0);
    if (!back || !same(back->value, start.value) || !same(back->derivative, start.derivative)) {
        return fuzz::Verdict{"the way back"};
    }
    // Over a third point on the side of the line that does not hold s.
    const Complex across = (to - from) * Complex{0.0, 0.25};
    const double side = std::imag((s - from) * std::conj(to - from));
    const Complex over = 0.5 * (from + to) + (side > 0.0 ? -across : across);
    const auto detour = ode_continued(ode, a, start, WideComplex{over}, 1.0).and_then([&](const BallJet& j) { return ode_continued(ode, WideComplex{over}, j, b, 1.0); });
    if (detour && (!same(detour->value, end->value) || !same(detour->derivative, end->derivative))) {
        return fuzz::Verdict{"a detour"};
    }
    // Abel: W(b) / W(a) = exp(-int Q / P) = exp(-q1 (b - a)) ((b - s) / (a - s))^-(q0 + q1 s).
    const auto other = ode_continued(ode, a, {WideBall{1.0}, WideBall{0.0}}, b, 1.0);
    if (!other) {
        return fuzz::Verdict{"another solution"};
    }
    const WideBall wronskian = other->value * end->derivative - other->derivative * end->value;
    const WideComplex ratio = (b - WideComplex{s}) / (a - WideComplex{s});
    const WideComplex q1{c.at(1)};
    const WideComplex exact = wide_exp(-q1 * (b - a)) * wide_exp(-(WideComplex{c.front()} + q1 * WideComplex{s}) * wide_log(ratio));
    return same(wronskian, WideBall{exact}.widened(exact.exponent() - 470)) ? fuzz::pass() : fuzz::Verdict{"the Wronskian"};
}

}  // namespace

auto main() -> int {
    const auto part = fuzz::mapped(fuzz::integers(-192, 192), [](std::int64_t n) { return static_cast<double>(n) / 64.0; });
    const auto point = fuzz::complex_of(part, part);
    return fuzz::Suite("fuzz: nimblecas.wide_linear_ode", 40).function("ode_continued", continuation, point, fuzz::vectors_of(point, 4, 4), point, point, point).run();
}
