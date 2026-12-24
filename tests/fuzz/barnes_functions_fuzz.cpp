// Fuzz tests for nimblecas.barnes_functions (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A value with few bits has to hold the one with many bits at a point of the argument's ball. The functional equations are taken with the first period, while the
// module steps with the largest one, and with a period divided into two.

import std;
import nimblecas.core;
import nimblecas.bigfloat;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.fuzz;
import nimblecas.barnes_functions;

using namespace nimblecas;
using balls::Ball;
using balls::complex_ball;
using balls::ComplexArithmetic;
using balls::ComplexBall;

namespace {

using C = std::complex<double>;
using Periods = std::vector<Ball>;
auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

struct Case {
    std::vector<double> periods;
    C w;
    C s;
    std::int64_t bits = 60;
    std::int64_t width = 60;  // the radius of w is 2^-width; none above 80
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("[w ({}, {}), s ({}, {}), periods {}, {} bits, radius 2^-{}]", w.real(), w.imag(), s.real(), s.imag(), fuzz::show(periods), bits, width);
    }
};
auto cases(std::uint64_t most) -> fuzz::Domain<Case> {
    return {.draw = [=](fuzz::Source& s) {
        const auto eighths = [&](std::int64_t lo, std::int64_t hi) { return static_cast<double>(static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(hi - lo + 1))) + lo) / 8.0; };
        Case c;
        const std::uint64_t count = s.below(most) + 1;
        for (std::uint64_t k = 0; k < count; ++k) {
            c.periods.push_back(eighths(3, 24));
        }
        const double x = eighths(-20, 60);
        const double y = s.below(3) == 0 ? 0.0 : eighths(-24, 24);
        c.w = {x, y};
        const double u = eighths(-20, 44);
        const double v = s.below(2) == 0 ? 0.0 : eighths(-16, 16);
        c.s = {u, v};
        c.bits = static_cast<std::int64_t>(s.below(50)) + 40;
        c.width = static_cast<std::int64_t>(s.below(80)) + 30;
        return c;
    }};
}
auto periods_of(const Case& c) -> Periods { return c.periods | std::views::transform(balls::from_double) | std::ranges::to<std::vector>(); }
auto others(const Periods& p) -> Periods { return p | std::views::drop(1) | std::ranges::to<std::vector>(); }
auto shifted(const ComplexArithmetic& a, const ComplexBall& w, const Ball& p) -> ComplexBall { return a.add(w, real_ball(p)); }
// Also for r = 0: Gamma_0(w) = 1 / w and zeta_0(s, w) = w^-s.
auto log_gamma_of(const ComplexArithmetic& a, const ComplexBall& w, const Periods& p) -> ComplexBall { return p.empty() ? -a.log(w) : balls::log_multiple_gamma(a, w, p); }
auto zeta_of(const ComplexArithmetic& a, const ComplexBall& s, const ComplexBall& w, const Periods& p) -> ComplexBall { return p.empty() ? a.pow(w, -s) : balls::multiple_zeta(a, s, w, p); }

using Function = std::function<ComplexBall(const ComplexArithmetic&, const ComplexBall&)>;
auto included(const Case& c, const Function& f) -> bool {
    const bool exact = c.width > 80;
    const ComplexBall few = f(ComplexArithmetic{c.bits}, exact ? complex_ball(c.w) : widened(complex_ball(c.w), balls::power_of_two(-c.width)));
    const double half = std::ldexp(0.5, static_cast<int>(-c.width));
    const ComplexBall point = exact ? complex_ball(c.w) : ComplexArithmetic{400}.add(complex_ball(c.w), complex_ball(C{half, -half}));
    const ComplexBall many = f(ComplexArithmetic{c.bits + 60}, point);
    if (exact && few.usable() && balls::Radius{few.re.r + few.im.r}.top() > std::max<std::int64_t>(upper_bound(few).top(), 0) - c.bits + 40) {
        return false;
    }
    return !(few.usable() && many.usable()) || overlap(few, many);
}

auto gammas(const Case& c) -> fuzz::Verdict {
    const Periods p = periods_of(c);
    if (!included(c, [&](const ComplexArithmetic& a, const ComplexBall& w) { return balls::log_multiple_gamma(a, w, p); })) {
        return "log_multiple_gamma: outside or not sharp";
    }
    const ComplexArithmetic a{c.bits + 20};
    const ComplexBall w = complex_ball(c.w);
    const ComplexBall value = balls::log_multiple_gamma(a, w, p);
    if (value.failure()) {
        // Only on the lattice -(n_1 p_1 + ..).
        return holds(c.w.imag() == 0.0 && c.w.real() <= 0.0 && value.failure() == MathError::domain_error, "a failure away from the poles");
    }
    if (!overlap(a.subtract(value, balls::log_multiple_gamma(a, shifted(a, w, p.front()), p)), log_gamma_of(a, w, others(p)))) {
        return "the step by the first period";
    }
    Periods doubled = p;
    doubled.front() = balls::scaled(p.front(), 1);
    if (!overlap(value, a.add(balls::log_multiple_gamma(a, w, doubled), balls::log_multiple_gamma(a, shifted(a, w, p.front()), doubled)))) {
        return "the multiplication formula";
    }
    // log Gamma_r(3 w | 3 p) = log Gamma_r(w | p) - log(3) zeta_r(0, w | p).
    const Periods larger = p | std::views::transform([&](const Ball& v) { return a.real().multiply(v, balls::whole(3)); }) | std::ranges::to<std::vector>();
    const ComplexBall change = a.multiply(balls::multiple_zeta(a, complex_ball(0), w, p), a.real().log(balls::whole(3)));
    return holds(overlap(balls::log_multiple_gamma(a, a.multiply(w, balls::whole(3)), larger), a.subtract(value, change)), "homogeneity");
}

auto zetas(const Case& c) -> fuzz::Verdict {
    const Periods p = periods_of(c);
    const ComplexBall s = complex_ball(c.s);
    if (!included(c, [&](const ComplexArithmetic& a, const ComplexBall& w) { return balls::multiple_zeta(a, s, w, p); })) {
        return "multiple_zeta: outside or not sharp";
    }
    const ComplexArithmetic a{c.bits + 20};
    const ComplexBall w = complex_ball(c.w);
    const ComplexBall value = balls::multiple_zeta(a, s, w, p);
    const bool pole = c.s.imag() == 0.0 && c.s.real() >= 1.0 && c.s.real() <= static_cast<double>(p.size()) && c.s.real() == std::floor(c.s.real());
    if (value.failure()) {
        return holds(value.failure() == MathError::domain_error && (pole || (c.w.imag() == 0.0 && c.w.real() <= 0.0)), "a failure away from the poles");
    }
    if (pole) {
        return "a value at a pole";
    }
    const ComplexBall lower = zeta_of(a, s, w, others(p));
    if (lower.usable() && !overlap(a.subtract(value, balls::multiple_zeta(a, s, shifted(a, w, p.front()), p)), lower)) {
        return "the step by the first period";
    }
    // The polynomial at s = 0, -1, .., and the series for a ball about the same s, which does not know that s is whole.
    const ComplexBall order = complex_ball(-static_cast<std::int64_t>(std::abs(c.s.real())));
    const ComplexBall polynomial = balls::multiple_zeta(a, order, w, p);
    const ComplexBall series = balls::multiple_zeta(a, widened(order, balls::power_of_two(-300)), w, p);
    return holds(polynomial.usable() && (!series.usable() || overlap(polynomial, series)), "s = 0, -1, ..");
}

auto sines(const Case& c) -> fuzz::Verdict {
    const Periods p = periods_of(c);
    const ComplexArithmetic a{c.bits + 20};
    const ComplexBall w = complex_ball(c.w);
    const ComplexBall value = balls::multiple_sine(a, w, p);
    const ComplexBall next = balls::multiple_sine(a, shifted(a, w, p.front()), p);
    if (!value.usable() || !next.usable()) {
        return holds(c.w.imag() == 0.0, "no value off the real axis");
    }
    if (p.size() == 1 && !overlap(value, a.multiply(a.sin_pi(a.divide(w, p.front())), balls::whole(2)))) {
        return "S_1";
    }
    // S_1(w + p) = -S_1(w), and S_r(w + p_1) = S_r(w) / S_(r - 1)(w).
    const ComplexBall lower = p.size() == 1 ? complex_ball(-1) : balls::multiple_sine(a, w, others(p));
    if (lower.usable() && !overlap(a.multiply(next, lower), value)) {
        return "the step of S_r";
    }
    return holds(big_multiple_sine(w, p, c.bits).transform([&](const balls::ComplexBounded& b) {
        return overlap(widened(ComplexBall{balls::from_bigfloat(b.re), balls::from_bigfloat(b.im)}, upper_bound(balls::from_bigfloat(b.radius))), value);
    }).value_or(false), "big_multiple_sine");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.barnes_functions", 30)
        .law("log_multiple_gamma", gammas, cases(3))
        .law("multiple_zeta", zetas, cases(2))
        .law("multiple_sine", sines, cases(3))
        .law("big_multiple_sine", sines, cases(1))
        .excluded("big_log_multiple_gamma", "to_precision of the ball, whose laws are above")
        .excluded("big_multiple_gamma", "to_precision of the ball, whose laws are above")
        .excluded("big_multiple_zeta", "to_precision of the ball, whose laws are above")
        .run();
}
