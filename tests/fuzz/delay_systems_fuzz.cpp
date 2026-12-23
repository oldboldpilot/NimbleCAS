// Fuzz tests for nimblecas.delay_systems (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.odesolve;
import nimblecas.fuzz;
import nimblecas.delay_systems;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using Vector = std::vector<double>;

// u = cos(w t) + 2 and v = exp(-t/3) solve an equation that is made for them, with a delay that depends on time and on the state,
// and with the slope of u at one of them.
auto manufactured(double w, double a, double b, double c, bool neutral) -> Verdict {
    const auto exact = [w](double t) { return Vector{std::cos(w * t) + 2.0, std::exp(-t / 3.0)}; };
    const auto slope = [w](double t) { return Vector{-w * std::sin(w * t), -std::exp(-t / 3.0) / 3.0}; };
    const auto by_time = [a](double t) { return t - a * (1.1 + std::sin(t)); };
    const auto by_state = [b](double t, double u) { return t - b * u * u; };
    DelayProblem p{.rhs = [=](double t, std::span<const double> y, const DelayedValues& late, std::span<double> out) -> Result<void> {
                       const double second = by_state(t, exact(t).front());
                       const double n = neutral ? 0.5 * (late.slopes.front().front() - slope(t - 0.7).front()) : 0.0;
                       out.front() = slope(t).front() + c * (late.values.front().front() * y.back() - exact(by_time(t)).front() * exact(t).back()) + n;
                       out.back() = slope(t).back() + c * (late.values.back().back() - exact(second).back()) - (y.back() - exact(t).back());
                       return {};
                   },
                   .values_at = {[=](double t, std::span<const double>) -> Result<double> { return by_time(t); }, [=](double t, std::span<const double> y) -> Result<double> { return by_state(t, y.front()); }},
                   .history = exact,
                   .history_slope = slope};
    if (neutral) {
        p.slopes_at = {constant_delay(0.7)};
    }
    const auto y = solve_delay_system(p, 2.5, {.relative = 1e-8, .absolute = 1e-8});
    if (!y) {
        return "no solution";
    }
    for (const double t : {0.3, 1.1, 1.9, 2.5}) {
        const auto v = y->at(t);
        const auto s = y->slope(t);
        if (!s || std::abs(s->front() - slope(t).front()) + std::abs(s->back() - slope(t).back()) > 1e-4) {
            return "DelaySolution::slope";
        }
        if (!v || std::abs(v->front() - exact(t).front()) + std::abs(v->back() - exact(t).back()) > 2e-6) {
            return std::format("at {}: {}", t, v ? std::abs(v->front() - exact(t).front()) + std::abs(v->back() - exact(t).back()) : 0.0);
        }
    }
    // DelaySolution::steps counts the pieces, which end at each breaking point.
    return y->dimension() == 2 && y->steps() >= y->breaking_points().size() ? fuzz::pass() : Verdict{"DelaySolution::dimension or DelaySolution::steps"};
}
// y' = a y + b y(t - tau) with y = 1 before 0, one interval after the other as ordinary equations: the unknowns are the
// solution on each interval.
auto method_of_steps(double a, double b, double tau) -> Verdict {
    constexpr std::size_t count = 4;
    const OdeRhs all = [=](double, std::span<const double> y, std::span<double> out) -> Result<void> {
        double before = 1.0;
        for (auto&& [v, s] : std::views::zip(y, out)) {
            s = a * v + b * before;
            before = v;
        }
        return {};
    };
    // The start of each interval is the end of the one before.
    Vector starts{1.0};
    Vector ends;
    for (std::size_t k = 0; k < count; ++k) {
        const auto s = solve_ivp(all, 0.0, starts, tau, {.relative = 1e-11, .absolute = 1e-12});
        if (!s) {
            return fuzz::skip();
        }
        ends = s->final_state();
        starts.push_back(ends.back());
    }
    const DelayProblem p{.rhs = [=](double, std::span<const double> y, const DelayedValues& late, std::span<double> out) -> Result<void> {
                             out.front() = a * y.front() + b * late.values.front().front();
                             return {};
                         },
                         .values_at = {constant_delay(tau)},
                         .history = [](double) { return Vector{1.0}; }};
    const auto y = solve_delay_system(p, tau * count);
    const auto v = y.and_then([](const DelaySolution& s) { return s.at(s.final_time()); });
    if (!v || y->breaking_points().size() != count) {
        return "no solution, or breaking points missing";
    }
    const double miss = std::abs(v->front() - ends.back());
    return miss <= 1e-7 * (1.0 + std::abs(ends.back())) && miss <= 10.0 * y->error() + 1e-9 * (1.0 + std::abs(ends.back())) ? fuzz::pass() : Verdict{std::format("{} is not {}, estimate {}", v->front(), ends.back(), y->error())};
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("delay_systems", 8)
        .function("solve_delay_system", manufactured, fuzz::reals(0.3, 2.0), fuzz::reals(0.1, 1.0), fuzz::reals(0.02, 0.4), fuzz::reals(-1.0, 1.0), fuzz::one_of<bool>({false, true}))
        .law("solve_delay_system as ordinary equations", method_of_steps, fuzz::reals(-2.0, 1.0), fuzz::reals(-2.0, 2.0), fuzz::reals(0.2, 2.0))
        .function("constant_delay", [](double tau) { return constant_delay(tau)(1.0, {}); }, fuzz::any_real())
        .run();
}
