// Fuzz tests for nimblecas.backward_sde (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.backward_sde;
import nimblecas.evalnum;
import nimblecas.expr_operators;
import nimblecas.expr_points;
import nimblecas.fuzz;
import nimblecas.rng;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto s(std::string_view name) -> Expr { return Expr::symbol(std::string{name}); }
auto n(std::int64_t v) -> Expr { return Expr::integer(v); }

struct Drawn {
    LinearBackward equation;
    std::array<double, 4> numbers;  // drift, noise, a, b
};
auto draw(std::uint64_t seed) -> Drawn {
    fuzz::Source source(seed);
    const auto halves = [&](std::int64_t lo, std::int64_t hi) { return fuzz::integers(lo, hi).draw(source); };
    const auto drift = halves(-2, 2);
    const auto noise = halves(0, 2);
    const auto a = halves(-2, 2);
    const auto b = halves(-2, 2);
    const auto terms = [&] {
        Expr sum = n(0);
        const auto count = halves(0, 2);
        for (std::int64_t i = 0; i < count; ++i) {
            const auto c = halves(-3, 3);
            const auto power = halves(0, 3);
            sum = sum + n(c) * Expr::power(s("x"), n(power)) * exp_of(n(halves(-1, 1)) * s("x") / n(2));
        }
        return sum;
    };
    const Expr source_term = terms();
    return {.equation = {.drift = n(drift) / n(2), .noise = n(noise) / n(2), .a = n(a) / n(2), .b = n(b) / n(2), .source = source_term, .terminal = terms(), .horizon = n(1)},
            .numbers = {static_cast<double>(drift) / 2, static_cast<double>(noise) / 2, static_cast<double>(a) / 2, static_cast<double>(b) / 2}};
}
auto value(const Expr& u, double t, double x) -> double { return eval_double(u, {{"t", t}, {"x", x}}).value_or(std::nan("")); }

auto linear(std::uint64_t seed) -> fuzz::Verdict {
    const auto drawn = draw(seed);
    const auto& e = drawn.equation;
    const auto u = solve_linear_backward(e);
    if (!u) {
        return "refused";
    }
    const BackwardEquation equation{.drift = e.drift, .noise = e.noise, .driver = e.a * s("y") + e.b * s("z") + e.source};
    if (!testing::same_values(semilinear_residual(equation, *u), n(0), 1.0, 1e-7)) {
        return "the equation";
    }
    return holds(std::abs(value(*u, 1.0, 0.7) - value(e.terminal, 1.0, 0.7)) < 1e-8 && !semilinear_residual({.drift = e.drift, .noise = e.noise, .driver = n(0), .names = {.value = "x"}}, *u),
                 "the terminal value");
}
auto quadratic(std::int64_t g, std::int64_t slope, std::int64_t noise) -> fuzz::Verdict {
    const LinearBackward e{.drift = s("m"), .noise = n(noise), .a = n(0), .b = n(0), .source = n(0), .terminal = n(slope) * s("x"), .horizon = n(1)};
    const auto u = solve_quadratic_backward(e, n(g) / n(2));
    if (g == 0) {
        return holds(u == std::unexpected(MathError::undefined_value), "gamma = 0");
    }
    const BackwardEquation equation{.drift = e.drift, .noise = e.noise, .driver = n(g) * s("z") * s("z") / n(4)};
    return holds(u && testing::same_values(semilinear_residual(equation, *u), n(0), 1.0, 1e-7) && testing::same_values(backward_control(equation, *u), n(noise * slope)), "the equation");
}
// Both schemes against the closed form.
auto problem_of(const Drawn& d) -> BackwardProblem {
    const auto [drift, noise, a, b] = d.numbers;
    return {.drift = [drift](double, double) { return drift; },
            .noise = [noise](double, double) { return noise; },
            .driver = [a, b, source = d.equation.source](double, double x, double y, double z) { return a * y + b * z + value(source, 0.0, x); },
            .terminal = [terminal = d.equation.terminal](double x) { return value(terminal, 0.0, x); },
            .start = 0.3,
            .horizon = 1.0};
}
auto grid(std::uint64_t seed) -> fuzz::Verdict {
    const auto d = draw(seed);
    const auto u = solve_linear_backward(d.equation);
    if (!u) { return "solve_linear_backward gives an error"; }
    const BackwardEquation equation{.drift = d.equation.drift, .noise = d.equation.noise, .driver = n(0)};
    const auto got = solve_backward_grid(problem_of(d), {.steps = 8, .points = 61});
    if (!got) { return "solve_backward_grid gives an error"; }
    const double want = value(*u, 0.0, 0.3);
    const auto backward_control_result = backward_control(equation, *u);
    if (!backward_control_result) { return "backward_control gives an error"; }
    const double control = value(*backward_control_result, 0.0, 0.3);
    return holds(std::abs(got->value - want) <= got->value_error + 1e-6 * (1 + std::abs(want)) && std::abs(got->control - control) <= got->control_error + 1e-6 * (1 + std::abs(control)),
                 std::format("{} +- {} for {}, control {} +- {} for {}", got->value, got->value_error, want, got->control, got->control_error, control));
}
auto regression(std::uint64_t seed) -> fuzz::Verdict {
    auto d = draw(seed);
    auto p = problem_of(d);
    // No driver, a linear terminal value: no bias, so that only the noise is left.
    const auto [drift, noise, a, b] = d.numbers;
    p.driver = [](double, double, double, double) { return 0.0; };
    p.terminal = [](double x) { return 2.0 * x - 1.0; };
    auto rng = Rng::seeded(seed);
    const auto got = solve_backward_regression(p, {.paths = 100, .batches = 16, .steps = 3, .degree = 1}, rng);
    if (!got) { return "solve_backward_regression gives an error"; }
    return holds(std::abs(got->value - (2 * (0.3 + drift) - 1)) <= 8 * got->value_error + 1e-9 && std::abs(got->control - 2 * noise) <= 8 * got->control_error + 1e-9 &&
                     !solve_backward_regression(p, {.batches = 1}, rng),
                 std::format("{} +- {}, {} +- {}", got->value, got->value_error, got->control, got->control_error));
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.backward_sde", 40)
        .function("semilinear_residual", linear, seeds)
        .function("solve_linear_backward", linear, seeds)
        .function("backward_control", quadratic, fuzz::integers(-3, 3), fuzz::integers(-3, 3), fuzz::integers(0, 3))
        .function("solve_quadratic_backward", quadratic, fuzz::integers(-3, 3), fuzz::integers(-3, 3), fuzz::integers(0, 3))
        .function("solve_backward_grid", grid, seeds)
        .function("solve_backward_regression", regression, seeds)
        .run();
}
