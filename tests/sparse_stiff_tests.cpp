// Tests for nimblecas.sparse_stiff against closed forms and SciPy (Radau with a tolerance of 1e-12).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.odesolve;
import nimblecas.sparse_newton;
import nimblecas.sparse_stiff;
import nimblecas.stationary;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using In = std::span<const double>;
using Out = std::span<double>;
using Done = Result<void>;
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr double kPi = std::numbers::pi;

auto robertson(TestContext& t) -> void {
    const OdeRhs f = [](double, In y, Out d) -> Done {
        d[0] = -0.04 * y[0] + 1e4 * y[1] * y[2];
        d[2] = 3e7 * y[1] * y[1];
        d[1] = -d[0] - d[2];
        return {};
    };
    const std::vector<double> times{0.0, 0.4, 40.0, 4000.0, 40000.0};
    const std::vector<std::vector<double>> known{{0.9851721138609888, 3.3863953789748744e-05, 0.014794022185221477},
                                                 {0.7158270687194159, 9.1855347645587e-06, 0.2841637457458215},
                                                 {0.1832022577769505, 8.94237125277751e-07, 0.816796847985928},
                                                 {0.038983377085651263, 1.6217683159169837e-07, 0.9610164607375231}};
    const auto s = solve_sparse_stiff(f, times, std::vector{1.0, 0.0, 0.0}, *banded_pattern(3, 2, 2), {.relative = 1e-7, .absolute = 1e-12});
    if (!s) {
        t.expect(false, "refused");
        return;
    }
    t.expect(s->states.size() == 5 && s->states.front() == std::vector{1.0, 0.0, 0.0}, "the start");
    for (const auto& [got, expected] : std::views::zip(s->states | std::views::drop(1), known)) {
        for (const auto [a, b] : std::views::zip(got, expected)) {
            t.expect(std::abs(a - b) < 1e-5 * b, std::format("{} instead of {}", a, b));
        }
    }
    t.expect(s->statistics.steps < 1500 && s->statistics.factorizations < s->statistics.steps, std::format("{} steps", s->statistics.steps));
}
auto heat(TestContext& t) -> void {
    // u_t = u_xx in differences: the sine decays with the rate 4 (n + 1)^2 sin^2(pi / (2 (n + 1))).
    constexpr std::size_t n = 2000;
    const double h = 1.0 / (n + 1.0);
    const OdeRhs f = [h](double, In y, Out d) -> Done {
        const double scale = 1.0 / (h * h);
        for (std::size_t i = 0; i < y.size(); ++i) {
            d[i] = -2.0 * scale * y[i];
        }
        for (auto [v, left] : std::views::zip(d.subspan(1), y)) {
            v += scale * left;
        }
        for (auto [v, right] : std::views::zip(d, y.subspan(1))) {
            v += scale * right;
        }
        return {};
    };
    std::vector<double> start;
    for (std::size_t i = 1; i <= n; ++i) {
        start.push_back(std::sin(kPi * static_cast<double>(i) * h));
    }
    const double rate = 4.0 / (h * h) * std::pow(std::sin(0.5 * kPi * h), 2.0);
    const auto s = solve_sparse_stiff(f, std::vector{0.0, 0.03, 0.1}, start, *banded_pattern(n, 1, 1), {});
    t.expect(s.has_value(), "2000 equations");
    for (const auto& [state, time] : std::views::zip(s->states, std::array{0.0, 0.03, 0.1})) {
        t.expect(std::abs(state.at(999) - start.at(999) * std::exp(-rate * time)) < 1e-5, "decays");
    }
    t.expect(s->statistics.evaluations < 3000, std::format("{} evaluations", s->statistics.evaluations));
}
auto directions(TestContext& t) -> void {
    // Backwards, with t in f, and values between the steps: y = cos(t^2).
    const OdeRhs f = [](double x, In y, Out d) -> Done {
        d[0] = -2.0 * x * y[1];
        d[1] = 2.0 * x * y[0];
        return {};
    };
    std::vector<double> times;
    for (int i = 0; i <= 40; ++i) {
        times.push_back(2.0 - 0.05 * i);
    }
    const auto s = solve_sparse_stiff(f, times, std::vector{std::cos(4.0), std::sin(4.0)}, {{1}, {0}}, {.relative = 1e-8, .absolute = 1e-10});
    t.expect(s.has_value(), "backwards");
    for (const auto& [state, x] : std::views::zip(s->states, times)) {
        t.expect(std::abs(state.at(0) - std::cos(x * x)) < 1e-6, std::format("{} at {}", state.at(0), x));
    }
    // With the Jacobian given.
    const auto j = [](double, In) -> Result<SparseRows> { return SparseRows{.rows = {{{0, -1e6}}}}; };
    const auto stiff = solve_sparse_stiff(
        [](double x, In y, Out d) -> Done {
            d[0] = -1e6 * (y[0] - std::sin(x)) + std::cos(x);
            return {};
        },
        std::vector{0.0, 1.0}, std::vector{1.0}, {{0}}, {.jacobian = j});
    t.expect(stiff && std::abs(stiff->states.back().front() - std::sin(1.0)) < 1e-6, "a very stiff one");
    t.expect(stiff && stiff->statistics.steps < 200, "in few steps");
}
auto mass(TestContext& t) -> void {
    // u_t = u_xx in linear finite elements, times 1 / h: (1/6, 2/3, 1/6) u' = (1, -2, 1) u / h^2. The sine
    // through n nodes decays with the rate 6 / h^2 (1 - c) / (2 + c), c = cos(pi h).
    constexpr std::size_t n = 500;
    const double h = 1.0 / (n + 1.0);
    const OdeRhs f = [h](double, In y, Out d) -> Done {
        double left = 0.0;
        for (std::size_t i = 0; i < y.size(); ++i) {
            const double right = i + 1 < y.size() ? y.subspan(i).subspan(1).front() : 0.0;
            d[i] = (left - 2.0 * y[i] + right) / (h * h);
            left = y[i];
        }
        return {};
    };
    SparseRows m;
    std::vector<double> start;
    for (std::size_t i = 0; i < n; ++i) {
        auto& row = m.rows.emplace_back();
        for (const std::size_t j : {i - 1, i, i + 1}) {  // i - 1 wraps for the first
            if (j < n) {
                row.push_back({j, j == i ? 2.0 / 3.0 : 1.0 / 6.0});
            }
        }
        start.push_back(std::sin(kPi * static_cast<double>(i + 1) * h));
    }
    const double c = std::cos(kPi * h);
    const double rate = 6.0 / (h * h) * (1.0 - c) / (2.0 + c);
    t.with(solve_sparse_stiff(f, std::vector{0.0, 0.1}, start, *banded_pattern(n, 1, 1), {.relative = 1e-8, .absolute = 1e-10, .mass = m}), "finite elements", [&](const SparseStiffSolution& s) {
        double miss = 0.0;
        for (const auto [v, first] : std::views::zip(s.states.back(), start)) {
            miss = std::max(miss, std::abs(v - first * std::exp(-0.1 * rate)));
        }
        t.expect(miss < 1e-7, std::format("the sine is off by {}", miss));
    });
}
auto algebraic(TestContext& t) -> void {
    // Robertson's reactions with the sum of the three in place of the last equation: the values of the test above.
    const OdeRhs f = [](double, In y, Out d) -> Done {
        d[0] = -0.04 * y[0] + 1e4 * y[1] * y[2];
        d[1] = 0.04 * y[0] - 1e4 * y[1] * y[2] - 3e7 * y[1] * y[1];
        d[2] = y[0] + y[1] + y[2] - 1.0;
        return {};
    };
    const SparseRows m{.rows = {{{0, 1.0}}, {{1, 1.0}}, {}}};
    const std::vector<double> known{0.7158270687194159, 9.1855347645587e-06, 0.2841637457458215};
    t.expect_that(solve_sparse_stiff(f, std::vector{0.0, 40.0}, std::vector{1.0, 0.0, 0.0}, *banded_pattern(3, 2, 2), {.relative = 1e-7, .absolute = 1e-12, .mass = m}), [&](const SparseStiffSolution& s) {
        return std::ranges::equal(s.states.back(), known, [](double a, double b) { return std::abs(a - b) < 1e-5 * b; });
    }, "Robertson with a sum that stays 1");
    // y' = -z, 0 = z - y - sin t, but as the sum and the difference of the two, so that M = (1 0; 1 0) shows no row of
    // zeros. y' = -y - sin t: y = (cos t - sin t + e^-t) / 2 from y = 1, and z = y + sin t.
    const OdeRhs g = [](double x, In y, Out d) -> Done {
        const double rest = y[1] - y[0] - std::sin(x);
        d[0] = -y[1] + rest;
        d[1] = -y[1] - rest;
        return {};
    };
    const SparseRows mixed{.rows = {{{0, 1.0}}, {{0, 1.0}}}};
    const auto run = [&](double z) { return solve_sparse_stiff(g, std::vector{0.0, 0.5, 3.0}, std::vector{1.0, z}, {{0, 1}, {0, 1}}, {.relative = 1e-8, .absolute = 1e-10, .mass = mixed}); };
    t.expect_that(run(1.0), [](const SparseStiffSolution& s) {
        const double y = 0.5 * (std::cos(3.0) - std::sin(3.0) + std::exp(-3.0));
        return std::abs(s.states.back().at(0) - y) < 1e-6 && std::abs(s.states.back().at(1) - y - std::sin(3.0)) < 1e-6;
    }, "an equation without a derivative");
    t.expect_error(run(1.1), MathError::domain_error, "a start that does not satisfy it");
    t.expect_error(solve_sparse_stiff(g, std::vector{0.0, 1.0}, std::vector{1.0, 1.0}, {{0, 1}, {0, 1}}, {.mass = {.rows = {{{0, 1.0}}}}}), MathError::domain_error, "a mass matrix of another size");
}
auto refusals(TestContext& t) -> void {
    const OdeRhs f = [](double, In y, Out d) -> Done {
        d[0] = y[0] * y[0];
        return {};
    };
    const std::vector<double> times{0.0, 0.5};
    const std::vector<double> one{1.0};
    const auto error_of = [](const Result<SparseStiffSolution>& r) { return r.transform([](const auto&) { return 0; }); };
    const auto bad = std::unexpected(MathError::domain_error);
    t.expect(solve_sparse_stiff(f, times, one, {{0}}, {}).has_value(), "y^2 before its pole");
    t.expect(!solve_sparse_stiff(f, std::vector{0.0, 2.0}, one, {{0}}, {}), "and across it");
    t.expect(error_of(solve_sparse_stiff(f, std::vector{0.0}, one, {{0}}, {})) == bad, "one time");
    t.expect(error_of(solve_sparse_stiff(f, std::vector{0.0, 1.0, 0.5}, one, {{0}}, {})) == bad, "times out of order");
    t.expect(error_of(solve_sparse_stiff(f, times, std::vector{kNan}, {{0}}, {})) == bad, "NaN");
    t.expect(error_of(solve_sparse_stiff(f, times, one, {{0}, {0}}, {})) == bad, "a pattern of another size");
    t.expect(error_of(solve_sparse_stiff(f, times, one, {{0}}, {.absolute = 0.0})) == bad, "no tolerance");
    t.expect(error_of(solve_sparse_stiff(f, times, one, {{0}}, {.max_steps = 2})) == std::unexpected(MathError::not_converged), "too few steps");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.sparse_stiff")
        .test("robertson", robertson)
        .test("heat", heat)
        .test("directions", directions)
        .test("a mass matrix", mass)
        .test("equations without a derivative", algebraic)
        .test("refusals", refusals)
        .run();
}
