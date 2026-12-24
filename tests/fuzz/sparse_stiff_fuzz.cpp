// Fuzz tests for nimblecas.sparse_stiff (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Chains of equations with known solutions, stiff or not, forwards and backwards.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.odesolve;
import nimblecas.sparse_newton;
import nimblecas.sparse_stiff;
import nimblecas.stationary;

using namespace nimblecas;

namespace {

using In = std::span<const double>;
using Out = std::span<double>;

// y_i follows g_i(t) = sin(t + i) with the rate given, and the difference of its neighbour from g adds to it: the exact
// solution stays g.
auto follows(const std::vector<double>& rates, double from, double length, bool back) -> fuzz::Verdict {
    const std::size_t n = rates.size();
    const double sign = back ? 1.0 : -1.0;  // stable in the direction of integration
    const auto g = [](double t, std::size_t i) { return std::sin(t + static_cast<double>(i)); };
    const OdeRhs f = [&](double t, In y, Out d) -> Result<void> {
        double before = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            const double off = y[i] - g(t, i);
            d[i] = sign * rates[i] * (off - 0.5 * before) + std::cos(t + static_cast<double>(i));
            before = off;
        }
        return {};
    };
    const double to = back ? from - length : from + length;
    const std::vector<double> times{from, std::lerp(from, to, 0.37), to};
    std::vector<double> start;
    for (std::size_t i = 0; i < n; ++i) {
        start.push_back(g(from, i));
    }
    const auto s = solve_sparse_stiff(f, times, start, *banded_pattern(n, 1, 0), {.relative = 1e-7, .absolute = 1e-7});
    if (!s || s->states.size() != 3) {
        return "refused";
    }
    for (const auto& [state, t] : std::views::zip(s->states, times)) {
        for (std::size_t i = 0; i < n; ++i) {
            if (std::abs(state.at(i) - g(t, i)) > 2e-5) {
                return std::format("{} instead of {}", state.at(i), g(t, i));
            }
        }
    }
    return fuzz::pass();
}
// The same solutions with a mass matrix: some of the equations lose their derivative and say that y_i is off g_i
// by half of what its neighbour is, and to each equation half of the one before is added.
auto weighted(const std::vector<double>& rates, const std::vector<bool>& without, double length) -> fuzz::Verdict {
    const std::size_t n = rates.size();
    const auto g = [](double t, std::size_t i) { return std::sin(t + static_cast<double>(i)); };
    const auto algebraic = [&](std::size_t i) { return i < without.size() && without[i]; };
    const OdeRhs f = [&](double t, In y, Out d) -> Result<void> {
        double before = 0.0;
        double equation = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            const double off = y[i] - g(t, i);
            const double own = -rates[i] * (off - 0.5 * before) + (algebraic(i) ? 0.0 : std::cos(t + static_cast<double>(i)));
            d[i] = own + 0.5 * equation;
            equation = own;
            before = off;
        }
        return {};
    };
    SparseRows m;
    std::vector<double> start;
    for (std::size_t i = 0; i < n; ++i) {
        auto& row = m.rows.emplace_back();
        if (i > 0 && !algebraic(i - 1)) {
            row.push_back({i - 1, 0.5});
        }
        if (!algebraic(i)) {
            row.push_back({i, 1.0});
        }
        start.push_back(g(0.0, i));
    }
    const auto s = solve_sparse_stiff(f, std::vector{0.0, 0.4 * length, length}, start, *banded_pattern(n, 2, 0), {.relative = 1e-7, .absolute = 1e-7, .mass = m});
    if (!s || s->states.size() != 3) {
        return "refused";
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (!(std::abs(s->states.back().at(i) - g(length, i)) <= 5e-5)) {
            return std::format("{} instead of {}", s->states.back().at(i), g(length, i));
        }
    }
    return fuzz::pass();
}
// Logistic growth y' = r y (1 - y), one for each start.
auto logistic(const std::vector<double>& starts, double rate, double length) -> fuzz::Verdict {
    const OdeRhs f = [&](double, In y, Out d) -> Result<void> {
        for (auto [slope, v] : std::views::zip(d, y)) {
            slope = rate * v * (1.0 - v);
        }
        return {};
    };
    const auto s = solve_sparse_stiff(f, std::vector{0.0, length}, starts, *banded_pattern(starts.size(), 0, 0), {.relative = 1e-8, .absolute = 1e-10});
    if (!s) {
        return "refused";
    }
    for (const auto [got, a] : std::views::zip(s->states.back(), starts)) {
        const double expected = a / (a + (1.0 - a) * std::exp(-rate * length));
        if (std::abs(got - expected) > 1e-5) {
            return std::format("{} instead of {}", got, expected);
        }
    }
    return fuzz::pass();
}
auto contract(const std::vector<double>& times, const std::vector<double>& start, double relative, double absolute, double step) -> fuzz::Verdict {
    const OdeRhs f = [](double t, In y, Out d) -> Result<void> {
        for (auto [slope, v] : std::views::zip(d, y)) {
            slope = t - v * v;
        }
        return {};
    };
    const auto pattern = banded_pattern(std::max<std::size_t>(1, start.size()), 0, 0);
    const auto s = solve_sparse_stiff(f, times, start, *pattern, {.relative = relative, .absolute = absolute, .initial_step = step, .max_steps = 200});
    return !s || std::ranges::all_of(s->states, [](const auto& y) { return std::ranges::all_of(y, [](double v) { return std::isfinite(v); }); })
               ? fuzz::pass()
               : fuzz::Verdict{"not finite"};
}

}  // namespace

auto main() -> int {
    using fuzz::reals;
    using fuzz::vectors_of;
    return fuzz::Suite("fuzz: nimblecas.sparse_stiff", 200)
        .law("follows", follows, vectors_of(fuzz::magnitudes(-3.0, 20.0), 1, 8), reals(-5.0, 5.0), reals(0.1, 6.0), fuzz::one_of(std::vector{false, true}))
        .law("weighted", weighted, vectors_of(fuzz::magnitudes(-1.0, 8.0), 1, 8), vectors_of(fuzz::one_of(std::vector{false, true}), 0, 8), reals(0.1, 6.0))
        .law("logistic", logistic, vectors_of(reals(0.01, 2.0), 1, 6), reals(0.1, 5.0), reals(0.1, 5.0))
        .law("contract", contract, vectors_of(fuzz::any_real(), 0, 4), vectors_of(fuzz::any_real(), 0, 3), fuzz::any_real(), fuzz::any_real(), fuzz::any_real())
        .excluded("solve_sparse_stiff", "all of the laws")
        .run();
}
