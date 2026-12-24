// Tests for nimblecas.difference_green. References: the second difference and the numbers of Fibonacci, worked by hand; Kelley and Peterson, Difference Equations (2nd ed.), section 6.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.difference_green;
import nimblecas.railway;
import nimblecas.rsolve;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);
using Row = std::vector<BigRational>;

auto over(std::int64_t a, std::int64_t b = 1) -> BigRational { return BigRational::from_int(a).divide(BigRational::from_int(b)).value_or(BigRational{}); }
auto row(std::initializer_list<std::int64_t> v) -> Row { return v | std::views::transform([](std::int64_t c) { return over(c); }) | std::ranges::to<Row>(); }
auto refused(const auto& r, MathError error = MathError::domain_error) -> bool { return r.transform([](const auto&) { return true; }) == std::unexpected(error); }

auto second_difference(TestContext& t) -> void {
    // u(n) - 2 u(n + 1) + u(n + 2) with u(0) = u(5) = 0: the row s has its middle at m = s + 1, and G(n, s) = -min(n, m) (5 - max(n, m)) / 5.
    const auto problem = constant_difference(row({1, -2, 1}), 4, 1);
    t.with(problem.and_then(difference_green), "a string", [&](const DifferenceGreen& g) {
        bool same = g.green.size() == 6 && g.responses.size() == 6;
        for (const auto& [n, values] : std::views::enumerate(g.green)) {
            for (const auto& [s, v] : std::views::enumerate(values)) {
                const std::int64_t m = s + 1;
                same = same && v == over(-std::min<std::int64_t>(n, m) * (5 - std::max<std::int64_t>(n, m)), 5);
            }
        }
        t.expect(same, "all values");
        t.expect(g.responses[2] == Row{over(3, 5), over(2, 5)}, "the straight lines");
    });
    // The load 1 everywhere: u = -n (5 - n) / 2 and the line from 1 to 6.
    t.expect(problem.and_then([](const DifferenceProblem& p) { return solve_difference(p, row({1, 1, 1, 1}), row({1, 6})); }) == row({1, 0, 0, 1, 3, 6}), "a load");
}

auto causal(TestContext& t) -> void {
    // u(n + 2) = u(n + 1) + u(n) + f(n) from u(0) = u(1) = 0: the numbers of Fibonacci.
    const Row fibonacci = row({-1, -1, 1});
    t.expect(constant_difference(fibonacci, 5, 2).and_then(difference_green).transform([](const DifferenceGreen& g) { return g.green[6] == row({5, 3, 2, 1, 1}) && g.green[2] == row({1, 0, 0, 0, 0}) && g.responses[6] == row({5, 8}); }) == true, "initial values");
    t.with(difference_impulse(fibonacci), "a closed form", [&](const ClosedForm& b) { t.expect(b.value(1) == over(1) && b.value(5) == over(5) && b.value(10) == over(55) && b.value(0) == over(0), "Fibonacci"); });
    // 2 u(n + 1) - u(n) = f(n): b(n) = 1 / 2 (1 / 2)^n.
    t.expect(difference_impulse(row({-1, 2})).and_then([](const ClosedForm& b) { return b.value(3); }) == over(1, 16), "first order");
    t.expect(refused(difference_impulse(row({1, 0}))) && refused(difference_impulse(row({1}))), "no equation");
}

auto other_conditions(TestContext& t) -> void {
    // A first difference with u(0) + u(3) = 0: the kernel is 1/2 after the source and -1/2 before it.
    const DifferenceProblem swing{.order = 1, .rows = std::vector<Row>(3, row({-1, 1})), .conditions = {{{0, over(1)}, {3, over(1)}}}};
    t.expect(difference_green(swing).transform([](const DifferenceGreen& g) { return g.green[1] == Row{over(1, 2), over(-1, 2), over(-1, 2)} && g.green[3] == Row(3, over(1, 2)) && g.responses[0] == Row{over(1, 2)}; }) == true, "both ends");
    // Coefficients that vary: n + 1 times the first difference, from u(0) = 0.
    const DifferenceProblem harmonic{.order = 1, .rows = {row({-1, 1}), row({-2, 2}), row({-3, 3})}, .conditions = {{{0, over(1)}}}};
    t.expect(solve_difference(harmonic, row({1, 1, 1}), row({0})) == Row{over(0), over(1), over(3, 2), over(11, 6)}, "harmonic numbers");
    // The difference with u(0) = u(3) has the constants as solutions.
    const DifferenceProblem circle{.order = 1, .rows = std::vector<Row>(3, row({-1, 1})), .conditions = {{{0, over(1)}, {3, over(-1)}}}};
    t.expect(refused(difference_green(circle)), "not determined");
    DifferenceProblem wrong = swing;
    wrong.conditions = {{{4, over(1)}}};
    t.expect(refused(difference_green(wrong)) && refused(difference_green({.order = 2, .rows = swing.rows, .conditions = {}})) && refused(solve_difference(swing, row({1}), row({1}))) && refused(constant_difference(row({1, 1}), 0, 1)) && refused(constant_difference(row({1, 1}), 3, 2)), "refused");
    t.expect(refused(constant_difference(row({1, 1}), 256, 1).and_then(difference_green), MathError::not_implemented), "too large");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.difference_green").test("second difference", second_difference).test("causal", causal).test("other conditions", other_conditions).run(); }
