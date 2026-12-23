// Tests for nimblecas.stationary with systems solved by hand and known convergence rates.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.stationary;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

// The second difference -1, 2, -1.
auto poisson(std::size_t n) -> SparseRows {
    SparseRows a{std::vector<std::vector<SparseRows::Entry>>(n)};
    for (const auto [i, row] : std::views::zip(std::views::iota(std::size_t{0}), a.rows)) {
        row.push_back({i, 2.0});
        if (i > 0) {
            row.push_back({i - 1, -1.0});
        }
        if (i + 1 < n) {
            row.push_back({i + 1, -1.0});
        }
    }
    return a;
}
auto close(const Result<StationaryResult>& r, const std::vector<double>& expected) -> bool {
    return r && std::ranges::equal(r->x, expected, [](double x, double y) { return std::abs(x - y) < 1e-7; });
}

auto solves(TestContext& t) -> void {
    // -u'' = 1 with 5 inner points: x_i = i (6 - i) / 2.
    const auto a = poisson(5);
    const std::vector<double> b(5, 1.0);
    const std::vector<double> expected{2.5, 4.0, 4.5, 4.0, 2.5};
    t.expect(close(jacobi_iteration(a, b), expected), "Jacobi");
    t.expect(close(jacobi_iteration(a, b, {}, 0.5), expected), "damped Jacobi");
    t.expect(close(gauss_seidel(a, b), expected), "Gauss-Seidel");
    t.expect(close(sor(a, b, 1.3), expected), "SOR");
    t.expect(close(ssor(a, b, 1.3), expected), "SSOR");
    const auto exact = gauss_seidel(a, b, {.start = expected});
    t.expect(exact && exact->iterations == 0, "starting at the solution takes no steps");
    t.expect(gauss_seidel({}, {}).has_value(), "the empty system");
}
auto rates(TestContext& t) -> void {
    // The Jacobi radius is cos(pi / (n + 1)). Gauss-Seidel squares it, and SOR with the best
    // weight has the radius omega - 1 (Young 1954).
    const auto a = poisson(20);
    const std::vector<double> b(20, 1.0);
    const double rho = std::cos(std::numbers::pi / 21.0);
    const auto jacobi = jacobi_iteration(a, b);
    const auto seidel = gauss_seidel(a, b);
    const auto omega = optimal_sor_weight(rho);
    const auto best = sor(a, b, omega.value_or(1.0));
    t.expect(jacobi && seidel && best, "all converge");
    if (jacobi && seidel && best) {
        const auto ratio = static_cast<double>(jacobi->iterations) / static_cast<double>(seidel->iterations);
        t.expect(ratio > 1.9 && ratio < 2.1, "Gauss-Seidel takes half the steps of Jacobi");
        t.expect(best->iterations * 8 < seidel->iterations, "the best weight is much faster");
    }
    t.expect(omega && std::abs(*omega - 1.7406) < 1e-4, "the best weight for n = 20");
}
auto refusals(TestContext& t) -> void {
    const std::vector<double> b{1.0, 1.0};
    const SparseRows strong{{{{0, 1.0}, {1, 3.0}}, {{0, 3.0}, {1, 1.0}}}};
    const auto diverges = jacobi_iteration(strong, b);
    t.expect(!diverges && diverges == std::unexpected(MathError::not_converged), "a divergent iteration");
    const auto zero = gauss_seidel({{{{1, 1.0}}, {{0, 1.0}}}}, b);
    t.expect(!zero && zero == std::unexpected(MathError::division_by_zero), "a zero diagonal");
    const auto a = poisson(2);
    for (const auto& r : {sor(a, b, 2.0), sor(a, b, 0.0), ssor(a, b, -1.0), jacobi_iteration(a, b, {}, 1.5),
                          gauss_seidel(a, std::vector{1.0}), gauss_seidel({{{{5, 1.0}}, {{1, 1.0}}}}, b),
                          gauss_seidel(a, b, {.start = {1.0}}), gauss_seidel(a, b, {.tolerance = -1.0})}) {
        t.expect(!r && r == std::unexpected(MathError::domain_error), "bad arguments");
    }
    t.expect(!optimal_sor_weight(1.0) && !optimal_sor_weight(-0.1), "a radius outside [0, 1)");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.stationary")
        .test("solves", solves)
        .test("rates", rates)
        .test("refusals", refusals)
        .run();
}
