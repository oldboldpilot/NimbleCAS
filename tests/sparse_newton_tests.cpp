// Tests for nimblecas.sparse_newton against derivatives in closed form and SciPy (fsolve).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.sparse_newton;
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
constexpr auto kBad = std::unexpected(MathError::domain_error);

// Broyden's tridiagonal function (3 - 2 x_i) x_i - x_(i-1) - 2 x_(i+1) + 1.
auto broyden(In x, Out f) -> Done {
    for (std::size_t i = 0; i < x.size(); ++i) {
        f[i] = (3.0 - 2.0 * x[i]) * x[i] + 1.0;
    }
    for (auto [v, left] : std::views::zip(f.subspan(1), x)) {
        v -= left;
    }
    for (auto [v, right] : std::views::zip(f, x.subspan(1))) {
        v -= 2.0 * right;
    }
    return {};
}
auto broyden_jacobian(In x) -> Result<SparseRows> {
    SparseRows a;
    for (std::size_t i = 0; i < x.size(); ++i) {
        a.rows.emplace_back();
        if (i > 0) {
            a.rows.back().push_back({i - 1, -1.0});
        }
        a.rows.back().push_back({i, 3.0 - 4.0 * x[i]});
        if (i + 1 < x.size()) {
            a.rows.back().push_back({i + 1, -2.0});
        }
    }
    return a;
}

auto patterns(TestContext& t) -> void {
    const auto band = banded_pattern(4, 1, 2);
    t.expect(band == Result<SparsityPattern>{SparsityPattern{{0, 1, 2}, {0, 1, 2, 3}, {1, 2, 3}, {2, 3}}}, "a band");
    t.expect(banded_pattern(0, 1, 1) == kBad, "an empty one");
    // x_1^2 has the derivative 0 at 0, and is found all the same.
    const auto found = find_pattern(
        [](In x, Out f) -> Done {
            f[0] = x[1] * x[1];
            f[1] = 7.0;
            f[2] = x[0] + std::sin(x[2]);
            return {};
        },
        std::vector{1.0, 0.0, 2.0}, 3);
    t.expect(found == Result<SparsityPattern>{SparsityPattern{{1}, {}, {0, 2}}}, "found with NaN");
}
auto jacobians(TestContext& t) -> void {
    const std::vector<double> x{0.5, -1.0, 2.0, 0.0, 3.0, 1.0};
    const auto j = SparseJacobian::make(*banded_pattern(6, 1, 1), 6);
    t.expect(j && j->groups() == 3, "three evaluations for three diagonals");
    std::vector<double> fx(6);
    t.expect(broyden(x, fx).has_value(), "f");
    const auto got = j->evaluate(broyden, x, fx, 1.0);
    const auto expected = broyden_jacobian(x);
    t.expect(got.has_value(), "evaluated");
    for (const auto& [a, b] : std::views::zip(got->rows, expected->rows)) {
        t.expect(a.size() == b.size(), "as many elements");
        for (const auto& [u, v] : std::views::zip(a, b)) {
            t.expect(u.column == v.column && std::abs(u.value - v.value) < 1e-6, std::format("{} instead of {}", u.value, v.value));
        }
    }
    // One row that uses all columns leaves no two of them together.
    auto arrow = *banded_pattern(5, 0, 0);
    arrow.front() = {0, 1, 2, 3, 4};
    t.expect_that(SparseJacobian::make(arrow, 5), [&](const auto& value) { return value.groups() == 5; }, "a full row");
    t.expect(!SparseJacobian::make({{0, 0}}, 1) && !SparseJacobian::make({{1}}, 1) && !SparseJacobian::make({}, 1), "bad patterns");
    t.expect(!j->evaluate(broyden, x, std::vector{1.0}, 1.0) && !j->evaluate(broyden, x, fx, 0.0), "bad arguments");
}
auto zeros(TestContext& t) -> void {
    const std::vector<double> known{-0.5648283986150788, -0.666273717804693, -0.6609170444367877, -0.595050047379894, -0.416201107738261};
    for (const bool exact : {false, true}) {
        SparseNewtonOptions options;
        if (exact) {
            options.jacobian = broyden_jacobian;
        }
        const auto s = solve_sparse_newton(broyden, std::vector<double>(5, -1.0), *banded_pattern(5, 1, 1), options);
        t.expect(s.has_value(), "solved");
        for (const auto [a, b] : std::views::zip(s->x, known)) {
            t.expect(std::abs(a - b) < 1e-13, std::format("{} instead of {}", a, b));
        }
        t.expect(s->error < 1e-10 && s->residual < 1e-9 && s->iterations < 8, "quickly");
    }
    const auto large = solve_sparse_newton(broyden, std::vector<double>(20000, -1.0), *banded_pattern(20000, 1, 1), {});
    t.expect(large && large->evaluations < 50, "20000 unknowns");
    // Far from the center the constant value x of the function solves (3 - 2 x) x - 3 x + 1 = 0.
    t.expect(large && std::abs(large->x.at(10000) + std::sqrt(0.5)) < 1e-12, "in the middle");
    // atan needs shorter steps from 3 on: the full ones diverge.
    const auto damped = solve_sparse_newton(
        [](In x, Out f) -> Done {
            f[0] = std::atan(x[0]);
            return {};
        },
        std::vector{3.0}, {{0}}, {});
    t.expect(damped && std::abs(damped->x.front()) < 1e-12, "damped");
}
auto refusals(TestContext& t) -> void {
    const auto error_of = [](const Result<SparseNewtonResult>& r) { return r.transform([](const auto&) { return 0; }); };
    const auto square = [](In x, Out f) -> Done {
        f[0] = x[0] * x[0] + 1.0;
        return {};
    };
    t.expect(!solve_sparse_newton(square, std::vector{0.7}, {{0}}, {}), "no zero");
    // Where no step reduces |f| the search stops at once: a step taken all the same would go on for all iterations.
    int calls = 0;
    const auto counted = [&](In x, Out f) -> Done {
        ++calls;
        return square(x, f);
    };
    const auto stuck = solve_sparse_newton(counted, std::vector{1e-9}, {{0}}, {});
    t.expect(error_of(stuck) == std::unexpected(MathError::not_converged) && calls < 50, std::format("stuck after {} calls", calls));
    t.expect(error_of(solve_sparse_newton(square, std::vector{kNan}, {{0}}, {})) == kBad, "NaN");
    t.expect(error_of(solve_sparse_newton(square, std::vector{1.0, 1.0}, {{0}}, {})) == kBad, "sizes");
    t.expect(error_of(solve_sparse_newton(square, std::vector{1.0}, {{0}}, {.tolerance = 0.0})) == kBad, "no tolerance");
    t.expect(error_of(solve_sparse_newton(square, std::vector{1.0}, {{}}, {})) == std::unexpected(MathError::division_by_zero), "singular");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.sparse_newton")
        .test("patterns", patterns)
        .test("jacobians", jacobians)
        .test("zeros", zeros)
        .test("refusals", refusals)
        .run();
}
