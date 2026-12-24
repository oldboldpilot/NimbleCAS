// Tests for nimblecas.dense_solvers against mpmath (60 digits), NumPy and SciPy (nnls, lsq_linear, pinv).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.dense_solvers;
import nimblecas.port.linear_solver;
import nimblecas.statbase;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr auto kBad = std::unexpected(MathError::domain_error);

auto matrix(const std::vector<std::vector<double>>& rows) -> RealMatrix {
    return RealMatrix::from_rows(rows).value_or(RealMatrix{});
}
auto distance(const std::vector<double>& x, const std::vector<double>& y) -> double {
    double most = x.size() == y.size() ? 0.0 : kInf;
    for (const auto [a, b] : std::views::zip(x, y)) {
        most = std::max(most, std::abs(a - b));
    }
    return most;
}
auto close(TestContext& t, double got, double expected, std::string_view what) -> void {
    t.expect(std::abs(got - expected) <= 1e-13 * std::max(1.0, std::abs(expected)), std::format("{}: got {}, expected {}", what, got, expected));
}
template <typename R>
auto same(TestContext& t, const R& r, const std::vector<double>& expected, std::string_view what) -> void {
    t.expect(r && distance(r->x, expected) <= 1e-13, std::format("{}: {}", what, r ? std::format("{}", r->x) : "refused"));
}

auto hilbert(std::size_t n) -> RealMatrix {
    RealMatrix h(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            h.set(i, j, 1.0 / static_cast<double>(i + j + 1));
        }
    }
    return h;
}
// The solution of h x = (1, ..) for the doubles nearest to the Hilbert matrix of order 8, not of the matrix itself.
const std::vector<double> kHilbert{-7.999999949964206,   503.9999950878592,   -7559.999915088206,  46199.999455705794,
                                   -138599.99835567476, 216215.99746902086, -168167.99807885004, 51479.99942952376};

auto square_systems(TestContext& t) -> void {
    const std::vector<double> ones(8, 1.0);
    const auto lu = RealLu::factorize(hilbert(8));
    const auto symmetric = SymmetricFactors::factorize(hilbert(8));
    if (!lu || !symmetric) {
        t.expect(false, "refused");
        return;
    }
    for (const auto& s : {lu->solve(ones), lu->solve_transposed(ones), symmetric->solve(ones)}) {
        if (!s) {
            t.expect(false, "refused to solve");
            continue;
        }
        const double error = distance(s->x, kHilbert);
        t.expect(error <= 1e-10 && error <= s->error && s->error < 1e-7, std::format("error {}, estimated {}", error, s->error));
        t.expect(s->condition > 1e8 && s->condition < 1e11, std::format("condition {}", s->condition));
    }
    // 3 x = 1: fma gives 3 x - 1 for the double x exactly. The estimate covers this rounding, and little more.
    const auto third = RealLu::factorize(matrix({{3.0}})).and_then([](const RealLu& f) { return f.solve(std::vector{1.0}); });
    t.expect(third.transform([](const DenseSolution& s) { return std::abs(std::fma(3.0, s.x.front(), -1.0)) / 3.0 <= s.error && s.error < 1e-15; }) == true, "an estimate for 1/3");
    const double condition = lu->condition();
    t.expect(condition > 1.1e10 && condition < 3.4e10, std::format("condition {} of 3.387e10", condition));
    t.expect(symmetric->inertia() == MatrixInertia{.positive = 8}, "the Hilbert matrix is definite");

    const auto a = RealLu::factorize(matrix({{0.0, 2.0}, {3.0, 4.0}}));
    const auto [log, sign] = a->log_determinant();
    close(t, log, std::log(6.0), "log |det|");
    t.expect(sign == -1, "the sign of the determinant");
    const auto inverse = a->inverse();
    t.expect(inverse && std::abs(inverse->at(0, 0) + 2.0 / 3.0) < 1e-15 && std::abs(inverse->at(0, 1) - 1.0 / 3.0) < 1e-15 && inverse->at(1, 0) == 0.5 &&
                 std::abs(inverse->at(1, 1)) < 1e-15,
             "the inverse");
    // 1e13 is the pivot, and the 1 below 1e30 is lost: the refinement brings it back.
    t.with(RealLu::factorize(matrix({{1e13, 1e30}, {1.0, 1.0}})), "factorize gives a value", [&](const auto& value) {
        const auto scaled = value.solve(std::vector{1e30, 2.0});
        same(t, scaled, {1.0, 1.0}, "an equation of another scale");
    });
    t.expect_that(RealLu::factorize(matrix({{-3.0}})), [&](const auto& value) {
        return !value.solve(std::vector{-std::numeric_limits<double>::max()});
    }, "a residual beyond the doubles");
}
auto elimination(TestContext& t) -> void {
    using ports::LinearSolution;
    // The first pivot is 0; x = (1, 2, 3).
    const std::vector<double> a{0.0, 2.0, 1.0, 1.0, 1.0, 1.0, 4.0, 0.0, -1.0};
    const auto solution = solve_by_elimination(a, std::vector{7.0, 6.0, 1.0});
    t.expect_that(solution, [](const LinearSolution& s) { return distance(s.x, {1.0, 2.0, 3.0}) < 1e-15 && s.smallest_pivot > 0.1; }, "three equations");
    t.expect(solution.and_then(&LinearSolution::unless_singular).has_value(), "a regular matrix");
    // Three times the first row, up to the rounding of the decimals.
    const auto dependent = solve_by_elimination(std::vector{0.1, 0.7, 0.3, 2.1}, std::vector{1.0, 1.0});
    t.expect_error(dependent.and_then(&LinearSolution::unless_singular), MathError::domain_error, "singular up to rounding");
    t.expect_error(solve_by_elimination(std::vector{1.0, 2.0, 2.0, 4.0}, std::vector{1.0, 1.0}), MathError::domain_error, "a pivot of 0");
    // The size of the numbers does not matter.
    const auto tiny = solve_by_elimination(std::vector{2e-200, 1e-200, 1e-200, 1e-200}, std::vector{3e-200, 2e-200});
    t.expect_that(tiny.and_then(&LinearSolution::unless_singular), [](const std::vector<double>& x) { return distance(x, {1.0, 1.0}) < 1e-15; }, "tiny");
    t.expect_error(solve_by_elimination(std::vector{1e-300}, std::vector{1e10}), MathError::overflow, "too large");
    t.expect_error(solve_by_elimination(a, std::vector{1.0, 2.0}), MathError::domain_error, "sizes");
    t.expect_error(solve_by_elimination({}, {}), MathError::domain_error, "nothing");
}
auto indefinite(TestContext& t) -> void {
    // The distances of four points on a line.
    const auto f = SymmetricFactors::factorize(matrix({{0, 1, 2, 3}, {1, 0, 1, 2}, {2, 1, 0, 1}, {3, 2, 1, 0}}));
    t.expect(f.has_value(), "factorized");
    same(t, f->solve(std::vector{1.0, 2.0, 3.0, 5.0}), {1.5, 0.0, 0.5, 0.0}, "distances");
    t.expect(f->inertia() == MatrixInertia{.positive = 1, .negative = 3}, "one positive eigenvalue");
    const auto diagonal = f->inverse_diagonal();
    t.expect(diagonal && distance(*diagonal, {-1.0 / 3.0, -1.0, -1.0, -1.0 / 3.0}) < 1e-15, "the diagonal of the inverse");
    const auto zero = SymmetricFactors::factorize(matrix({{0, 0, 0}, {0, 0, 1}, {0, 1, 0}}));
    t.expect(zero && zero->inertia() == MatrixInertia{.positive = 1, .negative = 1, .zero = 1}, "with a zero");
    t.expect(!zero->solve(std::vector{0.0, 1.0, 1.0}), "a singular one is not solved");
    t.expect(!SymmetricFactors::factorize(matrix({{1, 2}, {3, 1}})), "not symmetric");
}
auto updates(TestContext& t) -> void {
    // diag(4, 9) + (1, 2)(1, 2)' = [[5, 2], [2, 13]].
    const auto up = cholesky_update(matrix({{2, 0}, {0, 3}}), {1.0, 2.0}, false);
    t.expect(up.has_value(), "updated");
    close(t, up->at(0, 0), std::sqrt(5.0), "l00");
    close(t, up->at(1, 0), 2.0 / std::sqrt(5.0), "l10");
    close(t, up->at(1, 1), std::sqrt(13.0 - 0.8), "l11");
    const auto down = cholesky_update(*up, {1.0, 2.0}, true);
    t.expect(down.has_value(), "downdated");
    close(t, down->at(0, 0), 2.0, "back to 2");
    close(t, down->at(1, 0), 0.0, "back to 0");
    close(t, down->at(1, 1), 3.0, "back to 3");
    t.expect(cholesky_update(matrix({{1, 0}, {0, 1}}), {1.0, 0.0}, true) == kBad, "singular after the downdate");
    t.expect(cholesky_update(matrix({{1, 1}, {0, 1}}), {1.0, 0.0}, false) == kBad, "not lower triangular");
}

const auto kTall = std::vector<std::vector<double>>{{1, 2, 0}, {0, 1, 1}, {2, 1, -1}, {1, 0, 3}, {0, 2, 1}};
const std::vector<double> kRight{1.0, -2.0, 3.0, 0.5, -1.0};

auto least_squares(TestContext& t) -> void {
    const auto deficient = minimum_norm_least_squares(matrix({{1, 2, 3}, {2, 4, 6}, {1, 0, 1}, {0, 2, 2}}), std::vector{1.0, 0.0, 2.0, -1.0}, 0.0);
    same(t, deficient, {29.0 / 22.0, -1.0, 7.0 / 22.0}, "rank 2 of 3");
    t.expect(deficient && deficient->rank == 2 && deficient->smallest_kept > 0.1 && deficient->largest_dropped < 1e-15, "the rank");
    close(t, deficient->residual, 1.044465935734187, "its residual");
    const auto wide = minimum_norm_least_squares(matrix({{1, 2, 3, 4}, {5, 6, 7, 8}}), std::vector{1.0, 2.0}, 0.0);
    same(t, wide, {-0.05, 0.025, 0.1, 0.175}, "two equations for four");
    const auto zero = minimum_norm_least_squares(matrix({{0, 0}}), std::vector{3.0}, 0.0);
    same(t, zero, {0.0, 0.0}, "a zero matrix");
    t.expect(zero->rank == 0 && zero->residual == 3.0, "of rank 0");
    const auto equality = equality_least_squares(matrix(kTall), kRight, {.c = matrix({{1, 1, 1}, {2, 2, 2}}), .d = {1.0, 2.0}});
    same(t, equality, {25.0 / 14.0, -3.0 / 7.0, -5.0 / 14.0}, "on a plane given twice");
    close(t, equality->residual, 1.3496031162636561, "its residual");
    t.expect(equality->rank == 3, "its rank");
    t.expect(!equality_least_squares(matrix(kTall), kRight, {.c = matrix({{1, 1, 1}, {2, 2, 2}}), .d = {1.0, 3.0}}), "contradictory constraints");
}
auto bounded(TestContext& t) -> void {
    const auto positive = bounded_least_squares(matrix(kTall), kRight, {.lower = {0.0, 0.0, 0.0}, .upper = {}});
    same(t, positive, {1.25, 0.0, 0.0}, "not negative");
    close(t, positive->residual, 2.4238399287081647, "its residual");
    t.expect(std::abs(positive->gradient.at(0)) < 1e-14 && positive->gradient.at(1) < 0.0 && positive->gradient.at(2) < 0.0, "the gradient");
    const auto box = bounded_least_squares(matrix(kTall), kRight, {.lower = {-1.0, -0.5, -0.25}, .upper = {0.75, 0.5, 0.1}});
    same(t, box, {0.75, -0.15, -0.25}, "in a box");
    close(t, box->residual, 2.2967368155711703, "its residual");
    const auto unbounded = bounded_least_squares(matrix(kTall), kRight, {});
    const auto free = minimum_norm_least_squares(matrix(kTall), kRight, 0.0);
    t.expect(unbounded && free && distance(unbounded->x, free->x) < 1e-14, "without bounds");
    // Found by the fuzz test: b is 0, and what cancels in the residual comes from the bounds alone.
    const auto still = bounded_least_squares(matrix({{-3, -2, 0, 3, -1, 3}, {-1, -1.032973432, 2, -1, 2, -3}}), std::vector{0.0, 0.0},
                                             {.lower = {1, 0, 1, -kInf, 1, 0}, .upper = {1, 1, kInf, 3, 5, kInf}});
    t.expect(still && still->residual < 1e-14, "only bounds");
    t.expect(!bounded_least_squares(matrix(kTall), kRight, {.lower = {1.0, 0.0, 0.0}, .upper = {0.0, 1.0, 1.0}}), "crossed bounds");
}
auto refusals(TestContext& t) -> void {
    t.expect(!RealLu::factorize(matrix({{1, 2}, {0, 0}})), "a zero row");
    t.expect(!RealLu::factorize(matrix({{1, 0}, {2, 0}})), "a zero column");
    t.expect(!RealLu::factorize(matrix({{1, 2, 3}, {4, 5, 6}})), "not square");
    t.expect(!RealLu::factorize(RealMatrix{}), "empty");
    // Singular, but rounding leaves a pivot of 1e-16.
    const auto rounded = RealLu::factorize(matrix({{0.1, 0.2, 0.3}, {0.4, 0.5, 0.6}, {0.7, 0.8, 0.9}}));
    t.expect(!rounded || !rounded->solve(std::vector{1.0, 0.0, 0.0}), "singular to working precision");
    const auto lu = RealLu::factorize(matrix({{1, 0}, {0, 1}}));
    t.expect(!lu->solve(std::vector{1.0}) && !lu->solve(std::vector{1.0, kNan}), "right sides");
    t.expect_that(RealLu::factorize(matrix({{1e-300}})), [&](const auto& value) { return !value.solve(std::vector{1e300}); }, "a solution beyond the doubles");
    t.expect(!minimum_norm_least_squares(matrix({{1}}), std::vector{1.0}, -1.0), "a negative tolerance");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.dense_solvers")
        .test("square systems", square_systems)
        .test("elimination", elimination)
        .test("indefinite", indefinite)
        .test("updates", updates)
        .test("least squares", least_squares)
        .test("bounded", bounded)
        .test("refusals", refusals)
        .run();
}
