// Tests for nimblecas.conic_programming against closed forms and Clarabel.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.conic_programming;
import nimblecas.statbase;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr auto kBad = std::unexpected(MathError::domain_error);

auto matrix(const std::vector<std::vector<double>>& rows) -> RealMatrix {
    return RealMatrix::from_rows(rows).value_or(RealMatrix{});
}
auto near(double a, double b, double error = 1e-9) -> bool {
    return std::abs(a - b) <= error;
}
auto all_near(std::span<const double> a, std::span<const double> b, double error = 1e-8) -> bool {
    return std::ranges::equal(a, b, [error](double x, double y) { return near(x, y, error); });
}
auto show(const Result<ConicSolution>& s) -> std::string {
    return s ? std::format("status {}, objective {}, x {}, gap {:g}, violations {:g} {:g}, {} steps", static_cast<int>(s->status), s->objective, s->x, s->gap,
                           s->violation, s->dual_violation, s->iterations)
             : std::string{to_string_view(s.error())};
}
auto good(const Result<ConicSolution>& s, double objective) -> bool {
    return s && s->status == ConicStatus::optimal && near(s->objective, objective) && s->gap < 1e-7 && s->violation < 1e-7 && s->dual_violation < 1e-7;
}
auto has(const Result<ConicSolution>& s, ConicStatus status) -> bool {
    return s && s->status == status && s->x.empty() && s->violation < 1e-7 && s->dual_violation < 1e-7;
}
auto kind(const Result<ConicSolution>& s) -> Result<int> {
    return s.transform([](const auto&) { return 0; });
}

auto linear(TestContext& t) -> void {
    // Maximize 3 x + 5 y with x <= 4, 2 y <= 12, 3 x + 2 y <= 18: 36 at (2, 6), with the prices 0, 3/2, 1.
    const ConicProgram p{.objective = {-3.0, -5.0}, .g = matrix({{1, 0}, {0, 2}, {3, 2}, {-1, 0}, {0, -1}}), .bound = {4, 12, 18, 0, 0}};
    const auto s = solve_conic(p);
    t.expect(good(s, -36.0) && all_near(s->x, std::vector{2.0, 6.0}), show(s));
    t.expect(s && all_near(s->inequality_multipliers, std::vector{0.0, 1.5, 1.0, 0.0, 0.0}), "prices");
    // x + y = 2, x - y <= 1, the least -x: 3/2. An equation twice changes nothing.
    const ConicProgram q{.objective = {-1, 0}, .g = matrix({{1, -1}}), .bound = {1}, .e = matrix({{1, 1}, {2, 2}}), .value = {2, 4}};
    const auto r = solve_conic(q);
    t.expect(good(r, -1.5) && all_near(r->x, std::vector{1.5, 0.5}) && all_near(r->inequality_multipliers, std::vector{0.5}), show(r));
    t.expect(r && near(r->equality_multipliers.front() + 2.0 * r->equality_multipliers.back(), 0.5), "the price of the equation");
    // The first one with the unknowns in units a thousandth and ten thousand times as large, and factors for the rows.
    const ConicProgram far{
        .objective = {-3e-3, -5e4}, .g = matrix({{100, 0}, {0, 0.2}, {3e-3, 2e4}, {-1, 0}, {0, -1}}), .bound = {4e5, 1.2e-4, 18, 0, 0}};
    const auto f = solve_conic(far);
    t.expect(f && near(f->objective, -36.0, 1e-7) && f->x.size() == 2 && near(f->x.front(), 2000.0, 1e-5) && near(f->x.back(), 6e-4, 1e-12), show(f));
}
auto norms(TestContext& t) -> void {
    const auto ball = solve_conic({.objective = {1, 1}, .norms = {{.a = matrix({{1, 0}, {0, 1}}), .b = {0, 0}, .c = {}, .d = 1.0}}});
    t.expect(good(ball, -std::numbers::sqrt2) && all_near(ball->x, std::vector(2, -std::sqrt(0.5))), show(ball));
    t.expect(ball && ball->norm_multipliers.size() == 1 && near(ball->norm_multipliers.front().front(), std::numbers::sqrt2), "its multiplier");
    // The point with the least sum of distances from the corners of a right triangle with the sides 3, 4 and 5.
    ConicProgram fermat{.objective = {0, 0, 1, 1, 1}};
    const std::vector<std::vector<double>> corners{{0, 0}, {3, 0}, {0, 4}};
    for (std::size_t i = 0; i < corners.size(); ++i) {
        std::vector<double> c(5);
        std::span{c}.subspan(2)[i] = 1.0;
        fermat.norms.push_back({.a = matrix({{1, 0, 0, 0, 0}, {0, 1, 0, 0, 0}}), .b = {-corners[i].front(), -corners[i].back()}, .c = c, .d = 0.0});
    }
    const auto f = solve_conic(fermat);
    t.expect(good(f, std::sqrt(25.0 + 12.0 * std::numbers::sqrt3)), show(f));
    // A norm without a vector part is a linear inequality.
    const auto plain = solve_conic({.objective = {1}, .norms = {{.a = {}, .b = {}, .c = {2}, .d = -3.0}}});
    t.expect(good(plain, 1.5), show(plain));
}
auto lovasz(TestContext& t) -> void {
    // Lovasz: the largest sum of the elements of X with trace 1 and X_ij = 0 on the edges of a pentagon is sqrt 5.
    TraceProgram p{.cost = RealMatrix(5, 5), .constraints = {RealMatrix(5, 5)}, .values = {1.0, 0, 0, 0, 0, 0}};
    for (std::size_t i = 0; i < 5; ++i) {
        p.constraints.front().set(i, i, 1.0);
        std::ranges::fill(p.cost.row(i), -1.0);
    }
    for (std::size_t i = 0; i < 5; ++i) {
        RealMatrix edge(5, 5);
        const std::size_t next = (i + 1) % 5;
        edge.set(i, next, 1.0);
        edge.set(next, i, 1.0);
        p.constraints.push_back(edge);
    }
    const auto s = minimize_trace(p);
    t.expect(s && s->status == ConicStatus::optimal && near(s->objective, -std::sqrt(5.0), 1e-8) && s->gap < 1e-7 && s->violation < 1e-7,
             s ? std::format("{} gap {:g} violation {:g}", s->objective, s->gap, s->violation) : "failed");
    t.expect(s && near(s->multipliers.front(), -std::sqrt(5.0), 1e-8), "its multiplier");
}
auto traces(TestContext& t) -> void {
    const RealMatrix a = matrix({{2, 1, 0}, {1, 2, 1}, {0, 1, 2}});
    const RealMatrix one = matrix({{1, 0, 0}, {0, 1, 0}, {0, 0, 1}});
    // The least trace of a X with trace X = 1 is the least eigenvalue, 2 - sqrt 2.
    const auto s = minimize_trace({.cost = a, .constraints = {one}, .values = {1}});
    t.expect(s && near(s->objective, 2.0 - std::numbers::sqrt2) && near(s->x.at(1, 1), 0.5, 1e-7), "the least eigenvalue");
    const auto status = [](const Result<TraceSolution>& r) { return r.transform([](const TraceSolution& v) { return v.status; }); };
    const RealMatrix cost = matrix({{1, 0}, {0, -1}});
    const RealMatrix corner = matrix({{1, 0}, {0, 0}});
    t.expect(status(minimize_trace({.cost = a, .constraints = {one}, .values = {-1}})) == ConicStatus::infeasible, "a negative trace");
    t.expect(status(minimize_trace({.cost = cost, .constraints = {corner}, .values = {1}})) == ConicStatus::unbounded, "no bound");
    t.expect(status(minimize_trace({.cost = cost, .constraints = {corner}, .values = {-1}})) == ConicStatus::infeasible, "neither");
    t.expect(status(minimize_trace({.cost = a, .constraints = {one}, .values = {1, 2}})) == kBad, "values");
    t.expect(status(minimize_trace({.cost = a, .constraints = {}, .values = {}})) == kBad, "no constraints");
}
auto mixed_program() -> ConicProgram {
    return {.objective = {-1, -2, -0.5},
            .g = matrix({{1, 2, -1}, {-1, 0, 0}, {0, -1, 3}}),
            .bound = {4, 1, 5},
            .norms = {{.a = matrix({{1, 0.5, -0.25}, {0, 2, 1}}), .b = {0.5, -1}, .c = {0.25, 0, 0.125}, .d = 3}},
            .matrices = {{.constant = matrix({{3, 1, 0}, {1, 4, -1}, {0, -1, 2}}),
                          .coefficients = {matrix({{1, 0, 1}, {0, -1, 0}, {1, 0, 0}}), matrix({{0, 2, 0}, {2, 1, 0}, {0, 0, 1}}),
                                           matrix({{-1, 0, 0}, {0, 0, 1}, {0, 1, 1}})}}}};
}
auto mixed(TestContext& t) -> void {
    ConicProgram p = mixed_program();
    const auto s = solve_conic(p);
    // The objective is flat at the optimum, so x has half as many digits.
    t.expect(good(s, -5.250444955625518) && all_near(s->x, std::vector{3.3244772601840222, 0.5042927825114603, 1.83476426083715}, 2e-5), show(s));
    t.expect(s && all_near(s->inequality_multipliers, std::vector{0.0, 0.0, 0.111430528}, 1e-6), "multipliers");
    p.e = matrix({{1, 1, 1}});
    p.value = {1};
    const auto r = solve_conic(p);
    t.expect(good(r, -2.834184603849202) && all_near(r->x, std::vector{0.04642623110363699, 1.540647658864922, -0.5870738899685589}, 2e-5), show(r));
    t.expect(r && near(r->equality_multipliers.front(), 0.56292934, 1e-7), "the price of the equation");
}
auto no_solution(TestContext& t) -> void {
    const auto apart = solve_conic({.objective = {1}, .g = matrix({{1}, {-1}}), .bound = {1, -2}});
    t.expect(has(apart, ConicStatus::infeasible) && all_near(apart->inequality_multipliers, std::vector{1.0, 1.0}, 1e-6), show(apart));
    const auto equations = solve_conic({.objective = {1, 0}, .e = matrix({{1, 1}, {2, 2}}), .value = {1, 3}});
    t.expect(has(equations, ConicStatus::infeasible) && all_near(equations->equality_multipliers, std::vector{2.0, -1.0}), show(equations));
    const auto nothing = solve_conic({.objective = {1}, .g = matrix({{0}}), .bound = {-1}});
    t.expect(has(nothing, ConicStatus::infeasible), show(nothing));
    const auto disks = solve_conic({.objective = {0}, .norms = {{matrix({{1}}), {0}, {}, 1}, {matrix({{1}}), {-3}, {}, 1}}});
    t.expect(has(disks, ConicStatus::infeasible) && disks->norm_multipliers.size() == 2, show(disks));
    const auto falls = solve_conic({.objective = {-2, 0}, .g = matrix({{-1, 1}}), .bound = {0}});
    t.expect(has(falls, ConicStatus::unbounded) && near(falls->ray.front(), 0.5, 1e-7) && falls->ray.back() < 0.5 + 1e-7, show(falls));
    // The second unknown is in no constraint.
    const auto loose = solve_conic({.objective = {1, 1}, .g = matrix({{-1, 0}}), .bound = {0}});
    t.expect(has(loose, ConicStatus::unbounded) && near(loose->ray.back(), -1.0), show(loose));
    const auto both = solve_conic({.objective = {1, 1}, .g = matrix({{-1, 0}, {1, 0}}), .bound = {0, -1}});
    t.expect(has(both, ConicStatus::infeasible), show(both));
    const auto bare = solve_conic({.objective = {2, 2}, .e = matrix({{1, 1}}), .value = {3}});
    t.expect(good(bare, 6.0) && near(bare->equality_multipliers.front(), -2.0), show(bare));
    // x y >= 1: x comes as near to 0 as one likes, and never gets there.
    const auto open = solve_conic({.objective = {1, 0}, .matrices = {{matrix({{0, 1}, {1, 0}}), {matrix({{1, 0}, {0, 0}}), matrix({{0, 0}, {0, 1}})}}}});
    t.expect(!open || (open->status == ConicStatus::optimal && std::abs(open->objective) < 1e-3), show(open));
}
auto refusals(TestContext& t) -> void {
    t.expect(kind(solve_conic({})) == kBad, "nothing");
    t.expect(kind(solve_conic({.objective = {kNan}})) == kBad, "NaN");
    t.expect(kind(solve_conic({.objective = {1}, .g = matrix({{1}}), .bound = {1, 2}})) == kBad, "bounds");
    t.expect(kind(solve_conic({.objective = {1}, .g = matrix({{1, 2}}), .bound = {1}})) == kBad, "columns");
    t.expect(kind(solve_conic({.objective = {1}, .norms = {{matrix({{1}}), {1}, {1, 2}, 0}}})) == kBad, "a norm");
    t.expect(kind(solve_conic({.objective = {1}, .matrices = {{matrix({{1, 2}, {0, 1}}), {matrix({{1, 0}, {0, 1}})}}}})) == kBad, "not symmetric");
    t.expect(kind(solve_conic({.objective = {1}, .matrices = {{matrix({{1}}), {}}}})) == kBad, "coefficients");
    t.expect(kind(solve_conic(mixed_program(), {.tolerance = 0.0})) == kBad && kind(solve_conic(mixed_program(), {.tolerance = kNan})) == kBad, "tolerance");
    t.expect(kind(solve_conic(mixed_program(), {.max_iterations = 2})) == std::unexpected(MathError::not_converged), "two steps");
    t.expect(kind(solve_conic({.objective = std::vector<double>(1100, 1.0), .g = RealMatrix(1100, 1100), .bound = std::vector<double>(1100)})) ==
                 std::unexpected(MathError::not_implemented),
             "too large");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.conic_programming")
        .test("linear", linear)
        .test("norms", norms)
        .test("lovasz", lovasz)
        .test("traces", traces)
        .test("mixed", mixed)
        .test("no_solution", no_solution)
        .test("refusals", refusals)
        .run();
}
