// Tests for nimblecas.parametric_bvp against closed forms, and against eigenvalues of the Mathieu equation from a matrix of
// its Fourier coefficients (mpmath, 25 digits) and from SciPy.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.odesolve;
import nimblecas.parametric_bvp;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using In = std::span<const double>;
using Out = std::span<double>;
using Done = Result<void>;
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

auto near(TestContext& t, double got, double expected, double error, std::string_view what) -> void {
    const double off = std::abs(got - expected);
    t.expect(off <= std::max(error, 1e-13) && off < 1e-6, std::format("{}: got {} +- {}, expected {}", what, got, error, expected));
}

auto eigenvalue(TestContext& t) -> void {
    // y'' + (a - 10 cos 2x) y = 0 with y' = 0 at 0 and pi, and y(0) = 1.
    ParametricBvp mathieu{.rhs = [](double x, In y, In a, Out d) -> Done {
                              d[0] = y[1];
                              d[1] = (10.0 * std::cos(2.0 * x) - a[0]) * y[0];
                              return {};
                          },
                          .conditions = [](In y, In, Out r) -> Done {
                              r[0] = y[0] - 1.0;
                              r[1] = y[1];
                              r[2] = y[3];
                              return {};
                          },
                          .points = {0.0, std::numbers::pi},
                          .guess = [](double x) { return std::vector{std::cos(2.0 * x), -2.0 * std::sin(2.0 * x)}; },
                          .parameters = {7.0}};
    const auto second = solve_parametric_bvp(mathieu, {});
    if (!second) {
        t.expect(false, "refused");
        return;
    }
    near(t, second->parameters()[0], 7.44910973952917781, second->parameter_errors()[0], "a_2(5)");
    mathieu.guess = [](double x) { return std::vector{1.0 - 0.8 * std::cos(2.0 * x), 1.6 * std::sin(2.0 * x)}; };
    mathieu.parameters = {-6.0};
    const auto lowest = solve_parametric_bvp(mathieu, {.tolerance = 1e-8});
    t.expect(lowest.has_value(), "another guess");
    near(t, lowest->parameters()[0], -5.80004602085150842, lowest->parameter_errors()[0], "a_0(5)");
}
auto inner_points(TestContext& t) -> void {
    // y'' = -y, y(0) = 0, y(1) = 2 y(2) + 1: y = A sin t.
    const auto three = solve_parametric_bvp({.rhs = [](double, In y, In, Out d) -> Done {
                                                 d[0] = y[1];
                                                 d[1] = -y[0];
                                                 return {};
                                             },
                                             .conditions = [](In y, In, Out r) -> Done {
                                                 r[0] = y[0];
                                                 r[1] = y[2] - 2.0 * y[4] - 1.0;
                                                 return {};
                                             },
                                             .points = {0.0, 1.0, 2.0},
                                             .guess = [](double) { return std::vector{0.0, 0.0}; },
                                             .parameters = {}},
                                            {});
    const double a = 1.0 / (std::sin(1.0) - 2.0 * std::sin(2.0));
    t.expect(three && three->parameters().empty(), "three points");
    for (const double x : {0.0, 0.7, 1.0, 1.4, 2.0}) {
        near(t, three->at(x)->at(0), a * std::sin(x), three->error(), "A sin t");
    }
    t.expect(!three->at(2.1) && !three->at(-0.1) && !three->at(kNan), "outside");
    // y' = 1 before t = 1 and p after it, with y(0) = 0, y(3) = -3: p = -2.
    // Which of the two holds at t = 1 itself makes no difference.
    for (const bool closed : {false, true}) {
        const auto before = [closed](double x) { return closed ? x <= 1.0 : x < 1.0; };
        const auto jump = solve_parametric_bvp({.rhs = [&](double x, In, In p, Out d) -> Done {
                                                    d[0] = before(x) ? 1.0 : p[0];
                                                    return {};
                                                },
                                                .conditions = [](In y, In, Out r) -> Done {
                                                    r[0] = y[0];
                                                    r[1] = y[2] + 3.0;
                                                    return {};
                                                },
                                                .points = {0.0, 1.0, 3.0},
                                                .guess = [](double) { return std::vector{0.0}; },
                                                .parameters = {0.0}},
                                               {});
        t.expect(jump.has_value(), "a jump");
        near(t, jump->parameters()[0], -2.0, jump->parameter_errors()[0], "the slope after the jump");
        near(t, jump->at(1.0)->at(0), 1.0, jump->error(), "the corner");
    }
}
auto refusals(TestContext& t) -> void {
    const ParametricBvp good{.rhs = [](double, In y, In p, Out d) -> Done {
                                 d[0] = p[0] * y[0];
                                 return {};
                             },
                             .conditions = [](In y, In, Out r) -> Done {
                                 r[0] = y[0] - 1.0;
                                 r[1] = y[1] - 3.0;
                                 return {};
                             },
                             .points = {0.0, 1.0},
                             .guess = [](double) { return std::vector{1.0}; },
                             .parameters = {0.5}};
    const auto growth = solve_parametric_bvp(good, {.tolerance = 1e-9});
    t.expect(growth.has_value(), "growth from 1 to 3");
    near(t, growth->parameters()[0], std::log(3.0), growth->parameter_errors()[0], "log 3");
    const auto refused = [&](const ParametricBvp& problem, std::string_view what) {
        const auto r = solve_parametric_bvp(problem, {}).transform([](const auto& s) { return s.error(); });
        t.expect(r == std::unexpected(MathError::domain_error), what);
    };
    auto bad = good;
    bad.points = {1.0};
    refused(bad, "one point");
    bad.points = {0.0, 1.0, 1.0};
    refused(bad, "a point twice");
    bad = good;
    bad.parameters = {kNan};
    refused(bad, "NaN");
    bad = good;
    bad.guess = [](double) { return std::vector<double>{}; };
    refused(bad, "an empty system");
    bad = good;
    bad.rhs = [](double, In, In, Out) -> Done { return make_error<void>(MathError::undefined_value); };
    t.expect(!solve_parametric_bvp(bad, {}), "f without a value");
    // Growth from 1 to -3 has no rate.
    bad = good;
    bad.conditions = [](In y, In, Out r) -> Done {
        r[0] = y[0] - 1.0;
        r[1] = y[1] + 3.0;
        return {};
    };
    t.expect(!solve_parametric_bvp(bad, {}), "no solution");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.parametric_bvp")
        .test("eigenvalue", eigenvalue)
        .test("inner points", inner_points)
        .test("refusals", refusals)
        .run();
}
