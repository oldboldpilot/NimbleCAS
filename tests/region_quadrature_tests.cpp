// Tests for nimblecas.region_quadrature against closed forms and mpmath (25 digits).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.quadrature;
import nimblecas.region_quadrature;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kPi = std::numbers::pi;
constexpr auto kBad = std::unexpected(MathError::domain_error);
using Point = std::span<const double>;

auto value_of(const Result<QuadratureResult>& r) -> Result<double> {
    return r.transform([](const QuadratureResult& q) { return q.value; });
}
// Within 1e-8, and within the error returned.
auto close(TestContext& t, const Result<QuadratureResult>& r, double expected, std::string_view what) -> void {
    const double error = r ? std::abs(r->value - expected) : kInf;
    t.expect(r && error <= r->error + 1e-14 * std::abs(expected) && error <= 1e-8 * std::abs(expected),
             r ? std::format("{}: got {} +- {}, expected {}", what, r->value, r->error, expected) : std::format("{}: refused", what));
}
const QuadratureOptions kOptions{.absolute = 0.0, .relative = 1e-9};
auto one(const IntegrationSimplex& s) -> std::vector<IntegrationSimplex> { return {s}; }

auto rules(TestContext& t) -> void {
    // Order 1 in the plane: the middle with -9/16 and three points with 25/48.
    const auto rule = simplex_rule(2, 1);
    t.expect(rule && rule->weights.size() == 4 && std::abs(rule->weights.at(0) + 9.0 / 16.0) < 1e-15 && std::abs(rule->weights.at(1) - 25.0 / 48.0) < 1e-15,
             "the rule of degree 3 for a triangle");
    t.expect(rule && std::abs(rule->magnification - 2.125) < 1e-15 && std::abs(rule->coordinates.at(1).at(2) - 0.6) < 1e-15, "its points");
    // The integral of x^3 y^2 z over the unit simplex is 3! 2! 1! / (6 + 3)!, its volume 1/6.
    const auto seven = simplex_rule(3, 3);
    double sum = 0.0;
    for (const auto& [p, w] : std::views::zip(seven->coordinates, seven->weights)) {
        sum += w * p.at(0) * p.at(0) * p.at(0) * p.at(1) * p.at(1) * p.at(2);
    }
    t.expect(std::abs(sum / 6.0 - 12.0 / 362880.0) < 1e-18, "degree 6 in a tetrahedron");
    t.expect(!simplex_rule(0, 1) && !simplex_rule(2, 11) && !simplex_rule(2, -1), "arguments");
}
auto simplices(TestContext& t) -> void {
    t.expect(simplex_volume({{0, 0, 0}, {3, 0, 0}, {0, 0, 4}}) == Result<double>{6.0}, "the area of a triangle in space");
    t.expect(simplex_volume({{1, 1}, {2, 2}, {3, 3}}).value_or(1.0) < 1e-15, "points on a line");
    t.expect(simplex_volume({{1}, {2}, {3}}) == kBad, "a triangle in one dimension");
    const auto wave = [](Point x) { return std::exp(x[0]) * std::cos(x[1]); };
    close(t, integrate_simplices(wave, one({{0, 0}, {2, 0}, {1, 3}}), kOptions), 4.13136399797107147, "a triangle");
    // The square of side 1 in two triangles, for 1 / |x|: 2 log(1 + sqrt 2), infinite at a vertex.
    const auto pole = [](Point x) { return 1.0 / std::hypot(x[0], x[1]); };
    close(t, integrate_simplices(pole, std::vector<IntegrationSimplex>{{{0, 0}, {1, 0}, {1, 1}}, {{0, 0}, {1, 1}, {0, 1}}}, kOptions),
          2.0 * std::log(1.0 + std::numbers::sqrt2), "a pole at a vertex");
    close(t, integrate_simplices([](Point x) { return x[0] * x[1] * x[2] * x[3]; }, one({{0, 0, 0, 0}, {1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}}), kOptions),
          1.0 / 40320.0, "four dimensions");
    // The arc length parameter: x + y along the segment from (0, 0) to (3, 4).
    close(t, integrate_simplices([](Point x) { return x[0] + x[1]; }, one({{0, 0}, {3, 4}}), kOptions), 17.5, "a segment");
    t.expect(value_of(integrate_simplices([](Point x) { return 1.0 / (x[0] * x[0]); }, one({{0, 0}, {1, 0}, {1, 1}}), kOptions)) ==
                 std::unexpected(MathError::not_converged),
             "a divergent integral");
}
auto balls(TestContext& t) -> void {
    const Ball disc{.centre = {1.0, 0.5}, .radius = 2.0};
    const auto slope = [](Point x) { return std::exp(x[0] + 2.0 * x[1]); };
    close(t, integrate_ball(slope, disc, kOptions), 622.981873878485654, "a disc");
    const Ball ball{.centre = {0.0, 0.0, 0.0}, .radius = 1.5};
    const auto third = [](Point x) { return std::exp(x[0] + 2.0 * x[1] - 2.0 * x[2]); };
    close(t, integrate_ball(third, ball, kOptions), 73.33200029991394, "a ball");
    close(t, integrate_sphere(third, ball, kOptions), 282.762258449033863, "its surface");
    close(t, integrate_sphere([](Point x) { return x[0] * x[0]; }, {.centre = {0.0, 0.0}, .radius = 2.0}, kOptions), 8.0 * kPi, "a circle");
    close(t, integrate_ball([](Point x) { return 1.0 / std::hypot(x[0], x[1], x[2]); }, ball, kOptions), 2.0 * kPi * 2.25, "a pole at the centre");
    close(t, integrate_ball([](Point x) { return x[0] * x[0]; }, {.centre = {1.0}, .radius = 2.0}, kOptions), 28.0 / 3.0, "an interval");
    close(t, integrate_ball([](Point) { return 1.0; }, {.centre = {0, 0, 0, 0}, .radius = 1.0}, kOptions), kPi * kPi / 2.0,
          "the volume of the ball in four dimensions");
}
auto unbounded(TestContext& t) -> void {
    const auto bell = [](Point x) { return std::exp(-x[0] * x[0] - x[1]) / ((1.0 + x[1]) * (1.0 + x[2] * x[2])); };
    close(t, integrate_unbounded_box(bell, std::vector{-kInf, 0.0, -kInf}, std::vector{kInf, kInf, 0.0}, {.absolute = 0.0, .relative = 1e-7}),
          1.66032885673049197, "three ranges");
    close(t, integrate_unbounded_box([](Point x) { return 1.0 / (1.0 + x[0] * x[0]); }, std::vector{-kInf}, std::vector{kInf}, kOptions), kPi, "a line");
    close(t, integrate_unbounded_box([](Point x) { return x[0] * std::exp(x[1] - 3.0); }, std::vector{1.0, -kInf}, std::vector{2.0, 3.0}, kOptions), 1.5,
          "bounded in one variable");
}
auto refusals(TestContext& t) -> void {
    const auto f = [](Point) { return 1.0; };
    const auto triangle = one({{0, 0}, {1, 0}, {0, 1}});
    const auto refused = [&](const Result<QuadratureResult>& r, std::string_view what) { t.expect(value_of(r) == kBad, what); };
    refused(integrate_simplices(f, {}, kOptions), "no simplex");
    refused(integrate_simplices(f, triangle, {.absolute = 0.0, .relative = 0.0}), "no tolerance");
    refused(integrate_simplices(f, triangle, {.breakpoints = {0.5}}), "breakpoints");
    refused(integrate_simplices(f, std::vector<IntegrationSimplex>{{{0, 0}, {1, 0}, {0, 1}}, {{0, 0}, {1, 0}}}, kOptions), "two kinds");
    refused(integrate_simplices([](Point) { return kInf; }, triangle, kOptions), "a value that is not finite");
    refused(integrate_ball(f, {.centre = {0.0, 0.0}, .radius = 0.0}, kOptions), "no radius");
    refused(integrate_ball(f, {.centre = {}, .radius = 1.0}, kOptions), "no centre");
    refused(integrate_sphere(f, {.centre = {0.0}, .radius = 1.0}, kOptions), "a sphere in one dimension");
    refused(integrate_unbounded_box(f, std::vector{1.0}, std::vector{0.0}, kOptions), "limits the wrong way");
    refused(integrate_unbounded_box(f, std::vector{kInf}, std::vector{kInf}, kOptions), "from infinity");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.region_quadrature")
        .test("rules", rules)
        .test("simplices", simplices)
        .test("balls", balls)
        .test("unbounded", unbounded)
        .test("refusals", refusals)
        .run();
}
