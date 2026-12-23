// Tests for nimblecas.grid_interpolation against SciPy (CubicSpline, PchipInterpolator, RectBivariateSpline,
// RegularGridInterpolator) and polynomials.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.grid_interpolation;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using enum GridMethod;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

auto close(TestContext& t, const Result<double>& r, double expected, std::string_view what) -> void {
    t.expect(r && std::abs(*r - expected) <= 1e-13 * std::max(1.0, std::abs(expected)),
             std::format("{}: got {}, expected {}", what, r.value_or(kNan), expected));
}
auto one(double x) -> std::vector<double> { return {x}; }
auto two(double x, double y) -> std::vector<double> { return {x, y}; }

const std::vector<double> kNodes{0.0, 1.0, 2.5, 3.0, 5.0};
const std::vector<double> kValues{1.0, 2.0, 0.5, 0.25, 4.0};

// sin(x) exp(y) + x y^2 on two sets of nodes.
auto surface(GridMethod method) -> Result<GridInterpolant> {
    const std::vector<double> ys{-1.0, 0.0, 0.5, 2.0, 2.5};
    std::vector<double> values;
    for (const double x : kNodes) {
        for (const double y : ys) {
            values.push_back(std::sin(x) * std::exp(y) + x * y * y);
        }
    }
    return GridInterpolant::make({kNodes, ys}, values, method);
}

auto one_variable(TestContext& t) -> void {
    const auto spline = GridInterpolant::make({kNodes}, kValues, cubic);
    const auto pchip = GridInterpolant::make({kNodes}, kValues, monotone);
    const auto line = GridInterpolant::make({kNodes}, kValues, linear);
    if (!spline || !pchip || !line) {
        t.expect(false, "refused");
        return;
    }
    close(t, spline->evaluate(one(0.5)), 1.8803846153846153, "spline 0.5");
    close(t, spline->evaluate(one(2.7)), 0.3571184615384614, "spline 2.7");
    close(t, spline->evaluate(one(4.5)), 2.1965384615384616, "spline 4.5");
    close(t, spline->derivative(one(2.7), std::vector{1}), -0.577607692307692, "slope");
    close(t, spline->derivative(one(2.7), std::vector{2}), 1.4089230769230774, "second derivative");
    close(t, spline->derivative(one(2.7), std::vector{4}), 0.0, "fourth derivative");
    close(t, spline->integral(one(0.5), one(4.5)), 4.395897435897436, "integral");
    close(t, spline->integral(one(4.5), one(0.5)), -4.395897435897436, "integral, reversed");
    close(t, pchip->evaluate(one(0.5)), 1.725, "monotone 0.5");
    close(t, pchip->evaluate(one(2.7)), 0.3665263157894736, "monotone 2.7");
    close(t, pchip->evaluate(one(4.5)), 2.35234375, "monotone 4.5");
    close(t, pchip->derivative(one(2.7), std::vector{1}), -0.6442105263157893, "monotone slope");
    close(t, pchip->integral(one(0.5), one(4.5)), 4.544423314144737, "monotone integral");
    close(t, line->evaluate(one(1.75)), 1.25, "linear");
    close(t, line->derivative(one(1.0), std::vector{1}), -1.0, "linear slope at a node: of the cell after it");
    close(t, line->derivative(one(5.0), std::vector{1}), 1.875, "linear slope at the last node");
    close(t, line->integral(one(0.0), one(5.0)), 1.5 + 1.875 + 0.1875 + 4.25, "trapezoids");
}
auto two_variables(TestContext& t) -> void {
    const auto spline = surface(cubic);
    const auto plane = surface(linear);
    if (!spline || !plane) {
        t.expect(false, "refused");
        return;
    }
    close(t, spline->evaluate(two(1.7, 0.8)), 3.1589541354188584, "spline");
    close(t, spline->derivative(two(1.7, 0.8), std::vector{1, 0}), 0.3736168213375199, "d/dx");
    close(t, spline->derivative(two(1.7, 0.8), std::vector{0, 2}), 5.524858323681671, "d2/dy2");
    close(t, spline->integral(two(0.5, -0.5), two(4.0, 2.2)), 40.561199483751786, "integral");
    close(t, plane->evaluate(two(1.7, 0.8)), 3.736261878611681, "bilinear");
    const auto gradient = spline->gradient(two(1.7, 0.8));
    t.expect(gradient && gradient->size() == 2 && std::abs(gradient->front() - 0.3736168213375199) < 1e-13, "gradient");
}
auto few_nodes(TestContext& t) -> void {
    const auto two_nodes = GridInterpolant::make({{1.0, 3.0}}, {2.0, 6.0}, cubic);
    t.expect(two_nodes.has_value(), "two nodes");
    close(t, two_nodes->evaluate(one(1.5)), 3.0, "a line through two");
    const auto three = GridInterpolant::make({{0.0, 1.0, 3.0}}, {0.0, 1.0, 9.0}, cubic);
    close(t, three->evaluate(one(2.0)), 4.0, "a parabola through three");
    const auto flat = GridInterpolant::make({{0.0, 1.0, 2.0, 3.0}}, {0.0, 0.0, 1.0, 1.0}, monotone);
    close(t, flat->evaluate(one(0.5)), 0.0, "flat data stay flat");
    close(t, flat->evaluate(one(1.5)), 0.5, "and rise between");
}
auto refusals(TestContext& t) -> void {
    const auto bad = MathError::domain_error;
    const auto refused = [&](const GridAxes& axes, const std::vector<double>& values, GridMethod method, std::string_view what) {
        const auto r = GridInterpolant::make(axes, values, method);
        t.expect(!r && r.error() == bad, what);
    };
    refused({}, {}, linear, "no variables");
    refused({{0.0}}, {1.0}, linear, "one node");
    refused({{0.0, 0.0}}, {1.0, 1.0}, linear, "equal nodes");
    refused({{0.0, 1.0}}, {1.0}, linear, "too few values");
    refused({{0.0, kInf}}, {1.0, 1.0}, linear, "an infinite node");
    refused({{0.0, 1.0}}, {1.0, kNan}, cubic, "NaN");
    refused({{0.0, 1.0}, {0.0, 1.0}}, {1.0, 1.0, 1.0, 1.0}, monotone, "monotone in two variables");
    const auto line = GridInterpolant::make({{0.0, 1.0}}, {1.0, 2.0}, linear);
    t.expect(line->evaluate(one(1.1)) == std::unexpected(bad), "outside");
    t.expect(line->evaluate(one(kNan)) == std::unexpected(bad), "at NaN");
    t.expect(line->evaluate(two(0.5, 0.5)) == std::unexpected(bad), "too many coordinates");
    t.expect(line->derivative(one(0.5), std::vector{-1}) == std::unexpected(bad), "a negative order");
    t.expect(line->integral(one(0.0), one(2.0)) == std::unexpected(bad), "an integral that leaves the grid");
    t.expect(!GridInterpolant::make({{0.0, 1e-300}}, {0.0, 1e300}, cubic), "a slope beyond the doubles");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.grid_interpolation")
        .test("one variable", one_variable)
        .test("two variables", two_variables)
        .test("few nodes", few_nodes)
        .test("refusals", refusals)
        .run();
}
