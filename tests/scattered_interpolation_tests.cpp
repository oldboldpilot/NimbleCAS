// Tests for nimblecas.scattered_interpolation against SciPy (RBFInterpolator).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.scattered_interpolation;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using enum RadialKernel;

namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
using Points = std::vector<std::vector<double>>;

const Points kPoints{{0, 0}, {1, 0}, {0, 1}, {1, 1}, {0.4, 0.7}, {2, 0.5}, {0.6, 1.8}, {-1, 0.3}};

// sin(x) + y^2
auto values_at(const Points& points) -> std::vector<double> {
    std::vector<double> values;
    for (const auto& p : points) {
        values.push_back(std::sin(p.at(0)) + p.at(1) * p.at(1));
    }
    return values;
}
auto through(const RadialOptions& options) -> Result<RadialInterpolant> {
    return RadialInterpolant::make(kPoints, values_at(kPoints), options);
}
auto close(TestContext& t, const Result<double>& r, double expected, std::string_view what) -> void {
    t.expect(r && std::abs(*r - expected) <= 1e-12, std::format("{}: got {}, expected {}", what, r.value_or(kNan), expected));
}
const std::vector<double> kAt{0.3, 0.4};

auto kernels(TestContext& t) -> void {
    struct Case {
        RadialKernel kernel;
        double exact;
        double smoothed;
        std::string_view name;
    };
    for (const auto& c : {Case{thin_plate, 0.536128674433901, 0.543281345881324, "thin plate"},
                          Case{cubic, 0.49446706476062896, 0.5048312581435488, "cubic"},
                          Case{linear, 0.5207737112397038, 0.5421714332740705, "linear"},
                          Case{multiquadric, 0.46616216362736607, 0.5835112833536447, "multiquadric"},
                          Case{inverse_multiquadric, 0.43261589401669354, 0.5405339313455182, "inverse multiquadric"},
                          Case{gaussian, 0.38573638746895544, 0.44033003996506115, "gaussian"}}) {
        for (const double smoothing : {0.0, 0.1}) {
            const auto s = through({.kernel = c.kernel, .scale = 1.5, .smoothing = smoothing});
            close(t, s.and_then([](const auto& f) { return f.evaluate(kAt); }), smoothing > 0.0 ? c.smoothed : c.exact, c.name);
        }
    }
}
auto derived(TestContext& t) -> void {
    const auto s = through({});
    if (!s) {
        t.expect(false, "refused");
        return;
    }
    const auto errors = s->leave_one_out();
    t.expect(errors.has_value(), "cross-validated");
    close(t, errors->at(4), -0.11204834020960652, "the interpolant through the others at the fifth point");
    const auto gradient = s->gradient(kAt);
    const double h = 1e-5;
    for (const std::size_t k : {0U, 1U}) {
        auto more = kAt;
        auto less = kAt;
        more.at(k) += h;
        less.at(k) -= h;
        t.expect(gradient && std::abs(gradient->at(k) - (*s->evaluate(more) - *s->evaluate(less)) / (2.0 * h)) < 1e-8, "the gradient");
    }
    const auto five = through({.neighbours = 5});
    close(t, five->evaluate(kAt), 0.5339429606749143, "through the five nearest");
    t.expect(five->gradient(kAt).has_value(), "its gradient");
    t.expect(five->leave_one_out() == std::unexpected(MathError::not_implemented), "no cross-validation of neighbours");
}
auto many_points(TestContext& t) -> void {
    Points points;
    for (int i = 0; i < 400; ++i) {
        points.push_back({std::fmod(i * 0.7548776662466927, 1.0), std::fmod(i * 0.5698402909980532, 1.0)});
    }
    const auto s = RadialInterpolant::make(points, values_at(points), {});
    close(t, s->evaluate(points.at(77)), values_at(points).at(77), "at a datum");
    const auto value = s->evaluate(std::vector{0.5, 0.5});
    t.expect(value && std::abs(*value - std::sin(0.5) - 0.25) < 1e-4, std::format("sin(x) + y^2 from 400 values: {}", value.value_or(kNan)));
}
auto refusals(TestContext& t) -> void {
    const auto refused = [&](const Points& points, const RadialOptions& options, std::string_view what) {
        const auto r = RadialInterpolant::make(points, std::vector<double>(points.size(), 1.0), options).transform([](const auto& f) { return f.rounding(); });
        t.expect(r == std::unexpected(MathError::domain_error), what);
    };
    refused({}, {}, "no points");
    refused({{}}, {}, "no variables");
    refused({{0, 0}, {1}}, {}, "different dimensions");
    refused({{0, 0}, {1, kNan}}, {}, "NaN");
    refused({{0, 0}, {1, 1}, {2, 2}, {3, 3}}, {}, "points on a line");
    refused({{0, 0}, {0, 0}, {2, 1}, {3, 3}}, {}, "a point twice");
    refused({{0}, {1}}, {.kernel = gaussian, .scale = 0.0}, "no scale");
    refused({{0}, {1}}, {.kernel = gaussian, .smoothing = -1.0}, "a negative smoothing");
    refused({{0}, {1}, {2}, {3}, {4}, {5}, {6}, {7}, {8}, {9}}, {.kernel = gaussian, .scale = 1000.0}, "a kernel that is too flat");
    refused(Points(2001, {0.0}), {}, "too many points");
    t.expect(RadialInterpolant::make({{0, 0}, {0, 0}, {2, 1}, {3, 3}}, {1, 2, 3, 4}, {.smoothing = 0.1}).has_value(), "twice, with smoothing");
    const auto rough = through({.kernel = linear});
    t.expect(rough->gradient(kPoints.at(1)) == std::unexpected(MathError::undefined_value), "no gradient at a datum");
    t.expect(rough->evaluate(std::vector{1.0}) == std::unexpected(MathError::domain_error), "too few coordinates");
    const auto three = RadialInterpolant::make({{0, 0}, {1, 0}, {0, 1}}, {1, 2, 4}, {});
    close(t, three->evaluate(std::vector{1.0, 1.0}), 5.0, "a plane through three");
    t.expect(three->leave_one_out() == std::unexpected(MathError::domain_error), "two points have no plane");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.scattered_interpolation")
        .test("kernels", kernels)
        .test("derived", derived)
        .test("many points", many_points)
        .test("refusals", refusals)
        .run();
}
