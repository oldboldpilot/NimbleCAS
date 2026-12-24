// Tests for nimblecas.layer_potentials. References: Kress, Linear Integral Equations (3rd ed.), sections 6.3 and 12.3; closed forms on circles; the round and the
// conformal kernels of nimblecas.round_green and nimblecas.planar_green.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.layer_potentials;
import nimblecas.planar_green;
import nimblecas.product_green;
import nimblecas.railway;
import nimblecas.round_green;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Z = std::complex<double>;
constexpr double kPi = std::numbers::pi;
constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr DomainEnd kSlope{.kind = EndCondition::slope};

auto near(const Result<Z>& got, Z want, double error = 1e-12) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::max(1e-2, std::abs(want)); }) == true; }
auto circle(double r) -> ClosedCurve { return ellipse_curve({0.0, 0.0}, r, r).value_or(ClosedCurve{}); }
auto refused(const auto& r, MathError e = MathError::domain_error) -> bool { return r.transform([](const auto&) { return true; }) == std::unexpected(e); }

auto layers(TestContext& t) -> void {
    const ClosedCurve c = circle(2);
    const auto one = [](double) { return Z{1.0}; };
    // On a circle: S 1 = -R log(max(r, R)), D 1 = -1 inside and 0 outside; S cos(t) = R / 2 (r< / r>) cos.
    t.expect(near(single_layer(c, 0, one, {0.5, 0.3}), -2 * std::log(2)) && near(single_layer(c, 0, one, {3, 4}), -2 * std::log(5)) && near(double_layer(c, 0, one, {0.5, 0.3}), -1.0) && near(double_layer(c, 0, one, {3, 4}), 0.0), "constants");
    t.expect(near(single_layer(c, 0, [](double u) { return Z{std::cos(u)}; }, {1, 0}), 0.5) && near(single_layer(c, 0, one, {1.99, 0}), -2 * std::log(2)) && refused(single_layer(c, 0, one, {1.9999, 0}), MathError::not_converged) && refused(single_layer(c, 0, one, {2, 0}), MathError::not_converged), "a wave, and close to the curve");
    t.expect(encloses(c, {1, 1}) == true && encloses(c, {2, 1}) == false && refused(ellipse_curve({0.0, 0.0}, 0, 1)) && refused(star_curve({0.0, 0.0}, 1, std::array{0.6, -0.5})), "sides");
    // exp(-x) for -Delta + 1 from its data on an ellipse, and 0 on the other side.
    const ClosedCurve e = ellipse_curve({0.5, 0.0}, 2, 1).value_or(c);
    const auto u = [&](double a) { return Z{std::exp(-e.point(a).front())}; };
    const auto du = [&](double a) { const PlaneVector v = e.velocity(a); return Z{-std::exp(-e.point(a).front()) * v.back() / std::hypot(v.front(), v.back())}; };
    t.expect(near(from_cauchy_data(e, 1, false, u, du, {0.3, 0.2}), std::exp(-0.3)) && near(from_cauchy_data(e, 1, false, u, du, {3, 1}), 0.0), "from values and slopes");
}

auto inside(TestContext& t) -> void {
    const ClosedCurve star = star_curve({0.2, 0.0}, 1, std::array{0.0, 0.1, 0.2}).value_or(circle(1));
    // Re z^3, and its slope along the normal: 3 Re(z^2 n).
    const auto at = [&](double a) { const PlaneVector p = star.point(a); return Z{p.front(), p.back()}; };
    const auto normal = [&](double a) { const PlaneVector v = star.velocity(a); return Z{v.back(), -v.front()} / std::hypot(v.front(), v.back()); };
    const auto value = CurveSolution::make({.curve = star, .data = [&](double a) { return Z{std::pow(at(a), 3).real()}; }}, 256);
    const Z x{0.3, 0.4};
    const double want = std::pow(x, 3).real();
    t.expect(near(value.and_then([](const CurveSolution& s) { return s.at({0.3, 0.4}); }), want, 1e-10) && value.transform([](const CurveSolution& s) { return s.change() < 1e-6 && s.defect() == 0.0; }) == true, "values");
    const auto slope = [&](double a) { return Z{3 * (at(a) * at(a) * normal(a)).real()}; };
    const auto film = CurveSolution::make({.curve = star, .condition = {.kind = EndCondition::film, .film = 2}, .data = [&](double a) { return slope(a) + 2 * std::pow(at(a), 3).real(); }}, 256);
    t.expect(near(film.and_then([](const CurveSolution& s) { return s.at({0.3, 0.4}); }), want, 1e-10), "film");
    // With the slope only differences are known.
    const auto flux = CurveSolution::make({.curve = star, .condition = kSlope, .data = [&](double a) { return slope(a) + 1.0; }}, 256);
    t.expect(near(flux.and_then([](const CurveSolution& s) { return zip_results(s.at({0.3, 0.4}), s.at({0.0, 0.0})); }).transform(unpacked([](Z a, Z b) { return a - b; })), want, 1e-10) && flux.transform([](const CurveSolution& s) { return s.defect().real() > 6; }) == true, "slope");
    t.expect(refused(value.and_then([](const CurveSolution& s) { return s.at({3, 0}); })) && refused(CurveSolution::make({.curve = star, .data = {}})) && refused(CurveSolution::make({.curve = star, .data = [](double) { return Z{1.0}; }}, 130)), "refused");
    // The mean on the curve is 0, also where that of the potential of the layer is not: x^2 - y^2 on an ellipse.
    const ClosedCurve e = ellipse_curve({0.0, 0.0}, 2, 1).value_or(circle(1));
    double mean = 0;
    double perimeter = 0;
    for (const int k : std::views::iota(0, 256)) {
        const PlaneVector p = e.point(2 * kPi * k / 256);
        const PlaneVector v = e.velocity(2 * kPi * k / 256);
        mean += (p.front() * p.front() - p.back() * p.back()) * std::hypot(v.front(), v.back());
        perimeter += std::hypot(v.front(), v.back());
    }
    const auto saddle = CurveSolution::make({.curve = e, .condition = kSlope, .data = [&](double a) { const PlaneVector p = e.point(a); const PlaneVector v = e.velocity(a); return Z{2 * (p.front() * v.back() + p.back() * v.front()) / std::hypot(v.front(), v.back())}; }});
    t.expect(near(saddle.and_then([](const CurveSolution& s) { return s.at({0.5, 0.2}); }), 0.25 - 0.04 - mean / perimeter, 1e-10), "the mean on the curve");
    // The highest wave that 16 points hold: cos(8 t) with a film of 2 on the unit circle gives r^8 cos(8 t) / 10.
    const auto high = CurveSolution::make({.curve = circle(1), .condition = {.kind = EndCondition::film, .film = 2}, .data = [](double a) { return Z{std::cos(8 * a)}; }}, 16);
    t.expect(near(high.and_then([](const CurveSolution& s) { return s.at({0.5, 0.0}); }), std::pow(0.5, 8) / 10, 1e-13), "the highest wave");
    // The first eigenvalue of a disc with u = 0 is the square of the first zero of J_0.
    t.expect(refused(CurveSolution::make({.curve = circle(1), .sigma = -2.404825557695773 * 2.404825557695773, .data = [](double) { return Z{1.0}; }})), "an eigenvalue");
}

auto outside(TestContext& t) -> void {
    const ClosedCurve e = ellipse_curve({0.0, 0.0}, 2, 1).value_or(circle(1));
    // The potential of a held ellipse by the conformal map, waves around a circle by their series.
    t.expect(near(curve_green(e, 0, true, {}, {3, 1}, {-1, 2}), ellipse_outside_map(2, 1).and_then([](const DiscMap& m) { return conformal_green(m, {3, 1}, {-1, 2}); }).value_or(0.0), 1e-10), "ellipse");
    const RoundDomain disc{.dimension = 2, .inner = 1};
    const RoundDomain hard{.dimension = 2, .inner = 1, .at_inner = kSlope};
    const RoundDomain soft{.dimension = 2, .inner = 1, .at_inner = {.kind = EndCondition::film, .film = 2}};
    const std::array x{1.5, 0.8};
    const std::array s{-1.2, 1.1};
    t.expect(near(curve_green(circle(1), -9, true, {}, {1.5, 0.8}, {-1.2, 1.1}), round_green(disc, -9, x, s).value_or(0.0), 1e-10) && near(curve_green(circle(1), -10, true, kSlope, {1.5, 0.8}, {-1.2, 1.1}), round_green(hard, -10, x, s).value_or(0.0), 1e-10) && near(curve_green(circle(1), {-4, 2}, true, soft.at_inner, {1.5, 0.8}, {-1.2, 1.1}), round_green(soft, {-4, 2}, x, s).value_or(0.0), 1e-10), "waves around a circle");
    const RoundDomain in{.dimension = 2, .outer = 1, .at_outer = soft.at_inner};
    t.expect(near(curve_green(circle(1), {3, 1}, false, soft.at_inner, {0.3, 0.2}, {-0.4, 0.1}), round_green(in, {3, 1}, std::array{0.3, 0.2}, std::array{-0.4, 0.1}).value_or(0.0), 1e-10) && near(curve_green(circle(1), 0, false, soft.at_inner, {0.3, 0.2}, {-0.4, 0.1}), round_green(in, 0, std::array{0.3, 0.2}, std::array{-0.4, 0.1}).value_or(0.0), 1e-10), "in a circle with a film");
    t.expect(refused(curve_green(e, 0, true, kSlope, {3, 1}, {-1, 2}), MathError::not_implemented) && refused(curve_green(e, 1, true, {}, {3, 1}, {0, 0.5})) && refused(curve_green(e, 1, true, {}, {3, 1}, {3, 1})), "refused");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.layer_potentials").test("layers", layers).test("inside", inside).test("outside", outside).run(); }
