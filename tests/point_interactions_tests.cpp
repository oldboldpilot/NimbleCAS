// Tests for nimblecas.point_interactions. References: mpmath 1.3 with 40 digits, by the linear system for the conditions at the centers, by the equations for the
// levels of two equal centers, and for the kernel of time by the integral over all states; closed forms for one center.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.point_interactions;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Z = std::complex<double>;
using Point = std::vector<double>;
constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr double kPi = std::numbers::pi;
constexpr double kGamma = std::numbers::egamma;

auto near(const Result<Z>& got, Z want, double error = 1e-14) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::abs(want); }) == true; }
auto are(const Result<std::vector<double>>& got, const std::vector<double>& want, double error = 4e-15) -> bool {
    return got.transform([&](const std::vector<double>& v) { return std::ranges::equal(v, want, [&](double a, double b) { return std::abs(a - b) <= error * std::abs(b); }); }) == true;
}

auto kernels(TestContext& t) -> void {
    const PointInteractions line{.mass = 0.5, .centers = {{0}, {1.5}}, .strengths = {-2, 3}};
    t.expect(near(point_green(line, 2, Point{-1}, Point{0.5}), {0.17073649369636921263, 0.33237154291151082988}), "two centers on the line");
    const PointInteractions plane{.centers = {{0, 0}, {1, 0.5}}, .strengths = {0.5, 2}};
    t.expect(near(point_green(plane, {-1, 0.25}, Point{0.25, 1}, Point{2, 0}), {-0.014735119471165500297, -0.0082138325373807644034}), "in the plane");
    const PointInteractions space{.mass = 1.5, .centers = {{0, 0, 0}, {1, 0.5, 0}}, .strengths = {-1, 2}};
    t.expect(near(point_green(space, 0.75, Point{0.25, 1, 0}, Point{2, 0, -1}), {0.004801244834242105531, 0.099961431442972896514}), "in space");
    // At E = 0 in space: -m / (2 pi) (1 / |x - y| - a / (|x| |y|)).
    t.expect(near(point_green({.centers = {{0, 0, 0}}, .strengths = {0.5}}, 0, Point{1, 0, 0}, Point{0, 0, 2}), -(1 / std::sqrt(5.0) - 0.25) / (2 * kPi)), "at rest");
    // A center without strength is as good as none.
    t.expect(near(point_green({.centers = {{0}, {1}}, .strengths = {0, 0}}, 0.5, Point{0}, Point{3}), Z{0, -1} * std::polar(1.0, 3.0)), "free");
    t.expect(near(point_green({.centers = {{1}, {0}}, .strengths = {0, -2}}, -0.5, Point{2}, Point{3}), 2 * std::exp(-5.0) - std::exp(-1.0)), "one of two acts");
}

auto matrices(TestContext& t) -> void {
    // One center: T = g / (1 + i m g / k), and 2 pi / m / (1 / a + i k).
    t.expect(point_t_matrix({.mass = 2, .centers = {{7}}, .strengths = {3}}, 1).transform([&](const auto& m) { return m.size() == 1 && near(m.front().front(), 3.0 / Z{1, 3}); }) == true, "the line");
    t.expect(point_t_matrix({.mass = 2, .centers = {{0, 0, 7}}, .strengths = {0.25}}, 1).transform([&](const auto& m) { return near(m.front().front(), kPi / Z{4, 2}); }) == true, "space");
    t.expect(point_t_matrix({.centers = {{0}, {1}, {2}}, .strengths = {1, 0, 1}}, 2).transform([](const auto& m) { return m.size() == 3 && m[1] == std::vector<Z>(3) && m[0][1] == 0.0 && m[0][2] == m[2][0] && m[0][2] != 0.0; }) == true, "a center that does nothing");
    // |t|^2 + |r|^2 = 1, with t = 1 / (1 + i m g / k).
    const PointInteractions one{.centers = {{0.5}}, .strengths = {2}};
    t.with(point_transition(one, Point{4}, Point{4}), "forward", [&](Z f) { t.expect(near(1.0 - Z{0, 0.25} * f, 1.0 / Z{1, 0.5}), "transmitted"); });
    t.expect(near(point_transition(one, Point{-4}, Point{4}), 2.0 / Z{1, 0.5} * std::polar(1.0, 4.0)), "reflected");
    t.expect(near(point_transition({.centers = {{0, 0, 0}}, .strengths = {2}}, Point{0, 0, 3}, Point{3, 0, 0}), 2 * kPi / Z{0.5, 3}), "the same in all directions");
}

auto levels(TestContext& t) -> void {
    t.expect(are(point_levels({.centers = {{0}, {1.5}}, .strengths = {-2, -2}}), {-2.1785076640142476256, -1.7690044734579179504}), "two wells");
    t.expect(are(point_levels({.centers = {{0, 0}, {1.5, 0}}, .strengths = {1, 1}}), {-0.81262761393847319826, -0.34813042810746346209}), "the plane");
    t.expect(are(point_levels({.centers = {{0, 0, 0}, {0, 1.5, 0}}, .strengths = {1, 1}}), {-0.63121969238594899702, -0.3190888827027033881}), "space");
    t.expect(are(point_levels({.mass = 2, .centers = {{3, 4}}, .strengths = {0.5}}), {-4 * std::exp(-2 * kGamma)}), "one center in the plane");
    // Close together they have one level, far away the two are equal, and one far too weak is still found.
    t.expect(are(point_levels({.centers = {{0}, {0.25}}, .strengths = {-2, -2}}).transform([](const auto& v) { return std::vector<double>(1, static_cast<double>(v.size())); }), {1}), "the odd state is not bound");
    t.expect(are(point_levels({.centers = {{0}, {500}}, .strengths = {-2, -2}}), {-2, -2}) && are(point_levels({.centers = {{0}, {1e30}}, .strengths = {-1, -1e-20}}), {-0.5, -0.5e-40}), "far apart");
    // Where the search meets a pivot that is 0.
    t.expect(are(point_levels({.mass = 3, .centers = {{0}, {0.4}, {0.8}}, .strengths = {-1, -1, -1}}).transform([](const auto& v) { return std::vector<double>(1, static_cast<double>(v.size())); }), {2}), "three wells");
    t.expect(are(point_levels({.centers = {{0}}, .strengths = {1}}), {}) && are(point_levels({.centers = {{0, 0, 0}}, .strengths = {-1}}), {}) && are(point_levels({.centers = {{0, 0, 0}}, .strengths = {0}}), {}), "none");
    const PointInteractions one{.centers = {{0}}, .strengths = {-2}};
    t.expect(point_green(one, -2, Point{1}, Point{2}) == kDomain && point_t_matrix(one, -2) == kDomain, "at a level");
    // Strengths of any size: only the product with the lengths matters.
    t.expect(point_t_matrix({.centers = {{0, 0, 0}}, .strengths = {1e200}}, 1e-300).transform([](const auto& m) { return near(m.front().front(), 2 * kPi / Z{1e-200, std::sqrt(2e-300)}); }) == true && are(point_levels({.centers = {{0}}, .strengths = {-1e140}}), {-5e279}), "a strong center");
}

auto time(TestContext& t) -> void {
    t.expect(near(delta_kernel(1, -0.75, {0.5, 0.25}, 0.5, -1), {0.079470089400999712701, 0.078416812108170721514}, 1e-13), "a well");
    t.expect(near(delta_kernel(1.5, 2, {0.75, -2}, 0.5, 0.25), {0.0050970954370634835418, 0.12159915703227176485}, 1e-13), "a wall");
    t.expect(near(delta_kernel(1, 0, {0.75, -2}, 0.5, 0.25), {0.22530653245116331429, 0.15161158590560097283}), "free");
    // After a long time the bound state is left: kappa exp(-kappa (|x| + |y|) + kappa^2 tau / 2), kappa = 1; a strong wall lets nothing through.
    t.expect(near(delta_kernel(1, -1, 100, 0.5, -1), std::exp(48.5), 1e-13) && delta_kernel(1, 1e9, 1, 1, -1).transform([](Z k) { return std::abs(k) < 1e-9; }) == true, "limits");
}

auto refused(TestContext& t) -> void {
    const Point x{1};
    const Point y{2};
    const PointInteractions one{.centers = {{0}}, .strengths = {1}};
    t.expect(point_green(one, 0, x, y) == kDomain && point_green(one, std::numeric_limits<double>::infinity(), x, y) == kDomain && point_green(one, 1, x, Point{1, 2}) == kDomain, "energies and points");
    t.expect(point_green({.centers = {{0, 0}}, .strengths = {1}}, 1, Point{0, 0}, Point{1, 0}) == kDomain && point_green({.centers = {{0, 0}}, .strengths = {1}}, 1, Point{1, 0}, Point{1, 0}) == kDomain, "infinite values");
    t.expect(point_levels({.centers = {{0}, {0}}, .strengths = {1, 1}}) == kDomain && point_levels({.centers = {{0}, {1, 2}}, .strengths = {1, 1}}) == kDomain && point_levels({.centers = {{0}}, .strengths = {}}) == kDomain && point_levels({}) == kDomain, "centers");
    t.expect(point_levels({.centers = {{0, 0}}, .strengths = {-1}}) == kDomain && point_levels({.mass = 0, .centers = {{0}}, .strengths = {-1}}) == kDomain && point_levels({.centers = {{0, 0, 0, 0}}, .strengths = {-1}}) == kDomain, "lengths");
    t.expect(point_transition(one, Point{2}, Point{1}) == kDomain && point_transition(one, Point{0}, Point{0}) == kDomain && delta_kernel(1, 1, 0, 1, 1) == kDomain && delta_kernel(1, 1, -1, 1, 1) == kDomain, "waves and times");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.point_interactions").test("kernels", kernels).test("matrices", matrices).test("levels", levels).test("time", time).test("refused", refused).run();
}
