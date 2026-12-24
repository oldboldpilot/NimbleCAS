// Tests for nimblecas.round_green. References: images in circles and spheres (Sommerfeld, Partial Differential Equations in Physics, section
// 23); the first zeros of the functions of Bessel (DLMF 10.21); Timoshenko and Woinowsky-Krieger, Theory of Plates and Shells, section 19 (a clamped
// circular plate with a force in the middle: P a^2 / (16 pi)); Sommerfeld's half plane; images in wedges of pi / n.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.free_green;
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
using Point = std::vector<double>;
constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr double kPi = std::numbers::pi;
constexpr DomainEnd kSlope{.kind = EndCondition::slope};

auto near(const Result<Z>& got, Z want, double error = 1e-12) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::max(1e-3, std::abs(want)); }) == true; }
auto near(const Result<double>& got, double want, double error = 1e-12) -> bool { return near(got.transform([](double v) { return Z{v}; }), Z{want}, error); }

auto balls(TestContext& t) -> void {
    const RoundDomain disc{.dimension = 2, .outer = 2};
    // On the axis: log((4 - x s) / (2 |x - s|)) / (2 pi), and for the ball (1 / |x - s| - 2 / (4 - x s)) / (4 pi).
    t.expect(near(round_green(disc, 0, Point{0.5, 0}, Point{1.5, 0}), std::log(3.25 / 2) / (2 * kPi)) && near(round_green({.dimension = 3, .outer = 2}, 0, Point{0.5, 0, 0}, Point{-1.5, 0, 0}), (0.5 - 2 / 4.75) / (4 * kPi)) && near(round_green({.dimension = 3, .inner = 2}, 0, Point{4, 0, 0}, Point{3, 0, 0}), (1 - 2.0 / 8) / (4 * kPi)) && near(round_green({.dimension = 2, .inner = 2}, 0, Point{4, 0}, Point{3, 0}), std::log(8.0 / 2) / (2 * kPi)), "images in circles and spheres");
    // By the series, with a sigma that hardly counts.
    t.expect(near(round_green(disc, 1e-14, Point{0.5, 0.3}, Point{0.2, 1.4}), round_green(disc, 0, Point{0.5, 0.3}, Point{0.2, 1.4}).value_or(0.0)) && near(round_green({.dimension = 5, .outer = 2}, 1e-14, Point{0.5, 0.3, 0, 0.1, 0}, Point{0.2, 1.2, 0, 0, 0}), round_green({.dimension = 5, .outer = 2}, 0, Point{0.5, 0.3, 0, 0.1, 0}, Point{0.2, 1.2, 0, 0, 0}).value_or(0.0)), "the series");
    // Waves from the middle of a ball: sin(k (R - r)) / (4 pi r sin(k R)).
    t.expect(near(round_green({.dimension = 3, .outer = 2}, -1, Point{0, 0, 0}, Point{0.5, 0, 0}), std::sin(1.5) / (2 * kPi * std::sin(2.0))), "waves in a ball");
    // Outside of a ball with u = 0 the source at the distance s seen from the other end; only l = 0 for a source far away is checked by the total field on the sphere.
    t.expect(near(round_green({.dimension = 3, .inner = 1}, -4, Point{0, 1, 0}, Point{0.5, 1.5, 0}), 0.0, 1e-9), "at rest on the sphere");
    t.expect(round_green({.dimension = 3, .outer = 1}, -kPi * kPi, Point{0.1, 0, 0}, Point{0.5, 0, 0}).transform([](Z v) { return std::abs(v) > 1e10; }).value_or(true), "an eigenvalue");
    t.expect(round_green(disc, 0, Point{0.5, 0}, Point{0.5, 0}) == kDomain && round_green(disc, 0, Point{2.5, 0}, Point{0.5, 0}) == kDomain && round_green(disc, 0, Point{0.5}, Point{0.5, 0}) == kDomain && round_green({.dimension = 2}, 0, Point{1, 0}, Point{2, 0}) == kDomain && round_green({.dimension = 2, .inner = 1, .at_inner = kSlope}, 0, Point{3, 0}, Point{2, 0}) == kDomain && !round_green(disc, 1, Point{1.99999, 0}, Point{1.99999, 0.001}), "refused");
}

auto without_flux(TestContext& t) -> void {
    // The closed forms of the disc and the ball against their series, by an annulus with a hole that does not count.
    const RoundDomain disc{.dimension = 2, .outer = 1.5, .at_outer = kSlope};
    const RoundDomain ring{.dimension = 2, .inner = 1e-8, .outer = 1.5, .at_inner = kSlope, .at_outer = kSlope};
    t.expect(near(round_green(disc, 0, Point{0.5, 0.3}, Point{0.2, 1.1}), round_green(ring, 0, Point{0.5, 0.3}, Point{0.2, 1.1}).value_or(0.0)), "disc");
    const RoundDomain ball{.dimension = 3, .outer = 1.5, .at_outer = kSlope};
    const RoundDomain shell{.dimension = 3, .inner = 1e-6, .outer = 1.5, .at_inner = kSlope, .at_outer = kSlope};
    t.expect(near(round_green(ball, 0, Point{0.5, 0.3, 0.1}, Point{0.2, 1.1, 0}), round_green(shell, 0, Point{0.5, 0.3, 0.1}, Point{0.2, 1.1, 0}).value_or(0.0)), "ball");
    // The mean over the disc is 0: by the values on circles around the middle for a source in the middle, r^2 / (4 pi R^2) - log(r / R) / (2 pi) - 3 / (8 pi).
    t.expect(near(round_green(disc, 0, Point{0, 0}, Point{0.6, 0}), (0.36 / 2.25 / 2 - std::log(0.4) - 0.75) / (2 * kPi)), "from the middle");
}

auto in_time(TestContext& t) -> void {
    // After a long time only the first eigenfunction counts: exp(-j^2 t) / (pi J_1(j)^2) in the middle, j the first zero of J_0.
    const double j = 2.404825557695773;
    const double j1 = 0.5191474972894669;
    t.expect(near(round_heat_kernel({.dimension = 2, .outer = 1}, 1.0, Point{0, 0}, Point{0, 0}), std::exp(-j * j) / (kPi * j1 * j1), 1e-6), "disc");
    t.expect(near(round_heat_kernel({.dimension = 3, .outer = 1}, 0.5, Point{0, 0, 0}, Point{0, 0, 0}), kPi / 2 * std::exp(-kPi * kPi / 2), 1e-5), "ball");
    t.expect(near(round_heat_kernel({.dimension = 2, .outer = 1, .at_outer = kSlope}, 3.0, Point{0.3, 0}, Point{0, 0.7}), 1 / kPi, 1e-8) && near(round_heat_kernel({.dimension = 2, .outer = 1}, 1e-4, Point{0.3, 0}, Point{0.31, 0}), 1 / (4 * kPi * 1e-4) * std::exp(-0.25)), "an isolated disc, and a short time");
    t.expect(round_heat_kernel({.dimension = 2, .outer = 1}, 0, Point{0, 0}, Point{0, 0}) == kDomain, "no time");
}

auto poisson(TestContext& t) -> void {
    t.expect(near(round_poisson_kernel({.dimension = 2, .outer = 2}, 0, Point{1, 0}, Point{2, 0}), 3 / (4 * kPi)) && near(round_poisson_kernel({.dimension = 3, .inner = 2}, 0, Point{4, 0, 0}, Point{0, 2, 0}), 12 / (8 * kPi * std::pow(20, 1.5))) && near(round_poisson_kernel({.dimension = 2, .outer = 2}, 1e-14, Point{1, 0.2}, Point{0, 2}), round_poisson_kernel({.dimension = 2, .outer = 2}, 0, Point{1, 0.2}, Point{0, 2}).value_or(0.0)), "kernels");
    t.expect(round_poisson_kernel({.dimension = 2, .outer = 2}, 0, Point{1, 0}, Point{1, 1}) == kDomain, "a point that is not on the boundary");
}

auto plates(TestContext& t) -> void {
    t.expect(near(clamped_ball_green(2, Point{0, 0}, Point{0, 0}), 4 / (16 * kPi)) && near(clamped_ball_green(1, Point{0.5, 0}, Point{0, 0}), ((1 - 0.25) / 2 + 0.25 * std::log(0.5)) / (8 * kPi)) && clamped_ball_green(1, Point{1, 0}, Point{0.3, 0.2}).transform([](double v) { return std::abs(v) < 1e-20; }) == true, "a clamped plate");
    // A half plane: 4 x y in the image, (d^2 log(d / image) + 2 x y) / (8 pi).
    t.expect(near(clamped_half_space_green(Point{0, 1}, Point{0, 3}), (4 * std::log(0.5) + 6) / (8 * kPi)) && near(clamped_half_space_green(Point{0, 0, 1}, Point{0, 0, 1}), 2 / (16 * kPi)), "half spaces");
    t.expect(clamped_half_space_green(Point{0, -1}, Point{0, 3}) == kDomain && clamped_ball_green(1, Point{0, 0, 0, 0}, Point{0, 0, 0, 0}) == kDomain && clamped_ball_green(1, Point{2, 0}, Point{0, 0}) == kDomain, "refused");
}

auto wedges(TestContext& t) -> void {
    // A quarter of the plane has three images, and a half plane one.
    const auto quarter = product_green({HalfLine{}, HalfLine{kSlope}}, -4, Point{std::cos(0.3), std::sin(0.3)}, Point{2 * std::cos(1.2), 2 * std::sin(1.2)});
    t.expect(near(wedge_green({kPi / 2, EndCondition::slope, EndCondition::value}, -4, {1, 0.3}, {2, 1.2}), quarter.value_or(0.0), 1e-10), "a quarter");
    t.expect(near(wedge_green({kPi, EndCondition::value, EndCondition::value}, 0, {1, 0.3}, {2, 1.2}), std::log((5 - 4 * std::cos(1.5)) / (5 - 4 * std::cos(0.9))) / (4 * kPi)), "a half plane");
    // By the map z^(pi / opening): log|(z^m - conj(s)^m) / (z^m - s^m)| / (2 pi), for three quarters of the plane and for the plane with a cut.
    const auto mapped = [](double opening, double a, double b) {
        const double m = kPi / opening;
        const Z z = std::polar(1.0, m * a);
        const Z s = std::polar(std::pow(2.0, m), m * b);
        return std::log(std::abs((z - std::conj(s)) / (z - s))) / (2 * kPi);
    };
    t.expect(near(wedge_green({1.5 * kPi, EndCondition::value, EndCondition::value}, 0, {1, 0.3}, {2, 4.2}), mapped(1.5 * kPi, 0.3, 4.2), 1e-10) && near(wedge_green({2 * kPi, EndCondition::value, EndCondition::value}, 0, {1, 0.3}, {2, 6.0}), mapped(2 * kPi, 0.3, 6.0), 1e-10), "corners that look inward");
    // Three dimensions before a screen: at 45 degrees behind it only what bends around the edge.
    t.expect(near(wedge_green({kPi, EndCondition::value, EndCondition::value}, -4, {1, 0.3}, {2, 1.2}, 0.7), product_green({WholeLine{}, HalfLine{}, WholeLine{}}, -4, Point{std::cos(0.3), std::sin(0.3), 0.7}, Point{2 * std::cos(1.2), 2 * std::sin(1.2), 0}).value_or(0.0), 1e-10), "with a height");
    // The tip of a cone of the whole angle g has the heat kernel (2 pi / g) / (4 pi t) for a source at it, on a wedge with du/dn = 0: pi / opening.
    t.expect(near(wedge_heat_kernel({2.0, EndCondition::slope, EndCondition::slope}, 1.0, {1e-9, 0.3}, {1e-9, 1.2}), kPi / 2.0 * 2 / (4 * kPi), 1e-7), "at the tip");
    t.expect(wedge_green({7, EndCondition::value, EndCondition::value}, 0, {1, 0.3}, {2, 1.2}) == kDomain && wedge_green({1, EndCondition::value, EndCondition::value}, 0, {1, 0.3}, {2, 1.2}) == kDomain && wedge_green({2, EndCondition::value, EndCondition::value}, 0, {1, 0.3}, {1, 0.3}) == kDomain, "refused");
}

auto cylinder_and_sphere(TestContext& t) -> void {
    const RoundDomain disc{.dimension = 2, .outer = 1};
    const Point x{0.3, 0.1, 0.4};
    const Point s{-0.2, 0.3, 0.7};
    // A tall can is an infinite cylinder, a periodic one too.
    const auto pipe = cylinder_green(disc, WholeLine{}, 0, x, s);
    t.expect(near(cylinder_green(disc, PeriodicLine{12}, 0, x, s), pipe.value_or(0.0), 1e-8) && near(cylinder_green(disc, Interval{12, {}, {}}, 0, Point{0.3, 0.1, 6.4}, Point{-0.2, 0.3, 6.7}), pipe.value_or(0.0), 1e-8), std::format("tall cans and a pipe: {} {} {}", pipe.value_or(0.0).real(), cylinder_green(disc, PeriodicLine{12}, 0, x, s).value_or(0.0).real(), cylinder_green(disc, Interval{12, {}, {}}, 0, Point{0.3, 0.1, 6.4}, Point{-0.2, 0.3, 6.7}).value_or(0.0).real()));
    // Two half pipes make a pipe.
    const auto half = zip_results(cylinder_green(disc, HalfLine{}, 0, x, s), cylinder_green(disc, HalfLine{kSlope}, 0, x, s)).transform(unpacked([](Z a, Z b) { return (a + b) / 2.0; }));
    t.expect(near(half, pipe.value_or(0.0), 1e-8) && cylinder_green({.dimension = 3, .outer = 1}, WholeLine{}, 0, x, s) == kDomain, "half pipes");
    // Waves in a pipe without end, by mpmath as the sum over the guided and the decaying modes J_m(j r): none is guided for k = 2, three for k = 7 but for their angles.
    const Point here{0.3, 0.1, 0.2};
    const Point there{-0.2, 0.3, 1.7};
    t.expect(near(cylinder_green(disc, WholeLine{}, -9, here, there), {-0.1031174953922881, -0.2092578039743277}, 1e-10) && near(cylinder_green(disc, WholeLine{}, -49, here, there), {-0.1801872078756008, -0.04720726363201896}, 1e-10), "guided waves");
    t.expect(near(cylinder_green(disc, HalfLine{}, -49, here, there), {0.05504237081029687, -0.1518730133558397}, 1e-10), "a closed end");
    // A little damping changes little, on either side of the axis.
    t.expect(near(cylinder_green(disc, WholeLine{}, {-9, -1e-7}, here, there), {-0.1031174953922881, -0.2092578039743277}, 1e-6) && near(cylinder_green(disc, WholeLine{}, {-9, 1e-7}, here, there), {-0.1031174953922881, 0.2092578039743277}, 1e-6), "damping");
    // Short waves cost a series for each mode: refused beyond a million terms, symmetric in x and s before that.
    const auto waves = [&](double k2, const Point& a, const Point& b) { return cylinder_green(disc, PeriodicLine{2}, -k2, a, b); };
    t.expect(waves(47574074.6, x, s) == std::unexpected(MathError::not_converged) && waves(1e300, x, s) == std::unexpected(MathError::not_converged) && near(waves(2500.3, x, s), waves(2500.3, s, x).value_or(1e300), 1e-8), "short waves");
    t.expect(near(sphere_surface_green(3, 0, kPi), -1 / (4 * kPi)) && near(sphere_surface_green(3, 0, kPi / 2), (std::numbers::ln2 - 1) / (4 * kPi)) && near(sphere_surface_green(2, 0.75 / 4 + 0.25 / 4 * 0, kPi / 2), sphere_surface_green(1, 0.75, kPi / 2).value_or(0.0)), "sphere");
    // Near the source it is that of the plane, -log(R angle) / (2 pi) and a constant.
    t.expect(zip_results(sphere_surface_green(1, 2, 1e-4), sphere_surface_green(1, 2, 2e-4)).transform(unpacked([](Z a, Z b) { return std::abs(a - b - std::numbers::ln2 / (2 * kPi)) < 1e-6; })) == true && sphere_surface_green(1, -2, 1) == kDomain && sphere_surface_green(1, 1, 0) == kDomain, "singularity and eigenvalue");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.round_green").test("balls", balls).test("without flux", without_flux).test("in time", in_time).test("Poisson", poisson).test("plates", plates).test("wedges", wedges).test("cylinder and sphere", cylinder_and_sphere).run();
}
