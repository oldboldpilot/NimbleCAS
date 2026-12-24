// Tests for nimblecas.planar_green. References: Nehari, Conformal Mapping, chapter 5; Driscoll and Trefethen, Schwarz-Christoffel Mapping; images in lines
// and circles; the conformal radius of the unit square at its middle, 8 sqrt(pi) / Gamma(1/4)^2 = 1.0787052 times half of its side (Polya and Szego).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.planar_green;
import nimblecas.product_green;
import nimblecas.railway;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Z = PlanePoint;
constexpr double kPi = std::numbers::pi;
constexpr auto kDomain = std::unexpected(MathError::domain_error);

auto near(const Result<double>& got, double want, double error = 1e-13) -> bool { return got.transform([&](double v) { return std::abs(v - want) <= error * std::max(1e-3, std::abs(want)); }) == true; }
auto green(const Result<DiscMap>& map, Z x, Z s) -> Result<double> { return map.and_then([&](const DiscMap& m) { return conformal_green(m, x, s); }); }

auto maps(TestContext& t) -> void {
    const Z x{0.4, 0.7};
    const Z s{1.1, 0.3};
    t.expect(near(green(half_plane_map(), x, s), std::log(std::abs((x - std::conj(s)) / (x - s))) / (2 * kPi)), "half plane");
    t.expect(near(green(disc_map({1, 0}, 2), x, s), std::log(std::abs((4.0 - (x - 1.0) * std::conj(s - 1.0)) / (2.0 * (x - s)))) / (2 * kPi)), "disc");
    t.expect(near(green(strip_map(2), x, s), product_green({WholeLine{}, Interval{2.0}}, 0, std::array{0.4, 0.7}, std::array{1.1, 0.3}).value_or(0.0).real()) && near(green(strip_map(2), 12.0 + x, 12.0 + s), green(strip_map(2), x, s).value_or(0.0), 1e-6), "strip, and far away in it");
    t.expect(near(green(half_strip_map(2), x, s), product_green({Interval{2.0}, HalfLine{}}, 0, std::array{0.4, 0.7}, std::array{1.1, 0.3}).value_or(0.0).real()), "half strip");
    t.expect(near(green(wedge_map(kPi / 2), x, s), product_green({HalfLine{}, HalfLine{}}, 0, std::array{0.4, 0.7}, std::array{1.1, 0.3}).value_or(0.0).real()), "quarter");
    // A half disc has the images of the disc turned over; the whole disc with a cut is the largest sector.
    const auto disc = disc_map(0.0, 2.0);
    t.expect(near(green(sector_map(kPi, 2), x, s), green(disc, x, s).value_or(0.0) - green(disc, x, std::conj(s)).value_or(0.0), 1e-12) && green(sector_map(2 * kPi, 2), x, s).transform([](double g) { return g > 0.01; }) == true, "half disc");
    // Outside of a disc, an ellipse and a slit; far away G is bounded, and that of a slit follows from 1 / w = z + sqrt(z^2 - 1).
    const auto slit = [](Z z) { const Z q = z + std::sqrt(z - 1.0) * std::sqrt(z + 1.0); return 1.0 / q; };
    const Z a = slit({2, 1});
    const Z b = slit({-1, 0.5});
    t.expect(near(green(ellipse_outside_map(1, 0), {2, 1}, {-1, 0.5}), -std::log(std::abs((a - b) / (1.0 - std::conj(b) * a))) / (2 * kPi)) && near(green(ellipse_outside_map(2, 2), {3, 0}, {0, 4}), std::log(std::abs(Z{3, 0} * Z{0, -4} - 4.0) / (2 * 5)) / (2 * kPi)) && near(green(disc_outside_map({1, 1}, 1), {3, 1}, {1, 4}), std::log(std::abs(Z{2, 0} * Z{0, -3} - 1.0) / std::sqrt(13)) / (2 * kPi)), "outsides");
    t.expect(green(ellipse_outside_map(2, 1), {2, 0}, {3, 0}).transform([](double g) { return std::abs(g) < 1e-14; }) == true && green(ellipse_outside_map(2, 1), {0, 1}, {3, 0}).transform([](double g) { return std::abs(g) < 1e-14; }) == true, "zero on the ellipse");
}

auto polygons(TestContext& t) -> void {
    const std::array<Z, 4> square{Z{0, 0}, Z{1, 0}, Z{1, 1}, Z{0, 1}};
    const auto map = polygon_map(square);
    t.expect(near(green(map, {0.3, 0.4}, {0.6, 0.5}), product_green({Interval{1.0}, Interval{1.0}}, 0, std::array{0.3, 0.4}, std::array{0.6, 0.5}).value_or(0.0).real(), 1e-8), "a square");
    const double g = std::tgamma(0.25);
    t.expect(near(map.and_then([](const DiscMap& m) { return conformal_radius(m, {0.5, 0.5}); }), 4 * std::sqrt(kPi) / (g * g), 1e-8), "its conformal radius");
    // By symmetry each side has a quarter of the measure from the middle, and a corner of an L is hidden.
    t.expect(near(map.and_then([](const DiscMap& m) { return harmonic_measure(m, {0.5, 0.5}, {0, 0}, {1, 0}); }), 0.25, 1e-6) && green(map, {1.2, 0.5}, {0.5, 0.5}).transform([](double) { return true; }).value_or(false) == false, "sides");
    const std::array<Z, 6> corner{Z{0, 0}, Z{2, 0}, Z{2, 1}, Z{1, 1}, Z{1, 2}, Z{0, 2}};
    const auto l = polygon_map(corner);
    t.expect(zip_results(green(l, {1.7, 0.5}, {0.5, 1.7}), green(l, {0.5, 1.7}, {1.7, 0.5}), green(map, {0.4, 0.5}, {0.5, 0.6})).transform(unpacked([](double a, double b, double c) { return a > 0 && std::abs(a - b) < 1e-9 && a < c / 10; })) == true, "an L");
}

auto boundary_values(TestContext& t) -> void {
    const DiscMap half = half_plane_map();
    t.expect(near(conformal_poisson_kernel(half, {1, 2}, 0.0), 2 / (kPi * 5)) && conformal_poisson_kernel(half, {1, 2}, {0, 1}) == kDomain, "Poisson's kernel");
    t.expect(near(harmonic_measure(half, {0, 1}, -1.0, 1.0), 0.5) && near(harmonic_measure(half, {0, 1}, 1.0, -1.0), 0.5), "the angle at which a piece is seen");
    t.expect(near(harmonic_measure(half, {1, 1}, -1.0, 1.0), std::atan(2.0) / kPi) && near(harmonic_measure(half, {1, 1}, 1.0, -1.0), 1 - std::atan(2.0) / kPi), "seen from the side");
    // High up in a half strip the map has another form: its slope is still that of a difference.
    t.with(half_strip_map(2), "half strip", [&](const DiscMap& m) {
        const Z z{0.7, 13.5};
        t.expect(zip_results(m.slope(z), m.to_disc(z + 1e-4), m.to_disc(z - 1e-4), m.to_disc(z)).transform(unpacked([](Z d, Z a, Z b, Z w) { return std::abs(d) > 1e-10 && std::abs((a - b) / 2e-4 / d - 1.0) < 1e-3 && std::abs(w) < 1; })) == true, "far up");
    });
    // The data Re(z^2) on a disc and exp(-y) cos(x) on the half strip.
    t.expect(near(disc_map({1, 0}, 2).and_then([](const DiscMap& m) { return conformal_harmonic(m, [](Z y) { return (y * y).real(); }, {0.5, 0.8}); }), 0.25 - 0.64, 1e-10) && near(half_strip_map(2).and_then([](const DiscMap& m) { return conformal_harmonic(m, [](Z y) { return std::exp(-y.imag()) * std::cos(y.real()); }, {0.5, 0.8}); }), std::exp(-0.8) * std::cos(0.5), 1e-9), "harmonic functions");
    const std::array<Z, 2> jumps{Z{-1}, Z{1}};
    t.expect(near(conformal_harmonic(half, [](Z y) { return std::abs(y.real()) < 1 ? 1.0 : 0.0; }, {0, 1}, jumps), 0.5, 1e-10), "a jump");
    // N on the half plane: -(log|x - s| + log|x - conj s|) / (2 pi) and what depends on one point only.
    const auto n = [&](Z x, Z s) { return conformal_neumann_green(half, x, s).value_or(0.0) + std::log(std::abs((x - s) * (x - std::conj(s)))) / (2 * kPi); };
    t.expect(std::abs(n({1, 2}, {0.3, 1}) + n({-2, 1}, {4, 0.2}) - n({1, 2}, {4, 0.2}) - n({-2, 1}, {0.3, 1})) < 1e-14, "without flux");
    t.expect(conformal_green(half, {1, 1}, {1, 1}) == kDomain && conformal_green(half, {1, -1}, {1, 1}) == kDomain && !strip_map(0) && !wedge_map(7) && !ellipse_outside_map(1, 2) && !disc_map(0.0, -1) && conformal_harmonic(half, {}, {0, 1}) == kDomain, "refused");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.planar_green").test("maps", maps).test("polygons", polygons).test("boundary values", boundary_values).run(); }
