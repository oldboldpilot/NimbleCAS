// Tests for nimblecas.heat_radiation. Known answers: Planck's law and its integral with mpmath, the view factors by numerical
// integration of their definition, and textbook formulas for simple enclosures (Incropera and DeWitt, chapter 13).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.heat_radiation;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();

auto near(TestContext& t, const Result<double>& got, double want, double relative, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= relative * std::abs(want); }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}

auto blackbodies(TestContext& t) -> void {
    near(t, blackbody_power(1000), 56703.74419184429, 1e-14, "power");
    near(t, spectral_power(2e-6, 1500), 97428969386.65733, 1e-13, "Planck");
    near(t, peak_wavelength(5800), 2.897771955e-3 / 5800, 1e-9, "Wien");  // CODATA
    near(t, band_fraction(0, 2.898e-6, 1000), 0.2501062936572949, 1e-13, "band");
    near(t, band_fraction(0, 5.796e-6, 1000), 0.7197636948194772, 1e-13, "band");
    near(t, band_fraction(0, 2e-5, 1000), 0.9855538386660654, 1e-13, "band");
    near(t, band_fraction(2.898e-6, kInfinity, 1000), 1 - 0.2501062936572949, 1e-13, "the rest");
    t.expect(band_fraction(2e-6, 1e-6, 1000) == std::unexpected(MathError::domain_error) && !blackbody_power(-1), "refused");
}

auto views(TestContext& t) -> void {
    near(t, parallel_rectangles_view(2, 1, 1.5), 0.17593492815451567, 1e-12, "parallel");
    near(t, perpendicular_rectangles_view(2, 1, 1.5), 0.27488497202751827, 1e-12, "perpendicular");
    near(t, coaxial_disks_view(1, 2, 1.5), 0.6016533443880439, 1e-12, "disks");
    // The faces of a cube: an opposite one and four at its sides.
    t.with(zip_results(parallel_rectangles_view(1, 1, 1), perpendicular_rectangles_view(1, 1, 1)), "parallel_rectangles_view and perpendicular_rectangles_view give values", [&](const auto& made) {
        const auto& [first, second] = made;
        near(t, first + 4 * second, 1, 1e-14, "a cube");
    });
    // Long strips: opposite sides of a square, two sides at an angle of 90 degrees.
    near(t, segment_view({0, 0}, {1, 0}, {0, 1}, {1, 1}), std::numbers::sqrt2 - 1, 1e-14, "strips");
    near(t, segment_view({0, 0}, {1, 0}, {1, 0}, {1, 1}), 1 - std::numbers::sqrt2 / 2, 1e-14, "a corner");
    t.expect(segment_view({0, 0}, {1, 0}, {0.5, -1}, {0.5, 1}) == std::unexpected(MathError::domain_error), "through each other");
}

auto exchange(TestContext& t) -> void {
    const RadiatingSurface hot{.area = 2, .emissivity = 0.8, .temperature = 1000};
    const RadiatingSurface cold{.area = 2, .emissivity = 0.5, .temperature = 500};
    const double net = 53159.76017985402;  // sigma (1000^4 - 500^4)
    // Parallel plates: 1 / (1 / e1 + 1 / e2 - 1) = 4 / 9.
    near(t, two_surface_exchange(hot, cold, 1), 2 * net * 4 / 9, 1e-14, "plates");
    near(t, shielded_plates(hot, cold, {}), net * 4 / 9, 1e-14, "without a shield");
    near(t, shielded_plates(hot, cold, std::array{0.1}), net / (2.25 + 19), 1e-14, "one shield");
    t.with(radiation_coefficient(0.5, 400, 300), "radiation_coefficient gives a value", [&](const auto& value) {
        near(t, value * 100, 0.5 * 5.670374419184429e-8 * (256e8 - 81e8), 1e-14, "coefficient");
    });

    // A long triangular duct of equal sides, black surfaces, one insulated: q = A sigma (T1^4 - T2^4) (F12 + 1 / (1 / F13 + 1 / F23)) = 3/4.
    const std::vector<std::vector<double>> triangle{{0, 0.5, 0.5}, {0.5, 0, 0.5}, {0.5, 0.5, 0}};
    const std::array<RadiatingSurface, 3> duct{{{.area = 1, .temperature = 1000}, {.area = 1, .temperature = 500}, {.area = 1, .emissivity = 0.3}}};
    t.with(solve_enclosure(duct, triangle), "solve_enclosure gives a value", [&](const auto& r) {
        near(t, r.front().heat, 0.75 * net, 1e-13, "a duct");
        near(t, r.at(1).heat, -0.75 * net, 1e-13, "its cold side");
        near(t, r.back().temperature, std::pow((1e12 + 0.0625e12) / 2, 0.25), 1e-13, "the insulated side");
    });
    // Given heats: the same enclosure from the heat of the first surface.
    auto given = duct;
    given.front() = {.area = 1, .heat = 0.75 * net};
    t.with(solve_enclosure(given, triangle), "solve_enclosure gives a value", [&](const auto& value) {
        near(t, value.front().temperature, 1000, 1e-13, "the temperature");
    });
    given.at(1) = {.area = 1, .heat = 1};
    t.expect(solve_enclosure(given, triangle) == std::unexpected(MathError::division_by_zero), "only heats");
    t.expect(solve_enclosure(duct, {{0, 0.5, 0.4}, {0.5, 0, 0.5}, {0.5, 0.5, 0}}) == std::unexpected(MathError::domain_error), "an open enclosure");
    // Two pairs that do not see each other, one without a temperature.
    const std::array<RadiatingSurface, 4> apart{{{.area = 1, .temperature = 400}, {.area = 1}, {.area = 1}, {.area = 1}}};
    t.expect(solve_enclosure(apart, {{0, 1, 0, 0}, {1, 0, 0, 0}, {0, 0, 0, 1}, {0, 0, 1, 0}}) == std::unexpected(MathError::division_by_zero), "apart");
    // The last two surfaces see the hot one through a hole: with a share of 1e-9 they take its temperature, and with 1e-14
    // rounding decides about them.
    const std::array<RadiatingSurface, 3> hidden{{{.area = 1, .temperature = 400}, {.area = 1}, {.area = 1}}};
    const auto behind = [&](double hole) { return solve_enclosure(hidden, {{1 - hole, hole, 0}, {hole, 0, 1 - hole}, {0, 1 - hole, hole}}); };
    t.expect_that(behind(1e-9), [](const auto& s) { return std::abs(s.back().temperature - 400) < 1e-4; }, "through a hole");
    t.expect_error(behind(1e-14), MathError::division_by_zero, "a hole that is too small");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.heat_radiation").test("blackbodies", blackbodies).test("views", views).test("exchange", exchange).run(); }
