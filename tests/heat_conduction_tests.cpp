// Tests for nimblecas.heat_conduction. Known answers: transients by inverting the Laplace transform and the fins by integrating
// the temperature, both with mpmath (25 digits); worked examples of Incropera and DeWitt (6th edition).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.heat_conduction;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr double kPi = std::numbers::pi;
auto near(TestContext& t, const Result<double>& got, double want, double relative, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= relative * std::abs(want); }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}

auto steady(TestContext& t) -> void {
    near(t, layer_resistance(BodyShape::plate, 0, 0.1, 0.5, 2), 0.1, 1e-15, "a wall");
    near(t, layer_resistance(BodyShape::cylinder, 1, std::numbers::e, 1, 2), 1 / (4 * kPi), 1e-15, "a tube");
    near(t, layer_resistance(BodyShape::sphere, 1, 2, 1), 1 / (8 * kPi), 1e-15, "a shell");
    t.with(zip_results(series_resistance(std::array{1.0, 2.0}), parallel_resistance(std::array{1.0, 2.0})), "series_resistance and parallel_resistance give values", [&](const auto& made) {
        const auto& [first, second] = made;
        near(t, first * second, 2, 1e-15, "both ways");
    });
    // Example 3.5: k = 0.055, h = 5 give 11 mm.
    near(t, critical_insulation_radius(BodyShape::cylinder, 0.055, 5), 0.011, 1e-14, "insulation");
    near(t, source_temperature(BodyShape::sphere, 2, 3, 1, 10, 0), 12, 1e-15, "a source");
    // The eccentric cylinders with the same axis are a tube.
    t.with(layer_resistance(BodyShape::cylinder, 0.5, 1.5, 1), "layer_resistance gives a value", [&](const auto& value) {
        near(t, shape_factor(ShapeFactor::eccentric, 1, 3, 0), 1 / value, 1e-14, "concentric");
    });
    // The mirror image of a cylinder below a plane, halfway: twice the factor of the pair.
    t.with(shape_factor(ShapeFactor::two_cylinders, 1, 1, 4), "shape_factor gives a value", [&](const auto& value) {
        near(t, shape_factor(ShapeFactor::buried_cylinder, 1, 2, 10), 2 * 10 * value, 1e-14, "the image");
    });
    t.expect(shape_factor(ShapeFactor::buried_cylinder, 1, 2, 5) == std::unexpected(MathError::domain_error) && !critical_insulation_radius(BodyShape::plate, 1, 1), "not valid");
}
auto fins(TestContext& t) -> void {
    // m = 20 from h = 40, k = 100, t = 2 mm, with a corrected length of 0.03.
    t.with(fin_performance({.shape = FinShape::annular, .length = 0.029, .thickness = 0.002, .base_radius = 0.02, .conductivity = 100, .coefficient = 40}), "fin_performance gives a value", [&](const auto& ring) {
        near(t, ring.efficiency, 0.8428903570852991, 1e-12, "a ring");
        near(t, ring.area, 2 * kPi * (0.05 * 0.05 - 0.02 * 0.02), 1e-13, "its area");
    });
    t.with(fin_performance({.shape = FinShape::triangular, .length = 0.05, .thickness = 0.002, .conductivity = 100, .coefficient = 40}), "fin_performance gives a value", [&](const auto& value) {
        near(t, value.efficiency, 0.697774657964008, 1e-12, "a wedge");
    });
    t.with(fin_performance({.shape = FinShape::triangular, .length = 1, .thickness = 0.001, .conductivity = 1, .coefficient = 100}), "fin_performance gives a value", [&](const auto& value) {
        near(t, value.efficiency, 0.00223481762772285923, 1e-11, "a long wedge");
    });
    t.with(fin_performance({.shape = FinShape::pin, .length = 0.05, .thickness = 0.004, .conductivity = 100, .coefficient = 40}), "fin_performance gives a value", [&](const auto& pin) {
        near(t, pin.heat, std::sqrt(40 * kPi * 0.004 * 100 * kPi * 4e-6) * std::tanh(20 * 0.051), 1e-12, "a pin");
    });
    near(t, fin_temperature(FinTip::insulated, 2, 1, 0.25), std::cosh(1.5) / std::cosh(2), 1e-14, "insulated");
    near(t, fin_temperature(FinTip::convective, 2, 1, 0.25, 0.3), (std::cosh(1.5) + 0.3 * std::sinh(1.5)) / (std::cosh(2) + 0.3 * std::sinh(2)), 1e-14, "convective");
    near(t, fin_temperature(FinTip::fixed, 2, 1, 0.25, 0.4), (std::sinh(1.5) + 0.4 * std::sinh(0.5)) / std::sinh(2), 1e-14, "fixed");
    near(t, finned_surface_efficiency(8, 10, 0.5), 0.6, 1e-15, "a finned surface");
    t.expect(fin_performance({.length = 0.1, .thickness = 0.01, .conductivity = 0.1, .coefficient = 50}) == std::unexpected(MathError::domain_error), "a thick fin");
}
auto transients(TestContext& t) -> void {
    const auto check = [&](BodyShape shape, double biot, double fourier, double x, double temperature, double heat) {
        t.with(transient_response(shape, biot, fourier, x), "transient_response gives a value", [&](const auto& r) {
            near(t, r.temperature, temperature, 1e-12, "temperature");
            near(t, r.heat, heat, 1e-11, "heat");
        });
    };
    check(BodyShape::plate, 2, 0.3, 0.5, 0.7155414304406465, 0.3189958325483602);
    check(BodyShape::cylinder, 0.5, 0.05, 0.8, 0.9429201551898079, 0.04578263200015261);
    check(BodyShape::sphere, 5, 0.01, 0.9, 0.8278431741116273, 0.1056321704683202);
    // Table 5.1: Bi = 1 has the roots 0.8603, 1.2558 and 1.5708.
    t.with(transient_roots(BodyShape::plate, 1, 1), "transient_roots gives a value", [&](const auto& value) {
        near(t, value.front(), 0.8603335890193798, 1e-15, "plate");
    });
    t.with(transient_roots(BodyShape::cylinder, 1, 1), "transient_roots gives a value", [&](const auto& value) {
        near(t, value.front(), 1.2558, 5e-5, "cylinder");
    });
    t.with(transient_roots(BodyShape::sphere, 1, 3), "transient_roots gives a value", [&](const auto& value) {
        near(t, value.back(), 2.5 * kPi, 1e-15, "sphere");
    });
    t.expect(transient_response(BodyShape::plate, 1, 1e-5, 0) == std::unexpected(MathError::not_implemented) && !heisler_response(BodyShape::plate, 1, 0.1, 0) && !lumped_response(0.2, 1), "not valid");
    // Effusivities 4 and 1.
    near(t, contact_temperature({4, 1}, 10, {2, 4}, 20), 12, 1e-15, "contact");
}
auto half_spaces(TestContext& t) -> void {
    const HalfSpace wall{.conductivity = 1.5, .diffusivity = 1e-6};
    near(t, half_space_film(wall, 50, 0.01, 300), 0.2532822748124266, 1e-13, "film");
    near(t, half_space_film({1, 1}, 30, 0.4, 1), 0.7593579833745972, 1e-13, "a strong film");
    near(t, half_space_jump(wall, 0.01, 300), std::erfc(0.01 / 2 / std::sqrt(3e-4)), 1e-14, "jump");
    near(t, half_space_flux(wall, 1000, 0, 300), 2000 * std::sqrt(3e-4 / kPi) / 1.5, 1e-14, "flux");
    // Example 5.6: water mains. Soil at 20 degrees, surface at -15, 60 days, alpha = 0.138e-6: 0 degrees at 0.68 m.
    near(t, half_space_jump({.conductivity = 0.52, .diffusivity = 0.138e-6}, 0.68, 60 * 86400), 20.0 / 35, 0.01, "water mains");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.heat_conduction").test("steady conduction", steady).test("fins", fins).test("transients", transients).test("half spaces", half_spaces).run();
}
