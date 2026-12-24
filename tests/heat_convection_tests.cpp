// Tests for nimblecas.heat_convection. Known answers: worked examples and tables of Incropera and DeWitt (6th edition).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.heat_convection;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto near(TestContext& t, const Result<double>& got, double want, double relative, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= relative * std::abs(want); }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}

auto correlations(TestContext& t) -> void {
    using enum FlowCorrelation;
    const auto check = [&](FlowCorrelation kind, const FlowState& s, double want, std::string_view what) { near(t, nusselt_number(kind, s), want, 2e-3, what); };
    check(plate_laminar, {9597, 0.687}, 57.4, "example 7.1");                                          // printed
    check(cylinder_crossflow, {6071, 0.70}, 40.6, "example 7.4, Churchill and Bernstein");             // printed
    check(sphere_flow, {6510, 0.71}, 2 + (0.4 * std::sqrt(6510) + 0.06 * std::pow(6510, 2.0 / 3)) * std::pow(0.71, 0.4), "Whitaker");
    check(natural_plate, {1.813e9, 0.690}, 147, "example 9.2");                                        // printed
    near(t, nusselt_number(natural_cylinder, {5.073e6, 0.697}), 23.3, 0.01, "example 9.4");      // printed, with rounding
    // By hand from the formulas at round numbers.
    check(plate_laminar_local, {1e4, 1}, 33.2, "local");
    check(plate_turbulent_local, {1e6, 1}, 0.0296 * 63095.73445, "turbulent");
    check(plate_mixed, {1e6, 1}, 0.037 * 63095.73445 - 871, "mixed");
    check(tube_laminar_entry, {1000, 8, 8}, 3.66 + 66.8 / 5, "Hausen");
    check(tube_heating, {1e5, 1}, 230, "Dittus and Boelter");
    check(tube_cooling, {1e5, 10}, 230 * 1.995262, "cooling");
    check(tube_sieder_tate, {1e5, 8, 20, 2}, 540 * 1.101905, "Sieder and Tate");
    // f = (0.79 log(1e5) - 1.64)^-2 = 0.017992.
    check(tube_gnielinski, {1e5, 1}, 0.017992 / 8 * 99000, "Gnielinski");
    check(natural_sphere, {1e8, 0.7}, 2 + 58.9 / std::pow(1 + std::pow(0.67, 0.5625), 4.0 / 9), "a sphere");
    check(natural_hot_top, {1e8, 0.7}, 0.15 * 464.1589, "hot above");
    check(natural_hot_bottom, {1e8, 0.7}, 27, "hot below");
    t.expect(nusselt_number(tube_laminar_wall, {1000, 5}) == 3.66 && nusselt_number(tube_laminar_flux, {1000, 5}) == 4.36, "developed");
    t.expect(nusselt_number(tube_heating, {5000, 5}) == std::unexpected(MathError::domain_error) && !nusselt_number(tube_heating, {1e5, 5, 5}) && !nusselt_number(cylinder_crossflow, {1, 0.1}) &&
                 !nusselt_number(plate_laminar, {1e4, 1, 100, 2}),
             "outside the range");
    // Smooth tubes in Moody's diagram: 0.0180 at 1e5; with the roughness 0.01 and Re = 1e5: 0.0385.
    near(t, tube_friction(1e5), 0.0180, 3e-3, "smooth");
    near(t, tube_friction(1e5, 0.01), 0.0385, 5e-3, "rough");
    t.expect(tube_friction(1000) == 0.064 && !tube_friction(3000), "laminar");
    t.with(nusselt_number(tube_laminar_flux, {1000, 5}), "nusselt_number gives a value", [&](const auto& value) {
        near(t, film_coefficient(value, 0.5, 0.109), 20, 1e-14, "film");
    });
    near(t, rayleigh_number(10, 0.003, 10, 2, 1e-5, 2e-5), 1.2e10, 1e-14, "Rayleigh");
}

auto exchangers(TestContext& t) -> void {
    using enum ExchangerKind;
    // Example 11.1: oil cooled by water in counter flow: 8524 W, differences 43.2 K, U = 37.8 over pi 0.025 L with L = 66.5 m.
    const FluidStream oil{.capacity_rate = 0.1 * 2131, .inlet = 100};
    const FluidStream water{.capacity_rate = 0.2 * 4178, .inlet = 30};
    near(t, log_mean_difference(100 - 40.2, 60 - 30), 43.2, 1e-3, "example 11.1");
    // a (1 + x / 2 - x^2 / 12) for near values, where a difference of logarithms loses digits.
    const double x = 2.0e-5;
    near(t, log_mean_difference(0.01, 0.01 * (1 + x)), 0.01 * (1 + x / 2 - x * x / 12), 1e-14, "near differences");
    near(t, required_conductance(counter_flow, 8524, oil, water), 37.8 * std::numbers::pi * 0.025 * 66.5, 5e-3, "its size");
    // Closed values: e = 1 - exp(-2) and so on at a ratio of 1.
    near(t, exchanger_effectiveness(parallel_flow, 1, 1), (1 - std::exp(-2)) / 2, 1e-15, "parallel");
    near(t, exchanger_effectiveness(counter_flow, 3, 1), 0.75, 1e-15, "counter");
    near(t, exchanger_effectiveness(shell_and_tube, 200, 1), 2 / (2 + std::numbers::sqrt2), 1e-14, "one shell");
    // Two shells of effectiveness e in series: 2 e / (1 + e).
    t.with(exchanger_effectiveness(shell_and_tube, 0.7, 1), "exchanger_effectiveness gives a value", [&](double e) {
        near(t, exchanger_effectiveness(shell_and_tube, 1.4, 1, 2), 2 * e / (1 + e), 1e-14, "two shells");
    });
    near(t, exchanger_effectiveness(cross_unmixed, 1, 0.5), 0.54748983388114005, 1e-14, "unmixed, by a double integral");
    near(t, exchanger_effectiveness(cross_max_mixed, std::numbers::ln2, 0.5), 2 * (1 - std::exp(-0.25)), 1e-15, "max mixed");
    near(t, exchanger_effectiveness(cross_min_mixed, 2 * std::numbers::ln2, 0.5), 1 - std::exp(-1), 1e-15, "min mixed");
    near(t, log_mean_correction(counter_flow, 2, 0.4), 1, 1e-13, "no correction");
    near(t, log_mean_correction(counter_flow, 3, 0.999999999031), 1, 1e-13, "no correction near equal rates");
    t.with(rate_exchanger(counter_flow, 100, {100, 90}, {100, 10}), "rate_exchanger gives a value", [&](const auto& r) {
        t.expect(std::abs(r.heat - 4000) < 1e-9 && std::abs(r.hot_outlet - 50) < 1e-11 && std::abs(r.cold_outlet - 50) < 1e-11, "equal rates");
    });
    t.expect(exchanger_ntu(parallel_flow, 0.6, 1) == std::unexpected(MathError::domain_error) && !rate_exchanger(counter_flow, 1, {1, 0}, {1, 10}), "not possible");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.heat_convection").test("correlations", correlations).test("exchangers", exchangers).run(); }
