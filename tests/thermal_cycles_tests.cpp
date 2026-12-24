// Tests for nimblecas.thermal_cycles. Known answers: the closed formulas of the air-standard cycles (Cengel and Boles, chapter 9,
// whose Diesel example with ratio 18 and cutoff 2 has the efficiency 0.632), and a refrigerator with propane computed with
// mpmath from integrals of the Peng-Robinson equation.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.thermodynamics;
import nimblecas.thermal_cycles;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto near(TestContext& t, const Result<double>& got, double want, double relative, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= relative * std::abs(want); }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}
constexpr double kR = kGasConstant;

auto bounds(TestContext& t) -> void {
    near(t, carnot_efficiency(600, 300), 0.5, 1e-15, "Carnot");
    near(t, curzon_ahlborn_efficiency(400, 100), 0.5, 1e-15, "Curzon and Ahlborn");
    near(t, carnot_refrigeration(300, 250), 5, 1e-15, "refrigerator");
    near(t, carnot_heat_pump(300, 250), 6, 1e-15, "heat pump");
    t.expect(carnot_refrigeration(300, 300) == std::unexpected(MathError::domain_error) && !carnot_efficiency(300, 301) && !carnot_efficiency(300, 0), "the range");
}
auto gases(TestContext& t) -> void {
    const PerfectGas air{.heat_ratio = 1.4, .temperature = 290, .pressure = 95000};
    t.with(otto_cycle(air, 8, 23000), "otto_cycle gives a value", [&](const auto& otto) {
        near(t, otto.performance, 1 - std::pow(8, -0.4), 1e-13, "Otto");
        near(t, otto.heat_in, 23000, 1e-13, "Otto's heat");
        near(t, otto.states.at(2).temperature, 290 * std::pow(8, 0.4) + 23000 / (2.5 * kR), 1e-13, "after the combustion");
        t.expect(otto.states.size() == 4, "four states");
    });
    t.with(diesel_cycle(air, 18, 2), "diesel_cycle gives a value", [&](const auto& value) {
        near(t, value.performance, 1 - std::pow(18, -0.4) * (std::pow(2, 1.4) - 1) / 1.4, 1e-13, "Diesel");
    });
    t.with(diesel_cycle(air, 18, 2), "diesel_cycle gives a value", [&](const auto& value) {
        near(t, value.performance, 0.632, 1e-3, "Cengel's Diesel engine");
    });
    // Sabathe: 1 - r^(1-k) (a c^k - 1) / (a - 1 + k a (c - 1)).
    t.with(dual_cycle(air, 16, 1.5, 1.8), "dual_cycle gives a value", [&](const auto& value) {
        near(t, value.performance, 1 - std::pow(16, -0.4) * (1.5 * std::pow(1.8, 1.4) - 1) / (0.5 + 1.4 * 1.5 * 0.8), 1e-13, "dual");
    });
    const PerfectGas inlet{.temperature = 300, .pressure = 1e5};
    t.with(brayton_cycle(inlet, 8, 1300), "brayton_cycle gives a value", [&](const auto& value) {
        near(t, value.performance, 1 - std::pow(8, -0.4 / 1.4), 1e-13, "Brayton");
    });
    // Regeneration without losses: 1 - (T1 / T3) r^((k-1)/k).
    t.with(brayton_cycle(inlet, 8, 1300, {.regenerator = 1}), "brayton_cycle gives a value", [&](const auto& value) {
        near(t, value.performance, 1 - 300.0 / 1300 * std::pow(8, 0.4 / 1.4), 1e-13, "regeneration");
    });
    // Losses: w = cp (0.85 * 1300 (1 - 1/f) - 300 (f - 1) / 0.8).
    const double f = std::pow(8, 0.4 / 1.4);
    t.with(brayton_cycle(inlet, 8, 1300, {.compressor_efficiency = 0.8, .turbine_efficiency = 0.85}), "brayton_cycle gives a value", [&](const auto& value) {
        near(t, value.work, 3.5 * kR * (0.85 * 1300 * (1 - 1 / f) - 300 * (f - 1) / 0.8), 1e-12, "losses");
    });
    t.with(stirling_cycle(inlet, 3, 900), "stirling_cycle gives a value", [&](const auto& value) {
        near(t, value.performance, 2.0 / 3, 1e-14, "Stirling");
    });
    t.with(ericsson_cycle(inlet, 3, 900, 0.5), "ericsson_cycle gives a value", [&](const auto& value) {
        near(t, value.performance, kR * std::log(3) * 600 / (kR * std::log(3) * 900 + 0.5 * 3.5 * kR * 600), 1e-13, "Ericsson");
    });
    // Half of the heat between the isotherms is missing: (900 - 300) R / 0.4 / 2 for the isochores, 7/2 R for the isobars.
    t.with(stirling_cycle(inlet, 3, 900, 0.5), "stirling_cycle gives a value", [&](const auto& value) {
        near(t, value.heat_in, kR * (900 * std::log(3.0) + 750), 1e-13, "half a regenerator");
    });
    t.with(ericsson_cycle(inlet, 3, 900, 0.5), "ericsson_cycle gives a value", [&](const auto& value) {
        near(t, value.heat_in, kR * (900 * std::log(3.0) + 1050), 1e-13, "the same with isobars");
    });
    // At this ratio the exhaust is colder than the compressed gas.
    t.with(zip_results(brayton_cycle(inlet, 100, 1300, {.regenerator = 1}), brayton_cycle(inlet, 100, 1300)), "brayton_cycle gives a value", [&](const auto& made) {
        const auto& [first, second] = made;
        near(t, first.heat_in, second.heat_in, 1e-14, "no use of a regenerator");
    });
    t.expect(diesel_cycle(air, 4, 5) == std::unexpected(MathError::domain_error) && !brayton_cycle(inlet, 8, 400), "impossible");
}

const RealFluid kPropane{.equation = {CubicModel::peng_robinson, 369.83, 4.248e6, 0.152}, .heat_capacity = {20, 0.18}};

auto vapours(TestContext& t) -> void {
    t.with(vapour_compression_cycle(kPropane, 260, 310), "vapour_compression_cycle gives a value", [&](const auto& cooler) {
        near(t, cooler.states.front().pressure, 310235.748989, 1e-11, "the evaporator");
        near(t, cooler.states.at(1).pressure, 1274633.8039, 1e-11, "the condenser");
        near(t, cooler.states.at(1).temperature, 316.055190374, 1e-9, "after the compressor");
        near(t, cooler.heat_in, 11497.928984, 1e-9, "cooling");
        near(t, -cooler.work, 2919.31456077, 1e-9, "work");
        near(t, cooler.performance, 3.93857145046, 1e-9, "performance");
        t.with(vapour_compression_cycle(kPropane, 260, 310, {.superheat = 5, .subcooling = 5, .compressor_efficiency = 0.7}), "vapour_compression_cycle gives a value", [&](const auto& lossy) {
            t.expect(lossy.performance < cooler.performance && lossy.heat_in > cooler.heat_in, "losses");
        });
    });
    // Half of one mole each: the mean of the saturated states.
    t.with(saturation_at_pressure(kPropane.equation, 1e6), "saturation_at_pressure gives a value", [&](const auto& s) {
        t.with(fluid_state(kPropane, s.temperature, s.pressure, FluidPhase::liquid), "fluid_state gives a value", [&](const auto& value) {
            const double liquid = value.enthalpy;
            t.with(state_from_enthalpy(kPropane, 1e6, liquid + s.latent_heat / 2), "state_from_enthalpy gives a value", [&](const auto& half) {
                t.expect(half.quality && std::abs(*half.quality - 0.5) < 1e-9, "quality");
                near(t, half.state.volume, (s.liquid_volume + s.vapour_volume) / 2, 1e-9, "volume");
            });
        });
    });
    t.expect_that(state_from_entropy(kPropane, 1e6, 200), [&](const auto& value) { return !value.quality; }, "superheated");
    // A pump without losses works v dp, nearly.
    t.with(rankine_cycle(kPropane, 1e6, 3e6), "rankine_cycle gives a value", [&](const auto& plant) {
        const auto& liquid_in = plant.states.front();
        near(t, plant.states.at(1).enthalpy - liquid_in.enthalpy, liquid_in.volume * 2e6, 0.01, "the pump");
        t.expect_that(carnot_efficiency(plant.states.at(2).temperature, liquid_in.temperature), [&](const auto& value) {
            return plant.performance > 0.08 && plant.performance < value;
        }, "below Carnot");
        // Heated to the temperature of boiling and no more, it is the same vapour.
        t.expect_that(rankine_cycle(kPropane, 1e6, 3e6, {.superheat = plant.states.at(2).temperature}), [&](const ThermalCycle& c) { return std::abs(c.heat_in - plant.heat_in) < 1e-6 * plant.heat_in; }, "no superheat");
    });
    t.with(rankine_cycle(kPropane, 5e5, 5e6, {.superheat = 450, .reheat = 2e6}), "rankine_cycle gives a value", [&](const auto& reheated) {
        t.expect_that(rankine_cycle(kPropane, 5e5, 5e6, {.superheat = 450}), [&](const auto& value) {
            return reheated.states.size() == 6 && reheated.work > value.work;
        }, "reheating");
    });
    t.expect(rankine_cycle(kPropane, 1e6, 5e6) == std::unexpected(MathError::domain_error) && !rankine_cycle(kPropane, 1e6, 3e6, {.superheat = 300}), "no vapour");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.thermal_cycles").test("bounds", bounds).test("gas cycles", gases).test("vapour cycles", vapours).run(); }
