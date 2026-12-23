// Tests for nimblecas.statistical_mechanics. Reference values: mpmath with 25 digits (integrals of the
// definitions, not the formulas used here), hand derivations, and Beale, Phys. Rev. Lett. 76 (1996) 78
// for the principle of counting the states of the Ising lattice.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.evalnum;
import nimblecas.statistical_mechanics;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto near(TestContext& t, double got, double want, double relative, std::string_view what) -> void {
    t.expect(std::abs(got - want) <= relative * std::max(1e-300, std::abs(want)), std::format("{}: {}, not {}", what, got, want));
}
constexpr double inf = std::numeric_limits<double>::infinity();

auto ensembles(TestContext& t) -> void {
    // Two levels, 0 and 1, at T = 1/2: E = 1/(e^2 + 1).
    const auto two = canonical_ensemble(std::array{EnergyLevel{0, 1}, EnergyLevel{1, 1}}, 0.5).value();
    near(t, two.energy, 1 / (std::exp(2.0) + 1), 1e-15, "two levels");
    near(t, two.heat_capacity, 4 * std::exp(2.0) / std::pow(std::exp(2.0) + 1, 2), 1e-14, "Schottky");
    const auto cold = canonical_ensemble(std::array{EnergyLevel{-5e3, 3}, EnergyLevel{1e3, 1}}, 1e-3).value();
    near(t, cold.entropy, std::log(3.0), 1e-9, "a threefold ground state");
    const auto oscillator = oscillator_ensemble(2, 1).value();
    near(t, oscillator.energy, 1 / std::tanh(1.0), 1e-15, "coth");
    // Hot: ln Z = T/B + 1/3 + B/15T + ..
    near(t, std::exp(rotor_ensemble(1, 1e4).value().log_partition), 1e4 + 1.0 / 3 + 1 / 15e4, 1e-12, "Euler-Maclaurin");
}
auto symbolic(TestContext& t) -> void {
    // ln Z = -3/2 ln beta + c: energy 3/2 T, heat capacity 3/2.
    const auto s = symbolic_thermodynamics(parse("-3/2*ln(beta) + c").value()).value();
    t.expect(s.heat_capacity.to_string() == "3/2", s.heat_capacity.to_string());
    near(t, eval_double(s.energy, "beta", 0.25).value(), 6, 1e-15, "energy");
}
auto gases(TestContext& t) -> void {
    const auto cool = fermi_gas(0.5).value();
    near(t, cool.chemical_potential, 0.7431120842589131, 1e-12, "fermions, t = 1/2");
    near(t, cool.energy, 1.021642336790481, 1e-12, "energy");
    const auto hot = fermi_gas(3).value();
    near(t, hot.chemical_potential, -5.64456085219143, 1e-12, "fermions, t = 3");
    near(t, hot.energy, 4.614854987079695, 1e-12, "energy");
    near(t, fermi_gas(1e-3).value().energy, 0.6 * (1 + 5 * std::pow(std::numbers::pi, 2) / 12 * 1e-6), 1e-10, "Sommerfeld");
    const auto bosons = bose_gas(2).value();
    near(t, bosons.chemical_potential, -0.820701454897274, 1e-12, "bosons, t = 2");
    near(t, bosons.energy, 2.50146319011403, 1e-12, "energy");
    near(t, bose_gas(0.5).value().energy, 0.1361655500072151, 1e-13, "condensed");
    near(t, bose_gas(0.25).value().condensate, 0.875, 1e-15, "condensate");
    near(t, debye_heat_capacity(2).value(), 0.8254080384125028, 1e-14, "Debye");
    near(t, einstein_heat_capacity(2).value(), std::pow(1 / std::sinh(1.0), 2), 1e-15, "Einstein");
    // Helium at 300 K and 1 bar: 126.0 J/(mol K) (NIST 126.15 at 298.15 K and 1 bar).
    const double lambda = thermal_wavelength(6.6464731e-27, 298.15).value();
    const double entropy = sackur_tetrode(1.380649e-23 * 298.15 / 1e5 / std::pow(lambda, 3)).value();
    near(t, entropy * 8.314462618, 126.15, 1e-4, "helium");
    near(t, lennard_jones_virial(1).value(), -5.315745120262775, 1e-12, "Lennard-Jones, T = 1");
    near(t, lennard_jones_virial(10).value(), 0.9652549376938184, 1e-12, "Lennard-Jones, T = 10");
    const auto well = [](double r) { return r < 1 ? inf : r < 1.5 ? -1.0 : 0.0; };
    near(t, second_virial(well, 2, 1, std::array{1.0, 1.5}).value(), -1.132466696516822, 1e-9, "square well");
}
auto ising(TestContext& t) -> void {
    const auto hot = ising_square(1, 1 / 0.3).value();
    near(t, -0.3 * hot.free_energy, 0.7905590709512629, 1e-12, "K = 0.3, ln Z");
    near(t, hot.energy, -0.7044990708324451, 1e-12, "energy");
    near(t, hot.heat_capacity, 0.2862902028720458, 1e-11, "heat capacity");
    t.expect(hot.magnetization == 0, "no order");
    const auto cold = ising_square(-1, 1 / 0.6).value();
    near(t, -0.6 * cold.free_energy, 1.210132388288413, 1e-12, "K = 0.6, ln Z");
    near(t, cold.energy, -1.909086177684075, 1e-12, "energy");
    near(t, cold.heat_capacity, 0.3134453581261672, 1e-11, "heat capacity");
    near(t, cold.magnetization, 0.9736086674403005, 1e-13, "order");
    near(t, ising_critical_temperature(1).value(), 2.269185314213022, 1e-15, "critical temperature");
    near(t, ising_square(1, 2.269185314213022 * (1 + 1e-9)).value().energy, -std::numbers::sqrt2, 1e-7, "critical energy");
    // 4 x 4 with periodic boundaries: 2 states with no broken bond, 32 with 4, 64 with 6, 424 with 8.
    const auto counts = ising_state_counts(4, 4, true).value();
    t.expect(counts.at(0) == 2 && counts.at(2) == 0 && counts.at(4) == 32 && counts.at(6) == 64 && counts.at(8) == 424 &&
                 counts.at(32) == 2,
             "the 4 x 4 torus");
    t.expect(ising_state_counts(1, 3, false).value() == std::vector<std::int64_t>{2, 4, 2}, "three spins");
    near(t, ising_chain(1, 0, 2).value().energy, -std::tanh(0.5), 1e-15, "chain");
    near(t, ising_ring_log_partition(1, 0.5, 1, 1).value(), std::log(std::exp(1.5) + std::exp(0.5)), 1e-15, "a ring of one");
    // Without a coupling every spin is on its own, and the smaller eigenvalue is 0 for any field and temperature.
    for (const double h : {-1.1954, 0.3, 7.7}) {
        near(t, ising_ring_log_partition(0, h, 0.1, 1).value_or(0), std::log1p(std::exp(-20 * std::abs(h))) + 10 * std::abs(h), 1e-14,
             "one free spin");
    }
    near(t, ising_chain(1e-20, 0.5, 1).value().correlation_length, 0.021602036923588946, 1e-13, "a coupling that rounding hides");  // mpmath
    // z J = 2, T = 1: m = tanh 2m.
    near(t, mean_field_magnetization(0.5, 4, 0, 1).value(), 0.9575040240772687, 1e-14, "mean field");
}
auto refusals(TestContext& t) -> void {
    t.expect(!canonical_ensemble({}, 1) && !canonical_ensemble(std::array{EnergyLevel{}}, 0), "ensemble");
    t.expect(!oscillator_ensemble(1, -1) && !rotor_ensemble(0, 1), "temperature");
    t.expect(rotor_ensemble(1, 1e9) == std::unexpected(MathError::not_implemented), "too many terms");
    t.expect(!fermi_gas(1e-4) && !bose_gas(0) && !lennard_jones_virial(0.01), "ranges");
    t.expect(ising_square(1, 2 / std::asinh(1.0)) == std::unexpected(MathError::overflow), "at the critical point");
    t.expect(!ising_state_counts(2, 4, true) && !ising_state_counts(4, 7, true) && !ising_state_counts(0, 1, false), "lattices");
    t.expect(!mean_field_magnetization(-1, 4, 0, 1) && !second_virial({}, 1, 1), "models");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.statistical_mechanics")
        .test("ensembles", ensembles)
        .test("symbolic", symbolic)
        .test("gases", gases)
        .test("ising", ising)
        .test("refusals", refusals)
        .run();
}
