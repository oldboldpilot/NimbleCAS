// Tests for nimblecas.nuclear. Reference values: mpmath with 30 digits where stated, closed forms, and
// the evaluated masses of AME2020.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.nuclear;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto near(TestContext& t, const Result<double>& got, double want, double relative, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= relative * std::abs(want); }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}
constexpr double pi = std::numbers::pi;

auto masses(TestContext& t) -> void {
    // Measured: 492.26 MeV for Fe-56, 1636.43 MeV for Pb-208, 1801.69 MeV for U-238.
    near(t, binding_energy(56, 26), 492.26, 0.01, "Fe-56");
    near(t, binding_energy(208, 82), 1636.43, 0.01, "Pb-208");
    near(t, binding_energy(238, 92), 1801.69, 0.01, "U-238");
    // By hand: a_c (2Z - 1) / 5 = 4 a_a (125 - 2Z) / 125 at Z = 52.7.
    t.expect(most_bound_charge(125) == 53, "the bottom of the valley at A = 125");
    near(t, nuclear_mass(1, 1, {.volume = 0, .surface = 0, .coulomb = 0, .asymmetry = 0, .pairing = 0}),
         nuclear_constants::proton_mass, 1e-15, "the proton");
    near(t, nuclear_radius(125), 6.0, 1e-15, "radius");
}
auto decay(TestContext& t) -> void {
    // mpmath: the matrix exponential for the rates 1, 1.0000001, 3 at t = 2. The formula of Bateman loses
    // seven digits here.
    t.with(decay_chain(std::array{1.0, 0.0, 0.5}, std::array{1.0, 1.0000001, 3.0}, 2.0), "decay_chain gives a value", [&](const auto& chain) {
        near(t, chain.at(0), 0.13533528323661269, 1e-14, "first");
        near(t, chain.at(1), 0.27067053940617054, 1e-14, "second");
        near(t, chain.at(2), 0.10336052834460317, 1e-14, "third");
    });
    // Equal rates: the amounts of a Poisson distribution, also where they are tiny.
    const std::vector<double> rates(12, 1.0);
    std::vector<double> start(12, 0.0);
    start.front() = 1.0;
    t.with(decay_chain(start, rates, 1e-3), "decay_chain gives a value", [&](const auto& poisson) {
        near(t, poisson.at(11), std::exp(-1e-3) * 1e-33 / 39916800.0, 1e-13, "eleven decays in a short time");
    });
    // Secular equilibrium: the activities agree.
    t.with(decay_chain(std::array{1.0, 0.0}, std::array{1e-9, 1.0}, 1000.0), "decay_chain gives a value", [&](const auto& secular) {
        near(t, secular.at(1), 1e-9 / (1.0 - 1e-9) * std::exp(-1e-6), 1e-12, "secular equilibrium");
    });
    // A cycle, x' = -x + y and y' = x - y.
    t.with(decay_network(std::array{1.0, 0.0}, std::array{DecayBranch{0, 1, 1.0}, DecayBranch{1, 0, 1.0}}, 0.7), "decay_network gives a value", [&](const auto& cycle) {
        near(t, cycle.at(0), 0.5 + 0.5 * std::exp(-1.4), 1e-14, "a cycle");
    });
}
auto shells(TestContext& t) -> void {
    std::int64_t held = 0;
    std::vector<std::int64_t> closed;
    for (const auto& level : shell_levels()) {
        held += level.twice_j + 1;
        if (is_magic(held)) {
            closed.push_back(held);
        }
    }
    t.expect(held == 184 && closed == std::vector<std::int64_t>{2, 8, 20, 28, 50, 82, 126, 184}, "the closures");
    t.expect(shell_levels().at(3).name() == "1d5/2", shell_levels().at(3).name());
    // Measured: O-17 5/2+, Ca-41 7/2-, Pb-205 5/2-, Pb-207 1/2-, Bi-209 9/2-.
    t.expect(shell_model_ground_state(82, 123) == SpinParity{5, -1}, "Pb-205");
    t.expect(shell_model_ground_state(8, 9) == SpinParity{5, 1}, "O-17");
    t.expect(shell_model_ground_state(20, 21) == SpinParity{7, -1}, "Ca-41");
    t.expect(shell_model_ground_state(82, 125) == SpinParity{1, -1}, "Pb-207");
    t.expect(shell_model_ground_state(83, 126) == SpinParity{9, -1}, "Bi-209");
    t.expect(shell_model_ground_state(8, 8) == SpinParity{0, 1}, "O-16");
    t.expect(shell_model_ground_state(7, 7) == std::unexpected(MathError::not_implemented), "N-14");
}
auto reactions(TestContext& t) -> void {
    // Antiprotons: p + p -> 3p + anti-p has the threshold 6 m.
    const double m = nuclear_constants::proton_mass;
    near(t, threshold_energy(m, m, std::array{m, m, m, m}), 6 * m, 1e-14, "antiproton");
    // Equal masses, elastic, slow: 90 degrees between the two, and half the energy at 90 degrees.
    t.with(two_body_kinematics(1e-3, m, m, m, m, pi / 2), "two_body_kinematics gives a value", [&](const auto& half) {
        near(t, half.energy_b, 5e-4, 1e-9, "half the energy");
        near(t, half.angle_b + half.angle_recoil, pi / 2, 1e-6, "a right angle");
    });
    // Head on, the projectile stops.
    t.expect_that(two_body_kinematics(1e-3, m, m, m, m, pi), [&](const auto& value) { return value.energy_b < 1e-15; }, "it stops");
    near(t, coulomb_barrier(1, 1, 1), 1.4399645, 1e-7, "e^2");
}
auto cross_sections(TestContext& t) -> void {
    near(t, klein_nishina_total(0.005), 65.255043565845734, 1e-11, "5 keV (mpmath)");
    near(t, klein_nishina_total(1), 21.120788241042373, 1e-13, "1 MeV (mpmath)");
    near(t, klein_nishina_total(100), 0.81985168225330697, 1e-13, "100 MeV (mpmath)");
    near(t, klein_nishina_total(1e-9), 66.524587, 1e-7, "Thomson: 0.66524587 b");
    near(t, compton_energy(nuclear_constants::electron_mass, pi), nuclear_constants::electron_mass / 3, 1e-15,
         "backscattering");
    // Alpha particles of 5 MeV on gold at 90 degrees: (2 * 79 * 1.44 / 20)^2 * 4 fm^2.
    near(t, rutherford_cross_section(5, 2, 79, pi / 2), std::pow(2 * 79 * 1.4399645 / 20, 2) * 4, 1e-7, "gold");
    t.expect_that(zip_results(mott_cross_section(1e4, 6, pi), rutherford_cross_section(1e4, 1, 6, pi)), [&](const auto& made) {
        const auto& [first, second] = made;
        return first < 1e-6 * second;
    }, "no backscattering at high energy");
    // At the peak with all of the width in and out: 4 pi / k^2.
    const double peak = 4 * pi * std::pow(nuclear_constants::hbar_c, 2) / (2 * 900.0 * 0.5);
    near(t, breit_wigner(0.5, 900, {.energy = 0.5, .width = 0.1, .width_in = 0.1, .width_out = 0.1}), peak, 1e-14,
         "the unitary limit");
}
auto refusals(TestContext& t) -> void {
    const double inf = std::numeric_limits<double>::infinity();
    t.expect(!binding_energy(0, 0) && !binding_energy(10, 11) && !binding_energy(401, 100), "nuclides");
    t.expect(!decay_chain(std::array{-1.0}, std::array{1.0}, 1.0), "a negative amount");
    t.expect(!decay_network(std::array{1.0}, std::array{DecayBranch{0, 0, 1.0}}, 1.0), "a decay to itself");
    t.expect(!decay_network(std::array{1.0}, std::array{DecayBranch{0, 1, 1.0}}, 1.0), "out of range");
    t.expect(gamow_factor(5e-324, 0, 0, 1) == Result<double>{1.0}, "a neutral particle of the least energy meets no barrier");
    near(t, gamow_factor(1e-300, 1e-160, 1, 1e10), 0.9999996757872203, 1e-12, "a ratio of energies beyond a double");
    t.expect(!rutherford_cross_section(1, 1, 1, 0) && !gamow_factor(0, 1, 1, 1) && !klein_nishina(inf, 1), "limits");
    const double m = 938.0;
    t.expect(!two_body_kinematics(1, m, m, m, m + 10, 1), "below the threshold");
    t.expect(!breit_wigner(1, 1, {.energy = 1, .width = 1, .width_in = 2, .width_out = 1}), "a partial width above the total");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.nuclear")
        .test("masses", masses)
        .test("decay", decay)
        .test("shells", shells)
        .test("reactions", reactions)
        .test("cross_sections", cross_sections)
        .test("refusals", refusals)
        .run();
}
