// Tests for nimblecas.wave_mechanics. Reference values: closed forms, hand derivations, and for the
// quartic oscillator p^2 + x^4 the levels 1.0603620904841829 and 3.7996730298013942 (Banerjee,
// Bhatnagar, Choudhry and Kanwal, Proc. R. Soc. A 360, 1978), recomputed with a 120 x 120 matrix.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.wave_mechanics;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto near(TestContext& t, const Result<double>& got, double want, double absolute, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= absolute; }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}
constexpr double pi = std::numbers::pi;
auto harmonic(double x) -> double { return x * x / 2; }
auto no_potential(double) -> double { return 0.0; }

auto levels(TestContext& t) -> void {
    t.with(bound_states(harmonic, -10, 10, 6), "bound_states gives a value", [&](const auto& well) {
        for (const auto& [n, s] : std::views::zip(std::views::iota(0), well)) {
            near(t, s.energy, n + 0.5, 2e-9, "oscillator");
        }
    });
    t.with(bound_states([](double x) { return x * x * x * x; }, -6, 6, 2, {.mass = 0.5}), "bound_states gives a value", [&](const auto& quartic) {
        near(t, quartic.at(0).energy, 1.0603620904841829, 2e-9, "quartic");
        near(t, quartic.at(1).energy, 3.7996730298013942, 4e-9, "quartic, first excited");
    });
    t.with(bound_states(no_potential, 0, 2, 3), "bound_states gives a value", [&](const auto& box) {
        near(t, box.at(2).energy, 9 * pi * pi / 8, 1e-9, "a box");
    });
    // A step inside the box, at a breakpoint: against the finite well far from the walls.
    t.with(zip_results(finite_well_levels(10, 2), bound_states([](double x) { return std::abs(x) < 1 ? -10.0 : 0.0; }, -9, 9, 3, {.breakpoints = {-1, 1}})), "finite_well_levels and bound_states give values", [&](const auto& made) {
        const auto& [exact, finite] = made;
        t.expect(exact.size() == 3, "three levels");
        for (const auto& [a, b] : std::views::zip(exact, finite)) {
            near(t, b.energy, a, 1e-7, "finite well");
        }
    });
    // Two wells far apart: the pair of levels is nearly degenerate, and both are found.
    t.with(bound_states([](double x) { return 8 * (x * x - 4) * (x * x - 4) / 16; }, -6, 6, 2), "bound_states gives a value", [&](const auto& twin) {
        t.expect(twin.at(1).energy > twin.at(0).energy && twin.at(1).energy - twin.at(0).energy < 1e-2, "a doublet");
    });
}
auto radial(TestContext& t) -> void {
    const auto coulomb = [](double r) { return -1 / r; };
    t.with(radial_bound_states(coulomb, 0, 60, 3), "radial_bound_states gives a value", [&](const auto& s) {
        near(t, s.at(0).energy, -0.5, 2e-9, "1s");
        near(t, s.at(1).energy, -0.125, 2e-9, "2s");
        near(t, s.at(2).energy, -1.0 / 18, 2e-9, "3s");
    });
    t.with(radial_bound_states(coulomb, 1, 60, 1), "radial_bound_states gives a value", [&](const auto& value) {
        near(t, value.front().energy, -0.125, 2e-9, "2p");
    });
    t.with(radial_bound_states([](double r) { return r * r / 2; }, 2, 10, 1), "radial_bound_states gives a value", [&](const auto& value) {
        near(t, value.front().energy, 3.5, 2e-9, "oscillator, l = 2");
    });
    near(t, hydrogen_level(2, 3, 0.5), -1.0 / 9, 1e-16, "levels");
    // R_21 = r exp(-r/2) / sqrt 24, R_20 = (1 - r/2) exp(-r/2) / sqrt 2.
    near(t, hydrogen_radial(1, 2, 1, 1.5), 1.5 * std::exp(-0.75) / std::sqrt(24.0), 1e-15, "R21");
    near(t, hydrogen_radial(1, 2, 0, 3), -0.5 * std::exp(-1.5) / std::sqrt(2.0), 1e-15, "R20");
    near(t, hydrogen_radial(1, 1, 0, 0), 2, 1e-14, "R10 at 0");
}
auto functions(TestContext& t) -> void {
    t.with(wave_function(harmonic, -9, 9, 2.5, 2000), "wave_function gives a value", [&](const auto& wave) {
        double worst = 0.0;
        for (const auto& [x, p] : std::views::zip(wave.x, wave.psi)) {
            t.with(oscillator_function(2, x), "oscillator_function gives a value", [&](const auto& value) {
                worst = std::max(worst, std::abs(p - value));
            });
        }
        near(t, worst, 0, 1e-5, "the second excited state");
        near(t, expectation_value(wave, [](double x) { return x * x; }), 2.5, 1e-5, "virial theorem");
    });
    // psi_1 = sqrt 2 x exp(-x^2/2) / pi^(1/4).
    near(t, oscillator_function(1, 0.7), std::numbers::sqrt2 * 0.7 * std::exp(-0.245) / std::pow(pi, 0.25), 1e-15, "psi 1");
    t.expect_that(oscillator_function(5000, 60), [&](const auto& value) { return std::isfinite(value); }, "a high state");
    t.expect(oscillator_function(30, 1.7976931348623157e308) == 0.0, "far outside");
    t.with(morse_levels(10, 1), "morse_levels gives a value", [&](const auto& value) {
        near(t, value.front(), 10 * (1 - std::pow(1 - 0.5 / std::sqrt(20.0), 2)), 1e-14, "Morse");
    });
    t.expect(poschl_teller_levels(2) == std::vector{-2.0, -0.5}, "Poschl-Teller");
}
auto accidental_agreement(TestContext& t) -> void {
    // Two refinements of level 2 agree by chance 25 times better than they are right. The reference is the third
    // eigenvalue of the Hamiltonian in 250 oscillator functions.
    const auto quartic = [](double x) { return x * x / 2 + 1.2145 * x * x * x * x + x; };
    t.with(bound_states(quartic, -9, 9, 3, {.accuracy = 1e-8}), "bound_states gives a value", [&](const auto& value) {
        const auto level = value.back();
        near(t, level.energy, 5.4401494087147, 6e-8, "a level of the quartic oscillator");
    });
}
auto scattering(TestContext& t) -> void {
    // A barrier of height 2 and width 1, E = 1: T = 1 / (1 + V^2 sinh^2(kappa) / (4 E (V - E))).
    const auto barrier = [](double x) { return x > 0 && x < 1 ? 2.0 : 0.0; };
    const double sinh = std::sinh(std::sqrt(2.0));
    t.with(scatter(barrier, -1, 2, 1, {.breakpoints = {0, 1}}), "scatter gives a value", [&](const auto& s) {
        near(t, s.transmission, 1 / (1 + sinh * sinh), 1e-12, "tunnelling");
        near(t, s.transmission + s.reflection, 1, 1e-12, "flux");
    });
    // A potential step from 0 to 1, E = 2: R = ((k - q)/(k + q))^2.
    const double r = (std::sqrt(2.0) - 1) / (std::sqrt(2.0) + 1);
    t.with(scatter([](double x) { return x < 0 ? 0.0 : 1.0; }, -1, 1, 2, {.breakpoints = {0}}), "scatter gives a value", [&](const auto& value) {
        near(t, value.reflection, r * r, 1e-12, "a step");
    });
    // The well with lambda = 2 has no reflection at any energy.
    t.with(scatter([](double x) { return -3 / std::pow(std::cosh(x), 2); }, -20, 20, 0.3), "scatter gives a value", [&](const auto& value) {
        near(t, value.reflection, 0, 1e-8, "reflectionless");
    });
    // Hard sphere: the s wave shifts by -k R. Then a square well for l = 0.
    near(t, phase_shift(no_potential, 0, 0.5, 2, 2), -1, 1e-14, "hard sphere");
    near(t, phase_shift(no_potential, 0, 0.5, 4, 2), -1, 1e-9, "hard sphere inside");
    near(t, phase_shift(no_potential, 3, 1.5, 4), 0, 1e-9, "no potential");
    const double inside = std::sqrt(1 + 2 * 1.5);
    near(t, phase_shift([](double) { return -1.5; }, 0, 1, 1), std::atan(std::tan(inside) / inside) - 1 + pi * std::round(-(std::atan(std::tan(inside) / inside) - 1) / pi),
         1e-9, "square well");
    near(t, total_cross_section(std::array{-1e-4}, 1e-4), 4 * pi, 1e-6, "low energy");
    // A barrier of height 1 above the energy 1/2: inside the wave is sinh r.
    near(t, phase_shift([](double r) { return r < 1 ? 1.0 : 0.0; }, 0, 1, 1), std::atan(std::tanh(1.0)) - 1, 1e-9, "under a barrier");
    // Free particle: cos(k L), and a barrier opens a gap.
    near(t, bloch_cosine(no_potential, 0, 2, 3), std::cos(2 * std::sqrt(6.0)), 1e-12, "free");
}
auto approximations(TestContext& t) -> void {
    near(t, wkb_level(harmonic, -12, 12, 3), 3.5, 1e-7, "exact for the oscillator");
    near(t, wkb_action(harmonic, 0, 5, 2, true), pi, 1e-8, "a quarter of an ellipse");
    near(t, wkb_action([](double) { return 3.0; }, 0, 2, 1, false), 4, 1e-9, "a barrier");
    near(t, wkb_action([](double) { return 3.0; }, 0, 2, 1, true), 0, 0, "no part where E > V");
    // V = |x|^p: 2 sqrt 2 times the integral of sqrt(E - x^p) to E^(1/p), by mpmath. The rule once saw neither a well that is narrow against
    // the interval nor a turning point at the end of a panel.
    const auto power_well = [](double p) { return [p](double x) { return std::pow(std::abs(x), p); }; };
    near(t, wkb_action(power_well(1.4789297), -40, 40, 5, true, {.breakpoints = {0}}), 13.835160324464572, 1e-8, "a turning point at the end of a panel");
    near(t, wkb_action(power_well(0.5), -40, 40, 0.0625, true, {.breakpoints = {0}}), std::numbers::sqrt2 * 16 / 15 * std::pow(0.0625, 2.5), 1e-12, "a narrow well");
    near(t, wkb_action(harmonic, -40, 40, 1e-6, true), pi * 1e-6, 1e-14, "a well between two samples");
    // The rule of Bohr and Sommerfeld is exact for Morse's potential: E = w (n + 1/2) - w^2 (n + 1/2)^2 / (4 D), w = sqrt(2 D).
    near(t, wkb_level([](double x) { return 50 * std::pow(-std::expm1(-x), 2); }, -5, 60, 4), 45 - 10.125, 1e-8, "Morse");
    // -1/|x| on both sides of 0, by hand: the action is 2 pi / sqrt(-2 E).
    near(t, wkb_level([](double x) { return -1 / std::abs(x); }, -200, 200, 1, {.breakpoints = {0}}), -2 / 2.25, 1e-8, "a pole");
    // (e1 + e2)/2 - sqrt(1/4 + g^2) = -g^2 + g^4 - 2 g^6.
    t.with(perturbation_series(std::array{0.0, 1.0}, {{0, 1}, {1, 0}}, 0, 6), "perturbation_series gives a value", [&](const auto& e) {
        t.expect(e == std::vector{0.0, -1.0, 0.0, 1.0, 0.0, -2.0}, "two levels");
    });
    // A stationary state on the grid turns by the angle 2 atan(E dt/2) in every step.
    const double h = 0.1;
    std::vector<std::complex<double>> psi;
    for (int i = 1; i < 10; ++i) {
        psi.emplace_back(std::sin(pi * i * h));
    }
    const double energy = (1 - std::cos(pi * h)) / h / h;
    t.with(evolve_wave(no_potential, 0, 1, psi, 0.01, 50), "evolve_wave gives a value", [&](const auto& later) {
        const auto turn = std::polar(1.0, -100 * std::atan(energy * 0.005));
        near(t, std::abs(later.at(4) - psi.at(4) * turn), 0, 1e-13, "a stationary state");
    });
}
auto refusals(TestContext& t) -> void {
    t.expect(!bound_states(no_potential, 1, 0, 1) && !bound_states({}, 0, 1, 1) && !bound_states(no_potential, 0, 1, 1, {.mass = -1}), "arguments");
    t.expect(!bound_states([](double x) { return std::log(x); }, -1, 1, 1), "a potential that is not a number");
    t.expect(!radial_bound_states(no_potential, -1, 1, 1) && !scatter(no_potential, 0, 1, -1), "energies");
    t.expect(!perturbation_series(std::array{1.0, 1.0}, {{0, 1}, {1, 0}}, 0, 2), "degenerate");
    t.expect(!perturbation_series(std::array{1.0, 2.0}, {{0, 1}, {2, 0}}, 0, 2), "not symmetric");
    t.expect(!hydrogen_radial(1, 2, 2, 1) && !oscillator_function(-1, 0) && !evolve_wave(no_potential, 0, 1, {}, 1, 1), "states");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.wave_mechanics")
        .test("levels", levels)
        .test("radial", radial)
        .test("functions", functions)
        .test("accidental_agreement", accidental_agreement)
        .test("scattering", scattering)
        .test("approximations", approximations)
        .test("refusals", refusals)
        .run();
}
