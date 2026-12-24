// Tests for nimblecas.grand_canonical. Reference values: mpmath with 40 digits, sums over all occupations of the states
// (up to 13 bosons in each); closed forms where the test says so.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.evalnum;
import nimblecas.statistical_mechanics;
import nimblecas.grand_canonical;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto near(TestContext& t, double got, double want, double relative, std::string_view what) -> void {
    t.expect(std::abs(got - want) <= relative * std::abs(want), std::format("{}: {}, not {}", what, got, want));
}
struct Reference {
    double log_partition, particles, energy, entropy, particle_variance, energy_variance, covariance, heat_capacity, open_heat_capacity;
};
auto check(TestContext& t, const GrandThermodynamics& got, const Reference& want, std::string_view what) -> void {
    const auto one = [&](double a, double b, std::string_view name) { near(t, a, b, 1e-13, std::format("{}, {}", what, name)); };
    one(got.log_partition, want.log_partition, "ln Xi");
    one(got.particles, want.particles, "number");
    one(got.energy, want.energy, "energy");
    one(got.entropy, want.entropy, "entropy");
    one(got.particle_variance, want.particle_variance, "variance of the number");
    one(got.energy_variance, want.energy_variance, "variance of the energy");
    one(got.covariance, want.covariance, "covariance");
    one(got.heat_capacity, want.heat_capacity, "heat capacity, fixed number");
    one(got.open_heat_capacity, want.open_heat_capacity, "heat capacity, fixed potential");
}

const std::array kLevels{EnergyLevel{1.125, 2}, EnergyLevel{0, 1}, EnergyLevel{0.25, 1}, EnergyLevel{2, 1}};
constexpr Reference kFermions{3.8673067120233248, 2.2661338364941061, 1.0563289315553541, 2.5807638203928738, 0.85165208938055092,
                              0.84424981496761701, 0.67962415236466834, 1.20762049952081, 1.2154715467886975};
constexpr Reference kBosons{0.093166865141455809, 0.094996470219900939, 0.021479043565719823, 0.42111436293259827, 0.098767821574443539,
                            0.01908417925239059, 0.021785710522772619, 0.057115186133767313, 1.2266756374528256};

auto lists(TestContext& t) -> void {
    // All sets of fermions in the five states, as states of the whole system.
    const std::array energies{0.0, 0.25, 1.125, 1.125, 2.0};
    std::vector<ParticleState> states;
    for (const unsigned set : std::views::iota(0U, 32U)) {
        ParticleState s;
        for (const auto& [k, e] : energies | std::views::enumerate) {
            if ((set >> static_cast<unsigned>(k) & 1U) != 0) {
                s.energy += e;
                s.particles += 1;
            }
        }
        states.push_back(s);
    }
    t.with(grand_canonical_ensemble(states, 0.5, 0.75), "the ensemble of 32 states", [&](const auto& g) {
        check(t, g, kFermions, "sets of fermions");
        near(t, g.grand_potential, -0.5 * kFermions.log_partition, 1e-13, "grand potential");
    });
    // Langmuir: a site that is empty or holds one particle with the energy -e is full with the probability 1 / (1 + exp(-(mu + e) / T)).
    t.expect_that(grand_canonical_ensemble(std::array{ParticleState{0, 0, 1}, ParticleState{-1, 1, 1}}, 0.25, -0.5),
                  [](const auto& g) { return std::abs(g.particles - 1 / (1 + std::exp(-2.0))) < 1e-15; }, "Langmuir's isotherm");
    // A very cold system has the logarithm of the degeneracy of its best state as entropy.
    t.expect_that(grand_canonical_ensemble(std::array{ParticleState{-5e3, 3, 4}, ParticleState{1e3, 7, 1}}, 1e-3, 10), [](const auto& g) {
        return std::abs(g.entropy - std::log(4.0)) < 1e-9 && g.particles == 3 && g.heat_capacity == 0;
    }, "cold");
    t.expect_error(grand_canonical_ensemble({}, 1, 0), MathError::domain_error, "no states");
    t.expect_error(grand_canonical_ensemble(states, 0, 0), MathError::domain_error, "no temperature");
    t.expect_error(grand_canonical_ensemble(std::array{ParticleState{0, 0, 0}}, 1, 0), MathError::domain_error, "no degeneracy");
    t.expect_error(grand_canonical_ensemble(std::array{ParticleState{1e308, 1, 1}}, 1e-10, 0), MathError::overflow, "too cold");
}

auto symbolic(TestContext& t) -> void {
    // The ideal gas: ln Xi = V exp(beta mu) beta^(-3/2), with <N> = ln Xi, E = 3/2 N T, and the variance of N equal to N.
    t.with(parse("V*exp(beta*mu)*beta^(-3/2)"), "the expression", [&](const Expr& log_xi) {
        t.with(symbolic_grand_thermodynamics(log_xi), "the ideal gas", [&](const auto& s) {
            const std::unordered_map<std::string, double> at{{"V", 2.0}, {"beta", 0.8}, {"mu", -0.7}};
            const double number = 2 * std::exp(-0.56) * std::pow(0.8, -1.5);
            const auto value = [&](const Expr& e, double want, std::string_view what) {
                t.expect_that(eval_double(e, at), [&](double v) { return std::abs(v - want) <= 1e-14 * std::abs(want); }, what);
            };
            value(s.particles, number, "number");
            value(s.particle_variance, number, "variance");
            value(s.energy, 1.5 * number / 0.8, "energy");
            value(s.grand_potential, -number / 0.8, "grand potential");
            value(s.entropy, number * (2.5 + 0.56), "entropy: Sackur and Tetrode");
        });
        t.expect_error(symbolic_grand_thermodynamics(log_xi, "beta", "beta"), MathError::domain_error, "one name twice");
    });
}

auto independent(TestContext& t) -> void {
    t.with(independent_particles(kLevels, ParticleStatistics::fermion, 0.5, 0.75), "fermions", [&](const auto& g) {
        check(t, g.mean, kFermions, "fermions");
        near(t, g.occupations.front(), 1 / (std::exp(0.75) + 1), 1e-15, "Fermi and Dirac");
    });
    t.with(independent_particles(kLevels, ParticleStatistics::boson, 0.5, -1.5), "bosons", [&](const auto& g) {
        check(t, g.mean, kBosons, "bosons");
        near(t, g.occupations.at(1), 1 / std::expm1(3.0), 1e-15, "Bose and Einstein");
    });
    // Boltzmann: ln Xi = N, and every variance is that of a Poisson distribution.
    t.with(independent_particles(kLevels, ParticleStatistics::boltzmann, 0.5, 0.1), "distinct particles", [&](const auto& g) {
        near(t, g.mean.particles, g.mean.log_partition, 1e-15, "P V = N T");
        near(t, g.mean.particle_variance, g.mean.particles, 1e-15, "Poisson");
    });
    t.expect_error(independent_particles(kLevels, ParticleStatistics::boson, 0.5, 0), MathError::domain_error, "mu at the lowest level");
    t.expect_error(independent_particles({}, ParticleStatistics::fermion, 0.5, 0), MathError::domain_error, "no levels");
}

auto numbers(TestContext& t) -> void {
    t.with(independent_particles_of_number(kLevels, ParticleStatistics::fermion, 0.5, 2.5), "2.5 fermions", [&](const auto& g) {
        near(t, g.chemical_potential, 0.88687422295969488, 1e-14, "chemical potential");
        near(t, g.mean.particles, 2.5, 1e-15, "number");
    });
    // One electron in two equal levels: the chemical potential is that of the levels, at any temperature.
    t.expect_that(independent_particles_of_number(std::array{EnergyLevel{0.3, 1}, EnergyLevel{0.3, 1}}, ParticleStatistics::fermion, 1e-6, 1),
                  [](const auto& g) { return g.chemical_potential == 0.3 && std::abs(g.mean.entropy - 2 * std::numbers::ln2) < 1e-15; }, "half filling");
    // All states full but 1e-30 of one: the holes have the digits.
    t.expect_that(independent_particles_of_number(std::array{EnergyLevel{0, 1}, EnergyLevel{1, 1}}, ParticleStatistics::fermion, 1e-3, 1),
                  [](const auto& g) { return std::abs(g.chemical_potential - 0.5) < 1e-12; }, "in the middle of the gap");
    // A condensate: 1e20 bosons in the levels 0 and 1 at T = 1. The upper level holds 1 / (e - 1), and mu = -ln(1 + 1 / N_0).
    t.with(independent_particles_of_number(std::array{EnergyLevel{0, 1}, EnergyLevel{1, 1}}, ParticleStatistics::boson, 1, 1e20), "a condensate", [&](const auto& g) {
        const double upper = 1 / (std::numbers::e - 1);
        near(t, g.chemical_potential, -1e-20, 1e-14, "chemical potential");
        near(t, g.occupations.front(), 1e20, 1e-14, "condensate");
        near(t, g.mean.energy, upper, 1e-14, "energy");
        near(t, g.mean.heat_capacity, upper * (1 + upper), 1e-13, "heat capacity at a fixed number");
    });
    // The same above 0: here the chemical potential rounds to the level, and the occupations are still right.
    t.expect_that(independent_particles_of_number(std::array{EnergyLevel{5, 1}, EnergyLevel{6, 1}}, ParticleStatistics::boson, 1, 1e20), [](const auto& g) {
        return g.chemical_potential == 5 && std::abs(g.occupations.front() / 1e20 - 1) < 1e-14;
    }, "a condensate above 0");
    t.expect_that(independent_particles_of_number(kLevels, ParticleStatistics::boltzmann, 0.5, 7),
                  [](const auto& g) { return std::abs(g.mean.particles - 7) < 1e-14; }, "distinct particles");
    t.expect_error(independent_particles_of_number(kLevels, ParticleStatistics::fermion, 0.5, 5), MathError::domain_error, "as many fermions as states");
    t.expect_error(independent_particles_of_number(kLevels, ParticleStatistics::boson, 0.5, 0), MathError::domain_error, "no particles");
}

auto fixed(TestContext& t) -> void {
    const auto check_fixed = [&](const Result<Thermodynamics>& r, std::array<double, 4> want, std::string_view what) {
        t.with(r, what, [&](const Thermodynamics& g) {
            near(t, g.log_partition, want.at(0), 1e-13, std::format("{}, ln Z", what));
            near(t, g.energy, want.at(1), 1e-13, std::format("{}, energy", what));
            near(t, g.entropy, want.at(2), 1e-13, std::format("{}, entropy", what));
            near(t, g.heat_capacity, want.at(3), 1e-13, std::format("{}, heat capacity", what));
        });
    };
    check_fixed(fixed_number_ensemble(kLevels, ParticleStatistics::fermion, 0.5, 3), {-1.812669783746426, 1.6142264460507069, 1.4157831083549879, 0.95750311976534668}, "3 fermions");
    check_fixed(fixed_number_ensemble(kLevels, ParticleStatistics::boson, 0.5, 4), {1.0715128002956952, 0.539960883662419, 2.1514345676205332, 1.6865760375305061}, "4 bosons");
    // N bosons in the levels of an oscillator, here cut off at 60 quanta: ln Z = -sum ln(1 - exp(-k / T)), k = 1 .. N.
    std::vector<EnergyLevel> ladder;
    for (const int k : std::views::iota(0, 61)) {
        ladder.push_back({.energy = static_cast<double>(k), .degeneracy = 1});
    }
    double log_z = 0.0;
    for (const int k : std::views::iota(1, 21)) {
        log_z -= std::log(-std::expm1(-static_cast<double>(k)));
    }
    t.expect_that(fixed_number_ensemble(ladder, ParticleStatistics::boson, 1, 20), [&](const auto& g) { return std::abs(g.log_partition - log_z) < 1e-13; }, "bosons of an oscillator");
    // The same number for fermions, above their ground state of 190 quanta: the two oscillators are dual.
    t.expect_that(fixed_number_ensemble(ladder, ParticleStatistics::fermion, 1, 20), [&](const auto& g) { return std::abs(g.log_partition + 190 - log_z) < 1e-12; }, "fermions of an oscillator");
    // Cold fermions with a doubly degenerate last level: the entropy is ln 2 however large the energy is.
    t.expect_that(fixed_number_ensemble(std::array{EnergyLevel{-1e9, 3}, EnergyLevel{7e9, 2}, EnergyLevel{8e9, 1}}, ParticleStatistics::fermion, 1e-3, 4),
                  [](const auto& g) { return std::abs(g.entropy - std::numbers::ln2) < 1e-15 && g.energy == 4e9; }, "cold fermions");
    // Two distinct particles in two levels at 0: 2^2 / 2! states.
    t.expect_that(fixed_number_ensemble(std::array{EnergyLevel{0, 2}}, ParticleStatistics::boltzmann, 1, 2), [](const auto& g) { return std::abs(g.log_partition - std::numbers::ln2) < 1e-15; },
                  "the factorial of N");
    t.expect_that(fixed_number_ensemble(kLevels, ParticleStatistics::boson, 1, 0), [](const auto& g) { return g.log_partition == 0 && g.entropy == 0; }, "no particles");
    t.expect_error(fixed_number_ensemble(kLevels, ParticleStatistics::fermion, 1, 6), MathError::domain_error, "more fermions than states");
    t.expect_error(fixed_number_ensemble(std::array{EnergyLevel{0, 1.5}}, ParticleStatistics::boson, 1, 2), MathError::domain_error, "half a state");
    t.expect_error(fixed_number_ensemble(kLevels, ParticleStatistics::boson, 1, std::numeric_limits<std::int64_t>::max()), MathError::not_implemented, "too many");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.grand_canonical")
        .test("lists_of_states", lists)
        .test("symbolic", symbolic)
        .test("independent_particles", independent)
        .test("a_mean_number", numbers)
        .test("a_fixed_number", fixed)
        .run();
}
