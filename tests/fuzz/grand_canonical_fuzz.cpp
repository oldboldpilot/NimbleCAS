// Fuzz tests for nimblecas.grand_canonical (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.statistical_mechanics;
import nimblecas.grand_canonical;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto close(double a, double b, double relative, double absolute = 0.0) -> bool { return std::abs(a - b) <= absolute + relative * std::max(std::abs(a), std::abs(b)); }
constexpr std::array kKinds{ParticleStatistics::boltzmann, ParticleStatistics::fermion, ParticleStatistics::boson};

// Up to four levels with whole degeneracies up to 2, energies between -2 and 2.
auto levels_from(std::uint64_t seed) -> std::vector<EnergyLevel> {
    fuzz::Source source(seed);
    std::vector<EnergyLevel> out;
    for (auto count = 1 + source.below(4); count > 0; --count) {
        out.push_back({.energy = fuzz::reals(-2, 2).draw(source), .degeneracy = static_cast<double>(1 + source.below(2))});
    }
    return out;
}
// All sets of at most `most` particles in each one-particle state, as states of the whole system.
auto occupations(std::span<const EnergyLevel> levels, int most) -> std::vector<ParticleState> {
    std::vector<ParticleState> out{ParticleState{}};
    for (const EnergyLevel& l : levels) {
        for (double g = 0; g < l.degeneracy; ++g) {
            std::vector<ParticleState> next;
            for (const ParticleState& s : out) {
                for (int n = 0; n <= most; ++n) {
                    next.push_back({.energy = s.energy + n * l.energy, .particles = s.particles + n, .degeneracy = 1});
                }
            }
            out = std::move(next);
        }
    }
    return out;
}

// Fermions in levels against the sum over all sets of them.
auto enumerated(std::uint64_t seed, double t, double mu) -> fuzz::Verdict {
    const auto levels = levels_from(seed);
    const auto sum = grand_canonical_ensemble(occupations(levels, 1), t, mu);
    const auto gas = independent_particles(levels, ParticleStatistics::fermion, t, mu);
    if (!sum || !gas) {
        return "refused";
    }
    const GrandThermodynamics& a = *sum;
    const GrandThermodynamics& b = gas->mean;
    // The sum over all states has the rounding error of 1, the weight of the empty state.
    return holds(close(a.log_partition, b.log_partition, 1e-12, 1e-14) && close(a.particles, b.particles, 1e-12, 1e-14) && close(a.energy, b.energy, 1e-12, 1e-12) && close(a.entropy, b.entropy, 1e-12, 1e-13) &&
                     close(a.particle_variance, b.particle_variance, 1e-11, 1e-14) && close(a.energy_variance, b.energy_variance, 1e-11, 1e-13) && close(a.covariance, b.covariance, 1e-11, 1e-13) &&
                     close(a.heat_capacity, b.heat_capacity, 1e-10, 1e-12) && close(a.open_heat_capacity, b.open_heat_capacity, 1e-10, 1e-12),
                 std::format("sum {} {} {}, levels {} {} {}", a.log_partition, a.energy, a.entropy, b.log_partition, b.energy, b.entropy));
}
// N = T d lnXi / dmu, its variance is T dN / dmu, S = lnXi + (E - mu N) / T, and dS = d(open heat capacity) / T.
auto derivatives(std::uint64_t seed, std::int64_t kind, double t, double below) -> fuzz::Verdict {
    const auto levels = levels_from(seed);
    const auto statistics = kKinds.at(static_cast<std::size_t>(kind));
    const double mu = std::ranges::min(levels, {}, &EnergyLevel::energy).energy - below;
    const auto at = [&](double temperature, double potential) { return independent_particles(levels, statistics, temperature, potential).transform([](const auto& g) { return g.mean; }).value_or(GrandThermodynamics{}); };
    const double h = 1e-4 * std::min(below, t);
    const GrandThermodynamics g = at(t, mu);
    const double number = t * (at(t, mu + h).log_partition - at(t, mu - h).log_partition) / (2 * h);
    const double variance = t * (at(t, mu + h).particles - at(t, mu - h).particles) / (2 * h);
    const double heat = t * (at(t + h, mu).entropy - at(t - h, mu).entropy) / (2 * h);
    return holds(g.particles > 0 && close(number, g.particles, 1e-6) && close(variance, g.particle_variance, 1e-6) && close(heat, g.open_heat_capacity, 1e-5) &&
                     close(g.entropy, g.log_partition + (g.energy - mu * g.particles) / t, 1e-12, 1e-12),
                 std::format("N {} {}, variance {} {}, heat {} {}", g.particles, number, g.particle_variance, variance, g.open_heat_capacity, heat));
}
// The chemical potential of a number gives the number, and T dS/dT at this number is the heat capacity.
auto numbers(std::uint64_t seed, std::int64_t kind, double exponent, double share) -> fuzz::Verdict {
    const auto levels = levels_from(seed);
    const auto statistics = kKinds.at(static_cast<std::size_t>(kind));
    const double t = std::pow(10.0, exponent);
    const double states = std::ranges::fold_left(levels, 0.0, [](double sum, const EnergyLevel& l) { return sum + l.degeneracy; });
    const double n = statistics == ParticleStatistics::fermion ? share * states : std::pow(10.0, 20 * share - 8);
    const auto at = [&](double temperature) { return independent_particles_of_number(levels, statistics, temperature, n); };
    const auto g = at(t);
    const auto up = at(t * 1.0001);
    const auto down = at(t * 0.9999);
    if (!g || !up || !down) {
        return "refused";
    }
    const double heat = (up->mean.entropy - down->mean.entropy) / 0.0002;
    return holds(close(g->mean.particles, n, 1e-13) && close(heat, g->mean.heat_capacity, 1e-5, 1e-9 * (1 + std::abs(g->mean.entropy)) + 1e-11 * n),
                 std::format("N = {} for {}, heat capacity {} and {}", g->mean.particles, n, g->mean.heat_capacity, heat));
}
// Xi is the sum over N of Z_N exp(mu N / T); the grand means are those of the canonical ones.
auto fixed(std::uint64_t seed, std::int64_t kind, double t, double below) -> fuzz::Verdict {
    const auto levels = levels_from(seed);
    const auto statistics = kKinds.at(static_cast<std::size_t>(kind));
    const double mu = std::ranges::min(levels, {}, &EnergyLevel::energy).energy - below;
    const auto grand = independent_particles(levels, statistics, t, mu);
    if (!grand) {
        return "refused";
    }
    std::vector<ParticleState> states;  // one for each number, with E - T S in place of the energy
    std::vector<double> energies;
    for (std::int64_t n = 0; n <= 60; ++n) {
        const auto z = fixed_number_ensemble(levels, statistics, t, n);
        if (!z) {
            break;
        }
        if (!close(z->entropy, z->log_partition + z->energy / t, 1e-12, 1e-11) || !close(z->free_energy, -t * z->log_partition, 1e-13, 1e-13)) {
            return std::format("S = {} for ln Z = {}, E = {}", z->entropy, z->log_partition, z->energy);
        }
        states.push_back({.energy = -t * z->log_partition, .particles = static_cast<double>(n), .degeneracy = 1});
        energies.push_back(z->energy);
    }
    const auto sum = grand_canonical_ensemble(states, t, mu);
    if (!sum) {
        return "refused";
    }
    double energy = 0.0;
    for (const auto& [s, e] : std::views::zip(states, energies)) {
        energy += e * std::exp((mu * s.particles - s.energy) / t - sum->log_partition);
    }
    return holds(close(sum->log_partition, grand->mean.log_partition, 1e-11, 1e-12) && close(sum->particles, grand->mean.particles, 1e-11, 1e-11) &&
                     close(sum->particle_variance, grand->mean.particle_variance, 1e-9, 1e-9) && close(energy, grand->mean.energy, 1e-11, 1e-11),
                 std::format("ln Xi = {} and {}, E = {} and {}", sum->log_partition, grand->mean.log_partition, energy, grand->mean.energy));
}
// The expression for one level of fermions against the numbers.
auto symbolic(double e, double t, double mu) -> fuzz::Verdict {
    const Expr b = Expr::symbol("beta");
    const Expr y = Expr::product({b, Expr::sum({Expr::symbol("mu"), Expr::product({Expr::integer(-1), Expr::symbol("e")})})});
    const auto s = symbolic_grand_thermodynamics(Expr::apply("ln", {Expr::sum({Expr::integer(1), Expr::apply("exp", {y})})}));
    const auto g = independent_particles(std::array{EnergyLevel{.energy = e, .degeneracy = 1}}, ParticleStatistics::fermion, t, mu);
    if (!s || !g) {
        return "refused";
    }
    const std::unordered_map<std::string, double> at{{"beta", 1 / t}, {"mu", mu}, {"e", e}};
    const auto value = [&](const Expr& f, double want) { return close(eval_double(f, at).value_or(std::nan("")), want, 1e-10, 1e-11); };
    return holds(value(s->particles, g->mean.particles) && value(s->energy, g->mean.energy) && value(s->entropy, g->mean.entropy) && value(s->particle_variance, g->mean.particle_variance) &&
                     value(s->grand_potential, g->mean.grand_potential),
                 "one level of fermions");
}
auto hostile(double a, double b, double c, double d, std::int64_t kind, std::int64_t n) -> fuzz::Verdict {
    const auto statistics = kKinds.at(static_cast<std::size_t>(kind));
    const std::array levels{EnergyLevel{a, b}, EnergyLevel{c, 1}};
    const auto sound = [](const GrandThermodynamics& g) {
        return std::isfinite(g.log_partition) && std::isfinite(g.energy) && std::isfinite(g.entropy) && std::isfinite(g.heat_capacity) && g.particle_variance >= 0 && g.heat_capacity >= 0;
    };
    return holds(grand_canonical_ensemble(std::array{ParticleState{a, b, c}, ParticleState{c, d, 1}}, d, a).transform(sound).value_or(true) &&
                     independent_particles(levels, statistics, d, a).transform([&](const auto& g) { return sound(g.mean); }).value_or(true) &&
                     independent_particles_of_number(levels, statistics, d, b).transform([&](const auto& g) { return sound(g.mean) && std::isfinite(g.chemical_potential); }).value_or(true) &&
                     fixed_number_ensemble(levels, statistics, d, n).transform([](const Thermodynamics& r) { return std::isfinite(r.log_partition) && std::isfinite(r.entropy); }).value_or(true),
                 "a value that is not sound");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto wild = fuzz::Arbitrary<double>::make();
    return fuzz::Suite("fuzz: nimblecas.grand_canonical", 100)
        .function("grand_canonical_ensemble", enumerated, seeds, reals(0.1, 5), reals(-3, 3))
        .function("symbolic_grand_thermodynamics", symbolic, reals(-2, 2), reals(0.2, 5), reals(-2, 2))
        .function("independent_particles", derivatives, seeds, integers(0, 2), reals(0.2, 5), reals(0.1, 3))
        .function("independent_particles_of_number", numbers, seeds, integers(0, 2), reals(-1.5, 2), reals(0.02, 0.98))
        .function("fixed_number_ensemble", fixed, seeds, integers(0, 2), reals(0.3, 3), reals(3, 6))
        .law("any numbers", hostile, wild, wild, wild, wild, integers(0, 2), integers(-2, 40))
        .run();
}
