// The implementation of nimblecas.grand_canonical.
// @author Olumuyiwa Oluwasanmi

module nimblecas.grand_canonical;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.simplify;
import nimblecas.scalar_root;
import nimblecas.statistical_mechanics;

namespace nimblecas {

namespace {

constexpr double kMostWork = 67'108'864.0;  // 2^26

auto square(double x) -> double { return x * x; }
auto hot(double t) -> bool { return std::isfinite(t) && t > 0; }

// The heat capacities from the variances, which `spread(c)` gives for E - c N, and the check for the range of double.
template <class Spread>
auto complete(GrandThermodynamics out, double t, double mu, const Spread& spread) -> Result<GrandThermodynamics> {
    out.grand_potential = -t * out.log_partition;
    out.open_heat_capacity = spread(mu) / t / t;
    out.heat_capacity = spread(out.particle_variance > 0 ? out.covariance / out.particle_variance : mu) / t / t;
    const bool good = std::ranges::all_of(std::array{out.log_partition, out.grand_potential, out.particles, out.energy, out.entropy, out.particle_variance,
                                                     out.energy_variance, out.covariance, out.heat_capacity, out.open_heat_capacity},
                                          [](double v) { return std::isfinite(v); });
    return good ? Result<GrandThermodynamics>{out} : make_error<GrandThermodynamics>(MathError::overflow);
}

auto good_levels(std::span<const EnergyLevel> levels) -> bool {
    return !levels.empty() && std::ranges::all_of(levels, [](const EnergyLevel& l) { return std::isfinite(l.energy) && std::isfinite(l.degeneracy) && l.degeneracy > 0; });
}
auto lowest(std::span<const EnergyLevel> levels) -> EnergyLevel { return std::ranges::min(levels, {}, &EnergyLevel::energy); }
auto states_of(std::span<const EnergyLevel> levels) -> double {
    return std::ranges::fold_left(levels, 0.0, [](double sum, const EnergyLevel& l) { return sum + l.degeneracy; });
}

// One state at the distance y = (e - mu) / T from the chemical potential: its mean number, the variance of it, and its
// parts of ln Xi and of the entropy.
struct OneState {
    double number = 0.0;
    double variance = 0.0;
    double log_partition = 0.0;
    double entropy = 0.0;
};
auto one_state(ParticleStatistics statistics, double y) -> OneState {
    switch (statistics) {
        case ParticleStatistics::boltzmann: {
            const double n = std::exp(-y);
            return {.number = n, .variance = n, .log_partition = n, .entropy = n == 0.0 ? 0.0 : n + n * y};
        }
        case ParticleStatistics::fermion: {
            // Particles and holes behave alike: in terms of a = |y| nothing cancels.
            const double a = std::abs(y);
            const double few = 1 / (std::exp(a) + 1);
            const double many = 1 / (1 + std::exp(-a));
            const double rest = std::log1p(std::exp(-a));
            return {.number = y > 0 ? few : many, .variance = few * many, .log_partition = y > 0 ? rest : rest + a, .entropy = few == 0.0 ? 0.0 : rest + a * few};
        }
        case ParticleStatistics::boson: break;
    }
    const double n = 1 / std::expm1(y);
    const double log_xi = -std::log(-std::expm1(-y));
    return {.number = n, .variance = n / -std::expm1(-y), .log_partition = log_xi, .entropy = n == 0.0 ? 0.0 : log_xi + y * n};
}

// The chemical potential as a place `offset` temperatures below a reference energy: near a level this keeps digits that the
// difference of two energies would lose.
struct Place {
    double energy = 0.0;
    double offset = 0.0;
};
auto distance_from(const Place& mu, const EnergyLevel& l, double t) -> double { return (l.energy - mu.energy) / t + mu.offset; }

auto gas(std::span<const EnergyLevel> levels, ParticleStatistics statistics, double t, const Place& place, double mu) -> Result<IndependentParticles> {
    IndependentParticles out{.chemical_potential = mu, .mean = {}, .occupations = {}};
    struct Share {
        double energy = 0.0;
        double variance = 0.0;
    };
    std::vector<Share> shares;
    GrandThermodynamics& mean = out.mean;
    for (const EnergyLevel& l : levels) {
        const OneState s = one_state(statistics, distance_from(place, l, t));
        const double variance = l.degeneracy * s.variance;
        out.occupations.push_back(s.number);
        shares.push_back({.energy = l.energy, .variance = variance});
        mean.log_partition += l.degeneracy * s.log_partition;
        mean.entropy += l.degeneracy * s.entropy;
        mean.particles += l.degeneracy * s.number;
        mean.energy += l.degeneracy * s.number * l.energy;
        mean.particle_variance += variance;
        mean.energy_variance += variance * square(l.energy);
        mean.covariance += variance * l.energy;
    }
    const auto spread = [&](double c) { return std::ranges::fold_left(shares, 0.0, [c](double sum, const Share& s) { return sum + s.variance * square(s.energy - c); }); };
    return complete(mean, t, mu, spread).transform([&](const GrandThermodynamics& m) {
        out.mean = m;
        return std::move(out);
    });
}

// The mean number of particles, or with side = -1 that of the holes of fermions.
auto total(std::span<const EnergyLevel> levels, ParticleStatistics statistics, double t, const Place& mu, double side) -> double {
    return std::ranges::fold_left(levels, 0.0, [&](double sum, const EnergyLevel& l) { return sum + l.degeneracy * one_state(statistics, side * distance_from(mu, l, t)).number; });
}

// The states of a part of the system with one number of particles: ln Z and the energy relative to the ground state of that
// number, the variance of the energy and the entropy.
struct Part {
    double log_z = -std::numeric_limits<double>::infinity();  // no states
    double energy = 0.0;
    double variance = 0.0;
    double entropy = 0.0;
};
// Both lists of states together. All terms are positive.
auto together(const Part& a, const Part& b) -> Part {
    const double top = std::max(a.log_z, b.log_z);
    if (std::isinf(top)) {
        return a;
    }
    const double sum = std::exp(a.log_z - top) + std::exp(b.log_z - top);
    const double pa = std::exp(a.log_z - top) / sum;
    const double pb = std::exp(b.log_z - top) / sum;
    const auto mixing = [](double x) { return x == 0.0 ? 0.0 : -x * std::log(x); };
    return {.log_z = top + std::log(sum), .energy = pa * a.energy + pb * b.energy, .variance = pa * a.variance + pb * b.variance + pa * pb * square(a.energy - b.energy),
            .entropy = pa * a.entropy + pb * b.entropy + mixing(pa) + mixing(pb)};
}
// One more particle, in a state that lies `excess` >= 0 above the one it takes in the ground state.
auto with_one(const Part& p, double excess, double t) -> Part {
    return {.log_z = p.log_z - excess / t, .energy = p.energy + excess, .variance = p.variance, .entropy = p.entropy};
}

auto checked(const Thermodynamics& r) -> Result<Thermodynamics> {
    const bool good = std::isfinite(r.log_partition) && std::isfinite(r.energy) && std::isfinite(r.free_energy) && std::isfinite(r.entropy) && std::isfinite(r.heat_capacity);
    return good ? Result<Thermodynamics>{r} : make_error<Thermodynamics>(MathError::overflow);
}

}  // namespace

// --- A list of states --------------------------------------------------------

auto grand_canonical_ensemble(std::span<const ParticleState> states, double temperature, double chemical_potential) -> Result<GrandThermodynamics> {
    if (!hot(temperature) || !std::isfinite(chemical_potential) || states.empty() || !std::ranges::all_of(states, [](const ParticleState& s) {
            return std::isfinite(s.energy) && std::isfinite(s.particles) && std::isfinite(s.degeneracy) && s.degeneracy > 0;
        })) {
        return make_error<GrandThermodynamics>(MathError::domain_error);
    }
    // Weights relative to the greatest one.
    const auto exponent = [&](const ParticleState& s) { return std::log(s.degeneracy) - (s.energy - chemical_potential * s.particles) / temperature; };
    const double top = std::ranges::max(states | std::views::transform(exponent));
    if (!std::isfinite(top)) {
        return make_error<GrandThermodynamics>(MathError::overflow);
    }
    std::vector<double> weights;
    for (const ParticleState& s : states) {
        weights.push_back(std::exp(exponent(s) - top));
    }
    const double sum = std::ranges::fold_left(weights, 0.0, std::plus{});
    const auto mean_of = [&](const auto& value) {
        double mean = 0.0;
        for (const auto& [s, w] : std::views::zip(states, weights)) {
            mean += w == 0.0 ? 0.0 : w / sum * value(s);
        }
        return mean;
    };
    GrandThermodynamics out;
    out.log_partition = top + std::log(sum);
    out.particles = mean_of([](const ParticleState& s) { return s.particles; });
    out.energy = mean_of([](const ParticleState& s) { return s.energy; });
    out.entropy = mean_of([&](const ParticleState& s) { return std::log(sum) + (top - exponent(s)) + std::log(s.degeneracy); });
    out.particle_variance = mean_of([&](const ParticleState& s) { return square(s.particles - out.particles); });
    out.energy_variance = mean_of([&](const ParticleState& s) { return square(s.energy - out.energy); });
    out.covariance = mean_of([&](const ParticleState& s) { return (s.energy - out.energy) * (s.particles - out.particles); });
    return complete(out, temperature, chemical_potential, [&](double c) {
        return mean_of([&](const ParticleState& s) { return square(s.energy - out.energy - c * (s.particles - out.particles)); });
    });
}

auto symbolic_grand_thermodynamics(const Expr& log_partition, std::string_view beta, std::string_view mu) -> Result<SymbolicGrandThermodynamics> {
    if (beta == mu || beta.empty() || mu.empty()) {
        return make_error<SymbolicGrandThermodynamics>(MathError::domain_error);
    }
    const Expr b = Expr::symbol(std::string{beta});
    const Expr m = Expr::symbol(std::string{mu});
    const Expr minus = Expr::integer(-1);
    const Expr warm = Expr::power(b, minus);  // T
    return zip_results(differentiate(log_partition, beta), differentiate(log_partition, mu)).and_then(unpacked([&](const Expr& by_beta, const Expr& by_mu) {
        return differentiate(by_mu, mu).and_then([&](const Expr& twice) {
            return zip_results(simplify(Expr::product({warm, by_mu})), simplify(Expr::sum({Expr::product({m, warm, by_mu}), Expr::product({minus, by_beta})})),
                               simplify(Expr::sum({log_partition, Expr::product({minus, b, by_beta})})), simplify(Expr::product({warm, warm, twice})),
                               simplify(Expr::product({minus, warm, log_partition})));
        });
    })).transform(unpacked([](const Expr& particles, const Expr& energy, const Expr& entropy, const Expr& variance, const Expr& potential) {
        return SymbolicGrandThermodynamics{.particles = particles, .energy = energy, .entropy = entropy, .particle_variance = variance, .grand_potential = potential};
    }));
}

// --- Independent particles ---------------------------------------------------

auto independent_particles(std::span<const EnergyLevel> levels, ParticleStatistics statistics, double temperature, double chemical_potential)
    -> Result<IndependentParticles> {
    if (!hot(temperature) || !std::isfinite(chemical_potential) || !good_levels(levels) ||
        (statistics == ParticleStatistics::boson && chemical_potential >= lowest(levels).energy)) {
        return make_error<IndependentParticles>(MathError::domain_error);
    }
    return gas(levels, statistics, temperature, {.energy = chemical_potential, .offset = 0.0}, chemical_potential);
}

auto independent_particles_of_number(std::span<const EnergyLevel> levels, ParticleStatistics statistics, double temperature, double particles)
    -> Result<IndependentParticles> {
    if (!hot(temperature) || !hot(particles) || !good_levels(levels)) {
        return make_error<IndependentParticles>(MathError::domain_error);
    }
    const double states = states_of(levels);
    const EnergyLevel ground = lowest(levels);
    // The logarithm of the mean number over the number wanted.
    const auto excess = [&](double energy, double offset) { return std::log(total(levels, statistics, temperature, {.energy = energy, .offset = offset}, 1.0) / particles); };
    const auto finish = [&](double energy, double offset) {
        return gas(levels, statistics, temperature, {.energy = energy, .offset = offset}, energy - temperature * offset);
    };
    // The bounds are right up to rounding, for which there is room.
    const auto search = [&](double energy, double low, double high, double absolute, const auto& f) {
        const double room = 1e-9 * (std::abs(low) + std::abs(high));
        const double from = low > 0 ? low * (1 - 1e-9) : low - room - 1e-9;
        const double to = low > 0 ? high * (1 + 1e-9) : high + room + 1e-9;
        return bracketed_zero([&](double y) -> Result<double> { return f(y); }, from, to, absolute).and_then([&](double y) { return finish(energy, y); });
    };
    if (statistics == ParticleStatistics::boltzmann) {
        return finish(ground.energy, excess(ground.energy, 0.0));
    }
    if (statistics == ParticleStatistics::boson) {
        // The lowest level alone holds at most all the particles, and all levels at its place would hold too many.
        return search(ground.energy, std::log1p(ground.degeneracy / particles), std::log1p(states / particles), 0.0, [&](double y) { return excess(ground.energy, y); });
    }
    if (!(particles < states)) {
        return make_error<IndependentParticles>(MathError::domain_error);
    }
    // The reference is the level that the last particle takes at T = 0, near the chemical potential. All levels at the place of the
    // lowest one would hold too many particles, and at that of the highest one too few.
    std::vector<EnergyLevel> sorted(levels.begin(), levels.end());
    std::ranges::sort(sorted, {}, &EnergyLevel::energy);
    double filled = 0.0;
    const auto last = std::ranges::find_if(sorted, [&](const EnergyLevel& l) { return (filled += l.degeneracy) >= particles; });
    const double energy = last == sorted.end() ? sorted.back().energy : last->energy;
    const double holes = states - particles;
    const double even = std::log(holes / particles);
    const double low = even - (sorted.back().energy - energy) / temperature;
    const double high = even + (energy - sorted.front().energy) / temperature;
    if (!std::isfinite(low) || !std::isfinite(high)) {
        return make_error<IndependentParticles>(MathError::overflow);
    }
    // Where most states are full, the holes have the digits.
    return search(energy, std::min(low, 0.0), std::max(high, 0.0), 1e-20, [&](double y) {
        return particles <= holes ? excess(energy, y) : -std::log(total(levels, statistics, temperature, {.energy = energy, .offset = y}, -1.0) / holes);
    });
}

auto fixed_number_ensemble(std::span<const EnergyLevel> levels, ParticleStatistics statistics, double temperature, std::int64_t particles) -> Result<Thermodynamics> {
    if (!hot(temperature) || particles < 0 || !good_levels(levels)) {
        return make_error<Thermodynamics>(MathError::domain_error);
    }
    const auto number = static_cast<double>(particles);
    if (particles == 0) {
        return Thermodynamics{};
    }
    if (statistics == ParticleStatistics::boltzmann) {
        return canonical_ensemble(levels, temperature).and_then([&](const Thermodynamics& one) {
            const double same = std::lgamma(number + 1);  // ln N!
            return checked({.log_partition = number * one.log_partition - same, .energy = number * one.energy, .free_energy = number * one.free_energy + temperature * same,
                            .entropy = number * one.entropy - same, .heat_capacity = number * one.heat_capacity});
        });
    }
    const bool fermions = statistics == ParticleStatistics::fermion;
    const double states = states_of(levels);
    if (!std::ranges::all_of(levels, [](const EnergyLevel& l) { return l.degeneracy == std::floor(l.degeneracy); }) || (fermions && states < number)) {
        return make_error<Thermodynamics>(MathError::domain_error);
    }
    if (states * number > kMostWork) {
        return make_error<Thermodynamics>(MathError::not_implemented);
    }
    std::vector<EnergyLevel> sorted(levels.begin(), levels.end());
    std::ranges::sort(sorted, {}, &EnergyLevel::energy);
    std::vector<double> energies;  // of the states, in ascending order
    for (const EnergyLevel& l : sorted) {
        energies.insert(energies.end(), static_cast<std::size_t>(l.degeneracy), l.energy);
    }
    // The states that the ground state takes: the k-th fermion the k-th state, and every boson the first one.
    const auto count = static_cast<std::size_t>(particles);
    std::vector<double> places(count, energies.front());
    if (fermions) {
        std::ranges::copy(energies | std::views::take(count), places.begin());
    }
    // parts[k] holds the states of k particles in the one-particle states so far.
    std::vector<Part> parts(count + 1);
    parts.front().log_z = 0.0;
    for (const double e : energies) {
        // Downwards a state is taken once at most, upwards any number of times.
        for (std::size_t step = 0; step < count; ++step) {
            const std::size_t before = fermions ? count - 1 - step : step;
            Part& next = parts.at(before + 1);
            next = together(next, with_one(parts.at(before), e - places.at(before), temperature));
        }
    }
    const Part& all = parts.back();
    const double ground = std::ranges::fold_left(places, 0.0, std::plus{});
    return checked({.log_partition = all.log_z - ground / temperature, .energy = ground + all.energy, .free_energy = ground - temperature * all.log_z,
                    .entropy = all.entropy, .heat_capacity = all.variance / temperature / temperature});
}

}  // namespace nimblecas
