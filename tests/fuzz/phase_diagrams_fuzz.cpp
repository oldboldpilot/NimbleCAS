// Fuzz tests for nimblecas.phase_diagrams (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The energy of the balance that is found is compared with that of every other way to divide the mixture.

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.phase_diagrams;
import nimblecas.scene_fuzz;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::phase_diagrams;

namespace {

auto any_phases(fuzz::Source& s) -> std::vector<SolutionPhase> {
    std::vector<SolutionPhase> out;
    const std::size_t count = 1 + s.below(3);
    for (std::size_t i = 0; i < count; ++i) {
        SolutionPhase p;
        p.name = std::string(1, static_cast<char>('a' + static_cast<int>(i)));
        p.temperature = {300.0 + s.unit() * 1200.0, 300.0 + s.unit() * 1200.0};
        if (i > 0) {
            p.heat = {3000.0 + s.unit() * 30000.0, 3000.0 + s.unit() * 30000.0};
        }
        p.interaction = s.chance(0.6) ? (s.unit() - 0.3) * 40000.0 : 0.0;
        out.push_back(std::move(p));
    }
    return out;
}

// The energy of a phase as the interface writes it, per R T.
auto energy(const SolutionPhase& p, double x, double t) -> double {
    const double rt = kGasConstant * t;
    const auto term = [&](std::size_t i, double part) { return p.heat.at(i) == 0.0 ? 0.0 : part * p.heat.at(i) * (1.0 - t / p.temperature.at(i)) / rt; };
    const auto entropy = [](double part) { return part > 0.0 ? part * std::log(part) : 0.0; };
    return term(0, 1.0 - x) + term(1, x) + entropy(x) + entropy(1.0 - x) + p.interaction * x * (1.0 - x) / rt;
}

// At random compositions no phase, alone or as one of two, lies below the energy that the answer has.
auto lowest_energy(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto phases = any_phases(s);
    const double t = 250.0 + s.unit() * 1500.0;
    return equilibria(phases, t)
        .transform([&](const std::vector<TwoPhase>& fields) -> fuzz::Verdict {
            double last = 0.0;
            for (const TwoPhase& f : fields) {
                if (!(f.from >= last && f.from < f.to && f.to <= 1.0)) {
                    return "fields out of order";
                }
                last = f.to;
            }
            const auto found = [&](double x) -> Result<double> {
                for (const TwoPhase& f : fields) {
                    if (x >= f.from && x <= f.to) {
                        const double part = (x - f.from) / (f.to - f.from);
                        return (1.0 - part) * energy(phases.at(f.first), f.from, t) + part * energy(phases.at(f.second), f.to, t);
                    }
                }
                return stable_phase(phases, x, t).transform([&](std::optional<std::size_t> k) { return k ? energy(phases.at(*k), x, t) : 1e9; });
            };
            for (int i = 0; i < 40; ++i) {
                const double x = s.unit();
                const double mine = found(x).value_or(1e9);
                for (const SolutionPhase& p : phases) {
                    if (energy(p, x, t) < mine - 1e-6) {
                        return std::format("{} alone is lower at x = {}, T = {}", p.name, x, t);
                    }
                }
                // Divided into any two.
                const double a = x * s.unit();
                const double b = x + (1.0 - x) * s.unit();
                const double part = b > a ? (x - a) / (b - a) : 0.0;
                for (const SolutionPhase& p : phases) {
                    for (const SolutionPhase& q : phases) {
                        if ((1.0 - part) * energy(p, a, t) + part * energy(q, b, t) < mine - 1e-6) {
                            return std::format("{} at {} and {} at {} are lower at x = {}, T = {}", p.name, a, q.name, b, x, t);
                        }
                    }
                }
            }
            return fuzz::pass();
        })
        .value_or("refused");
}

// At an invariant temperature the energies of the three phases lie on one line.
auto three_on_a_line(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto phases = any_phases(s);
    return invariants(phases, 300.0, 1500.0)
        .transform([&](const std::vector<Invariant>& found) -> fuzz::Verdict {
            for (const Invariant& i : found) {
                std::array<double, 3> g{};
                for (std::size_t k = 0; k < 3; ++k) {
                    g.at(k) = energy(phases.at(i.phases.at(k)), i.composition.at(k), i.temperature);
                }
                const double part = (i.composition.at(1) - i.composition.at(0)) / (i.composition.at(2) - i.composition.at(0));
                if (!(part > 0.0 && part < 1.0) || std::abs((1.0 - part) * g.at(0) + part * g.at(2) - g.at(1)) > 1e-4) {
                    return std::format("at {} K", i.temperature);
                }
            }
            return fuzz::pass();
        })
        .value_or("refused");
}

auto any_substance(fuzz::Source& s) -> Substance {
    Substance out;
    out.name = "x";
    out.triple_temperature = 20.0 + s.unit() * 400.0;
    out.triple_pressure = std::pow(10.0, 1.0 + s.unit() * 4.0);
    out.critical_temperature = out.triple_temperature * (1.2 + s.unit() * 2.0);
    out.critical_pressure = 1e6 * (1.0 + s.unit() * 20.0);
    out.sublimation_heat = 5000.0 + s.unit() * 60000.0;
    out.melting_slope = (s.unit() - 0.3) * 1e7;
    out.boiling_temperature = s.chance(0.3) ? out.triple_temperature + s.unit() * (out.critical_temperature - out.triple_temperature) : 0.0;
    return out;
}

// On both sides of a boundary there are its two phases.
auto sides_of_a_boundary(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Substance x = any_substance(s);
    if (!phase_at(x, 1.0, 1.0)) {
        return fuzz::skip();
    }
    const double t3 = x.triple_temperature;
    const double boils = std::lerp(t3, x.critical_temperature, 0.05 + 0.9 * s.unit());
    const double sublimes = t3 * (0.5 + 0.49 * s.unit());
    const double melts = t3 + (x.melting_slope > 0.0 ? 1.0 : -1.0) * 0.1 * t3 * s.unit();
    const auto sides = [&](Boundary b, double t, double step, Phase low, Phase high) {
        return boundary_pressure(x, b, t)
            .transform([&](double p) { return phase_at(x, t, p * (1.0 - step)) == low && phase_at(x, t, p * (1.0 + step)) == high; })
            .value_or(false);
    };
    if (!sides(Boundary::boiling, boils, 1e-6, Phase::gas, Phase::liquid) && !(x.melting_slope > 0.0 && phase_at(x, boils, boundary_pressure(x, Boundary::boiling, boils).value_or(1.0)) == Phase::solid)) {
        return "the boiling curve";
    }
    if (sublimes > 0.1 * t3 && boundary_pressure(x, Boundary::sublimation, sublimes).value_or(0.0) > 1e-250 && !sides(Boundary::sublimation, sublimes, 1e-6, Phase::gas, Phase::solid)) {
        return "the sublimation curve";
    }
    const bool rises = x.melting_slope > 0.0;
    return melts == t3 || melts <= 0.0 || boundary_pressure(x, Boundary::melting, melts).value_or(0.0) < 1.001 * x.triple_pressure ||
                   (rises ? sides(Boundary::melting, melts, 1e-6, Phase::liquid, Phase::solid) || phase_at(x, melts, 0.999 * boundary_pressure(x, Boundary::melting, melts).value_or(1.0)) != Phase::solid
                          : sides(Boundary::melting, melts, 1e-6, Phase::solid, Phase::liquid))
               ? fuzz::pass()
               : fuzz::Verdict{"the melting curve"};
}

auto draws(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const plot::Options options = scene_fuzz::any_options(s);
    if (s.chance(0.5)) {
        return scene_fuzz::sound_scene(substance_diagram(any_substance(s), options));
    }
    return scene_fuzz::sound_scene(mixture_diagram(any_phases(s), {scene_fuzz::any_words(s), "B"}, options));
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.phase_diagrams", 60)
        .law("equilibria", lowest_energy, seeds)
        .law("stable_phase", lowest_energy, seeds)
        .law("invariants", three_on_a_line, seeds)
        .law("phase_at", sides_of_a_boundary, seeds)
        .law("boundary_pressure", sides_of_a_boundary, seeds)
        .law("draws", draws, seeds)
        .function("substance_diagram", [](double t, double p) { return substance_diagram({"", t, p, 2.0 * t, 1e7, 1e4, 1e6}).has_value(); }, fuzz::any_real(), fuzz::any_real())
        .function("mixture_diagram",
                  [](double t, double h, double w) {
                      const std::vector<SolutionPhase> phases{{.name = "a", .interaction = w}, {.name = "b", .temperature = {t, 500.0}, .heat = {h, 9000.0}}};
                      return mixture_diagram(phases).has_value();
                  },
                  fuzz::any_real(), fuzz::any_real(), fuzz::any_real())
        .run();
}
