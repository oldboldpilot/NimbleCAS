// Fuzz tests for nimblecas.orbit_families (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.orbit_families;

using namespace nimblecas;
using namespace nimblecas::astro;

template <>
struct std::formatter<State> {
    constexpr auto parse(std::format_parse_context& context) { return context.begin(); }
    auto format(const State& s, auto& context) const {
        return std::format_to(context.out(), "State({}, {})", s.r, s.v);
    }
};

namespace {

constexpr double kMu = 0.012150585;

// Orbits to perturb: computed once.
auto known() -> const std::vector<PeriodicOrbit>& {
    static const std::vector<PeriodicOrbit> orbits = [] {
        std::vector<PeriodicOrbit> out;
        for (const auto& found : {lyapunov_orbit(kMu, 1, 0.005), lyapunov_orbit(kMu, 1, 0.025),
                                  halo_orbit(kMu, 1, 0.02), lyapunov_orbit(kMu, 2, 0.015)}) {
            if (found) {
                out.push_back(*found);
            }
        }
        return out;
    }();
    return orbits;
}

auto hostile(fuzz::Source& s, double usual, double chance = 0.05) -> double {
    return s.chance(chance) ? fuzz::any_real().draw(s) : usual;
}
auto scalars(double lo, double hi) -> fuzz::Domain<double> {
    return {.draw = [lo, hi](fuzz::Source& s) { return hostile(s, lo + (hi - lo) * s.unit()); }};
}
auto which() -> fuzz::Domain<std::size_t> {
    return fuzz::mapped(fuzz::integers(0, 3), [](std::int64_t v) { return static_cast<std::size_t>(v); });
}
auto small_count(int lo, int hi) -> fuzz::Domain<std::size_t> {
    return fuzz::mapped(fuzz::integers(lo, hi), [](std::int64_t v) { return static_cast<std::size_t>(v); });
}
// A known orbit, often spoiled.
auto orbits() -> fuzz::Domain<PeriodicOrbit> {
    return {.draw = [](fuzz::Source& s) {
        PeriodicOrbit o = known().at(s.below(known().size()));
        if (s.chance(0.7)) {
            o.state.r.at(s.below(3)) += hostile(s, 0.2 * s.unit() - 0.1, 0.1);
            o.period = hostile(s, o.period * (0.5 + s.unit()), 0.1);
            o.jacobi = hostile(s, o.jacobi, 0.1);
            o.monodromy.at(s.below(6)).at(s.below(6)) = hostile(s, s.unit(), 0.2);
        }
        return o;
    }};
}
// A member of a family costs seconds to continue, so a whole orbit is tried only now and then; a
// displaced one is turned away at the door.
auto continuable() -> fuzz::Domain<PeriodicOrbit> {
    return {.draw = [](fuzz::Source& s) {
        PeriodicOrbit o = known().at(1);
        if (!s.chance(0.03)) {
            o.state.r.at(s.below(3)) += hostile(s, 0.01 + 0.1 * s.unit(), 0.1);
            o.jacobi = hostile(s, o.jacobi, 0.1);
        }
        return o;
    }};
}
// An L1 and an L2 planar orbit of one Jacobi constant, whose manifolds meet at the Moon.
auto joined() -> const std::vector<PeriodicOrbit>& {
    static const std::vector<PeriodicOrbit> pair = [] {
        std::vector<PeriodicOrbit> out;
        const PeriodicOrbit& first = known().at(1);
        const PeriodicOrbit& seed = known().at(3);
        if (const auto second = correct_orbit(seed.state, seed.period, kMu, 4, first.jacobi)) {
            out = {first, *second};
        }
        return out;
    }();
    return pair;
}
auto axes() -> fuzz::Domain<SectionAxis> { return fuzz::one_of(std::vector{SectionAxis::x, SectionAxis::y}); }

auto flat(const State& s) -> std::array<Vec3, 2> { return {s.r, s.v}; }
auto flat(const std::vector<SectionPoint>& points) -> std::vector<double> {
    std::vector<double> out;
    for (const SectionPoint& p : points) {
        out.insert(out.end(), {p.state.r[0], p.state.r[1], p.state.v[0], p.state.v[1], p.phase, p.duration});
    }
    return out;
}
auto gap(const State& a, const State& b) -> double {
    return std::hypot(a.r[0] - b.r[0], a.r[1] - b.r[1], a.r[2] - b.r[2]) +
           std::hypot(a.v[0] - b.v[0], a.v[1] - b.v[1], a.v[2] - b.v[2]);
}

// --- Laws ----------------------------------------------------------------------------------------

// A disturbed halo or Lyapunov orbit comes back to the orbit of its Jacobi constant.
auto shooting_recovers(std::size_t pick, double dx, double dv, double dt) -> fuzz::Verdict {
    const PeriodicOrbit& o = known().at(pick);
    State guess = o.state;
    guess.r[0] += dx;
    guess.v[1] += dv;
    const auto found = correct_orbit(guess, o.period + dt, kMu, 4, o.jacobi);
    if (!found) {
        return std::format("{}", to_string_view(found.error()));
    }
    const auto back = cr3bp_propagate(found->state, found->period, kMu);
    const double size = std::max(1.0, std::abs(found->stability[0]));
    if (!back || gap(*back, found->state) > 1e-9 * size || std::abs(found->jacobi - o.jacobi) > 1e-8) {
        return "not an orbit of that constant";
    }
    return std::abs(found->period - o.period) < 1e-3 ? fuzz::pass() : fuzz::Verdict{"another orbit"};
}

// Points of the torus flown for its period are on the torus again, turned by the rotation.
auto torus_is_invariant(double amplitude, double angle) -> fuzz::Verdict {
    const auto torus = quasi_periodic_orbit(known().front(), kMu, amplitude, 11);
    if (!torus) {
        return std::format("{}", to_string_view(torus.error()));
    }
    const auto from = torus_state(*torus, angle);
    const auto to = torus_state(*torus, angle + torus->rotation);
    if (!from || !to) {
        return "no point";
    }
    const auto flown = cr3bp_propagate(*from, torus->period, kMu);
    return flown && gap(*flown, *to) <= 1e-6 ? fuzz::pass() : fuzz::Verdict{"left the torus"};
}

}  // namespace

auto main() -> int {
    static_cast<void>(joined());  // the setup is not charged to the first case
    fuzz::Suite suite("fuzz: nimblecas.orbit_families", 40);
    suite.function("correct_orbit",
                   [](const PeriodicOrbit& o, double mu, std::size_t arcs, bool constant) {
                       return correct_orbit(o.state, o.period, mu, arcs,
                                            constant ? std::optional{o.jacobi} : std::nullopt)
                           .transform([](const PeriodicOrbit& x) { return flat(x.state); });
                   },
                   orbits(), fuzz::mixed(fuzz::one_of(std::vector{kMu}), fuzz::any_real(), 0.1), small_count(0, 5),
                   fuzz::Arbitrary<bool>::make())
        .function("continue_orbit_family",
                  [](const PeriodicOrbit& o, double step, std::size_t members, int direction) {
                      return continue_orbit_family(o, kMu, {.step = step, .members = members, .direction = direction})
                          .transform([](const OrbitFamily& f) { return f.members.size(); });
                  },
                  continuable(), scalars(-0.01, 0.02), small_count(0, 1),
                  fuzz::one_of(std::vector{-1, 0, 1}))
        .function("quasi_periodic_orbit",
                  [](const PeriodicOrbit& o, double amplitude, std::size_t nodes) {
                      return quasi_periodic_orbit(o, kMu, amplitude, nodes).transform([](const InvariantTorus& x) {
                          return flat(x.curve.front());
                      });
                  },
                  orbits(), scalars(-0.001, 0.004), small_count(3, 9))
        .function("torus_state",
                  [](const PeriodicOrbit& o, std::size_t size, double angle) {
                      InvariantTorus torus;
                      torus.curve.assign(size, o.state);
                      return torus_state(torus, angle).transform([](const State& s) { return flat(s); });
                  },
                  orbits(), small_count(0, 12), scalars(-10.0, 10.0))
        .function("manifold_section",
                  [](const PeriodicOrbit& o, bool stable, double offset, std::size_t count, SectionAxis axis,
                     double value) {
                      return manifold_section(o, kMu, stable ? Manifold::stable : Manifold::unstable, offset, count,
                                              axis, value)
                          .transform([](const std::vector<SectionPoint>& p) { return flat(p); });
                  },
                  orbits(), fuzz::Arbitrary<bool>::make(), scalars(-1e-3, 1e-3), small_count(0, 4), axes(),
                  scalars(-1.2, 1.2))
        .function("manifold_connection",
                  [](const PeriodicOrbit& a, const PeriodicOrbit& b, double offset, std::size_t count,
                     std::size_t meeting) {
                      // A join takes seconds, and every draw would ask for the same one: it is made once.
                      static const auto join = [] {
                          return joined().size() == 2
                                     ? manifold_connection(joined()[0], joined()[1], kMu, 1e-4, SectionAxis::x, 1.0 - kMu, 3)
                                     : Result<ManifoldConnection>{std::unexpected(MathError::not_converged)};
                      }();
                      const bool good = meeting == 0;
                      const auto found = good ? join
                                              : manifold_connection(a, b, kMu, offset, SectionAxis::x, 1.0 - kMu,
                                                                    std::min<std::size_t>(count, 1));
                      return found.transform([](const ManifoldConnection& c) { return c.delta_v; });
                  },
                  orbits(), orbits(), scalars(-1e-4, 1e-4), small_count(0, 2), small_count(0, 19))
        .law("shooting recovers a disturbed orbit", shooting_recovers, which(), fuzz::reals(-1e-6, 1e-6),
             fuzz::reals(-1e-6, 1e-6), fuzz::reals(-1e-4, 1e-4))
        .law("the torus is invariant", torus_is_invariant, fuzz::reals(0.0003, 0.003), fuzz::reals(-4.0, 4.0));
    return suite.run();
}
