// Fuzz tests for nimblecas.three_body (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.three_body;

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

constexpr double kPi = std::numbers::pi;

auto pick(fuzz::Source& s, double lo, double hi) -> double { return lo + (hi - lo) * s.unit(); }
auto hostile(fuzz::Source& s, double usual, double chance = 0.03) -> double {
    return s.chance(chance) ? fuzz::any_real().draw(s) : usual;
}
auto scalars(double lo, double hi) -> fuzz::Domain<double> {
    return {.draw = [lo, hi](fuzz::Source& s) { return hostile(s, pick(s, lo, hi)); }};
}
auto mass_ratios() -> fuzz::Domain<double> {
    return {.draw = [](fuzz::Source& s) {
        return hostile(s, s.chance(0.5) ? 0.012150585 : std::pow(10.0, pick(s, -6.0, -0.31)));
    }};
}
auto states() -> fuzz::Domain<State> {
    return {.draw = [](fuzz::Source& s) {
        State out;
        for (std::size_t i = 0; i < 3; ++i) {
            out.r.at(i) = hostile(s, pick(s, -1.5, 1.5), 0.02);
            out.v.at(i) = hostile(s, pick(s, -1.0, 1.0), 0.02);
        }
        if (s.chance(0.1)) {
            out = {{0.8, 0.0, 0.0}, {0.0, pick(s, -0.5, 0.5), 0.0}};
        }
        return out;
    }};
}
auto orbits() -> fuzz::Domain<PeriodicOrbit> {
    return {.draw = [](fuzz::Source& s) {
        // A drawn state is hardly ever on a periodic orbit, from which alone a family continues.
        if (s.chance(0.3)) {
            static const auto known = lyapunov_orbit(0.012150585, 1, 0.01);
            if (known) {
                return *known;
            }
        }
        PeriodicOrbit o{.state = states().draw(s), .period = hostile(s, pick(s, -1.0, 8.0))};
        for (std::size_t i = 0; i < 6; ++i) {
            for (std::size_t j = 0; j < 6; ++j) {
                o.monodromy.at(i).at(j) = hostile(s, pick(s, -10.0, 10.0), 0.003);
            }
        }
        o.stability = {hostile(s, pick(s, -100.0, 100.0)), 0.5};
        return o;
    }};
}
auto bodies() -> fuzz::Domain<std::vector<Body>> {
    return {.draw = [](fuzz::Source& s) {
        std::vector<Body> out(s.below(5));
        for (Body& b : out) {
            b.mass = hostile(s, pick(s, 0.0, 2.0), 0.02);
            b.state = states().draw(s);
        }
        if (out.size() > 1 && s.chance(0.05)) {
            out.back().state.r = out.front().state.r;
        }
        return out;
    }};
}
auto holds() -> fuzz::Domain<Held> { return fuzz::one_of(std::vector{Held::x, Held::z}); }
auto small_int(int lo, int hi) -> fuzz::Domain<int> {
    return fuzz::mapped(fuzz::integers(lo, hi), [](std::int64_t v) { return static_cast<int>(v); });
}

auto flat(const State& s) -> std::array<Vec3, 2> { return {s.r, s.v}; }
auto flat(const PeriodicOrbit& o) -> std::array<double, 7> {
    return {o.state.r[0], o.state.r[2], o.state.v[1], o.period, o.jacobi, o.stability[0], o.stability_imaginary};
}
auto flat(const std::vector<Body>& all) -> std::vector<Vec3> {
    std::vector<Vec3> out;
    for (const Body& b : all) {
        out.push_back(b.state.r);
        out.push_back(b.state.v);
    }
    return out;
}

auto gap(const State& a, const State& b) -> double {
    return std::hypot(a.r[0] - b.r[0], a.r[1] - b.r[1], a.r[2] - b.r[2]) +
           std::hypot(a.v[0] - b.v[0], a.v[1] - b.v[1], a.v[2] - b.v[2]);
}
// Away from both primaries by a tenth, where the motion is smooth.
auto calm(const State& s, double mu) -> bool {
    return std::hypot(s.r[0] + mu, s.r[1], s.r[2]) > 0.2 && std::hypot(s.r[0] - 1.0 + mu, s.r[1], s.r[2]) > 0.2 &&
           std::hypot(s.r[0], s.r[1], s.r[2]) < 3.0 && std::hypot(s.v[0], s.v[1], s.v[2]) < 2.0;
}

// --- Laws ----------------------------------------------------------------------------------------

auto jacobi_is_conserved(const State& s, double t) -> fuzz::Verdict {
    constexpr double mu = 0.012150585;
    if (!calm(s, mu)) {
        return fuzz::skip();
    }
    const auto later = cr3bp_propagate(s, t, mu);
    if (!later || !calm(*later, mu)) {
        return fuzz::skip();
    }
    const auto back = cr3bp_propagate(*later, -t, mu);
    const double before = *jacobi_constant(s, mu);
    if (std::abs(*jacobi_constant(*later, mu) - before) > 1e-9) {
        return "the Jacobi constant moved";
    }
    if (!back || gap(*back, s) > 1e-6) {
        return "no way back";
    }
    // Reflection in the x-z plane reverses time.
    const State mirrored{{s.r[0], -s.r[1], s.r[2]}, {-s.v[0], s.v[1], -s.v[2]}};
    const auto other = cr3bp_propagate(mirrored, -t, mu);
    const State expected{{later->r[0], -later->r[1], later->r[2]}, {-later->v[0], later->v[1], -later->v[2]}};
    return other && gap(*other, expected) <= 1e-6 ? fuzz::pass() : fuzz::Verdict{"not reversible"};
}

// The transition matrix against differences, and its symplecticity in position and momentum.
auto transition_holds(const State& s, double t) -> fuzz::Verdict {
    constexpr double mu = 0.012150585;
    if (!calm(s, mu)) {
        return fuzz::skip();
    }
    const auto whole = cr3bp_transition(s, t, mu);
    if (!whole || !calm(whole->state, mu)) {
        return fuzz::skip();
    }
    double largest = 0.0;
    for (const auto& row : whole->transition) {
        for (const double v : row) {
            largest = std::max(largest, std::abs(v));
        }
    }
    if (largest > 1e3) {
        return fuzz::skip();
    }
    // The central difference of the end state by coordinate j of the start.
    const auto differences = [&](std::size_t j, double h) -> std::optional<std::array<double, 6>> {
        State up = s;
        State down = s;
        const std::size_t c = j % 3;
        (j < 3 ? up.r : up.v).at(c) += h;
        (j < 3 ? down.r : down.v).at(c) -= h;
        const auto a = cr3bp_propagate(up, t, mu);
        const auto b = cr3bp_propagate(down, t, mu);
        if (!a || !b) {
            return std::nullopt;
        }
        std::array<double, 6> out{};
        for (std::size_t i = 0; i < 6; ++i) {
            const std::size_t k = i % 3;
            out.at(i) = ((i < 3 ? a->r : a->v).at(k) - (i < 3 ? b->r : b->v).at(k)) / (2.0 * h);
        }
        return out;
    };
    for (std::size_t j = 0; j < 6; ++j) {
        const auto coarse = differences(j, 1e-6);
        const auto fine = differences(j, 2.5e-7);
        if (!coarse || !fine) {
            return fuzz::skip();
        }
        for (std::size_t i = 0; i < 6; ++i) {
            const double difference = fine->at(i);
            // A close pass between the ends leaves the differences themselves unsettled.
            if (std::abs(coarse->at(i) - difference) > 1e-6 * (1.0 + largest)) {
                return fuzz::skip();
            }
            if (std::abs(difference - whole->transition.at(i).at(j)) > 1e-5 * (1.0 + largest)) {
                return std::format("entry {} {}: {} and {}", i, j, whole->transition.at(i).at(j), difference);
            }
        }
    }
    // Columns as (dr, dp) with p = v + (-y, x, 0).
    const auto column = [&](std::size_t j) {
        std::array<double, 6> out{};
        State seed;
        const std::size_t c = j % 3;
        (j < 3 ? seed.r : seed.v).at(c) = 1.0;
        std::array<double, 6> start{seed.r[0], seed.r[1], seed.r[2], seed.v[0], seed.v[1], seed.v[2]};
        // dv = dp - (-dy, dx, 0) at the start.
        start[3] += seed.r[1];
        start[4] -= seed.r[0];
        for (std::size_t i = 0; i < 6; ++i) {
            for (std::size_t k = 0; k < 6; ++k) {
                out.at(i) += whole->transition.at(i).at(k) * start.at(k);
            }
        }
        out[3] -= out[1];
        out[4] += out[0];
        return out;
    };
    for (std::size_t i = 0; i < 6; ++i) {
        for (std::size_t j = 0; j < 6; ++j) {
            const auto a = column(i);
            const auto b = column(j);
            double form = 0.0;
            for (std::size_t k = 0; k < 3; ++k) {
                const std::size_t p = 3 + k;
                form += a.at(k) * b.at(p) - a.at(p) * b.at(k);
            }
            const double expected = j == i + 3 ? 1.0 : (i == j + 3 ? -1.0 : 0.0);
            if (std::abs(form - expected) > 1e-8 * (1.0 + largest * largest)) {
                return std::format("symplectic form {} {} is {}", i, j, form);
            }
        }
    }
    return fuzz::pass();
}

auto orbits_close(double mu, int point, double amplitude) -> fuzz::Verdict {
    const auto p = libration_points(mu);
    if (!p) {
        return fuzz::skip();
    }
    const double x = p->at(static_cast<std::size_t>(point - 1))[0];
    const double scale = std::min(std::abs(x + mu), std::abs(x - 1.0 + mu));
    const auto o = lyapunov_orbit(mu, point, amplitude * scale);
    if (!o) {
        return std::format("{}", to_string_view(o.error()));
    }
    const auto back = cr3bp_propagate(o->state, o->period, mu);
    const double multiplier = 1.0 + 2.0 * std::abs(o->stability[0]);
    if (!back || gap(*back, o->state) > 1e-9 * multiplier) {
        return std::format("open by {}", back ? gap(*back, o->state) : -1.0);
    }
    // A monodromy matrix has a pair of multipliers at 1 besides the two indexed.
    double trace = 0.0;
    for (std::size_t i = 0; i < 6; ++i) {
        trace += o->monodromy.at(i).at(i);
    }
    if (std::abs(trace - 2.0 - 2.0 * (o->stability[0] + o->stability[1])) > 1e-7 * multiplier) {
        return "indices and trace disagree";
    }
    double squared = 0.0;
    for (std::size_t i = 0; i < 6; ++i) {
        for (std::size_t j = 0; j < 6; ++j) {
            squared += o->monodromy.at(i).at(j) * o->monodromy.at(j).at(i);
        }
    }
    const double a = o->stability[0];
    const double b = o->stability[1];
    const double im = o->stability_imaginary;
    return std::abs(squared + 2.0 - 4.0 * (a * a + b * b - 2.0 * im * im)) <= 1e-7 * multiplier * multiplier
               ? fuzz::pass()
               : fuzz::Verdict{"indices and the trace of the square disagree"};
}

auto nbody_conserves(const std::vector<Body>& start, double t) -> fuzz::Verdict {
    for (const Body& b : start) {
        // Ordinary sizes: momenta are compared absolutely.
        if (!(b.mass > 0.01) || !(std::hypot(b.state.r[0], b.state.r[1], b.state.r[2]) < 10.0) ||
            !(std::hypot(b.state.v[0], b.state.v[1], b.state.v[2]) < 5.0)) {
            return fuzz::skip();
        }
    }
    const auto before = nbody_invariants(start, 1.0);
    if (!before) {
        return fuzz::skip();
    }
    for (std::size_t i = 0; i < start.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            const Vec3& a = start.at(i).state.r;
            const Vec3& b = start.at(j).state.r;
            if (!(std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) > 0.8)) {
                return fuzz::skip();
            }
        }
    }
    const auto end = nbody_integrate(start, 1.0, t, 400);
    if (!end) {
        return fuzz::skip();
    }
    // Halving the step must not change the answer: otherwise a close pass is unresolved.
    const auto finer = nbody_integrate(start, 1.0, t, 800);
    if (!finer) {
        return fuzz::skip();
    }
    for (std::size_t i = 0; i < start.size(); ++i) {
        if (gap(finer->at(i).state, end->at(i).state) > 1e-7) {
            return fuzz::skip();
        }
    }
    const auto after = nbody_invariants(*end, 1.0);
    const auto back = nbody_integrate(*end, 1.0, -t, 400);
    if (!after || !back) {
        return "lost on the way";
    }
    // Rounding is that of the largest momenta met, which a close pass raises.
    double carried = 1.0;
    for (const Body& b : *end) {
        carried += b.mass * std::hypot(b.state.v[0], b.state.v[1], b.state.v[2]);
    }
    for (std::size_t c = 0; c < 3; ++c) {
        if (std::abs(after->momentum.at(c) - before->momentum.at(c)) > 1e-10 * carried ||
            std::abs(after->angular_momentum.at(c) - before->angular_momentum.at(c)) > 1e-9 * carried) {
            return "momentum";
        }
    }
    // The method is symmetric: it retraces its steps.
    for (std::size_t i = 0; i < start.size(); ++i) {
        if (gap(back->at(i).state, start.at(i).state) > 1e-8) {
            return "not reversible";
        }
    }
    return std::abs(after->energy - before->energy) <= 1e-5 * (1.0 + std::abs(before->energy))
               ? fuzz::pass()
               : fuzz::Verdict{std::format("energy {}", after->energy - before->energy)};
}

// A fall towards a primary, at rest but for `drift` in the inertial frame: the Jacobi constant or a refusal.
auto close_passages(const State& s, double height, double drift, double t, bool restricted) -> fuzz::Verdict {
    const double r = std::hypot(s.r[0], s.r[1], s.r[2]);
    const double v = std::hypot(s.v[0], s.v[1], s.v[2]);
    if (!(r > 1e-3 && r < 1e3) || !(v > 1e-3 && v < 1e3)) {
        return fuzz::skip();
    }
    constexpr double mu = 0.3;
    const Vec3 p{height * s.r[0] / r, height * s.r[1] / r, height * s.r[2] / r};
    const State start{{p[0] - (restricted ? mu : 0.0), p[1], p[2]},
                      {p[1] + drift * s.v[0] / v, -p[0] + drift * s.v[1] / v, drift * s.v[2] / v}};
    const auto constant = [restricted](const State& x) { return restricted ? jacobi_constant(x, mu) : hill_jacobi_constant(x); };
    const auto end = restricted ? cr3bp_propagate(start, t, mu) : hill_propagate(start, t);
    if (!end || std::hypot(end->r[0] + (restricted ? mu : 0.0), end->r[1], end->r[2]) < 0.01) {
        return fuzz::skip();
    }
    const auto a = constant(start);
    const auto b = constant(*end);
    return a && b && std::abs(*a - *b) <= 1e-6 ? fuzz::pass() : fuzz::Verdict{std::format("moved by {}", b.value_or(0) - a.value_or(0))};
}

auto hill_is_conserved(const State& s, double t) -> fuzz::Verdict {
    const auto far = [](const State& x) {
        return std::hypot(x.r[0], x.r[1], x.r[2]) > 0.2 && std::hypot(x.r[0], x.r[1], x.r[2]) < 3.0;
    };
    if (!far(s) || !(std::hypot(s.v[0], s.v[1], s.v[2]) < 5.0)) {
        return fuzz::skip();
    }
    const auto later = hill_propagate(s, t);
    if (!later || !far(*later)) {
        return fuzz::skip();
    }
    const auto a = hill_jacobi_constant(s);
    const auto b = hill_jacobi_constant(*later);
    return a && b && std::abs(*a - *b) <= 1e-9 * (1.0 + std::abs(*a)) ? fuzz::pass() : fuzz::Verdict{"moved"};
}

}  // namespace

auto main() -> int {
    fuzz::Suite suite("nimblecas.three_body", 200);
    const auto mu = mass_ratios();
    const auto state = states();
    const auto time = scalars(-5.0, 5.0);

    suite.function("libration_points", libration_points, mu)
        .function("jacobi_constant", jacobi_constant, state, mu)
        .function("cr3bp_rate", cr3bp_rate, state, mu)
        .function("periodic_orbit",
                  [](const State& s, double t, double m, std::size_t known) {
                      // Now and then an orbit that does close.
                      static const auto orbit = lyapunov_orbit(0.012150585, 1, 0.01);
                      const bool good = known == 0 && orbit.has_value();
                      return periodic_orbit(good ? orbit->state : s, good ? orbit->period : t, good ? 0.012150585 : m)
                          .transform([](const PeriodicOrbit& o) { return flat(o.state); });
                  },
                  state, time, mu,
                  fuzz::mapped(fuzz::integers(0, 9), [](std::int64_t v) { return static_cast<std::size_t>(v); }))
        .function("cr3bp_propagate",
                  [](const State& s, double t, double m) {
                      return cr3bp_propagate(s, t, m).transform([](const State& x) { return flat(x); });
                  },
                  state, time, mu)
        .function("cr3bp_transition",
                  [](const State& s, double t, double m) {
                      return cr3bp_transition(s, t, m).transform([](const Propagation& x) { return x.transition; });
                  },
                  state, time, mu)
        .function("zero_velocity_curve",
                  [](double m, double c, double extent, int cells) {
                      return zero_velocity_curve(m, c, extent, cells).transform([](const std::vector<Segment>& v) {
                          std::vector<std::array<double, 2>> out;
                          for (const Segment& s : v) {
                              out.push_back(s.from);
                              out.push_back(s.to);
                          }
                          return out;
                      });
                  },
                  mu, scalars(-1.0, 5.0), scalars(-1.0, 3.0), small_int(-1, 40))
        .function("correct_periodic_orbit",
                  [](const State& s, double m, Held h) {
                      return correct_periodic_orbit(s, m, h).transform([](const PeriodicOrbit& o) { return flat(o); });
                  },
                  state, mu, holds())
        .function("lyapunov_orbit",
                  [](double m, int p, double a) {
                      return lyapunov_orbit(m, p, a).transform([](const PeriodicOrbit& o) { return flat(o); });
                  },
                  mu, small_int(0, 4), scalars(-0.01, 0.05))
        .function("halo_orbit",
                  [](int p, double h) {
                      return halo_orbit(0.012150585, p, h).transform([](const PeriodicOrbit& o) { return flat(o); });
                  },
                  small_int(0, 3), scalars(-0.04, 0.04))
        .function("continue_family",
                  [](const PeriodicOrbit& o, double m, Held h, double step, int n) {
                      return continue_family(o, m, h, step, n).transform([](const std::vector<PeriodicOrbit>& v) {
                          return v.size();
                      });
                  },
                  orbits(), mu, holds(), scalars(-0.01, 0.01), small_int(-1, 3))
        .function("linear_libration_state",
                  [](double m, int p, double ax, double az, double a, double b) {
                      return linear_libration_state(m, p, ax, az, a, b).transform(
                          [](const State& x) { return flat(x); });
                  },
                  mu, small_int(0, 4), scalars(-0.1, 0.1), scalars(-0.1, 0.1), scalars(-7.0, 7.0),
                  scalars(-7.0, 7.0))
        .function("manifold_states",
                  [](const PeriodicOrbit& o, double m, bool stable, double offset, int n) {
                      return manifold_states(o, m, stable ? Manifold::stable : Manifold::unstable, offset, n)
                          .transform([](const std::vector<State>& v) {
                              std::vector<Vec3> out;
                              for (const State& s : v) {
                                  out.push_back(s.r);
                                  out.push_back(s.v);
                              }
                              return out;
                          });
                  },
                  orbits(), mu, fuzz::Arbitrary<bool>::make(), scalars(-1e-4, 1e-4), small_int(-1, 4))
        .function("nbody_integrate",
                  [](const std::vector<Body>& b, double g, double t, int steps) {
                      return nbody_integrate(b, g, t, static_cast<std::size_t>(std::max(steps, 0)))
                          .transform([](const std::vector<Body>& x) { return flat(x); });
                  },
                  bodies(), scalars(-0.1, 2.0), time, small_int(-1, 100))
        .function("nbody_invariants",
                  [](const std::vector<Body>& b, double g) {
                      return nbody_invariants(b, g).transform([](const Invariants& x) {
                          return std::array{Vec3{x.energy, 0.0, 0.0}, x.momentum, x.angular_momentum, x.centre_of_mass};
                      });
                  },
                  bodies(), scalars(-0.1, 2.0))
        .function("figure_eight",
                  [](bool) {
                      const Choreography eight = figure_eight();
                      return flat(std::vector<Body>(eight.bodies.begin(), eight.bodies.end()));
                  },
                  fuzz::Arbitrary<bool>::make())
        .function("hill_jacobi_constant", hill_jacobi_constant, state)
        .function("hill_propagate",
                  [](const State& s, double t) {
                      return hill_propagate(s, t).transform([](const State& x) { return flat(x); });
                  },
                  state, time)
        .function("edelbaum_delta_v", edelbaum_delta_v, scalars(-1.0, 10.0), scalars(-1.0, 10.0),
                  scalars(-2.5, 2.5));

    suite.law("jacobi_is_conserved", jacobi_is_conserved, state, fuzz::reals(-4.0, 4.0))
        .law("transition_holds", transition_holds, state, fuzz::reals(-2.0, 2.0))
        .law("orbits_close", orbits_close, fuzz::one_of(std::vector{0.012150585, 3.0404e-6, 0.001}),
             small_int(1, 2), fuzz::reals(0.005, 0.2))
        .law("nbody_conserves", nbody_conserves, bodies(), fuzz::reals(-0.5, 0.5))
        .law("close_passages",
             [](const State& s, double height, double drift, double t, std::int64_t restricted) {
                 return close_passages(s, height, drift, t, restricted == 1);
             },
             state, fuzz::reals(0.02, 0.3), fuzz::magnitudes(-8.0, -1.0), fuzz::reals(0.01, 1.0), fuzz::integers(0, 1))
        .law("hill_is_conserved", hill_is_conserved, state, fuzz::reals(-3.0, 3.0));
    return suite.run();
}
