// Fuzz tests for nimblecas.regularisation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.astrodynamics;
import nimblecas.regularisation;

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

auto states() -> fuzz::Domain<State> {
    return {.draw = [](fuzz::Source& s) {
        const auto entry = [&] { return s.chance(0.02) ? fuzz::any_real().draw(s) : 4.0 * s.unit() - 2.0; };
        State out{{entry(), entry(), entry()}, {entry(), entry(), entry()}};
        if (s.chance(0.1)) {
            out.r[2] = 0.0;
            out.v[2] = 0.0;
        }
        return out;
    }};
}
auto values(double lo, double hi) -> fuzz::Domain<double> {
    return fuzz::mixed(fuzz::reals(lo, hi), fuzz::any_real(), 0.03);
}

auto flat(const State& s) -> std::array<Vec3, 2> { return {s.r, s.v}; }
auto gap(const State& a, const State& b) -> double {
    return std::hypot(a.r[0] - b.r[0], a.r[1] - b.r[1], a.r[2] - b.r[2]) +
           std::hypot(a.v[0] - b.v[0], a.v[1] - b.v[1], a.v[2] - b.v[2]);
}
auto ordinary(const State& s) -> bool {
    const double r = std::hypot(s.r[0], s.r[1], s.r[2]);
    return r > 0.3 && r < 4.0 && std::hypot(s.v[0], s.v[1], s.v[2]) < 3.0;
}

auto round_trip(const State& s) -> fuzz::Verdict {
    if (!ordinary(s)) {
        return fuzz::skip();
    }
    const auto back = ks_from_state(s).and_then(ks_to_state);
    return back && gap(*back, s) <= 1e-12 ? fuzz::pass() : fuzz::Verdict{"not the same state"};
}

// The regularised integrations against the universal-variable solution.
auto agrees_with_kepler(const State& s, double t, double alpha) -> fuzz::Verdict {
    if (!ordinary(s)) {
        return fuzz::skip();
    }
    const auto exact = propagate(s, t, 1.0);
    if (!exact) {
        return fuzz::skip();
    }
    // The error is measured where the state is smooth: away from a close passage.
    const double size = 1.0 + std::hypot(exact->v[0], exact->v[1], exact->v[2]);
    const auto ks = propagate_ks(s, t, 1.0);
    const Vec3 h{s.r[1] * s.v[2] - s.r[2] * s.v[1], s.r[2] * s.v[0] - s.r[0] * s.v[2],
                 s.r[0] * s.v[1] - s.r[1] * s.v[0]};
    if (std::hypot(h[0], h[1], h[2]) < 0.2 || std::hypot(exact->r[0], exact->r[1], exact->r[2]) < 0.2) {
        return fuzz::skip();
    }
    if (!ks || gap(ks->state, *exact) > 1e-7 * size) {
        return std::format("KS off by {}", ks ? gap(ks->state, *exact) : -1.0);
    }
    const auto other = propagate_sundman(s, t, 1.0, alpha);
    return other && gap(other->state, *exact) <= 1e-7 * size ? fuzz::pass() : fuzz::Verdict{"Sundman off"};
}

// Sundman's time through a close passage: the answer in KS variables, or a refusal.
auto close_passages(const State& s, double slowness, double t, double alpha) -> fuzz::Verdict {
    if (!ordinary(s)) {
        return fuzz::skip();
    }
    const State start{s.r, {s.v[0] * slowness, s.v[1] * slowness, s.v[2] * slowness}};
    const auto ks = propagate_ks(start, t, 1.0);
    if (!ks) {
        return fuzz::skip();
    }
    const Vec3& r = ks->state.r;
    const auto other = propagate_sundman(start, t, 1.0, alpha);
    if (!other || std::hypot(r[0], r[1], r[2]) < 0.1) {
        return fuzz::skip();
    }
    const Vec3& q = other->state.r;
    const double off = std::hypot(q[0] - r[0], q[1] - r[1], q[2] - r[2]);
    return off <= 1e-5 ? fuzz::pass() : fuzz::Verdict{std::format("off by {}", off)};
}

// The same motion in other units of length and time.
auto units(const State& s, double t, double length, double time, double alpha) -> fuzz::Verdict {
    if (!ordinary(s)) {
        return fuzz::skip();
    }
    const auto scale = [](const State& x, double a, double b) {
        return State{{x.r[0] * a, x.r[1] * a, x.r[2] * a}, {x.v[0] * b, x.v[1] * b, x.v[2] * b}};
    };
    const State other = scale(s, length, length / time);
    const double mu = length * (length / time) * (length / time);
    for (const auto& [here, there] :
         {std::pair{propagate_ks(s, t, 1.0), propagate_ks(other, t * time, mu)},
          std::pair{propagate_sundman(s, t, 1.0, alpha), propagate_sundman(other, t * time, mu, alpha)}}) {
        if (!here || std::hypot(here->state.r[0], here->state.r[1], here->state.r[2]) < 0.1) {
            continue;
        }
        if (!there) {
            return std::string{to_string_view(there.error())};
        }
        const auto same = scale(there->state, 1.0 / length, time / length);
        if (std::hypot(same.r[0] - here->state.r[0], same.r[1] - here->state.r[1], same.r[2] - here->state.r[2]) > 1e-6) {
            return "another orbit";
        }
    }
    return fuzz::pass();
}

// Under a constant push, going and coming back returns the start, and the energy changes by the
// work of the push.
auto push_and_return(const State& s, double t, double a) -> fuzz::Verdict {
    if (!ordinary(s)) {
        return fuzz::skip();
    }
    const Vec3 push{a, -0.5 * a, 0.25 * a};
    const Acceleration constant = [push](double, const State&) -> Result<Vec3> { return push; };
    const auto there = propagate_ks(s, t, 1.0, constant);
    if (!there || !ordinary(there->state)) {
        return fuzz::skip();
    }
    const auto energy = [&push](const State& x) {
        double out = -1.0 / std::hypot(x.r[0], x.r[1], x.r[2]);
        for (std::size_t i = 0; i < 3; ++i) {
            out += 0.5 * x.v.at(i) * x.v.at(i) - push.at(i) * x.r.at(i);
        }
        return out;
    };
    if (std::abs(energy(there->state) - energy(s)) > 1e-8) {
        return "energy";
    }
    const auto back = propagate_ks(there->state, -t, 1.0, constant);
    return back && gap(back->state, s) <= 1e-6 ? fuzz::pass() : fuzz::Verdict{"no way back"};
}

auto flat_result(const Result<RegularisedResult>& r) {
    return r.transform([](const RegularisedResult& x) { return flat(x.state); });
}

}  // namespace

auto main() -> int {
    const auto state = states();
    return fuzz::Suite("fuzz: nimblecas.regularisation", 150)
        .function("ks_from_state",
                  [](const State& s) {
                      return ks_from_state(s).transform([](const KsState& k) { return std::array{k.u, k.w}; });
                  },
                  state)
        .function("ks_to_state",
                  [](const State& a) {
                      const KsState k{{a.r[0], a.r[1], a.r[2], a.v[0]}, {a.v[1], a.v[2], a.r[0], a.r[1]}};
                      return ks_to_state(k).transform([](const State& x) { return flat(x); });
                  },
                  state)
        .function("levi_civita_from_state",
                  [](const State& s) {
                      return levi_civita_from_state(s).transform(
                          [](const LeviCivitaState& k) { return std::array{k.u, k.w}; });
                  },
                  state)
        .function("levi_civita_to_state",
                  [](const State& a) {
                      return levi_civita_to_state({{a.r[0], a.r[1]}, {a.v[0], a.v[1]}}).transform(
                          [](const State& x) { return flat(x); });
                  },
                  state)
        .function("propagate_ks",
                  [](const State& s, double t, double mu) { return flat_result(propagate_ks(s, t, mu, {}, 500)); },
                  state, values(-10.0, 10.0), values(0.1, 3.0))
        .function("propagate_sundman",
                  [](const State& s, double t, double mu, double alpha) {
                      return flat_result(propagate_sundman(s, t, mu, alpha, {}, 500));
                  },
                  state, values(-10.0, 10.0), values(0.1, 3.0), values(-0.5, 2.5))
        .law("KS round trip", round_trip, state)
        .law("the regularised motion is Kepler's", agrees_with_kepler, state, fuzz::reals(-6.0, 6.0),
             fuzz::reals(0.0, 2.0))
        .law("close passages", close_passages, state, fuzz::magnitudes(-8.0, 0.0), fuzz::reals(-9.0, 9.0),
             fuzz::reals(0.0, 2.0))
        .law("units", units, state, fuzz::reals(-6.0, 6.0), fuzz::magnitudes(-30.0, 30.0), fuzz::magnitudes(-20.0, 20.0),
             fuzz::reals(0.0, 2.0))
        .law("a push and back", push_and_return, state, fuzz::reals(-3.0, 3.0), fuzz::reals(-0.05, 0.05))
        .run();
}
