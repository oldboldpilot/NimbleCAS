// Fuzz tests for nimblecas.orbit_determination (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.orbit_determination;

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

constexpr double kMu = 398600.4418;
constexpr double kPi = std::numbers::pi;

auto length(const Vec3& a) -> double { return std::hypot(a[0], a[1], a[2]); }
auto gap(const Vec3& a, const Vec3& b) -> double { return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]); }
auto pick(fuzz::Source& s, double lo, double hi) -> double { return lo + (hi - lo) * s.unit(); }
auto hostile(fuzz::Source& s, double usual, double chance = 0.03) -> double {
    return s.chance(chance) ? fuzz::any_real().draw(s) : usual;
}
auto vector_of(fuzz::Source& s, double size) -> Vec3 {
    return {hostile(s, size * pick(s, -1.0, 1.0)), hostile(s, size * pick(s, -1.0, 1.0)),
            hostile(s, size * pick(s, -1.0, 1.0))};
}

auto vectors() -> fuzz::Domain<Vec3> {
    return {.draw = [](fuzz::Source& s) {
        Vec3 v = vector_of(s, std::pow(10.0, pick(s, 2.0, 5.0)));
        if (s.chance(0.05)) {
            v = {0.0, 0.0, s.chance(0.5) ? 0.0 : 7000.0};
        }
        return v;
    }};
}
auto orbit(fuzz::Source& s) -> State {
    const double perigee = pick(s, 6700.0, 12000.0);
    const double e = s.chance(0.2) ? 0.0 : pick(s, 0.0, 0.4);
    const ClassicalElements el{perigee * (1.0 + e), e, pick(s, 0.05, 2.9), pick(s, 0.0, 6.2), pick(s, 0.0, 6.2),
                               pick(s, -3.1, 3.1)};
    return state_from_classical(el, kMu).transform([&](const auto& value) -> State { return value; }).value_or(State{});
}
auto states() -> fuzz::Domain<State> {
    return {.draw = [](fuzz::Source& s) {
        if (s.chance(0.75)) {
            return orbit(s);
        }
        State out{vector_of(s, 1e4), vector_of(s, 10.0)};
        if (s.chance(0.2)) {
            out.v = out.r;
        }
        return out;
    }};
}

// An orbit and three observers some thousands of kilometres from it.
struct Scene {
    State truth;
    double step = 0.0;
    std::array<Vec3, 3> station{};
};

auto scenes(double lo, double hi) -> fuzz::Domain<Scene> {
    return {.draw = [lo, hi](fuzz::Source& s) {
        Scene c{orbit(s), pick(s, lo, hi), {}};
        const double n = length(c.truth.r);
        Vec3 base{};
        for (std::size_t i = 0; i < 3; ++i) {
            base.at(i) = c.truth.r.at(i) / n * 6378.0 + pick(s, -1500.0, 1500.0);
        }
        for (std::size_t k = 0; k < 3; ++k) {
            const double t = (static_cast<double>(k) - 1.0) * c.step;
            // A station that turns with the Earth.
            const double turn = 7.29e-5 * t;
            c.station.at(k) = {base[0] * std::cos(turn) - base[1] * std::sin(turn),
                               base[0] * std::sin(turn) + base[1] * std::cos(turn), base[2]};
        }
        return c;
    }};
}

auto sightings_of(const Scene& c) -> Result<std::array<Sighting, 3>> {
    std::array<Sighting, 3> out{};
    for (std::size_t k = 0; k < 3; ++k) {
        const double t = (static_cast<double>(k) - 1.0) * c.step;
        const auto there = propagate(c.truth, t, kMu);
        if (!there) {
            return make_error<std::array<Sighting, 3>>(there.error());
        }
        const Vec3& s = c.station.at(k);
        out.at(k) = {t, s, {there->r[0] - s[0], there->r[1] - s[1], there->r[2] - s[2]}};
    }
    return out;
}

auto sighting_triples() -> fuzz::Domain<std::array<Sighting, 3>> {
    return {.draw = [](fuzz::Source& s) {
        if (s.chance(0.6)) {
            if (const auto made = sightings_of(scenes(10.0, 900.0).draw(s))) {
                return *made;
            }
        }
        std::array<Sighting, 3> out{};
        double t = 0.0;
        for (Sighting& x : out) {
            t += hostile(s, pick(s, -10.0, 500.0));
            x = {t, vector_of(s, 8000.0), vector_of(s, 1.0)};
        }
        return out;
    }};
}

// Three positions of an orbit a little apart, or anything.
auto arcs() -> fuzz::Domain<std::array<Vec3, 3>> {
    return {.draw = [](fuzz::Source& s) {
        const State at = orbit(s);
        const double step = pick(s, 5.0, 60.0);
        const auto a = propagate(at, -step, kMu);
        const auto b = propagate(at, step, kMu);
        std::array<Vec3, 3> out{a ? a->r : Vec3{}, at.r, b ? b->r : Vec3{}};
        if (s.chance(0.3)) {
            out.at(s.below(3)) = vector_of(s, 1e4);
        }
        return out;
    }};
}

auto observations() -> fuzz::Domain<Observation> {
    return {.draw = [](fuzz::Source& s) {
        return Observation{.time = hostile(s, pick(s, -2000.0, 2000.0)),
                           .kind = static_cast<Measurement>(s.below(3)),
                           .station = vector_of(s, 7000.0),
                           .station_velocity = vector_of(s, 0.5),
                           .value = hostile(s, pick(s, -7.0, 1e4)),
                           .value2 = hostile(s, pick(s, -1.5, 1.5)),
                           .sigma = hostile(s, std::pow(10.0, pick(s, -6.0, 1.0)))};
    }};
}
auto matrices(double size) -> fuzz::Domain<Matrix6> {
    return {.draw = [size](fuzz::Source& s) {
        Matrix6 m{};
        for (std::size_t i = 0; i < 6; ++i) {
            m.at(i).at(i) = hostile(s, pick(s, 0.0, size) * (i < 3 ? 1.0 : 1e-6), 0.02);
        }
        if (s.chance(0.1)) {
            m.at(s.below(6)).at(s.below(6)) = fuzz::any_real().draw(s);
        }
        return m;
    }};
}
auto filters() -> fuzz::Domain<Filter> {
    return fuzz::one_of(std::vector{Filter::extended, Filter::unscented});
}
auto scalars(double lo, double hi) -> fuzz::Domain<double> {
    return {.draw = [lo, hi](fuzz::Source& s) { return hostile(s, pick(s, lo, hi)); }};
}

auto flat(const State& s) -> std::array<Vec3, 2> { return {s.r, s.v}; }
auto flat(const std::vector<State>& all) -> std::vector<Vec3> {
    std::vector<Vec3> out;
    for (const State& s : all) {
        out.push_back(s.r);
        out.push_back(s.v);
    }
    return out;
}

auto observe(const Scene& c, Measurement kind, double t) -> std::optional<Observation> {
    const auto there = propagate(c.truth, t, kMu);
    if (!there) {
        return std::nullopt;
    }
    Observation o{.time = t, .kind = kind, .station = c.station[1], .sigma = kind == Measurement::range ? 0.01 : 1e-5};
    const auto value = predicted_observation(*there, o);
    if (!value) {
        return std::nullopt;
    }
    o.value = (*value)[0];
    o.value2 = (*value)[1];
    return o;
}

// --- Laws ----------------------------------------------------------------------------------------

struct Three {
    std::array<State, 3> at;
    double step;
};

auto three(const State& s, double step) -> std::optional<Three> {
    // The laws are about orbits one could observe: below 100 km/s, within a million kilometres and
    // not nearly a straight line through the centre, where three positions fix no velocity.
    const Vec3 h{s.r[1] * s.v[2] - s.r[2] * s.v[1], s.r[2] * s.v[0] - s.r[0] * s.v[2],
                 s.r[0] * s.v[1] - s.r[1] * s.v[0]};
    if (!(length(s.v) < 100.0) || !(length(s.r) < 1e6) || !(length(h) > 0.01 * length(s.r) * length(s.v))) {
        return std::nullopt;
    }
    // Gibbs needs the three within one revolution.
    const double r = length(s.r);
    const double inverse = 2.0 / r - (s.v[0] * s.v[0] + s.v[1] * s.v[1] + s.v[2] * s.v[2]) / kMu;
    if (inverse > 0.0 && 2.0 * step >= 0.95 * 2.0 * kPi / std::sqrt(kMu * inverse * inverse * inverse)) {
        return std::nullopt;
    }
    const auto a = propagate(s, -step, kMu);
    const auto b = propagate(s, step, kMu);
    if (!a || !b) {
        return std::nullopt;
    }
    return Three{{*a, s, *b}, step};
}

auto gibbs_finds_the_velocity(const State& s, double step) -> fuzz::Verdict {
    const auto c = three(s, step);
    if (!c) {
        return fuzz::skip();
    }
    const auto v = gibbs(c->at[0].r, c->at[1].r, c->at[2].r, kMu, 1e-7);
    if (!v) {
        return v == std::unexpected(MathError::not_implemented) ? fuzz::skip()
                                                        : fuzz::Verdict{std::string{to_string_view(v.error())}};
    }
    return gap(*v, s.v) <= 1e-8 * length(s.v) ? fuzz::pass() : fuzz::Verdict{std::format("{}", gap(*v, s.v))};
}

// The truncation error of the series falls as the square of the spacing.
auto herrick_gibbs_on_short_arcs(const State& s, double step) -> fuzz::Verdict {
    const auto c = three(s, step);
    if (!c) {
        return fuzz::skip();
    }
    const auto v = herrick_gibbs(c->at[0].r, c->at[1].r, c->at[2].r, -step, 0.0, step, kMu, 1e-7);
    if (!v) {
        return v == std::unexpected(MathError::not_implemented) ? fuzz::skip()
                                                        : fuzz::Verdict{std::string{to_string_view(v.error())}};
    }
    // The step in units of the faster of the turning of the radius and the time of free fall.
    const double r = length(s.r);
    const double angle = step * std::max(length(s.v) / r, std::sqrt(kMu / r / r / r));
    return gap(*v, s.v) <= (std::pow(angle, 4.0) + 1e-9) * length(s.v)
               ? fuzz::pass()
               : fuzz::Verdict{std::format("{} at {}", gap(*v, s.v) / length(s.v), angle)};
}

// Whatever an angles-only method returns reproduces the three directions.
auto reproduces(const std::array<Sighting, 3>& seen, const State& s) -> bool {
    for (const Sighting& o : seen) {
        const auto there = propagate(s, o.time - seen[1].time, kMu);
        if (!there) {
            return false;
        }
        const Vec3 d{there->r[0] - o.station[0], there->r[1] - o.station[1], there->r[2] - o.station[2]};
        const double a = length(d);
        const double b = length(o.direction);
        const Vec3 miss{d[0] / a - o.direction[0] / b, d[1] / a - o.direction[1] / b,
                        d[2] / a - o.direction[2] / b};
        if (!(length(miss) <= 1e-9)) {
            return false;
        }
    }
    return true;
}

auto angles_answers_hold(const std::array<Sighting, 3>& seen, bool laplace) -> fuzz::Verdict {
    const auto found = laplace ? laplace_angles(seen, kMu) : gauss_angles(seen, kMu);
    if (!found) {
        return fuzz::skip();
    }
    return std::ranges::all_of(*found, [&](const State& s) { return reproduces(seen, s); })
               ? fuzz::pass()
               : fuzz::Verdict{"an orbit that misses the observations"};
}

auto double_r_answers_hold(const Scene& c, double first, double last) -> fuzz::Verdict {
    const auto seen = sightings_of(c);
    if (!seen) {
        return fuzz::skip();
    }
    const auto s = double_r(*seen, first * length((*seen)[0].direction), last * length((*seen)[2].direction), kMu,
                            false);
    if (!s) {
        return fuzz::skip();
    }
    return reproduces(*seen, *s) ? fuzz::pass() : fuzz::Verdict{"misses the observations"};
}

auto least_squares_finds_the_orbit(const Scene& c, const Vec3& error) -> fuzz::Verdict {
    std::vector<Observation> data;
    for (int k = -6; k <= 6; ++k) {
        for (const Measurement kind : {Measurement::direction, Measurement::range, Measurement::range_rate}) {
            const auto o = observe(c, kind, 60.0 * k);
            if (!o) {
                return fuzz::skip();
            }
            data.push_back(*o);
        }
    }
    State guess = c.truth;
    for (std::size_t i = 0; i < 3; ++i) {
        guess.r.at(i) += error.at(i);
    }
    const auto fit = batch_least_squares(data, guess, 0.0, kMu, 50);
    if (!fit) {
        return std::format("{}", to_string_view(fit.error()));
    }
    return gap(fit->state.r, c.truth.r) <= 1e-4 ? fuzz::pass()
                                                : fuzz::Verdict{std::format("{} km", gap(fit->state.r, c.truth.r))};
}

// With noise-free data a filter started on the truth stays on it.
auto filter_keeps_the_truth(const Scene& c, Filter filter) -> fuzz::Verdict {
    Matrix6 p{};
    for (std::size_t i = 0; i < 3; ++i) {
        p.at(i).at(i) = 1e-4;
        p.at(3 + i).at(3 + i) = 1e-10;
    }
    auto estimate = orbit_estimate(c.truth, p);
    for (int k = 1; k <= 5 && estimate; ++k) {
        const auto o = observe(c, k % 2 == 0 ? Measurement::range : Measurement::direction, 30.0 * k);
        if (!o) {
            return fuzz::skip();
        }
        estimate = orbit_predict(*estimate, 30.0, kMu, {}, filter);
        if (!estimate) {
            break;
        }
        const auto next = orbit_update(*estimate, *o, filter);
        if (!next) {
            return std::format("{}", to_string_view(next.error()));
        }
        estimate = next->state;
    }
    const auto last = propagate(c.truth, 150.0, kMu);
    if (!estimate || !last) {
        return "the filter stopped";
    }
    const double error = gap({estimate->x[0], estimate->x[1], estimate->x[2]}, last->r);
    return error <= 0.02 ? fuzz::pass() : fuzz::Verdict{std::format("{} km", error)};
}

}  // namespace

auto main() -> int {
    fuzz::Suite suite("nimblecas.orbit_determination", 300);
    const auto positions = vectors();
    const auto mu = scalars(-1.0, 1e6);
    const auto tolerance = scalars(-0.1, 0.1);

    suite.function("gibbs", gibbs, positions, positions, positions, mu, tolerance)
        .function("herrick_gibbs",
                  [](const std::array<Vec3, 3>& r, double t1, double t2, double t3, double m, double tol) {
                      return herrick_gibbs(r[0], r[1], r[2], t1, t2, t3, m, tol);
                  },
                  arcs(), scalars(-100.0, 0.0), scalars(-1.0, 1.0), scalars(0.0, 100.0), mu, tolerance)
        .function("line_of_sight_direction", line_of_sight_direction, scalars(-7.0, 7.0), scalars(-1.7, 1.7))
        .function("gauss_angles",
                  [](const std::array<Sighting, 3>& s) {
                      return gauss_angles(s, kMu).transform([](const std::vector<State>& x) { return flat(x); });
                  },
                  sighting_triples())
        .function("laplace_angles",
                  [](const std::array<Sighting, 3>& s) {
                      return laplace_angles(s, kMu).transform([](const std::vector<State>& x) { return flat(x); });
                  },
                  sighting_triples())
        .function("double_r",
                  [](const std::array<Sighting, 3>& s, double a, double b, bool back) {
                      return double_r(s, a, b, kMu, back).transform([](const State& x) { return flat(x); });
                  },
                  sighting_triples(), scalars(-100.0, 2e4), scalars(-100.0, 2e4), fuzz::Arbitrary<bool>::make())
        .function("predicted_observation", predicted_observation, states(), observations())
        .function("batch_least_squares",
                  [](const Scene& c, const Observation& odd, double error, double epoch, int limit) {
                      std::vector<Observation> data;
                      if (odd.time > 0.0) {
                          data.push_back(odd);
                      }
                      for (int k = -3; k <= 3; ++k) {
                          if (const auto o = observe(c, static_cast<Measurement>((k + 3) % 3), 60.0 * k)) {
                              data.push_back(*o);
                          }
                      }
                      State guess = c.truth;
                      guess.r[0] += error;
                      return batch_least_squares(data, guess, epoch, kMu, limit).transform(
                          [](const Fit& f) { return flat(f.state); });
                  },
                  scenes(30.0, 60.0), observations(), scalars(-50.0, 50.0), scalars(-10.0, 10.0),
                  fuzz::mapped(fuzz::integers(-1, 12), [](std::int64_t v) { return static_cast<int>(v); }))
        .function("orbit_estimate",
                  [](const State& s, const Matrix6& p) {
                      return orbit_estimate(s, p).transform([](const kalman::KalmanState& x) { return x.x; });
                  },
                  states(), matrices(100.0))
        .function("orbit_predict",
                  [](const State& s, double dt, const Matrix6& q, Filter f) {
                      Matrix6 p{};
                      for (std::size_t i = 0; i < 6; ++i) {
                          p.at(i).at(i) = i < 3 ? 1.0 : 1e-6;
                      }
                      return orbit_estimate(s, p)
                          .and_then([&](const kalman::KalmanState& e) { return orbit_predict(e, dt, kMu, q, f); })
                          .transform([](const kalman::KalmanState& x) { return x.x; });
                  },
                  states(), scalars(-5000.0, 5000.0), matrices(1e-3), filters())
        .function("orbit_update",
                  [](const State& s, const Observation& o, const Matrix6& p, Filter f) {
                      return orbit_estimate(s, p)
                          .and_then([&](const kalman::KalmanState& e) { return orbit_update(e, o, f); })
                          .transform([](const kalman::KalmanUpdateResult& x) { return x.state.x; });
                  },
                  states(), observations(), matrices(100.0), filters());

    suite.law("gibbs_finds_the_velocity", gibbs_finds_the_velocity, states(), fuzz::reals(60.0, 2000.0))
        .law("herrick_gibbs_on_short_arcs", herrick_gibbs_on_short_arcs, states(), fuzz::reals(1.0, 60.0))
        .law("angles_answers_hold", angles_answers_hold, sighting_triples(), fuzz::Arbitrary<bool>::make())
        .law("double_r_answers_hold", double_r_answers_hold, scenes(60.0, 600.0), fuzz::reals(0.8, 1.2),
             fuzz::reals(0.8, 1.2))
        .law("least_squares_finds_the_orbit", least_squares_finds_the_orbit, scenes(30.0, 60.0), fuzz::Domain<Vec3>{
                 .draw = [](fuzz::Source& s) {
                     return Vec3{pick(s, -20.0, 20.0), pick(s, -20.0, 20.0), pick(s, -20.0, 20.0)};
                 }})
        .law("filter_keeps_the_truth", filter_keeps_the_truth, scenes(30.0, 60.0), filters());
    return suite.run();
}
